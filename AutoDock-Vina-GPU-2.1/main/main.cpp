/*

   Copyright (c) 2006-2010, The Scripps Research Institute

   Licensed under the Apache License, Version 2.0 (the "License");
   you may not use this file except in compliance with the License.
   You may obtain a copy of the License at

	   http://www.apache.org/licenses/LICENSE-2.0

   Unless required by applicable law or agreed to in writing, software
   distributed under the License is distributed on an "AS IS" BASIS,
   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
   See the License for the specific language governing permissions and
   limitations under the License.

   Author: Dr. Oleg Trott <ot14@columbia.edu>,
		   The Olson Lab,
		   The Scripps Research Institute

*/

#include <iostream>
#include <string>
#include <exception>
#include <vector> // ligand paths
#include <cmath> // for ceila
#include <boost/program_options.hpp>
#include <boost/filesystem/fstream.hpp>
#include <boost/filesystem/exception.hpp>
#include <boost/version.hpp>
#if BOOST_VERSION < 108700
// filesystem::basename -- vestigial: nothing in this file calls it, and the header
// was removed in Boost 1.87. Kept for older Boost so those builds stay unchanged.
#include <boost/filesystem/convenience.hpp>
#endif
#include <boost/thread/thread.hpp> // hardware_concurrency // FIXME rm ?
#include "parse_pdbqt.h"
#include "parallel_mc.h"
#include "file.h"
#include "cache.h"
#include "non_cache.h"
#include "naive_non_cache.h"
#include "parse_error.h"
#include "everything.h"
#include "weighted_terms.h"
#include "current_weights.h"
#include "quasi_newton.h"
#include "tee.h"
#include "coords.h" // add_to_output_container
#include "main_procedure_cl.h"
#include <experimental/filesystem>
#include "tether.h"          // scaffold position tethering
#include "prepare_tether.h"  // --prepare_tether (non-docking scaffold prep)
#include "cluster.h"         // --cluster_ligands (non-docking scaffold clusterer)
#include "kernel2.h"         // MAX_NUM_OF_TETHERS (device tether-table capacity)
#include <fstream>
#include <sstream>
#include <iomanip>
#include <limits>
#include <boost/algorithm/string.hpp>

using boost::filesystem::path;

path make_path(const std::string& str) {
	//return path(str, boost::filesystem::native);
	return path(str);
}

void doing(int verbosity, const std::string& str, tee& log) {
	if (verbosity > 1) {
		log << str << std::string(" ... ");
		log.flush();
	}
}

void done(int verbosity, tee& log) {
	if (verbosity > 1) {
		log << "done.";
		log.endl();
	}
}
std::string default_output(const std::string& input_name) {
	std::string tmp = input_name;
	if (tmp.size() >= 6 && tmp.substr(tmp.size() - 6, 6) == ".pdbqt")
		tmp.resize(tmp.size() - 6); // FIXME?
	return tmp + "_out.pdbqt";
}

void write_all_output(model& m, const output_container& out, sz how_many,
	const std::string& output_name,
	const std::vector<std::string>& remarks) {
	if (out.size() < how_many)
		how_many = out.size();
	VINA_CHECK(how_many <= remarks.size());
	ofile f(make_path(output_name));
	VINA_FOR(i, how_many) {
		m.set(out[i].c);
		m.write_model(f, i + 1, remarks[i]); // so that model numbers start with 1
	}
}

void do_randomization(model& m,
	const std::string& out_name,
	const vec& corner1, const vec& corner2, int seed, int verbosity, tee& log) {
	conf init_conf = m.get_initial_conf();
	rng generator(static_cast<rng::result_type>(seed));
	if (verbosity > 1) {
		log << "Using random seed: " << seed;
		log.endl();
	}
	const sz attempts = 10000;
	conf best_conf = init_conf;
	fl best_clash_penalty = 0;
	VINA_FOR(i, attempts) {
		conf c = init_conf;
		c.randomize(corner1, corner2, generator);
		m.set(c);
		fl penalty = m.clash_penalty();
		if (i == 0 || penalty < best_clash_penalty) {
			best_conf = c;
			best_clash_penalty = penalty;
		}
	}
	m.set(best_conf);
	if (verbosity > 1) {
		log << "Clash penalty: " << best_clash_penalty; // FIXME rm?
		log.endl();
	}
	m.write_structure(make_path(out_name));
}

void refine_structure(model& m, const precalculate& prec, non_cache& nc, output_type& out, const vec& cap, sz max_steps = 1000) {
	change g(m.get_size());
	quasi_newton quasi_newton_par;
	quasi_newton_par.max_steps = max_steps;
	const fl slope_orig = nc.slope;
	VINA_FOR(p, 5) {
		nc.slope = 100 * std::pow(10.0, 2.0 * p);
		quasi_newton_par(m, prec, nc, out, g, cap);
		m.set(out.c); // just to be sure
		if (nc.within(m))
			break;
	}
	out.coords = m.get_heavy_atom_movable_coords();
	if (!nc.within(m))
		out.e = max_fl;
	nc.slope = slope_orig;
}

std::string vina_remark(fl e, fl lb, fl ub) {
	std::ostringstream remark;
	remark.setf(std::ios::fixed, std::ios::floatfield);
	remark.setf(std::ios::showpoint);
	remark << "REMARK VINA RESULT: "
		<< std::setw(9) << std::setprecision(1) << e
		<< "  " << std::setw(9) << std::setprecision(3) << lb
		<< "  " << std::setw(9) << std::setprecision(3) << ub
		<< '\n';
	return remark.str();
}

// ============================================================================
// Scaffold position tethering (flat-bottom quadratic restraints).
// Ported from the CPU fork (src/lib/vina.cpp). That fork carries this logic on
// its Vina class; this repo predates that class, so the same logic lives here
// as free functions taking `model&`. Behavior is intended to be identical.
// ============================================================================

// One scaffold atom given by COORDINATE (no index), for --tether_reference.
struct tether_reference_atom {
	vec pos;    // reference coordinate (x, y, z)
	double tol; // NaN => use the global --tether_tol
};

// Reads a tether file: one restraint per line, "atom x y z tol", '#' comments.
std::vector<tether_restraint> read_tether_file(const std::string& filename, double global_k) {
	if (!std::isfinite(global_k) || global_k < 0)
		throw std::runtime_error("Tether force constant k must be finite and >= 0.");
	std::ifstream in(filename.c_str());
	if (!in)
		throw std::runtime_error("Cannot open tether file: " + filename);

	std::vector<tether_restraint> tethers;
	std::string line;
	int line_number = 0;
	while (std::getline(in, line)) {
		++line_number;
		std::string trimmed = boost::algorithm::trim_copy(line);
		if (trimmed.empty() || trimmed[0] == '#')
			continue; // skip blank lines and comments

		std::istringstream ss(trimmed);
		int atom;
		double x, y, z, tol;
		std::string extra;
		if (!(ss >> atom >> x >> y >> z >> tol))
			throw std::runtime_error("Malformed tether file line " + std::to_string(line_number)
			                         + " (expected 'atom x y z tol'): " + line);
		if (ss >> extra)
			throw std::runtime_error("Too many fields on tether file line " + std::to_string(line_number)
			                         + " (expected exactly 5: 'atom x y z tol'): " + line);
		if (atom < 0)
			throw std::runtime_error("Negative atom index on tether file line "
			                         + std::to_string(line_number) + ": " + line);
		if (!std::isfinite(tol) || tol < 0)
			throw std::runtime_error("Negative or non-finite tol on tether file line "
			                         + std::to_string(line_number) + ": " + line);
		tether_restraint t;
		t.atom = (sz)atom;
		t.ref = vec(x, y, z);
		t.k = global_k;
		t.tol = tol;
		tethers.push_back(t);
	}
	return tethers;
}

// Reads a --dihedral_tether_file: lines "torsion_index ref [tol]" with angles in DEGREES
// (# comments allowed). tol optional -> global_tol_deg. Ported verbatim from the CPU fork
// (vina.cpp read_dihedral_tether_file); angles converted to radians for the model.
std::vector<dihedral_restraint> read_dihedral_tether_file(const std::string& filename,
                                                          double global_k, double global_tol_deg) {
	if (!std::isfinite(global_k) || global_k < 0)
		throw std::runtime_error("Dihedral tether force constant k must be finite and >= 0.");
	if (!std::isfinite(global_tol_deg) || global_tol_deg < 0 || global_tol_deg > 180.0)
		throw std::runtime_error("Dihedral tether tolerance must be finite and in [0, 180] degrees.");
	std::ifstream in(filename.c_str());
	if (!in)
		throw std::runtime_error("Cannot open dihedral tether file: " + filename);
	const double deg2rad = pi / 180.0;
	std::vector<dihedral_restraint> tethers;
	std::string line;
	int line_number = 0;
	while (std::getline(in, line)) {
		++line_number;
		std::string trimmed = boost::algorithm::trim_copy(line);
		if (trimmed.empty() || trimmed[0] == '#')
			continue;
		std::istringstream ss(trimmed);
		int torsion_index;
		double ref_deg;
		if (!(ss >> torsion_index >> ref_deg))
			throw std::runtime_error("Malformed dihedral tether file line " + std::to_string(line_number)
			                         + " (expected 'torsion_index ref [tol]'): " + line);
		if (torsion_index < 0)
			throw std::runtime_error("Negative torsion_index on dihedral tether file line "
			                         + std::to_string(line_number) + ": " + line);
		double tol_deg = global_tol_deg;
		std::string tok;
		if (ss >> tok) {
			try { size_t u_=0; tol_deg = std::stod(tok,&u_); if (u_!=tok.size()) throw std::invalid_argument("trailing characters"); }
			catch (const std::exception&) {
				throw std::runtime_error("Malformed tol on dihedral tether file line "
				                         + std::to_string(line_number) + ": " + line);
			}
			std::string extra;
			if (ss >> extra)
				throw std::runtime_error("Too many fields on dihedral tether file line " + std::to_string(line_number)
				                         + " (expected at most 3: 'torsion_index ref [tol]'): " + line);
		}
		if (!std::isfinite(tol_deg) || tol_deg < 0 || tol_deg > 180.0)
			throw std::runtime_error("tol must be in [0, 180] degrees on dihedral tether file line "
			                         + std::to_string(line_number) + ": " + line);
		dihedral_restraint t;
		t.torsion_index = (sz)torsion_index;
		t.ref = ref_deg * deg2rad;
		t.k = global_k;
		t.tol = tol_deg * deg2rad;
		tethers.push_back(t);
	}
	return tethers;
}

// Reads a --tether_reference file: plain "x y z [tol]" list, or a .pdb/.pdbqt
// (ATOM/HETATM records). Format auto-detected.
std::vector<tether_reference_atom> read_tether_reference_file(const std::string& filename) {
	std::ifstream in(filename.c_str());
	if (!in)
		throw std::runtime_error("Cannot open tether reference file: " + filename);

	std::vector<std::string> lines;
	std::string line;
	while (std::getline(in, line))
		lines.push_back(line);

	bool pdb_mode = false;
	std::string lower = boost::algorithm::to_lower_copy(filename);
	if (boost::algorithm::ends_with(lower, ".pdb") || boost::algorithm::ends_with(lower, ".pdbqt"))
		pdb_mode = true;
	if (!pdb_mode) {
		VINA_FOR_IN(i, lines) {
			std::string t = boost::algorithm::trim_left_copy(lines[i]);
			if (boost::algorithm::starts_with(t, "ATOM") || boost::algorithm::starts_with(t, "HETATM")) {
				pdb_mode = true;
				break;
			}
		}
	}

	const double NA = std::numeric_limits<double>::quiet_NaN();
	std::vector<tether_reference_atom> refs;
	int line_number = 0;
	VINA_FOR_IN(i, lines) {
		++line_number;
		const std::string& raw = lines[i];
		if (pdb_mode) {
			// PDB fixed columns 31-54 (0-indexed substrings 30..38, 38..46, 46..54).
			if (!(boost::algorithm::starts_with(raw, "ATOM") || boost::algorithm::starts_with(raw, "HETATM")))
				continue;
			if (raw.size() < 54)
				throw std::runtime_error("Truncated ATOM/HETATM record on tether reference file line "
				                         + std::to_string(line_number) + ": " + raw);
			try {
				double x = std::stod(raw.substr(30, 8));
				double y = std::stod(raw.substr(38, 8));
				double z = std::stod(raw.substr(46, 8));
				tether_reference_atom a;
				a.pos = vec(x, y, z);
				a.tol = NA; // no per-atom tol in a PDB record; use the global default
				refs.push_back(a);
			} catch (const std::exception&) {
				throw std::runtime_error("Malformed coordinates on tether reference file line "
				                         + std::to_string(line_number) + ": " + raw);
			}
		} else {
			std::string trimmed = boost::algorithm::trim_copy(raw);
			if (trimmed.empty() || trimmed[0] == '#')
				continue;
			std::istringstream ss(trimmed);
			double x, y, z;
			if (!(ss >> x >> y >> z))
				throw std::runtime_error("Malformed tether reference file line " + std::to_string(line_number)
				                         + " (expected 'x y z [tol]'): " + raw);
			// Read the optional 4th field as a token first, so a failed numeric
			// extraction doesn't clobber the NaN sentinel.
			double tol = NA;
			std::string tok;
			if (ss >> tok) {
				try {
					{ size_t u_=0; tol = std::stod(tok,&u_); if (u_!=tok.size()) throw std::invalid_argument("trailing characters"); }
				} catch (const std::exception&) {
					throw std::runtime_error("Malformed tol on tether reference file line "
					                         + std::to_string(line_number) + ": " + raw);
				}
				std::string extra;
				if (ss >> extra)
					throw std::runtime_error("Too many fields on tether reference file line "
					                         + std::to_string(line_number)
					                         + " (expected at most 4: 'x y z [tol]'): " + raw);
				if (!std::isfinite(tol) || tol < 0)
					throw std::runtime_error("Negative or non-finite tol on tether reference file line "
					                         + std::to_string(line_number) + ": " + raw);
			}
			tether_reference_atom a;
			a.pos = vec(x, y, z);
			a.tol = tol;
			refs.push_back(a);
		}
	}
	if (refs.empty())
		throw std::runtime_error("No reference atoms found in tether reference file: " + filename);
	return refs;
}

// Attaches one position tether, with the same bounds check + provenance line as the CPU fork.
// A --tether_file carries the ENGINE's movable-atom indices, which are a permutation of
// PDBQT line order, so a file written against line numbers silently anchors the wrong
// atoms and the run still succeeds. An anchor sitting far from the atom it names is the
// signature of that mistake. The threshold is a heuristic, not a measured constant: the
// largest legitimate scaffold alignment residual in this project's own prep output is
// about 1.8 A, and the index-permutation mistake recorded in the CPU repository's
// validation/1t46 showed 5.7 A, so 3.0 A separates the two without flagging good input.
static const double TETHER_ANCHOR_WARN_A = 3.0;

// Returns the distance from the anchor to the atom it names, so a caller adding a
// batch can report anchors that landed far from their atom (TETHER_ANCHOR_WARN_A).
double add_tether_to_model(model& m, int atom, double x, double y, double z, double k, double tol, int verbosity) {
	if (atom < 0 || (sz)atom >= m.num_movable_atoms()) {
		std::ostringstream msg;
		msg << "Tether atom index " << atom << " is out of range (ligand has "
		    << m.num_movable_atoms() << " movable atoms).";
		throw std::runtime_error(msg.str());
	}
	if (!std::isfinite(k) || k < 0)
		throw std::runtime_error("Tether force constant k must be finite and >= 0.");
	if (!std::isfinite(tol) || tol < 0)
		throw std::runtime_error("Tether tolerance tol must be finite and >= 0.");
	const std::vector<tether_restraint>& existing = m.tethers();
	VINA_FOR_IN(i, existing) {
		if (existing[i].atom == (sz)atom) {
			throw std::runtime_error("Movable atom " + std::to_string(atom)
			                         + " already has a position tether attached.");
		}
	}
	tether_restraint t;
	t.atom = (sz)atom;
	t.ref = vec(x, y, z);
	t.k = k;
	t.tol = tol;
	m.add_tether(t);
	if (verbosity > 0) {
		std::cout.setf(std::ios::fixed, std::ios::floatfield);
		std::cout << "Tether added: atom " << atom
		          << " tethered to reference (" << std::setprecision(3) << x << ", " << y << ", " << z << ")"
		          << " with k=" << k << ", tol=" << tol << "\n";
	}
	return std::sqrt(vec_distance_sqr(m.movable_coords((sz)atom), t.ref));
}

// Resolves each reference COORDINATE to the nearest movable ligand atom.
// The host model's movable-atom order is what main_procedure_cl.cpp copies into
// m_cl, so these indices are directly valid device indices.
void add_tethers_from_reference(model& m, const std::vector<tether_reference_atom>& refs,
                                double k, double global_tol, int verbosity,
                                double resolve_tol, double ambiguity_tol = 0.5) {
	if (!std::isfinite(k) || k < 0)
		throw std::runtime_error("Tether force constant k must be finite and >= 0.");
	if (!std::isfinite(global_tol) || global_tol < 0)
		throw std::runtime_error("Tether tolerance tol must be finite and >= 0.");
	if (!std::isfinite(resolve_tol) || resolve_tol < 0)
		throw std::runtime_error("Tether resolve tolerance must be finite and >= 0.");
	if (!std::isfinite(ambiguity_tol) || ambiguity_tol < 0)
		throw std::runtime_error("Tether ambiguity tolerance must be finite and >= 0.");
	sz n = m.num_movable_atoms();
	if (n == 0)
		throw std::runtime_error("Cannot resolve tether reference: model has no movable atoms.");

	std::vector<int> claimed_by(n, -1);
	VINA_FOR_IN(r, refs) {
		const vec& p = refs[r].pos;
		// Nearest movable atom by INPUT coordinate; track second-nearest for ambiguity.
		double best = std::numeric_limits<double>::max();
		double second = std::numeric_limits<double>::max();
		sz best_i = 0;
		VINA_FOR(i, n) {
			double dist = (m.movable_coords(i) - p).norm();
			if (dist < best) { second = best; best = dist; best_i = i; }
			else if (dist < second) { second = dist; }
		}
		if (best > resolve_tol) {
			std::ostringstream msg;
			msg.setf(std::ios::fixed, std::ios::floatfield);
			msg << std::setprecision(3)
			    << "Tether reference atom " << (r + 1) << " at (" << p[0] << ", " << p[1] << ", " << p[2]
			    << ") has no movable ligand atom within " << resolve_tol << " A (nearest is " << best << " A away).";
			throw std::runtime_error(msg.str());
		}
		if (second - best < ambiguity_tol) {
			std::ostringstream msg;
			msg.setf(std::ios::fixed, std::ios::floatfield);
			msg << std::setprecision(3)
			    << "Tether reference atom " << (r + 1) << " at (" << p[0] << ", " << p[1] << ", " << p[2]
			    << ") is ambiguous: nearest movable atom is " << best << " A away, second-nearest "
			    << second << " A (within " << ambiguity_tol << " A of each other).";
			throw std::runtime_error(msg.str());
		}
		if (claimed_by[best_i] >= 0) {
			std::ostringstream msg;
			msg << "Tether reference atom " << (r + 1) << " resolves to movable atom " << best_i
			    << ", which is already tethered by reference atom " << (claimed_by[best_i] + 1) << ".";
			throw std::runtime_error(msg.str());
		}
		claimed_by[best_i] = (int)r;
		double tol = std::isnan(refs[r].tol) ? global_tol : refs[r].tol;
		add_tether_to_model(m, (int)best_i, p[0], p[1], p[2], k, tol, verbosity);
	}
	if (verbosity > 0)
		std::cout << "Tether reference resolved: " << refs.size() << " atom(s) tethered"
		          << " (k=" << k << ", default tol=" << global_tol << ")\n";
}

// Provenance for the output pdbqt. Returns "" when nothing is tethered, so
// untethered output stays byte-identical to stock.
std::string tether_remarks(const model& m) {
	if (!m.has_tethers())
		return std::string();
	const std::vector<tether_restraint>& ts = m.tethers();
	std::ostringstream r;
	r.setf(std::ios::fixed, std::ios::floatfield);
	r << "REMARK TETHER k=" << std::setprecision(3) << ts[0].k
	  << " tol=" << std::setprecision(3) << ts[0].tol
	  << " natoms=" << ts.size() << "\n";
	VINA_FOR_IN(i, ts) {
		const tether_restraint& t = ts[i];
		r << "REMARK TETHER atom " << t.atom
		  << " ref " << std::setprecision(3) << t.ref[0] << " " << t.ref[1] << " " << t.ref[2]
		  << " tol " << std::setprecision(3) << t.tol << "\n";
	}
	return r.str();
}

struct pose_tether_dev {
	sz npos;
	sz ndih;
	sz nviol;
	double sumviol_norm;
	double penalty;
	std::string remarks;
};

pose_tether_dev eval_pose_tether_dev(model& m, const conf& c, const std::string& rank_mode) {
	pose_tether_dev res;
	res.npos = 0;
	res.ndih = 0;
	res.nviol = 0;
	res.sumviol_norm = 0.0;
	res.penalty = 0.0;
	if (!m.has_tethers() && !m.has_dihedral_tethers())
		return res;

	m.set(c);
	const std::vector<tether_restraint>& ts = m.tethers();
	const std::vector<dihedral_restraint>& dts = m.dihedral_tethers();
	res.npos = ts.size();
	res.ndih = dts.size();

	std::ostringstream r;
	r.setf(std::ios::fixed, std::ios::floatfield);
	r.setf(std::ios::showpoint);

	VINA_FOR_IN(i, ts) {
		const tether_restraint& t = ts[i];
		const vec pos = m.movable_coords(t.atom);
		const double d = (pos - t.ref).norm();
		const double tol = t.tol;
		const double viol = (d > tol) ? (d - tol) : 0.0;
		const double nviol = viol / std::max(tol, 1e-6);
		if (viol > 0.0) ++res.nviol;
		res.sumviol_norm += nviol;
		res.penalty += t.k * viol * viol;
		r << "REMARK TETHER DEV pos atom " << t.atom
		  << " d " << std::setprecision(3) << d
		  << " tol " << std::setprecision(3) << tol
		  << " viol " << std::setprecision(3) << viol << "\n";
	}

	const double rad2deg = 180.0 / pi;
	const sz n_tors = c.ligands.empty() ? 0 : c.ligands[0].torsions.size();
	VINA_FOR_IN(j, dts) {
		const dihedral_restraint& dt = dts[j];
		const double theta = (dt.torsion_index < n_tors) ? double(c.ligands[0].torsions[dt.torsion_index]) : 0.0;
		const double delta_rad = normalized_angle(theta - dt.ref);
		const double ad_rad = std::abs(delta_rad);
		const double tol_rad = dt.tol;
		const double viol_rad = (ad_rad > tol_rad) ? (ad_rad - tol_rad) : 0.0;
		const double nviol = viol_rad / std::max(tol_rad, 1e-6);
		if (viol_rad > 0.0) ++res.nviol;
		res.sumviol_norm += nviol;
		res.penalty += dt.k * viol_rad * viol_rad;
		r << "REMARK TETHER DEV dih tors " << dt.torsion_index
		  << " delta_deg " << std::setprecision(2) << (delta_rad * rad2deg)
		  << " tol_deg " << std::setprecision(2) << (tol_rad * rad2deg)
		  << " viol_deg " << std::setprecision(2) << (viol_rad * rad2deg) << "\n";
	}

	r << "REMARK TETHER DEV total npos " << res.npos
	  << " ndih " << res.ndih
	  << " nviol " << res.nviol
	  << " sumviol_norm " << std::setprecision(4) << res.sumviol_norm
	  << " penalty " << std::setprecision(4) << res.penalty
	  << " kpos " << std::setprecision(3) << (ts.empty() ? 0.0 : (double)ts[0].k)
	  << " kdih " << std::setprecision(3) << (dts.empty() ? 0.0 : (double)dts[0].k)
	  << " rank_mode " << rank_mode << "\n";
	res.remarks = r.str();
	return res;
}

std::string tether_dev_remarks(model& m, const conf& c, const std::string& rank_mode) {
	if (!m.has_tethers() && !m.has_dihedral_tethers())
		return std::string();
	return eval_pose_tether_dev(m, c, rank_mode).remarks;
}

// Returns true when it actually reordered out_cont. The caller needs to know: a
// reordered container breaks the assumption that out_cont[0] is the lowest-energy
// pose, which the output loop's energy window depends on.
bool rank_tethered_poses(model& m, output_container& out_cont, const std::string& rank_mode) {
	if ((!m.has_tethers() && !m.has_dihedral_tethers()) || rank_mode == "clean" || out_cont.size() <= 1)
		return false;
	std::vector<pose_tether_dev> devs(out_cont.size());
	std::vector<sz> order(out_cont.size());
	VINA_FOR_IN(i, out_cont) {
		devs[i] = eval_pose_tether_dev(m, out_cont[i].c, rank_mode);
		order[i] = i;
	}
	std::stable_sort(order.begin(), order.end(), [&](sz a, sz b) {
		if (rank_mode == "penalized") {
			const double pa = double(out_cont[a].e) + devs[a].penalty;
			const double pb = double(out_cont[b].e) + devs[b].penalty;
			if (pa != pb) return pa < pb;
			return out_cont[a].e < out_cont[b].e;
		}
		if (rank_mode == "filtered") {
			const bool oka = (devs[a].nviol == 0);
			const bool okb = (devs[b].nviol == 0);
			if (oka != okb) return oka;
			return out_cont[a].e < out_cont[b].e;
		}
		if (rank_mode == "deviation") {
			if (devs[a].nviol != devs[b].nviol) return devs[a].nviol < devs[b].nviol;
			if (devs[a].sumviol_norm != devs[b].sumviol_norm) return devs[a].sumviol_norm < devs[b].sumviol_norm;
			return out_cont[a].e < out_cont[b].e;
		}
		return out_cont[a].e < out_cont[b].e;
	});
	output_container sorted_out;
	VINA_FOR_IN(k, order)
		sorted_out.push_back(new output_type(out_cont[order[k]]));
	out_cont.swap(sorted_out);
	return true;
}

// Applies whichever tether source the user asked for to one parsed model.
void apply_tethers(model& m, const std::string& tether_file, const std::string& tether_reference,
                   double tether_k, double tether_tol, int verbosity,
                   double tether_resolve_tol, double tether_ambiguity_tol = 0.5) {
	if (!tether_reference.empty()) {
		std::vector<tether_reference_atom> refs = read_tether_reference_file(tether_reference);
		if (refs.size() > MAX_NUM_OF_TETHERS) {
			std::ostringstream msg;
			msg << "Too many tether reference atoms (" << refs.size() << "); the GPU tether table holds at most "
			    << MAX_NUM_OF_TETHERS << ".";
			throw std::runtime_error(msg.str());
		}
		add_tethers_from_reference(m, refs, tether_k, tether_tol, verbosity, tether_resolve_tol, tether_ambiguity_tol);
	} else if (!tether_file.empty()) {
		std::vector<tether_restraint> ts = read_tether_file(tether_file, tether_k);
		if (ts.size() > MAX_NUM_OF_TETHERS) {
			std::ostringstream msg;
			msg << "Too many tethers (" << ts.size() << "); the GPU tether table holds at most "
			    << MAX_NUM_OF_TETHERS << ".";
			throw std::runtime_error(msg.str());
		}
		sz far_anchors = 0;
		double worst_anchor = 0.0;
		VINA_FOR_IN(i, ts) {
			const double d = add_tether_to_model(m, (int)ts[i].atom, ts[i].ref[0], ts[i].ref[1],
			                                     ts[i].ref[2], ts[i].k, ts[i].tol, verbosity);
			if (d > TETHER_ANCHOR_WARN_A) ++far_anchors;
			if (d > worst_anchor) worst_anchor = d;
		}
		// One summary line, not one per atom: a probe run that lists every index with a
		// dummy reference would otherwise print a warning for every atom in the ligand.
		if (far_anchors > 0) {
			std::cerr << std::fixed << std::setprecision(1)
			          << "WARNING: " << far_anchors << " of " << ts.size()
			          << " --tether_file anchors are more than " << TETHER_ANCHOR_WARN_A
			          << " A from the atom they name (worst " << std::setprecision(2)
			          << worst_anchor << " A).\n"
			          << "         --tether_file takes the engine's movable-atom indices, which are a\n"
			          << "         permutation of PDBQT line order, not the line numbers themselves.\n"
			          << "         Generate the file with the CPU repository's benchmark/make_tether_file.py,\n"
			          << "         or use --tether_reference, which resolves anchors by proximity.\n"
			          << std::resetiosflags(std::ios::fixed);
		}
	}
}

output_container remove_redundant(const output_container& in, fl min_rmsd) {
	output_container tmp;
	VINA_FOR_IN(i, in)
		add_to_output_container(tmp, in[i], min_rmsd, in.size());
	return tmp;
}

void do_search(model& m, const boost::optional<model>& ref, const scoring_function& sf, const precalculate& prec, const igrid& ig, const precalculate& prec_widened, const igrid& ig_widened, non_cache& nc, // nc.slope is changed
	const std::string& out_name,
	const vec& corner1, const vec& corner2,
	const parallel_mc& par, fl energy_range, sz num_modes,
	int seed, int verbosity, bool score_only, bool local_only, tee& log, const terms& t, const flv& weights,
	const std::string& tether_rank = "clean") {
	conf_size s = m.get_size();
	conf c = m.get_initial_conf();
	fl e = max_fl;
	const vec authentic_v(1000, 1000, 1000);
	//score_only = true;
	if (score_only) {
		fl intramolecular_energy = m.eval_intramolecular(prec, authentic_v, c);
		naive_non_cache nnc(&prec); // for out of grid issues
		e = m.eval_adjusted(sf, prec, nnc, authentic_v, c, intramolecular_energy);
		log << "Affinity: " << std::fixed << std::setprecision(5) << e << " (kcal/mol)";
		log.endl();
		flv term_values = t.evale_robust(m);
		VINA_CHECK(term_values.size() == 5);
		log << "Intermolecular contributions to the terms, before weighting:\n";
		log << std::setprecision(5);
		log << "    gauss 1     : " << term_values[0] << '\n';
		log << "    gauss 2     : " << term_values[1] << '\n';
		log << "    repulsion   : " << term_values[2] << '\n';
		log << "    hydrophobic : " << term_values[3] << '\n';
		log << "    Hydrogen    : " << term_values[4] << '\n';
		VINA_CHECK(weights.size() == term_values.size() + 1);
		fl e2 = 0;
		VINA_FOR_IN(i, term_values)
			e2 += term_values[i] * weights[i];
		e2 = sf.conf_independent(m, e2);
		if (e < 100 && std::abs(e2 - e) > 0.05) {
			log << "WARNING: the individual terms are inconsisent with the\n";
			log << "WARNING: affinity. Consider reporting this as a bug:\n";
			log << "WARNING: http://vina.scripps.edu/manual.html#bugs\n";
		}
	}
	else if (local_only) {
		output_type out(c, e);
		doing(verbosity, "Performing local search", log);
		refine_structure(m, prec, nc, out, authentic_v, par.mc.ssd_par.evals);
		done(verbosity, log);
		fl intramolecular_energy = m.eval_intramolecular(prec, authentic_v, out.c);
		e = m.eval_adjusted(sf, prec, nc, authentic_v, out.c, intramolecular_energy);

		log << "Affinity: " << std::fixed << std::setprecision(5) << e << " (kcal/mol)";
		log.endl();
		if (!nc.within(m))
			log << "WARNING: not all movable atoms are within the search space\n";

		doing(verbosity, "Writing output", log);
		output_container out_cont;
		out_cont.push_back(new output_type(out));
		std::vector<std::string> remarks(1, tether_remarks(m) + vina_remark(e, 0, 0) + tether_dev_remarks(m, out.c, tether_rank));
		write_all_output(m, out_cont, 1, out_name, remarks); // how_many == 1
		done(verbosity, log);
	}
	else {
		//seed = -226066464; printf("seed is fixed to -226066464!\n");
		rng generator(static_cast<rng::result_type>(seed));
		log << "Using random seed: " << seed;
		log.endl();
		output_container out_cont;
		//doing(verbosity, "Performing search", log);
		par(m, out_cont, prec, ig, prec_widened, ig_widened, corner1, corner2, generator);
		//done(verbosity, log);
		
		std::cout << std::endl;
		doing(verbosity, "Refining results", log);
		VINA_FOR_IN(i, out_cont)
			refine_structure(m, prec, nc, out_cont[i], authentic_v, par.mc.ssd_par.evals);

		if (!out_cont.empty()) {
			out_cont.sort();
			const fl best_mode_intramolecular_energy = m.eval_intramolecular(prec, authentic_v, out_cont[0].c);
			VINA_FOR_IN(i, out_cont)
				if (not_max(out_cont[i].e))
					out_cont[i].e = m.eval_adjusted(sf, prec, nc, authentic_v, out_cont[i].c, best_mode_intramolecular_energy);
			// the order must not change because of non-decreasing g (see paper), but we'll re-sort in case g is non strictly increasing
			out_cont.sort();
		}

		const fl out_min_rmsd = 1;
		out_cont = remove_redundant(out_cont, out_min_rmsd);
		const bool tether_order_applied = rank_tethered_poses(m, out_cont, tether_rank);

		done(verbosity, log);

		log.setf(std::ios::fixed, std::ios::floatfield);
		log.setf(std::ios::showpoint);
		log << '\n';
		log << "mode |   affinity | dist from best mode\n";
		log << "     | (kcal/mol) | rmsd l.b.| rmsd u.b.\n";
		log << "-----+------------+----------+----------\n";

		model best_mode_model = m;
		if (!out_cont.empty())
			best_mode_model.set(out_cont.front().c);

		// Energy window. When tether ranking has reordered out_cont, out_cont[0] is no
		// longer the lowest-energy pose, so the window has to be measured from the minimum
		// over all poses, and a pose above the window must be SKIPPED rather than end the
		// loop, because a later pose can still be inside it. The CPU engine does exactly
		// this in Vina::pose_energy_limit() together with its
		// `if (m_tether_order_applied) continue;` branch. Without it this engine drops
		// poses in penalized mode and reports poses outside the window in deviation mode.
		double tether_energy_base = out_cont.empty() ? 0.0 : double(out_cont[0].e);
		if (tether_order_applied)
			VINA_FOR_IN(ei, out_cont)
				if (double(out_cont[ei].e) < tether_energy_base)
					tether_energy_base = double(out_cont[ei].e);
		const double tether_energy_limit = tether_energy_base + energy_range;

		sz how_many = 0;
		std::vector<std::string> remarks;
		VINA_FOR_IN(i, out_cont) {
			if (how_many >= num_modes) break;
			if (!not_max(out_cont[i].e) || double(out_cont[i].e) > tether_energy_limit) {
				if (tether_order_applied) continue;
				break;
			}
			++how_many;
			log << std::setw(4) << i + 1
				<< "    " << std::setw(9) << std::setprecision(1) << out_cont[i].e; // intermolecular_energies[i];
			m.set(out_cont[i].c);
			const model& r = ref ? ref.get() : best_mode_model;
			const fl lb = m.rmsd_lower_bound(r);
			const fl ub = m.rmsd_upper_bound(r);
			log << "  " << std::setw(9) << std::setprecision(3) << lb
				<< "  " << std::setw(9) << std::setprecision(3) << ub; // FIXME need user-readable error messages in case of failures

			// Prepend tether provenance (empty when nothing is tethered, so
			// untethered output stays byte-identical to stock).
			remarks.push_back(tether_remarks(m) + vina_remark(out_cont[i].e, lb, ub) + tether_dev_remarks(m, out_cont[i].c, tether_rank));
			log.endl();
		}
		doing(verbosity, "Writing output", log);
		write_all_output(m, out_cont, how_many, out_name, remarks);
		done(verbosity, log);

		if (how_many < 1) {
			log << "WARNING: Could not find any conformations completely within the search space.\n"
				<< "WARNING: Check that it is large enough for all movable atoms, including those in the flexible side chains.";
			log.endl();
		}
	}
}

void main_procedure(std::vector<model>& ms, const boost::optional<model>& ref, // m is non-const (FIXME?)
	const std::vector<std::string>& out_names,
	bool score_only, bool local_only, bool randomize_only, bool no_cache,
	const grid_dims& gd, int exhaustiveness,
	const flv& weights,
	int cpu, int seed, int verbosity, sz num_modes, fl energy_range, 
	tee& log, int search_depth, int thread, std::string opencl_binary_path, std::vector<std::vector<std::string>> ligand_names, int rilc_bfgs,
	const std::string& tether_rank = "clean") {

	doing(verbosity, "Setting up the scoring function", log);

	int ligand_num = ms.size();

	everything t;
	VINA_CHECK(weights.size() == 6);

	weighted_terms wt(&t, weights);
	precalculate prec(wt);
	const fl left = 0.25;
	const fl right = 0.25;
	precalculate prec_widened(prec); prec_widened.widen(left, right);

	done(verbosity, log);

	vec corner1(gd[0].begin, gd[1].begin, gd[2].begin);
	vec corner2(gd[0].end, gd[1].end, gd[2].end);

	parallel_mc par;

	if (search_depth != 0) {
		assert(search_depth >= 1);
		par.mc.search_depth.resize(ligand_num);
		par.mc.search_depth = std::vector<int>(ligand_num, search_depth);
		printf("Search_depth is fixed to %d\n", search_depth);
	}
	else {
		printf("Using heuristic search_depth\n");
		for (int ligand_count = 0; ligand_count < ligand_num; ligand_count++) {
			double tmp_steps;
			if(rilc_bfgs==1){tmp_steps = (0.24 * ms[ligand_count].num_movable_atoms() + 0.29 * ms[ligand_count].get_size().ligands[0] - 3.41) * 1.5;}
			else{tmp_steps = (0.24 * ms[ligand_count].num_movable_atoms() + 0.29 * ms[ligand_count].get_size().ligands[0] - 3.41);}
			if (tmp_steps < 1) tmp_steps = 1;
			par.mc.search_depth.push_back((int)tmp_steps);
		}
	}
	par.mc.thread = thread;

	for (int ligand_count = 0; ligand_count < ligand_num; ligand_count++) {
		par.mc.ssd_par.bfgs_steps.push_back(unsigned((25 + ms[ligand_count].num_movable_atoms()) / 3));
	}

	par.mc.min_rmsd = 1.0;
	par.mc.num_saved_mins = 20;
	par.mc.hunt_cap = vec(10, 10, 10);
	par.num_tasks = exhaustiveness;
	par.num_threads = cpu;
	par.display_progress = (verbosity > 1);

	const fl slope = 1e6; // FIXME: too large? used to be 100

	std::vector<non_cache> nc;

	for (int ligand_count = 0; ligand_count < ligand_num; ligand_count++) {
		non_cache tmp(ms[ligand_count], gd, &prec, slope);
		nc.push_back(tmp); // if gd has 0 n's, this will not constrain anything
	}

	doing(verbosity, "Analyzing the binding site", log);
	cache c("scoring_function_version001", gd, slope, atom_type::XS);
	done(verbosity, log);

	std::vector<output_container> out_conts(ligand_num);
	main_procedure_cl(c, ms, prec, par, corner1, corner2, seed, out_conts, opencl_binary_path, ligand_names, rilc_bfgs);
	
	const vec authentic_v(1000, 1000, 1000);
	const scoring_function& sf = wt;
	std::cout << std::endl;

	for (int ligand_count = 0; ligand_count < ligand_num; ligand_count++) {

		output_container out_cont = out_conts[ligand_count];
		model m = ms[ligand_count];

		std::string name_tmp = out_names[ligand_count];
		//int int1 = name_tmp.find("\\"); int int2 = name_tmp.find(".pdbqt");
		std::string name_tmp2 = name_tmp.substr(name_tmp.find("\\")+1, name_tmp.length() - name_tmp.find("\\") -11);
		std::cout << "Refining ligand " << name_tmp2 << " results...";
#ifndef NO_REFINEMENT
		VINA_FOR_IN(i, out_cont)
			refine_structure(m, prec, nc[ligand_count], out_cont[i], authentic_v, par.mc.ssd_par.bfgs_steps[ligand_count]);
#endif
		if (!out_cont.empty()) {
			out_cont.sort();
			const fl best_mode_intramolecular_energy = m.eval_intramolecular(prec, authentic_v, out_cont[0].c);
			VINA_FOR_IN(i, out_cont)
				if (not_max(out_cont[i].e))
					out_cont[i].e = m.eval_adjusted(sf, prec, nc[ligand_count], authentic_v, out_cont[i].c, best_mode_intramolecular_energy);
			// the order must not change because of non-decreasing g (see paper), but we'll re-sort in case g is non strictly increasing
			out_cont.sort();
		}
		else{
			std::cout << std::endl << "No results found for ligand " << name_tmp2 << std::endl << std::endl;
			continue;
		}

		const fl out_min_rmsd = 1;
		out_cont = remove_redundant(out_cont, out_min_rmsd);
		const bool tether_order_applied = rank_tethered_poses(m, out_cont, tether_rank);

		done(verbosity, log);

		log.setf(std::ios::fixed, std::ios::floatfield);
		log.setf(std::ios::showpoint);
		/*log << '\n';*/
		log << "mode |   affinity | dist from best mode\n";
		log << "     | (kcal/mol) | rmsd l.b.| rmsd u.b.\n";
		log << "-----+------------+----------+----------\n";

		model best_mode_model = m;
		if (!out_cont.empty())
			best_mode_model.set(out_cont.front().c);

		// Energy window. When tether ranking has reordered out_cont, out_cont[0] is no
		// longer the lowest-energy pose, so the window has to be measured from the minimum
		// over all poses, and a pose above the window must be SKIPPED rather than end the
		// loop, because a later pose can still be inside it. The CPU engine does exactly
		// this in Vina::pose_energy_limit() together with its
		// `if (m_tether_order_applied) continue;` branch. Without it this engine drops
		// poses in penalized mode and reports poses outside the window in deviation mode.
		double tether_energy_base = out_cont.empty() ? 0.0 : double(out_cont[0].e);
		if (tether_order_applied)
			VINA_FOR_IN(ei, out_cont)
				if (double(out_cont[ei].e) < tether_energy_base)
					tether_energy_base = double(out_cont[ei].e);
		const double tether_energy_limit = tether_energy_base + energy_range;

		sz how_many = 0;
		std::vector<std::string> remarks;
		VINA_FOR_IN(i, out_cont) {
			if (how_many >= num_modes) break;
			if (!not_max(out_cont[i].e) || double(out_cont[i].e) > tether_energy_limit) {
				if (tether_order_applied) continue;
				break;
			}
			++how_many;
			log << std::setw(4) << i + 1
				<< "    " << std::setw(9) << std::setprecision(1) << out_cont[i].e; // intermolecular_energies[i];
			m.set(out_cont[i].c);
			const model& r = ref ? ref.get() : best_mode_model;
			const fl lb = m.rmsd_lower_bound(r);
			const fl ub = m.rmsd_upper_bound(r);
			log << "  " << std::setw(9) << std::setprecision(3) << lb
				<< "  " << std::setw(9) << std::setprecision(3) << ub; // FIXME need user-readable error messages in case of failures

			// Prepend tether provenance (empty when nothing is tethered, so
			// untethered output stays byte-identical to stock).
			remarks.push_back(tether_remarks(m) + vina_remark(out_cont[i].e, lb, ub) + tether_dev_remarks(m, out_cont[i].c, tether_rank));
			log.endl();
		}
		std::cout << "Writing ligand " << name_tmp2 << " output...";
		write_all_output(m, out_cont, how_many, out_names[ligand_count], remarks);
		

		if (how_many < 1) {
			log << "WARNING: Could not find any conformations completely within the search space.\n"
				<< "WARNING: Check that it is large enough for all movable atoms, including those in the flexible side chains.";
			log.endl();
		}
		done(verbosity, log);
		std::cout << std::endl;
	}
}

struct usage_error : public std::runtime_error {
	usage_error(const std::string& message) : std::runtime_error(message) {}
};

struct options_occurrence {
	bool some;
	bool all;
	options_occurrence() : some(false), all(true) {} // convenience
	options_occurrence& operator+=(const options_occurrence& x) {
		some = some || x.some;
		all = all && x.all;
		return *this;
	}
};

options_occurrence get_occurrence(boost::program_options::variables_map& vm, boost::program_options::options_description& d) {
	options_occurrence tmp;
	VINA_FOR_IN(i, d.options())
		if (vm.count((*d.options()[i]).long_name()))
			tmp.some = true;
		else
			tmp.all = false;
	return tmp;
}

void check_occurrence(boost::program_options::variables_map& vm, boost::program_options::options_description& d) {
	VINA_FOR_IN(i, d.options()) {
		const std::string& str = (*d.options()[i]).long_name();
		if (!vm.count(str))
			std::cerr << "Required parameter --" << str << " is missing!\n";
	}
}

model parse_bundle(const std::string& rigid_name, const boost::optional<std::string>& flex_name_opt, const std::vector<std::string>& ligand_names) {
	model tmp = (flex_name_opt) ? parse_receptor_pdbqt(make_path(rigid_name), make_path(flex_name_opt.get()))
		: parse_receptor_pdbqt(make_path(rigid_name));
	VINA_FOR_IN(i, ligand_names)
		tmp.append(parse_ligand_pdbqt(make_path(ligand_names[i])));
	return tmp;
}

model parse_bundle(const std::vector<std::string>& ligand_names) {
	VINA_CHECK(!ligand_names.empty()); // FIXME check elsewhere
	model tmp = parse_ligand_pdbqt(make_path(ligand_names[0]));
	VINA_RANGE(i, 1, ligand_names.size())
		tmp.append(parse_ligand_pdbqt(make_path(ligand_names[i])));
	return tmp;
}

model parse_bundle(const boost::optional<std::string>& rigid_name_opt, const boost::optional<std::string>& flex_name_opt, const std::vector<std::string>& ligand_names) {
	if (rigid_name_opt)
		return parse_bundle(rigid_name_opt.get(), flex_name_opt, ligand_names);
	else
		return parse_bundle(ligand_names);
}

int main(int argc, char* argv[]) {
	clock_t start = clock();

	using namespace boost::program_options;
	const std::string version_string = "AutoDockVina-GPU 2.1";
	const std::string error_message = "\n\n\
Please contact the author, Jiansheng Wu <jansen@njupt.edu>, so\n\
that this problem can be resolved. The reproducibility of the\n\
error may be vital, so please remember to include the following in\n\
your problem report:\n\
* the EXACT error message,\n\
* your version of the program,\n\
* the type of computer system you are running it on,\n\
* all command line options,\n\
* configuration file (if used),\n\
* ligand file as PDBQT,\n\
* receptor file as PDBQT,\n\
* flexible side chains file as PDBQT (if used),\n\
* output file as PDBQT (if any),\n\
* input (if possible),\n\
* random seed the program used (this is printed when the program starts).\n\
\n\
Thank you!\n";

	const std::string cite_message = "\
#################################################################\n\
# If you used AutoDockVina-GPU 2.1 in your work, please cite:   #\n\
#                                                               #\n\
# Ding, Ji, et al. Vina-GPU 2.0: Further Accelerating AutoDock  #\n\
# Vina and Its Derivatives with Graphics Processing Units.      #\n\
# Journal of Chemical Information and Modeling (2023).          #\n\
#                                                               #\n\
# DOI https://doi.org/10.1021/acs.jcim.2c01504                  #\n\
#                                                               #\n\
# Shidi, Tang, Chen Ruiqi, Lin Mengru, Lin Qingde,              #\n\
# Zhu Yanxiang, Wu Jiansheng, Hu Haifeng, and Ling Ming.        #\n\
# Accelerating AutoDock Vina with GPUs.                         #\n\
# Molecules 27.9 (2022): 3041.                                  #\n\
#                                                               #\n\
# DOI https://doi.org/10.3390/molecules27093041                 #\n\
#                                                               #\n\
# And also the origin AutoDock Vina paper:                      #\n\
# O. Trott, A. J. Olson,                                        #\n\
# AutoDock Vina: improving the speed and accuracy of docking    #\n\
# with a new scoring function, efficient optimization and       #\n\
# multithreading, Journal of Computational Chemistry 31 (2010)  #\n\
# 455-461                                                       #\n\
#                                                               #\n\
# DOI 10.1002/jcc.21334                                         #\n\
#                                                               #\n\
#################################################################\n";

	try {
		std::string rigid_name, ligand_name, flex_name, config_name, out_name, log_name;
		fl center_x = -8.654, center_y = 2.229, center_z = 19.715, size_x = 24.0, size_y = 26.25, size_z = 22.5;
		int cpu = 1, seed, exhaustiveness = 1, verbosity = 2, num_modes = 9;
		fl energy_range = 2.0;
		int search_depth = 0;
		int thread = 8000;
		std::string ligand_directory, output_directory, opencl_binary_path;
		std::string ref_dir;           // [--ligand_directory] per-ligand tether refs paired by filename stem
		std::string dihedral_tether_dir; // [--ligand_directory] per-ligand dihedral tether files paired by stem
		std::string screen_out_table;  // [--ligand_directory] CSV results table path
		opencl_binary_path = ".";
		int rilc_bfgs = 1;
		
		// -0.035579, -0.005156, 0.840245, -0.035069, -0.587439, 0.05846
		fl weight_gauss1 = -0.035579;
		fl weight_gauss2 = -0.005156;
		fl weight_repulsion = 0.840245;
		fl weight_hydrophobic = -0.035069;
		fl weight_hydrogen = -0.587439;
		fl weight_rot = 0.05846;
		bool score_only = false, local_only = false, randomize_only = false, help = false, help_advanced = false, version = false; // FIXME

		// tethering
		double tether_k = 5.0;        // default force constant
		double tether_tol = 0.5;      // default (global) tolerance (Angstrom)
		double tether_resolve_tol = 0.3; // coordinate-resolution radius for --tether_reference (default 0.3 = unchanged)
		double tether_ambiguity_tol = 0.5; // second-nearest ambiguity gap for --tether_reference (default 0.5 = unchanged)
		std::string tether_file;      // multi-atom tether file; empty = not used
		std::string tether_reference; // coordinate reference file (indices resolved internally); empty = not used
		// dihedral (torsion-angle) tethering
		std::string dihedral_tether_file; // path to dihedral tether file; empty = not used
		double dihedral_tether_k = 5.0;   // default force constant (kcal/mol/rad^2)
		double dihedral_tether_tol = 10.0;// default tolerance (degrees)
		std::string tether_rank = "clean"; // clean | penalized | filtered | deviation

		// --prepare_tether (non-docking scaffold-prep mode)
		bool prepare_tether = false;
		bool pt_strict = false;
		double scaffold_min_frac = 0.7;
		std::string pt_ref, pt_analog, pt_scaffold_mol2, pt_scaffold_smarts, pt_out_ligand, pt_out_ref;
		// --prepare_tether --prepare_batch (STEP 3) + --cluster_ligands (STEP 1), non-docking
		bool pt_batch = false;
		std::string pt_analogs, pt_out_dir;
		bool cluster_ligands = false, cl_strict = false, cl_rigid_core = false;
		std::string cl_database, cl_out_clusters, cl_core_dir;
		int cl_min_core = 3, cl_max_core = 64;
		double cl_sim = 1.0;

		positional_options_description positional; // remains empty

		options_description inputs("Input");
		inputs.add_options()
			("receptor", value<std::string>(&rigid_name), "rigid part of the receptor (PDBQT)")
			("flex", value<std::string>(&flex_name), "flexible side chains, if any (PDBQT)")
			("ligand", value<std::string>(&ligand_name), "ligand (PDBQT)")
			("ligand_directory", value<std::string>(&ligand_directory), "ligand directory, if virtual screening is needed")
			("output_directory", value<std::string>(&output_directory), "output directory, if virtual screening is needed")
			("ref_dir", value<std::string>(&ref_dir), "[--ligand_directory] directory of <stem>_ref.txt tether references; each ligand is paired by filename stem (missing ref -> blind-docked, flagged). The tethered GPU screen.")("dihedral_tether_dir", value<std::string>(&dihedral_tether_dir), "[--ligand_directory] directory of <stem>_dihedral.txt torsion-angle tether files; each ligand is paired by filename stem (missing file -> no dihedral tether for that ligand). CPU --screen parity.")
			("out_table", value<std::string>(&screen_out_table), "[--ligand_directory] CSV results table (id,tethered,affinity,num_modes,status). The screen is resumable: a ligand whose <stem>_out.pdbqt already exists is skipped.")
			("thread", value<int>(&thread), "the number of computing lanes in Vina-GPU")
			("search_depth", value<int>(&search_depth), "the number of search depth in monte carlo")
			("opencl_binary_path", value<std::string>(&opencl_binary_path)->default_value(opencl_binary_path), "opencl precompiled binary file path")
			("rilc_bfgs",value<int>(&rilc_bfgs)->default_value(rilc_bfgs), "rilc_bfgs enable or not")
			;
		//options_description search_area("Search area (required, except with --score_only)");
		options_description search_area("Search space (required)");
		search_area.add_options()
			("center_x", value<fl>(&center_x), "X coordinate of the center")
			("center_y", value<fl>(&center_y), "Y coordinate of the center")
			("center_z", value<fl>(&center_z), "Z coordinate of the center")
			("size_x", value<fl>(&size_x), "size in the X dimension (Angstroms)")
			("size_y", value<fl>(&size_y), "size in the Y dimension (Angstroms)")
			("size_z", value<fl>(&size_z), "size in the Z dimension (Angstroms)")

			;
		//options_description outputs("Output prefixes (optional - by default, input names are stripped of .pdbqt\nare used as prefixes. _001.pdbqt, _002.pdbqt, etc. are appended to the prefixes to produce the output names");
		options_description outputs("Output (optional)");
		outputs.add_options()
			("out", value<std::string>(&out_name), "output models (PDBQT), the default is chosen based on the ligand file name")
			("log", value<std::string>(&log_name), "optionally, write log file")
			;
		options_description advanced("Advanced options (see the manual)");
		advanced.add_options()
			//("score_only", bool_switch(&score_only), "score only - search space can be omitted")
			//("local_only", bool_switch(&local_only), "do local search only")
			("randomize_only", bool_switch(&randomize_only), "randomize input, attempting to avoid clashes")
			("weight_gauss1", value<fl>(&weight_gauss1)->default_value(weight_gauss1), "gauss_1 weight")
			("weight_gauss2", value<fl>(&weight_gauss2)->default_value(weight_gauss2), "gauss_2 weight")
			("weight_repulsion", value<fl>(&weight_repulsion)->default_value(weight_repulsion), "repulsion weight")
			("weight_hydrophobic", value<fl>(&weight_hydrophobic)->default_value(weight_hydrophobic), "hydrophobic weight")
			("weight_hydrogen", value<fl>(&weight_hydrogen)->default_value(weight_hydrogen), "Hydrogen bond weight")
			("weight_rot", value<fl>(&weight_rot)->default_value(weight_rot), "N_rot weight")
			;
		options_description misc("Misc (optional)");
		misc.add_options()
			//("cpu", value<int>(&cpu), "the number of CPUs to use (the default is to try to detect the number of CPUs or, failing that, use 1)")
			("seed", value<int>(&seed), "explicit random seed")
			//("exhaustiveness", value<int>(&exhaustiveness)->default_value(1), "exhaustiveness of the global search (roughly proportional to time): 1+")
			("num_modes", value<int>(&num_modes)->default_value(9), "maximum number of binding modes to generate")
			("energy_range", value<fl>(&energy_range)->default_value(3.0), "maximum energy difference between the best binding mode and the worst one displayed (kcal/mol)")
			;
		options_description tethering("Tethering (optional)");
		tethering.add_options()
			("tether_k", value<double>(&tether_k)->default_value(5.0), "tether force constant (kcal/mol/Angstrom^2)")
			("tether_tol", value<double>(&tether_tol)->default_value(0.5), "tether tolerance radius (Angstrom); no penalty within this distance. Global default for --tether_reference atoms.")
			("tether_file", value<std::string>(&tether_file), "file with multiple tethers, one per line: 'atom x y z tol' (# comments allowed). Uses --tether_k as the global force constant.")
			("tether_resolve_tol", value<double>(&tether_resolve_tol)->default_value(0.3), "[--tether_reference] coordinate-resolution radius (Angstrom): a reference atom must have an input-ligand atom within this distance to resolve. Default 0.3 (unchanged). Raise it if the input pose is slightly perturbed relative to the reference (e.g. re-perceived geometry).")
			("tether_ambiguity_tol", value<double>(&tether_ambiguity_tol)->default_value(0.5), "[--tether_reference] minimum gap (Angstrom) between the nearest and second-nearest movable ligand atoms for an unambiguous coordinate resolution. Default 0.5.")
			("tether_reference", value<std::string>(&tether_reference), "scaffold reference by COORDINATE (no indices): a plain 'x y z [tol]' list or a .pdb/.pdbqt (ATOM/HETATM coords). Each atom is resolved to the nearest input ligand atom internally. Uses --tether_k and --tether_tol as defaults. Mutually exclusive with --tether_file.")
			("dihedral_tether_file", value<std::string>(&dihedral_tether_file), "file with dihedral (torsion-angle) tethers, one per line: 'torsion_index ref [tol]' with angles in DEGREES (# comments allowed). ref=0 holds a torsion at the input-pose conformation. Uses --dihedral_tether_k as the global force constant and --dihedral_tether_tol when a line omits tol.")
			("dihedral_tether_k", value<double>(&dihedral_tether_k)->default_value(5.0), "dihedral tether force constant (kcal/mol/rad^2)")
			("dihedral_tether_tol", value<double>(&dihedral_tether_tol)->default_value(10.0), "dihedral tether tolerance (degrees); no penalty within this angular deviation")
			("tether_rank", value<std::string>(&tether_rank)->default_value("clean"), "tethered pose ranking mode: clean (default), penalized, filtered, deviation")
			;
		options_description prepare("Scaffold tether preparation (non-docking)");
		prepare.add_options()
			("prepare_tether", bool_switch(&prepare_tether), "run the non-docking prep: match a scaffold in a reference and an analog (mol2), rigidly align the analog onto the reference over the scaffold, and write an aligned analog plus a reference-coordinate file for --tether_reference. No receptor/box needed.")
			("ref", value<std::string>(&pt_ref), "[--prepare_tether] reference ligand in its docked 3D pose (mol2)")
			("analog", value<std::string>(&pt_analog), "[--prepare_tether] analog ligand to align, any 3D conformer (mol2)")
			("scaffold_mol2", value<std::string>(&pt_scaffold_mol2), "[--prepare_tether] scaffold fragment as a mol2 (the query). Mutually exclusive with --scaffold_smarts.")
			("scaffold_smarts", value<std::string>(&pt_scaffold_smarts), "[--prepare_tether] scaffold as a SMARTS string")
			("out_ligand", value<std::string>(&pt_out_ligand), "[--prepare_tether] output path for the aligned analog (mol2)")
			("out_ref", value<std::string>(&pt_out_ref), "[--prepare_tether] output path for the reference-coordinate file consumed by --tether_reference")
			("scaffold_strict", bool_switch(&pt_strict), "[--prepare_tether] also require bond order/aromatic flag to match (default: element + connectivity)")
			("scaffold_min_frac", value<double>(&scaffold_min_frac)->default_value(0.7), "[--prepare_tether] minimum connected scaffold-atom fraction for partial-core fallback when full match fails (default 0.7 in --prepare_batch to match --sim 0.7; 1.0 = exact match only)")
			("prepare_batch", bool_switch(&pt_batch), "[--prepare_tether] batch mode: align every molecule in --analogs onto --ref, writing <id>.mol2 + <id>_ref.txt into --out_dir")
			("analogs", value<std::string>(&pt_analogs), "[--prepare_tether --prepare_batch] multi-molecule mol2 of cluster members to align")
			("out_dir", value<std::string>(&pt_out_dir), "[--prepare_tether --prepare_batch] output directory for aligned <id>.mol2 and <id>_ref.txt")
			("cluster_ligands", bool_switch(&cluster_ligands), "run the non-docking scaffold clusterer: group a multi-molecule mol2 database by shared Bemis-Murcko core and write clusters.txt. No receptor/box/GPU.")
			("database", value<std::string>(&cl_database), "[--cluster_ligands] input multi-molecule Tripos mol2")
			("out_clusters", value<std::string>(&cl_out_clusters), "[--cluster_ligands] output clusters file")
			("core_dir", value<std::string>(&cl_core_dir), "[--cluster_ligands] optional directory for per-cluster core mol2 files")
			("min_core", value<int>(&cl_min_core)->default_value(3), "[--cluster_ligands] minimum core heavy-atom count")
			("max_core", value<int>(&cl_max_core)->default_value(64), "[--cluster_ligands] maximum core heavy-atom count")
			("sim", value<double>(&cl_sim)->default_value(1.0), "[--cluster_ligands] minimum shared-core fraction to merge near-scaffolds; 1.0 = exact only")
			("cluster_strict", bool_switch(&cl_strict), "[--cluster_ligands] also require bond order/aromatic in core matching")
			("rigid_core", bool_switch(&cl_rigid_core), "[--cluster_ligands] also emit a RIGID sub-core per cluster (largest connected aromatic/sp2 component, dropping sp3 flexible linkers); with --core_dir writes cluster_<id>_rigidcore.mol2")
			;
		options_description config("Configuration file (optional)");
		config.add_options()
			("config", value<std::string>(&config_name), "the above options can be put here")
			;
		options_description info("Information (optional)");
		info.add_options()
			("help", bool_switch(&help), "display usage summary")
			("help_advanced", bool_switch(&help_advanced), "display usage summary with advanced options")
			("version", bool_switch(&version), "display program version")
			;
		options_description desc, desc_config, desc_simple;
		desc.add(inputs).add(search_area).add(outputs).add(advanced).add(tethering).add(prepare).add(misc).add(config).add(info);
		desc_config.add(inputs).add(search_area).add(outputs).add(advanced).add(tethering).add(prepare).add(misc);
		desc_simple.add(inputs).add(search_area).add(outputs).add(tethering).add(prepare).add(misc).add(config).add(info);

		variables_map vm;
		try {
			//store(parse_command_line(argc, argv, desc, command_line_style::default_style ^ command_line_style::allow_guessing), vm);
			store(command_line_parser(argc, argv)
				.options(desc)
				.style(command_line_style::default_style ^ command_line_style::allow_guessing)
				.positional(positional)
				.run(),
				vm);
			notify(vm);
		}
		catch (boost::program_options::error& e) {
			std::cerr << "Command line parse error: " << e.what() << '\n' << "\nCorrect usage:\n" << desc_simple << '\n';
			return 1;
		}
		if (vm.count("config")) {
			try {
				path name = make_path(config_name);
				ifile config_stream(name);
				store(parse_config_file(config_stream, desc_config), vm);
				notify(vm);
			}
			catch (boost::program_options::error& e) {
				std::cerr << "Configuration file parse error: " << e.what() << '\n' << "\nCorrect usage:\n" << desc_simple << '\n';
				return 1;
			}
		}
		if (help) {
			std::cout << desc_simple << '\n';
			return 0;
		}
		if (help_advanced) {
			std::cout << desc << '\n';
			return 0;
		}
		if (version) {
			std::cout << version_string << '\n';
			return 0;
		}
		if (tether_rank != "clean" && tether_rank != "penalized" &&
		    tether_rank != "filtered" && tether_rank != "deviation") {
			std::cerr << "ERROR: invalid --tether_rank '" << tether_rank
			          << "' (expected one of: clean, penalized, filtered, deviation).\n";
			return 1;
		}

		// --prepare_tether is a non-docking mode: no receptor, no box, no GPU.
		// Dispatch before any of the docking-input validation below.
		if (prepare_tether) {
			prepare_tether_options pt;
			pt.ref_file = pt_ref;
			pt.analog_file = pt_analog;
			pt.scaffold_mol2 = pt_scaffold_mol2;
			pt.scaffold_smarts = pt_scaffold_smarts;
			pt.out_ligand = pt_out_ligand;
			pt.out_ref = pt_out_ref;
			pt.strict_bonds = pt_strict;
			pt.batch = pt_batch;
			pt.analogs_file = pt_analogs;
			pt.out_dir = pt_out_dir;
			pt.min_scaffold_frac = (pt_batch || !vm["scaffold_min_frac"].defaulted()) ? scaffold_min_frac : 1.0;
			// The diagnostic must use the thresholds the user will dock with.
			pt.resolve_tol       = tether_resolve_tol;
			pt.ambiguity_tol     = tether_ambiguity_tol;
			return pt_batch ? run_prepare_tether_batch(pt) : run_prepare_tether(pt);
		}

		// --cluster_ligands: non-docking scaffold clusterer (no receptor/box/GPU).
		if (cluster_ligands) {
			cluster_options cl;
			cl.database = cl_database;
			cl.out_clusters = cl_out_clusters;
			cl.core_dir = cl_core_dir;
			cl.min_core = cl_min_core;
			cl.max_core = cl_max_core;
			cl.sim = cl_sim;
			cl.strict_bonds = cl_strict;
			cl.rigid_core   = cl_rigid_core;
			return run_cluster_ligands(cl);
		}

		// Coordinate-based scaffold tethering resolves indices internally; it cannot
		// be combined with the hand-indexed --tether_file.
		if (!tether_reference.empty() && !tether_file.empty()) {
			std::cerr << "ERROR: --tether_reference and --tether_file are mutually exclusive.\n";
			return 1;
		}

		bool search_box_needed = !score_only; // randomize_only and local_only still need the search space
		bool output_produced = !score_only;
		bool receptor_needed = !randomize_only;

		if (receptor_needed) {
			if (vm.count("receptor") <= 0) {
				std::cerr << "Missing receptor.\n" << "\nCorrect usage:\n" << desc_simple << '\n';
				return 1;
			}
		}
		/*if (vm.count("ligand") <= 0) {
			std::cerr << "Missing ligand.\n" << "\nCorrect usage:\n" << desc_simple << '\n';
			return 1;
		}*/
		if (vm.count("thread") <= 0) {
			std::cerr << "Missing thread, the recommend thread value is 8000";
			return 1;
		}else if (thread < 1000) {
			throw usage_error("thread must be at least 1000");
		}

		if (vm.count("ligand") > 0 && vm.count("ligand_directory") == 1) {
			std::cerr << "Can not define ligand and ligand_directory at the same time\n";
			return 1;
		}

		if (cpu < 1)
			cpu = 1;
		if (vm.count("seed") == 0)
			seed = auto_seed();
		if (exhaustiveness < 1)
			throw usage_error("exhaustiveness must be 1 or greater");
		if (num_modes < 1)
			throw usage_error("num_modes must be 1 or greater");
		sz max_modes_sz = static_cast<sz>(num_modes);

		boost::optional<std::string> rigid_name_opt;
		if (vm.count("receptor"))
			rigid_name_opt = rigid_name;

		boost::optional<std::string> flex_name_opt;
		if (vm.count("flex"))
			flex_name_opt = flex_name;

		if (vm.count("flex") && !vm.count("receptor"))
			throw usage_error("Flexible side chains are not allowed without the rest of the receptor"); // that's the only way parsing works, actually

		tee log;
		if (vm.count("log") > 0)
			log.init(log_name);

		if (search_box_needed) {
			options_occurrence oo = get_occurrence(vm, search_area);
			if (!oo.all) {
				check_occurrence(vm, search_area);
				std::cerr << "\nCorrect usage:\n" << desc_simple << std::endl;
				return 1;
			}
			if (size_x <= 0 || size_y <= 0 || size_z <= 0)
				throw usage_error("Search space dimensions should be positive");
		}

		log << cite_message << '\n';

		if (search_box_needed && size_x * size_y * size_z > 27e3) {
			log << "WARNING: The search space volume > 27000 Angstrom^3 (See FAQ)\n";
		}

		if (vm.count("ligand") <= 0 && vm.count("ligand_directory") == 1) {
			std::cout << "Using virtual sreening mode\n\n";
		}

		if (vm.count("ligand") <= 0 && vm.count("ligand_directory") <= 0) {
			std::cerr << "Missing ligand\n";
			return 1;
		}

		if (vm.count("ligand") > 0 && vm.count("ligand_directory") <= 0) {
			std::cout << "Using single ligand docking mode\n\n";
			if (output_produced) { // FIXME
				if (!vm.count("out")) {
					out_name = default_output(ligand_name);
					std::cout << "Output will be " << out_name << '\n';
				}
			}
		}

		if (vm.count("search_depth") == 1 && search_depth < 1) {
			throw usage_error("search_depth must be 1 or greater");
		}

		grid_dims gd; // n's = 0 via default c'tor

		flv weights;
		weights.push_back(weight_gauss1);
		weights.push_back(weight_gauss2);
		weights.push_back(weight_repulsion);
		weights.push_back(weight_hydrophobic);
		weights.push_back(weight_hydrogen);
		weights.push_back(5 * weight_rot / 0.1 - 1); // linearly maps onto a different range, internally. see everything.cpp

		if (search_box_needed) {
			const fl granularity = 0.375;
			vec span(size_x, size_y, size_z);
			vec center(center_x, center_y, center_z);
			VINA_FOR_IN(i, gd) {
				gd[i].n = sz(std::ceil(span[i] / granularity));
				fl real_span = granularity * gd[i].n;
				gd[i].begin = center[i] - real_span / 2;
				gd[i].end = gd[i].begin + real_span;
			}
		}
		//if (vm.count("cpu") == 0) {
		//	unsigned num_cpus = boost::thread::hardware_concurrency();
		//	if (verbosity > 1) {
		//		if (num_cpus > 0)
		//			log << "Detected " << num_cpus << " CPU" << ((num_cpus > 1) ? "s" : "") << '\n';
		//		else
		//			log << "Could not detect the number of CPUs, using 1\n";
		//	}
		//	if (num_cpus > 0)
		//		cpu = num_cpus;
		//	else
		//		cpu = 1;
		//}
		if (cpu < 1)
			cpu = 1;
		if (verbosity > 1 && exhaustiveness < cpu)
			log << "WARNING: at low exhaustiveness, it may be impossible to utilize all CPUs\n";

		

		std::vector<std::vector<std::string>> ligand_names;
		std::vector<std::string> out_names;
		
		if (vm.count("ligand_directory") == 1) {
			std::string out_dir;
			if (vm.count("output_directory") == 1)
				out_dir = output_directory;
			else
				out_dir = ligand_directory + "_out";

			std::experimental::filesystem::create_directory(out_dir);
			int resumed_skips = 0;
			for (const auto& entry : std::experimental::filesystem::directory_iterator(ligand_directory)) {
				std::string tmp2 = entry.path().string();
				if (tmp2.size() < 6 || tmp2.substr(tmp2.size() - 6) != ".pdbqt") continue; // only *.pdbqt
				std::string delimiter1 = ".pdbqt";
				std::string tmp3 = tmp2.substr(0, tmp2.find(delimiter1)) + "_out.pdbqt";
				std::string tmp4 = out_dir + tmp3.substr(ligand_directory.length(), tmp3.length());
				// Resumable: skip a ligand whose output already exists, so an interrupted
				// screen restarts cheaply instead of re-docking the whole database.
				if (std::experimental::filesystem::exists(tmp4)) { ++resumed_skips; continue; }
				std::vector<std::string> tmp = { tmp2 };
				ligand_names.push_back(tmp);
				out_names.push_back(tmp4);
			}
			if (resumed_skips > 0)
				std::cout << "Resuming: " << resumed_skips << " ligand(s) already docked, skipped\n";
			std::cout << "Output will be in the directory " << out_dir << std::endl;
		}
		else {
			std::vector<std::string> tmp = { ligand_name };
			ligand_names.push_back(tmp);
			std::vector<std::string> tmp2 = { out_name };
			out_names.push_back(out_name);
		}

		doing(verbosity, "Reading input", log);
		std::vector<model> ms;
		std::vector<std::string> out_names_valid;
		std::vector<char> tethered_valid;   // per valid ligand: did a tether attach? (for the CSV)
		for (int i = 0; i < ligand_names.size(); i++) {
			try {
				ms.push_back(parse_bundle(rigid_name_opt, flex_name_opt, ligand_names[i]));
				// Per-ligand tether pairing for the tethered GPU screen: if --ref_dir is set, pair
				// this ligand by filename stem with ref_dir/<stem>_ref.txt (missing -> blind, flagged);
				// otherwise fall back to the global --tether_reference.
				std::string this_ref = tether_reference;
				if (!ref_dir.empty()) {
					std::string p = ligand_names[i][0];
					std::string::size_type slash = p.find_last_of("/\\");
					std::string base = (slash == std::string::npos) ? p : p.substr(slash + 1);
					std::string::size_type dot = base.rfind(".pdbqt");
					std::string stem = (dot == std::string::npos) ? base : base.substr(0, dot);
					std::string cand = ref_dir + "/" + stem + "_ref.txt";
					std::ifstream rf(cand.c_str());
					if (rf.good()) { this_ref = cand; }
					else { this_ref = ""; if (verbosity > 0) std::cout << "  [blind] no ref for " << stem << "\n"; }
				}
				// Attach tethers now that the ligand is parsed: coordinate references
				// resolve against the INPUT pose, and the resulting movable-atom
				// indices are copied straight into the device tether table.
				apply_tethers(ms.back(), tether_file, this_ref, tether_k, tether_tol, verbosity, tether_resolve_tol, tether_ambiguity_tol);
				// Dihedral (torsion-angle) tethers: read the file, validate bounds, add to the model.
				// Per-ligand dihedral pairing, mirroring --ref_dir: <stem>_dihedral.txt.
				// Closes the CPU --screen / GPU --ligand_directory asymmetry (gemini out-of-lane finding).
				std::string this_dih = dihedral_tether_file;
				if (!dihedral_tether_dir.empty()) {
					std::string p2 = ligand_names[i][0];
					std::string::size_type sl2 = p2.find_last_of("/\\");
					std::string b2 = (sl2 == std::string::npos) ? p2 : p2.substr(sl2 + 1);
					std::string::size_type dt2 = b2.rfind(".pdbqt");
					std::string st2 = (dt2 == std::string::npos) ? b2 : b2.substr(0, dt2);
					std::string cand2 = dihedral_tether_dir + "/" + st2 + "_dihedral.txt";
					std::ifstream df(cand2.c_str());
					if (df.good()) { this_dih = cand2; }
					else { this_dih = ""; if (verbosity > 0) std::cout << "  [no-dih] no dihedral file for " << st2 << "\n"; }
				}
				if (!this_dih.empty()) {
					std::vector<dihedral_restraint> dts =
						read_dihedral_tether_file(this_dih, dihedral_tether_k, dihedral_tether_tol);
					if (dts.size() > MAX_NUM_OF_DIHEDRAL_TETHERS) {
						std::ostringstream msg;
						msg << "Too many dihedral tethers (" << dts.size() << "); the GPU dihedral tether table holds at most "
						    << MAX_NUM_OF_DIHEDRAL_TETHERS << ".";
						throw std::runtime_error(msg.str());
					}
					conf_size cs = ms.back().get_size();
					sz n_tors = cs.ligands.empty() ? 0 : cs.ligands[0];
					for (size_t di = 0; di < dts.size(); ++di) {
						if (dts[di].torsion_index >= n_tors) {
							throw std::runtime_error("Dihedral tether torsion index " + std::to_string(dts[di].torsion_index)
							                         + " out of range (ligand has " + std::to_string(n_tors) + " torsions).");
						}
						for (size_t dj = 0; dj < di; ++dj) {
							if (dts[dj].torsion_index == dts[di].torsion_index) {
								throw std::runtime_error("Torsion " + std::to_string(dts[di].torsion_index)
								                         + " already has a dihedral tether attached.");
							}
						}
						ms.back().add_dihedral_tether(dts[di]);
						if (verbosity > 0)
							std::cout << "Dihedral tether added: torsion " << dts[di].torsion_index
							          << " ref " << (dts[di].ref * 180.0 / pi) << " deg, k=" << dts[di].k
							          << ", tol=" << (dts[di].tol * 180.0 / pi) << " deg\n";
					}
				}
				out_names_valid.push_back(out_names[i]);
				tethered_valid.push_back((ms.back().has_tethers() || ms.back().has_dihedral_tethers()) ? 1 : 0);
			}
			catch (parse_error& e) {
				// The model may have been parsed before a later failure -- keep ms and
				// out_names_valid in lock-step by dropping the half-added model.
				if (ms.size() > out_names_valid.size()) ms.pop_back();
				std::cerr << "\nParse error on line " << e.line << " in file \"" << e.file.string() << "\": " << e.reason << '\n';
				continue;
			}
			catch (std::exception& e) {
				// Per-ligand failure isolation: a tether-resolve failure (input pose not near the
				// reference) or any other setup error is recorded and skipped -- one bad ligand must
				// not abort a database screen. Drop the half-added model to stay in lock-step.
				if (ms.size() > out_names_valid.size()) ms.pop_back();
				std::cerr << "\n[skip] " << (i < ligand_names.size() ? ligand_names[i][0] : std::string("?"))
				          << " : " << e.what() << "\n";
				continue;
			}
		}

		boost::optional<model> ref;
		done(verbosity, log);
		if (ms.size() == 0) {
			std::cerr << "No valid ligands in the input directory\n";
			return 1;
		}

		main_procedure(ms, ref,
			out_names_valid,
			score_only, local_only, randomize_only, false, // no_cache == false
			gd, exhaustiveness,
			weights,
			cpu, seed, verbosity, max_modes_sz, energy_range, log, search_depth, thread, opencl_binary_path, ligand_names, rilc_bfgs, tether_rank);

		// ---- Results table (id,tethered,affinity,num_modes,status) for the screen ----
		// Written after docking by parsing each written pose (the batch writes all outputs); the
		// per-ligand `tethered` flag was recorded when the model was built. Appends so a resumed run
		// extends the table rather than truncating it.
		if (!screen_out_table.empty()) {
			bool existed = std::experimental::filesystem::exists(screen_out_table);
			std::ofstream tbl(screen_out_table.c_str(), std::ios::app);
			if (tbl) {
				if (!existed) tbl << "id,tethered,affinity,num_modes,status\n";
				for (size_t k = 0; k < out_names_valid.size(); ++k) {
					std::string op = out_names_valid[k];
					std::string::size_type slash = op.find_last_of("/\\");
					std::string base = (slash == std::string::npos) ? op : op.substr(slash + 1);
					std::string::size_type suf = base.rfind("_out.pdbqt");
					std::string id = (suf == std::string::npos) ? base : base.substr(0, suf);
					double best = 0; int nmodes = 0; bool got = false;
					std::ifstream pf(op.c_str());
					std::string ln;
					while (std::getline(pf, ln))
						if (ln.compare(0, 19, "REMARK VINA RESULT:") == 0) {
							++nmodes;
							if (!got) { std::istringstream ss(ln.substr(19)); ss >> best; got = true; }
						}
					int teth = (k < tethered_valid.size()) ? (int)tethered_valid[k] : 0;
					tbl << id << ',' << teth << ',';
					if (got) tbl << std::fixed << std::setprecision(3) << best; else tbl << "NA";
					tbl << ',' << nmodes << ',' << (got ? "ok" : "no_pose") << '\n';
				}
				std::cout << "wrote results table " << screen_out_table << " (" << out_names_valid.size() << " rows)\n";
			}
		}
	}
	catch (file_error& e) {
		std::cerr << "\n\nError: could not open \"" << e.name.string() << "\" for " << (e.in ? "reading" : "writing") << ".\n";
		return 1;
	}
	catch (boost::filesystem::filesystem_error& e) {
		std::cerr << "\n\nFile system error: " << e.what() << '\n';
		return 1;
	}
	catch (usage_error& e) {
		std::cerr << "\n\nUsage error: " << e.what() << ".\n";
		return 1;
	}
	catch (parse_error& e) {
		std::cerr << "\n\nParse error on line " << e.line << " in file \"" << e.file.string() << "\": " << e.reason << '\n';
		return 1;
	}
	catch (std::bad_alloc&) {
		std::cerr << "\n\nError: insufficient memory!\n";
		return 1;
	}

	// Errors that shouldn't happen:

	catch (std::exception& e) {
		std::cerr << "\n\nAn error occurred: " << e.what() << ". " << error_message;
		return 1;
	}
	catch (internal_error& e) {
		std::cerr << "\n\nAn internal error occurred in " << e.file << "(" << e.line << "). " << error_message;
		return 1;
	}
	catch (...) {
		std::cerr << "\n\nAn unknown error occurred. " << error_message;
		return 1;
	}

	clock_t end = clock();

#ifdef TIME_ANALYSIS
	std::ofstream file("gpu_runtime.log", std::ios::app);
	if (file.is_open())
	{
		file << "AutoDockVina-GPU3 total runtime = " << (double)(end - start) / CLOCKS_PER_SEC << " s" << std::endl;
		file.close();
	}
#endif

	std::cout << "AutoDockVina-GPU3 total runtime = " << (double)(end - start) / CLOCKS_PER_SEC << " s" << std::endl;
	//getchar();
}
