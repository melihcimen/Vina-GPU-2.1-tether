#include "prepare_tether.h"

#include "mol2.h"
#include "subgraph_match.h"
#include "smarts.h"
#include "kabsch.h"

#include <iostream>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <sys/stat.h>   // mkdir for --batch out_dir

// Collects the scaffold atom coordinates of `mol` in query-atom order, given a match.
static std::vector<vec> scaffold_coords(const mol2_molecule& mol, const std::vector<int>& match) {
	std::vector<vec> out;
	out.reserve(match.size());
	for (sz i = 0; i < match.size(); ++i)
		out.push_back(mol.atoms[match[i]].coord);
	return out;
}

// Number of explicit hydrogen atoms in a molecule.
static int count_hydrogens(const mol2_molecule& m) {
	int n = 0;
	for (sz i = 0; i < m.atoms.size(); ++i)
		if (m.atoms[i].element == "H")
			n++;
	return n;
}

// Returns a copy of `m` with all hydrogens removed (heavy atoms kept in their
// original order, bonds among them re-indexed). Scaffold matching is heavy-atom
// only, so an explicit-H scaffold matches without the user pre-stripping it. The
// preserved heavy-atom order keeps the result byte-identical to a manually
// H-stripped (e.g. `obabel -d`) scaffold.
static mol2_molecule drop_hydrogens(const mol2_molecule& m) {
	mol2_molecule out;
	out.raw_lines = m.raw_lines; // not used downstream here, but keep the object complete
	std::vector<int> remap(m.atoms.size(), -1);
	for (sz i = 0; i < m.atoms.size(); ++i) {
		if (m.atoms[i].element == "H")
			continue;
		remap[i] = (int)out.atoms.size();
		out.atoms.push_back(m.atoms[i]);
	}
	for (sz b = 0; b < m.bonds.size(); ++b) {
		int na = remap[m.bonds[b].a];
		int nb = remap[m.bonds[b].b];
		if (na < 0 || nb < 0)
			continue; // bond touched a hydrogen
		mol2_bond nbnd = m.bonds[b];
		nbnd.a = na;
		nbnd.b = nb;
		out.bonds.push_back(nbnd);
	}
	out.build_adjacency();
	return out;
}

int run_prepare_tether(const prepare_tether_options& opt) {
	try {
		// --- Validate options ---
		if (opt.ref_file.empty() || opt.analog_file.empty()) {
			std::cerr << "ERROR: --prepare_tether requires --ref and --analog.\n";
			return 1;
		}
		if (opt.out_ligand.empty() || opt.out_ref.empty()) {
			std::cerr << "ERROR: --prepare_tether requires --out_ligand and --out_ref.\n";
			return 1;
		}
		bool have_mol2   = !opt.scaffold_mol2.empty();
		bool have_smarts = !opt.scaffold_smarts.empty();
		if (have_mol2 == have_smarts) {
			std::cerr << "ERROR: specify exactly one of --scaffold_mol2 or --scaffold_smarts.\n";
			return 1;
		}

		// --- Read molecules ---
		mol2_molecule ref      = read_mol2(opt.ref_file);
		mol2_molecule analog   = read_mol2(opt.analog_file);

		// H is stripped from the scaffold (matching is heavy-atom only); track how
		// many were dropped and whether the ligands carry explicit H, for hinting.
		int scaffold_h_dropped = 0;
		int ref_h = count_hydrogens(ref);
		int analog_h = count_hydrogens(analog);

		// --- Build the scaffold query, either from a mol2 fragment or a SMARTS ---
		query_graph query;
		std::string scaffold_desc;
		match_mode  mode;
		if (have_smarts) {
			// A SMARTS carries its own per-atom/bond predicates; the mol2 mode flags
			// (element-connectivity vs strict) do not apply, so match in default mode.
			query = parse_smarts(opt.scaffold_smarts);
			scaffold_desc = "SMARTS \"" + opt.scaffold_smarts + "\"";
			mode = MATCH_ELEMENT_CONNECTIVITY;
		} else {
			mol2_molecule scaffold = read_mol2(opt.scaffold_mol2);
			// Drop scaffold hydrogens so an explicit-H scaffold matches heavy-atom-wise
			// without the user pre-stripping it (heavy-atom order preserved).
			int raw_atoms = (int)scaffold.atoms.size();
			scaffold = drop_hydrogens(scaffold);
			scaffold_h_dropped = raw_atoms - (int)scaffold.atoms.size();
			if (scaffold.atoms.empty()) {
				std::cerr << "ERROR: scaffold has no heavy atoms after removing hydrogens ("
				          << opt.scaffold_mol2 << ").\n";
				return 1;
			}
			query = query_graph_from_mol2(scaffold);
			std::ostringstream sd;
			sd << opt.scaffold_mol2 << " (" << scaffold.atoms.size() << " heavy atoms";
			if (scaffold_h_dropped > 0)
				sd << ", " << scaffold_h_dropped << " H ignored";
			sd << ")";
			scaffold_desc = sd.str();
			mode = opt.strict_bonds ? MATCH_STRICT_BONDS : MATCH_ELEMENT_CONNECTIVITY;
		}

		// Emitted on a failed match to help the user diagnose (heavy-atom-only matching,
		// explicit-H notes, and how many scaffold atoms mapped partially).
		std::string match_hint;
		{
			std::ostringstream h;
			if (scaffold_h_dropped > 0)
				h << "  note: " << scaffold_h_dropped
				  << " explicit H in the scaffold were ignored (matching is heavy-atom only).\n";
			if (ref_h > 0 || analog_h > 0)
				h << "  note: the ligands carry explicit H (reference " << ref_h << ", analog "
				  << analog_h << "); these are ignored -- matching is heavy-atom only.\n";
			match_hint = h.str();
		}

		std::cout << "prepare_tether:\n";
		std::cout << "  reference : " << opt.ref_file << " (" << ref.atoms.size() << " atoms)\n";
		std::cout << "  analog    : " << opt.analog_file << " (" << analog.atoms.size() << " atoms)\n";
		std::cout << "  scaffold  : " << scaffold_desc << " (" << query.atoms.size() << " query atoms)\n";
		std::cout << "  matching  : " << (have_smarts ? "SMARTS predicates (element/aromatic/ring/charge + bond)"
		                                 : opt.strict_bonds ? "element + strict bond order/aromatic"
		                                                    : "element + connectivity (default)") << "\n";

		// --- Match scaffold in the reference (A) ---
		std::vector<std::vector<int> > matchesA = find_subgraph_matches(query, ref, mode);
		if (matchesA.empty()) {
			std::cerr << "ERROR: scaffold not found in reference ligand (" << opt.ref_file << ").\n";
			std::cerr << match_hint;
			std::cerr << "  partial match: " << max_partial_match(query, ref, mode) << " of "
			          << query.atoms.size() << " scaffold atoms mapped.\n";
			return 1;
		}
		if (matchesA.size() > 1)
			std::cerr << "WARNING: scaffold matched the reference " << matchesA.size()
			          << " times (symmetric); using the first match.\n";
		const std::vector<int>& mA = matchesA[0];
		std::vector<vec> ref_scaffold = scaffold_coords(ref, mA);

		// --- Match scaffold in the analog (B); pick the lowest-RMSD superposition ---
		std::vector<std::vector<int> > matchesB = find_subgraph_matches(query, analog, mode);
		if (matchesB.empty()) {
			std::cerr << "ERROR: scaffold not found in analog ligand (" << opt.analog_file << ").\n";
			std::cerr << match_hint;
			std::cerr << "  partial match: " << max_partial_match(query, analog, mode) << " of "
			          << query.atoms.size() << " scaffold atoms mapped.\n";
			return 1;
		}

		fl best_rmsd = max_fl;
		rigid_transform best_tf;
		sz best_idx = 0;
		for (sz m = 0; m < matchesB.size(); ++m) {
			std::vector<vec> b_scaffold = scaffold_coords(analog, matchesB[m]);
			// Superpose B's scaffold onto A's scaffold (query-index correspondence).
			rigid_transform tf = kabsch_superpose(b_scaffold, ref_scaffold);
			std::vector<vec> moved;
			moved.reserve(b_scaffold.size());
			for (sz i = 0; i < b_scaffold.size(); ++i)
				moved.push_back(tf.apply(b_scaffold[i]));
			fl rmsd = point_set_rmsd(moved, ref_scaffold);
			if (rmsd < best_rmsd) {
				best_rmsd = rmsd;
				best_tf = tf;
				best_idx = m;
			}
		}
		std::cout << "  reference matches: " << matchesA.size() << " (using first)\n";
		std::cout << "  analog matches   : " << matchesB.size()
		          << " (using match #" << (best_idx + 1) << ", lowest RMSD)\n";
		std::cout << std::fixed << std::setprecision(4)
		          << "  scaffold RMSD after alignment: " << best_rmsd << " A\n";

		// --- Apply the chosen rigid transform to ALL analog atoms ---
		for (sz i = 0; i < analog.atoms.size(); ++i)
			analog.atoms[i].coord = best_tf.apply(analog.atoms[i].coord);

		// --- Write outputs ---
		write_mol2(analog, opt.out_ligand);

		std::ofstream refout(opt.out_ref.c_str());
		if (!refout) {
			std::cerr << "ERROR: cannot open --out_ref for writing: " << opt.out_ref << "\n";
			return 1;
		}
		refout << "# reference scaffold coordinates for --tether_reference\n";
		refout << "# generated by 'vina --prepare_tether'\n";
		refout << std::fixed << std::setprecision(3);
		for (sz i = 0; i < ref_scaffold.size(); ++i)
			refout << ref_scaffold[i][0] << " " << ref_scaffold[i][1] << " " << ref_scaffold[i][2] << "\n";

		std::cout << "  wrote aligned analog   -> " << opt.out_ligand << "\n";
		std::cout << "  wrote reference coords -> " << opt.out_ref
		          << " (" << ref_scaffold.size() << " atoms)\n";
		std::cout << "Next: prepare " << opt.out_ligand << " with Meeko, then dock with"
		             " --tether_reference " << opt.out_ref << ".\n";
		return 0;
	} catch (const std::exception& e) {
		std::cerr << "ERROR (prepare_tether): " << e.what() << "\n";
		return 1;
	}
}

// ===========================================================================
// Batch mode (STEP 3 of the screening pipeline): one reference scaffold, many
// analogs from a multi-mol2. Reuses the exact single-pair alignment math so a
// batch member is treated identically to a lone --prepare_tether call.
// ===========================================================================

// Sanitizes a molecule name into a filename-safe id; falls back to member_<i>.
static std::string pt_safe_id(const std::string& name, sz i) {
	std::string s;
	for (sz k = 0; k < name.size(); ++k) {
		char c = name[k];
		if ((c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') ||
		    (c >= '0' && c <= '9') || c == '_' || c == '-' || c == '.')
			s += c;
		else if (c == ' ' || c == '\t')
			s += '_';
	}
	if (s.empty()) { std::ostringstream o; o << "member_" << i; s = o.str(); }
	return s;
}

// Builds the scaffold query from either --scaffold_mol2 or --scaffold_smarts.
static int pt_build_query(const prepare_tether_options& opt, query_graph& query,
                          std::string& desc, match_mode& mode) {
	bool have_mol2 = !opt.scaffold_mol2.empty();
	bool have_smarts = !opt.scaffold_smarts.empty();
	if (have_mol2 == have_smarts) {
		std::cerr << "ERROR: specify exactly one of --scaffold_mol2 or --scaffold_smarts.\n";
		return 1;
	}
	if (have_smarts) {
		query = parse_smarts(opt.scaffold_smarts);
		desc = "SMARTS \"" + opt.scaffold_smarts + "\"";
		mode = MATCH_ELEMENT_CONNECTIVITY;
	} else {
		mol2_molecule scaffold = drop_hydrogens(read_mol2(opt.scaffold_mol2));
		if (scaffold.atoms.empty()) {
			std::cerr << "ERROR: scaffold has no heavy atoms after removing hydrogens ("
			          << opt.scaffold_mol2 << ").\n";
			return 1;
		}
		query = query_graph_from_mol2(scaffold);
		std::ostringstream sd; sd << opt.scaffold_mol2 << " (" << scaffold.atoms.size() << " heavy atoms)";
		desc = sd.str();
		mode = opt.strict_bonds ? MATCH_STRICT_BONDS : MATCH_ELEMENT_CONNECTIVITY;
	}
	return 0;
}

// Aligns one analog onto ref_scaffold over `query` (lowest-RMSD symmetric match) and
// writes the aligned mol2 + reference-coord file. Returns true on success.
static bool pt_align_one(const std::vector<vec>& ref_scaffold, const query_graph& query,
                         match_mode mode, mol2_molecule analog,
                         const std::string& out_ligand, const std::string& out_ref,
                         fl& rmsd_out, std::string& err) {
	std::vector<std::vector<int> > mB = find_subgraph_matches(query, analog, mode);
	if (mB.empty()) {
		std::ostringstream e;
		e << "scaffold not found (partial " << max_partial_match(query, analog, mode)
		  << "/" << query.atoms.size() << ")";
		err = e.str();
		return false;
	}
	fl best = max_fl;
	rigid_transform best_tf;
	for (sz m = 0; m < mB.size(); ++m) {
		std::vector<vec> bs = scaffold_coords(analog, mB[m]);
		rigid_transform tf = kabsch_superpose(bs, ref_scaffold);
		std::vector<vec> moved; moved.reserve(bs.size());
		for (sz i = 0; i < bs.size(); ++i) moved.push_back(tf.apply(bs[i]));
		fl r = point_set_rmsd(moved, ref_scaffold);
		if (r < best) { best = r; best_tf = tf; }
	}
	for (sz i = 0; i < analog.atoms.size(); ++i)
		analog.atoms[i].coord = best_tf.apply(analog.atoms[i].coord);

	write_mol2(analog, out_ligand);
	std::ofstream refout(out_ref.c_str());
	if (!refout) { err = "cannot open " + out_ref + " for writing"; return false; }
	refout << "# reference scaffold coordinates for --tether_reference\n";
	refout << "# generated by 'vina --prepare_tether --batch'\n";
	refout << std::fixed << std::setprecision(3);
	for (sz i = 0; i < ref_scaffold.size(); ++i)
		refout << ref_scaffold[i][0] << " " << ref_scaffold[i][1] << " " << ref_scaffold[i][2] << "\n";
	rmsd_out = best;
	return true;
}

int run_prepare_tether_batch(const prepare_tether_options& opt) {
	try {
		if (opt.ref_file.empty()) {
			std::cerr << "ERROR: --prepare_tether --batch requires --ref.\n";
			return 1;
		}
		if (opt.analogs_file.empty() || opt.out_dir.empty()) {
			std::cerr << "ERROR: --prepare_tether --batch requires --analogs and --out_dir.\n";
			return 1;
		}
		mkdir(opt.out_dir.c_str(), 0755);   // create if absent; harmless if it exists

		mol2_molecule ref = read_mol2(opt.ref_file);

		query_graph query;
		std::string desc;
		match_mode  mode;
		if (pt_build_query(opt, query, desc, mode) != 0)
			return 1;

		// Match the scaffold in the reference once; its coords are the tether target.
		std::vector<std::vector<int> > mA = find_subgraph_matches(query, ref, mode);
		if (mA.empty()) {
			std::cerr << "ERROR: scaffold not found in reference (" << opt.ref_file << "); partial "
			          << max_partial_match(query, ref, mode) << "/" << query.atoms.size() << ".\n";
			return 1;
		}
		std::vector<vec> ref_scaffold = scaffold_coords(ref, mA[0]);

		std::vector<int> skipped;
		std::vector<mol2_molecule> analogs = read_multi_mol2(opt.analogs_file, &skipped);
		if (analogs.empty()) {
			std::cerr << "ERROR: no readable molecules in " << opt.analogs_file << ".\n";
			return 1;
		}

		std::cout << "prepare_tether (batch):\n";
		std::cout << "  reference : " << opt.ref_file << " (" << ref.atoms.size() << " atoms)\n";
		std::cout << "  scaffold  : " << desc << " (" << query.atoms.size() << " query atoms)\n";
		std::cout << "  analogs   : " << opt.analogs_file << " (" << analogs.size() << " molecules";
		if (!skipped.empty()) std::cout << ", " << skipped.size() << " unparsable skipped";
		std::cout << ")\n";
		std::cout << "  out_dir   : " << opt.out_dir << "\n";

		int ok = 0, fail = 0;
		for (sz i = 0; i < analogs.size(); ++i) {
			std::string id = pt_safe_id(analogs[i].mol_name, i);
			std::string out_ligand = opt.out_dir + "/" + id + ".mol2";
			std::string out_ref    = opt.out_dir + "/" + id + "_ref.txt";
			fl rmsd = 0;
			std::string err;
			if (pt_align_one(ref_scaffold, query, mode, analogs[i], out_ligand, out_ref, rmsd, err)) {
				++ok;
				std::cout << std::fixed << std::setprecision(4)
				          << "  [ok]   " << id << "  scaffold RMSD " << rmsd << " A  -> "
				          << id << ".mol2, " << id << "_ref.txt\n";
			} else {
				++fail;
				std::cout << "  [skip] " << id << "  " << err << "\n";
			}
		}
		std::cout << "batch done: " << ok << " aligned, " << fail << " skipped, of "
		          << analogs.size() << " members.\n";
		if (ok > 0)
			std::cout << "Next: prepare each " << opt.out_dir << "/<id>.mol2 with Meeko, then dock with"
			             " --tether_reference " << opt.out_dir << "/<id>_ref.txt.\n";
		return ok > 0 ? 0 : 1;
	} catch (const std::exception& e) {
		std::cerr << "ERROR (prepare_tether batch): " << e.what() << "\n";
		return 1;
	}
}
