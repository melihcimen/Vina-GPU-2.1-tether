#include "prepare_tether.h"

#include "mol2.h"
#include "subgraph_match.h"
#include "smarts.h"
#include "kabsch.h"

#include <vector>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <cmath>
#include <map>
#include <algorithm>
#include <sys/stat.h>   // mkdir for --batch out_dir

// Collects the mapped scaffold atom coordinates of `mol` and the corresponding
// reference scaffold coordinates `ref_all` in query-atom order, skipping any
// unmapped query atoms (`match[i] < 0` in partial matches). For a full match,
// every `match[i] >= 0`, so `ref_sub == ref_all`.
static void mapped_scaffold_coords(const mol2_molecule& mol,
                                   const std::vector<vec>& ref_all,
                                   const std::vector<int>& match,
                                   std::vector<vec>& mol_sub,
                                   std::vector<vec>& ref_sub) {
	mol_sub.clear();
	ref_sub.clear();
	mol_sub.reserve(match.size());
	ref_sub.reserve(match.size());
	for (sz i = 0; i < match.size(); ++i) {
		if (match[i] < 0) continue;
		mol_sub.push_back(mol.atoms[match[i]].coord);
		ref_sub.push_back(ref_all[i]);
	}
}

// Collects the scaffold atom coordinates of `mol` in query-atom order, given a full match.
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

// Aligns one analog onto ref_scaffold over `query` (lowest-RMSD symmetric match,
// falling back to connected partial-scaffold match when min_scaffold_frac < 1.0)
// and writes the aligned mol2 + reference-coord file. Returns true on success.
// Also emits the resolution forecast: which member's reference will not resolve at dock time.
// PDBQT UNITED-ATOM CANDIDATE SET.
// The engine (vina.cpp:867-908) resolves a reference coordinate against ALL
// movable atoms in the range `0 .. num_movable_atoms`. PDBQT is a united-atom
// format: apolar hydrogens are merged into their heavy atom, but a hydrogen-bond
// donor POLAR hydrogen (AutoDock type `HD`) survives as its own ATOM record and
// is part of the movable body. For this diagnostic to PREDICT the engine, its
// candidate set has to match the engine's exactly:
//   apolar H (bonded only to C) and isotopes -> absent from PDBQT, skipped
//   polar H (bonded to N/O/S/P)              -> present in PDBQT, kept
//   pseudo atoms (Du, LP, empty type)        -> absent from PDBQT, skipped
// An earlier version skipped ALL hydrogens. Measured: that never changed the
// verdict on any of 1246 real cells (0/1246 across tolerances 0.3-1.5 A), but it
// could have. Counting HD narrows the margin on 934 of 18326 reference atoms
// (5.1 percent), by at most 0.402 A. The window opens at d1 > (bond - ambig)/2,
// roughly 0.26 A, so at the shipped 0.3 A tolerance it is a 0.04 A margin, and it
// widens as the tolerance is raised. The job of a diagnostic is to predict the
// engine, so "has not been wrong yet" is not the same as "is correct".
static bool pt_is_hydrogen_el(const std::string& el) {
	return el == "H" || el == "h" || el == "D" || el == "d";   // D: deuterium isotope
}

static bool pt_is_pseudo_el(const std::string& el) {
	// Tripos pseudo atom / lone pair: never written to PDBQT, not a ligand atom.
	return el.empty() || el == "Du" || el == "du" || el == "LP" || el == "lp";
}

// AutoDock's `HD` definition: a hydrogen with at least one N/O/S/P neighbour. A
// hydrogen with no bonds cannot be classified, so it COUNTS AS A CANDIDATE: here a
// false alarm (one warning too many) costs less than a false clean (a missing one).
static bool pt_is_polar_hydrogen(const mol2_molecule& m, sz j) {
	if (j >= m.adj.size() || m.adj[j].empty()) return true;
	for (sz k = 0; k < m.adj[j].size(); ++k) {
		const std::string& n = m.atoms[m.adj[j][k].first].element;
		if (n == "N" || n == "O" || n == "S" || n == "P") return true;
	}
	return false;
}

// SUGGESTED TOLERANCE. The next multiple of 0.05 above `worst_d1`, plus a 0.05 A
// margin. The margin is deliberate: the engine compares against reference
// coordinates that a text file rounded to %.3f. A bare `std::ceil(x / 0.05)`
// jumps under IEEE-754, though: 0.30000000000000004 / 0.05 = 6.0000000000000009,
// so ceil returns 7 rather than 6 and the suggestion becomes +0.10 A instead of
// +0.05 A. An epsilon the size of the floating-point error is subtracted before
// the division.
static fl pt_suggest_tol(fl worst_d1) {
	const fl STEP = 0.05;
	fl k = std::ceil(worst_d1 / STEP - 1e-9);
	if (k < 0) k = 0;
	return STEP * k + STEP;
}

// Would the engine see this atom as a movable atom?
static bool pt_is_movable_candidate(const mol2_molecule& m, sz j) {
	const std::string& el = m.atoms[j].element;
	if (pt_is_pseudo_el(el)) return false;
	if (pt_is_hydrogen_el(el)) return pt_is_polar_hydrogen(m, j);
	return true;
}

struct pt_resolve_row {
	std::string id;
	fl worst_d1;     // distance from the worst reference atom to its nearest movable ligand atom
	fl min_margin;   // smallest (d2 - d1); this is the separation --tether_ambiguity_tol looks at
	// min_margin == 0 USED TO REPRESENT TWO DIFFERENT STATES WITH ONE VALUE:
	//   (a) only one candidate atom, d2 was never assigned -> NO ambiguity
	//   (b) d1 == d2 (two coincident or equidistant atoms)  -> MAXIMAL ambiguity
	// The `r.min_margin > 0` guard below therefore silenced (b) as well. The two
	// states now carry a separate flag.
	bool margin_valid;
	bool nearest_is_h;   // resolved atom is a polar hydrogen: the engine ties the restraint to H
	std::string worst_atom, margin_a, margin_b;   // makes the warning auditable
	pt_resolve_row(const std::string& i, fl w, fl m, bool mv, bool nh,
	               const std::string& wa, const std::string& ma, const std::string& mb)
	    : id(i), worst_d1(w), min_margin(m), margin_valid(mv), nearest_is_h(nh),
	      worst_atom(wa), margin_a(ma), margin_b(mb) {}
};

// ---------------------------------------------------------------------------
// SYMMETRY AMBIGUITY GATE.
//
// The defect this fixes: when the scaffold is SYMMETRIC (in the hif2a series the
// scaffold is a bare benzene ring, D6h, 12 automorphisms per ring), every match
// lands in the same noise band of within-scaffold Kabsch RMSD, and the old rule
// (`if (r < best)`) picked ONE OF THEM ARBITRARILY:
//   hif2a/lig_156 : the scaffold-RMSD difference between the chosen match and the
//                   correct one was 0.00008 A (80 femtometres), yet the whole
//                   molecule turns by 9.84 A, the anchors land 2.78-2.85 A (one
//                   benzene diameter) from the reference pose, and at dock time
//                   nviol=6 with a 71.6 kcal/mol penalty.
//   hif2a/lig_167 : difference 0.00112 A, displacement 10.05 A, penalty 53.1 kcal/mol.
// Those two cells were the ONLY support for two published claims, "hif2a is the one
// series that genuinely loses across 14 series" and "there is no single best
// --tether_k". Neither was a physical cost of anchoring; both were this selection
// artifact. Both claims were withdrawn (see benchmark/HEADLINE.md).
//
// The fix: when scaffold RMSD alone CANNOT discriminate (the spread among
// candidates is below PT_SYM_EPS), decide on CONTEXT instead. The analog's
// reference pose is NOT known at prep time; looking at it would be copying the
// answer. What is known is the full pose of the REFERENCE ligand, since that is
// the template. Criterion: the analog's non-scaffold heavy atoms should sit as
// close as possible to the reference ligand's heavy atoms.
//
// Measured over 14 series and 94 analogs: the rule changes the selection for
// hif2a/lig_156 and hif2a/lig_167 ONLY (the published alignment was 9.84 A and
// 10.05 A from the reference pose; the new selection is 0.22 A and 0.11 A), the
// remaining 92 analogs keep the same selection, and none degrades. The
// discrimination is not at noise level: the context score goes 5.01 -> 0.77 and
// 4.72 -> 0.63, about sevenfold.
static const fl PT_SYM_EPS = 0.1;   // band within which scaffold RMSD cannot discriminate (A)

static std::vector<vec> pt_heavy_coords(const mol2_molecule& m) {
	std::vector<vec> out;
	for (sz i = 0; i < m.atoms.size(); ++i) {
		const std::string& el = m.atoms[i].element;
		if (pt_is_hydrogen_el(el) || pt_is_pseudo_el(el)) continue;
		out.push_back(m.atoms[i].coord);
	}
	return out;
}

// Symmetric mean nearest-neighbour (chamfer) distance. The two sets can differ in
// size, since analogs carry different substituents, so this is a distance and not
// a matching. On an empty set it returns max_fl and NOT 0: returning 0 would let an
// empty set produce a verdict, a failure this project hit nine times.
static fl pt_chamfer(const std::vector<vec>& A, const std::vector<vec>& B) {
	if (A.empty() || B.empty()) return max_fl;
	fl sa = 0, sb = 0;
	for (sz i = 0; i < A.size(); ++i) {
		fl best = max_fl;
		for (sz j = 0; j < B.size(); ++j) {
			const fl dx = A[i][0] - B[j][0], dy = A[i][1] - B[j][1], dz = A[i][2] - B[j][2];
			const fl d = dx * dx + dy * dy + dz * dz;
			if (d < best) best = d;
		}
		sa += std::sqrt(best);
	}
	for (sz j = 0; j < B.size(); ++j) {
		fl best = max_fl;
		for (sz i = 0; i < A.size(); ++i) {
			const fl dx = A[i][0] - B[j][0], dy = A[i][1] - B[j][1], dz = A[i][2] - B[j][2];
			const fl d = dx * dx + dy * dy + dz * dz;
			if (d < best) best = d;
		}
		sb += std::sqrt(best);
	}
	return (fl)0.5 * (sa / (fl)A.size() + sb / (fl)B.size());
}

struct pt_match_choice {
	sz idx;                   // the chosen match
	rigid_transform tf;
	std::vector<vec> rs;      // reference coordinates of the chosen match
	fl rmsd;                  // scaffold RMSD of the chosen match
	sz rmsd_idx;              // what scaffold RMSD ALONE would have chosen (the old rule)
	fl rmsd_best;             // smallest scaffold RMSD
	sz band;                  // number of candidates inside the PT_SYM_EPS band
	fl ctx_best, ctx_second;  // best and second-best context score
	bool gate_used;           // did the context gate decide (band > 1)
	bool changed;             // did the gate CHANGE what the old rule would have picked
	pt_match_choice() : idx(0), rmsd(0), rmsd_idx(0), rmsd_best(0), band(0),
	                    ctx_best(0), ctx_second(0), gate_used(false), changed(false) {}
};

// Both paths, the single pair and --prepare_batch, call THIS function. One place on
// purpose: duplicated logic is the defect this project repeated most often, ten
// instances, two of them inside tools written to audit that very class. If the same
// selection were written twice, one copy would be fixed and the other forgotten.
static pt_match_choice pt_pick_scaffold_match(const mol2_molecule& analog,
                                              const std::vector<vec>& ref_scaffold,
                                              const std::vector<vec>& ref_heavy,
                                              const std::vector<std::vector<int> >& mB) {
	pt_match_choice ch;
	if (mB.empty()) return ch;                 // the caller already rejects an empty vector
	std::vector<rigid_transform> tfs(mB.size());
	std::vector<std::vector<vec> > rss(mB.size());
	std::vector<fl> rr(mB.size(), max_fl);
	fl best = max_fl;
	sz best_i = 0;
	for (sz m = 0; m < mB.size(); ++m) {
		std::vector<vec> bs, rs;
		mapped_scaffold_coords(analog, ref_scaffold, mB[m], bs, rs);
		tfs[m] = kabsch_superpose(bs, rs);
		std::vector<vec> moved; moved.reserve(bs.size());
		for (sz i = 0; i < bs.size(); ++i) moved.push_back(tfs[m].apply(bs[i]));
		rr[m] = point_set_rmsd(moved, rs);
		rss[m] = rs;
		if (rr[m] < best) { best = rr[m]; best_i = m; }   // the old rule: the FIRST minimum
	}
	ch.rmsd_idx = best_i; ch.rmsd_best = best;
	ch.idx = best_i; ch.tf = tfs[best_i]; ch.rs = rss[best_i]; ch.rmsd = rr[best_i];
	ch.ctx_best = ch.ctx_second = max_fl;

	std::vector<sz> band;
	for (sz m = 0; m < mB.size(); ++m)
		if (rr[m] <= best + PT_SYM_EPS) band.push_back(m);
	ch.band = band.size();
	if (band.size() < 2 || ref_heavy.empty()) return ch;   // RMSD already discriminates

	ch.gate_used = true;
	fl c1 = max_fl, c2 = max_fl;
	sz pick = best_i;
	for (sz k = 0; k < band.size(); ++k) {
		const sz m = band[k];
		std::vector<char> in_core(analog.atoms.size(), 0);
		for (sz q = 0; q < mB[m].size(); ++q) {
			const sz a = (sz)mB[m][q];
			if (a < in_core.size()) in_core[a] = 1;
		}
		std::vector<vec> sub;
		for (sz i = 0; i < analog.atoms.size(); ++i) {
			if (in_core[i]) continue;
			const std::string& el = analog.atoms[i].element;
			if (pt_is_hydrogen_el(el) || pt_is_pseudo_el(el)) continue;
			sub.push_back(tfs[m].apply(analog.atoms[i].coord));
		}
		const fl c = pt_chamfer(sub, ref_heavy);
		if (c < c1) { c2 = c1; c1 = c; pick = m; }      // on a tie the FIRST candidate stays
		else if (c < c2) { c2 = c; }
	}
	ch.ctx_best = c1; ch.ctx_second = c2;
	ch.idx = pick; ch.tf = tfs[pick]; ch.rs = rss[pick]; ch.rmsd = rr[pick];
	ch.changed = (pick != best_i);
	return ch;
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
		sz matched_atoms = query.atoms.size();
		sz min_atoms = query.atoms.size();
		if (matchesB.empty() && opt.min_scaffold_frac < 1.0) {
			min_atoms = std::max<sz>(3, (sz)std::ceil(opt.min_scaffold_frac * (double)query.atoms.size()));
			matchesB = find_partial_subgraph_matches(query, analog, mode, min_atoms, matched_atoms);
		}
		if (matchesB.empty()) {
			std::cerr << "ERROR: scaffold not found in analog ligand (" << opt.analog_file << ").\n";
			std::cerr << match_hint;
			if (opt.min_scaffold_frac < 1.0)
				std::cerr << "  maximum connected match: " << matched_atoms << " of "
				          << query.atoms.size() << " scaffold atoms; need " << min_atoms << ".\n";
			else
				std::cerr << "  matched prefix (diagnostic): "
				          << max_partial_match(query, analog, mode) << " of " << query.atoms.size() << ".\n";
			return 1;
		}

		// Selection happens in the SHARED function (batch mode calls the same one):
		// When scaffold RMSD cannot separate the candidates, the context gate decides.
		const pt_match_choice ch = pt_pick_scaffold_match(analog, ref_scaffold,
		                                                  pt_heavy_coords(ref), matchesB);
		const fl best_rmsd = ch.rmsd;
		const rigid_transform best_tf = ch.tf;
		const sz best_idx = ch.idx;
		const std::vector<vec> best_ref_scaffold = ch.rs;
		if (ch.gate_used) {
			std::cout << std::fixed << std::setprecision(4)
			          << "  symmetry gate     : " << ch.band << " of " << matchesB.size()
			          << " matches within " << PT_SYM_EPS << " A of the best scaffold RMSD ("
			          << ch.rmsd_best << " A); broke the tie on substituent context"
			          << " (score " << ch.ctx_best << " vs next " << ch.ctx_second << ")\n";
			if (ch.changed)
				std::cout << "  NOTE: scaffold RMSD alone would have picked match #"
				          << (ch.rmsd_idx + 1) << "; context picked #" << (ch.idx + 1)
				          << ". A symmetric scaffold makes the RMSD-only choice arbitrary.\n";
		}
		std::cout << "  reference matches: " << matchesA.size() << " (using first)\n";
		std::cout << "  analog matches   : " << matchesB.size()
		          << " (using match #" << (best_idx + 1)
		          << (ch.gate_used ? ", context-disambiguated" : ", lowest RMSD");
		if (matched_atoms < query.atoms.size())
			std::cout << ", partial " << matched_atoms << "/" << query.atoms.size();
		std::cout << ")\n";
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
		for (sz i = 0; i < best_ref_scaffold.size(); ++i)
			refout << best_ref_scaffold[i][0] << " " << best_ref_scaffold[i][1] << " " << best_ref_scaffold[i][2] << "\n";
		{   // atom-indexed anchor file; the rationale is in the same block on the batch path
			std::string out_match = opt.out_ref;
			const std::string suf = "_ref.txt";
			if (out_match.size() >= suf.size()
			    && out_match.compare(out_match.size() - suf.size(), suf.size(), suf) == 0)
				out_match.replace(out_match.size() - suf.size(), suf.size(), "_match.txt");
			else
				out_match += ".match.txt";
			std::ofstream mout(out_match.c_str());
			if (mout) {
				const std::vector<int>& bm = matchesB[ch.idx];
				mout << "# query_index analog_mol2_atom_index ref_x ref_y ref_z\n";
				mout << "# generated by 'vina --prepare_tether' (atom-index anchors)\n";
				mout << std::fixed << std::setprecision(3);
				sz j = 0;
				for (sz i = 0; i < bm.size(); ++i) {
					if (bm[i] < 0) continue;
					if (j >= best_ref_scaffold.size()) break;
					mout << i << " " << bm[i] << " " << best_ref_scaffold[j][0] << " "
					     << best_ref_scaffold[j][1] << " " << best_ref_scaffold[j][2] << "\n";
					++j;
				}
			}
		}

		std::cout << "  wrote aligned analog   -> " << opt.out_ligand << "\n";
		std::cout << "  wrote reference coords -> " << opt.out_ref
		          << " (" << best_ref_scaffold.size() << " atoms)\n";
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

static bool pt_align_one(const std::vector<vec>& ref_scaffold,
                         const std::vector<vec>& ref_heavy, const query_graph& query,
                         match_mode mode, double min_scaffold_frac, mol2_molecule analog,
                         const std::string& out_ligand, const std::string& out_ref,
                         fl& rmsd_out, sz& matched_out, std::string& err,
                         fl* worst_d1_out = 0, fl* min_margin_out = 0,
                         bool* margin_valid_out = 0, bool* nearest_is_h_out = 0,
                         std::string* worst_atom_out = 0,
                         std::string* margin_a_out = 0, std::string* margin_b_out = 0,
                         pt_match_choice* choice_out = 0) {
	std::vector<std::vector<int> > mB = find_subgraph_matches(query, analog, mode);
	matched_out = query.atoms.size();
	sz min_atoms = query.atoms.size();
	if (mB.empty() && min_scaffold_frac < 1.0) {
		min_atoms = std::max<sz>(3, (sz)std::ceil(min_scaffold_frac * (double)query.atoms.size()));
		try {
			mB = find_partial_subgraph_matches(query, analog, mode, min_atoms, matched_out);
		} catch (const std::runtime_error& e) {
			err = e.what();
			return false;
		}
	}
	if (mB.empty()) {
		std::ostringstream e;
		e << "scaffold not found";
		if (min_scaffold_frac < 1.0)
			e << " (maximum connected match " << matched_out << "/" << query.atoms.size()
			  << "; need " << min_atoms << ")";
		else
			e << " (matched prefix " << max_partial_match(query, analog, mode)
			  << "/" << query.atoms.size() << "; exact match required)";
		err = e.str();
		return false;
	}
	// Selection in the SHARED function: when scaffold RMSD cannot discriminate, the context gate decides.
	const pt_match_choice ch = pt_pick_scaffold_match(analog, ref_scaffold, ref_heavy, mB);
	if (choice_out) *choice_out = ch;
	const fl best = ch.rmsd;
	const rigid_transform best_tf = ch.tf;
	const std::vector<vec> best_rs = ch.rs;
	for (sz i = 0; i < analog.atoms.size(); ++i)
		analog.atoms[i].coord = best_tf.apply(analog.atoms[i].coord);

	write_mol2(analog, out_ligand);
	std::ofstream refout(out_ref.c_str());
	if (!refout) { err = "cannot open " + out_ref + " for writing"; return false; }
	refout << "# reference scaffold coordinates for --tether_reference\n";
	refout << "# generated by 'vina --prepare_tether --batch'\n";
	refout << std::fixed << std::setprecision(3);
	for (sz i = 0; i < best_rs.size(); ++i)
		refout << best_rs[i][0] << " " << best_rs[i][1] << " " << best_rs[i][2] << "\n";
	rmsd_out = best;

	// ---- ATOM-INDEXED ANCHOR FILE ------------------------------------------
	// Why it exists: `_ref.txt` carries COORDINATES only, and at dock time the
	// engine maps each coordinate to the nearest movable ligand atom BY PROXIMITY
	// (--tether_resolve_tol, 0.3 A by default). When the input conformer is the
	// bound conformer the anchor already sits on an atom and this works. In
	// prospective use, where the conformer is generated from SMILES, a flexible
	// scaffold leaves a Kabsch residual of 1-2 A, no atom falls inside the
	// tolerance, and docking NEVER STARTS: measured, 60 of 63 analogs with a
	// flexible scaffold are refused.
	// The correspondence is ALREADY known here, at prep time, from the graph
	// subgraph match. This file writes it out. The engine's `--tether_file` path
	// takes atom indices and performs no proximity search at all.
	// The index written is the 0-based index IN THE ANALOG'S MOL2 ORDER. Vina's own
	// movable-atom numbering is DIFFERENT, because it is built from the PDBQT
	// torsion tree, and it cannot be known here; the surrounding driver script
	// converts mol2 index to Vina index using the mapping the engine prints itself.
	// Line format:  query_index  analog_mol2_atom_index  ref_x ref_y ref_z
	// Line ORDER and SUBSET are identical to `_ref.txt` (the match[i] >= 0 entries).
	{
		std::string out_match = out_ref;
		const std::string suf = "_ref.txt";
		if (out_match.size() >= suf.size()
		    && out_match.compare(out_match.size() - suf.size(), suf.size(), suf) == 0)
			out_match.replace(out_match.size() - suf.size(), suf.size(), "_match.txt");
		else
			out_match += ".match.txt";
		std::ofstream mout(out_match.c_str());
		if (mout) {
			const std::vector<int>& bm = mB[ch.idx];
			mout << "# query_index analog_mol2_atom_index ref_x ref_y ref_z\n";
			mout << "# generated by 'vina --prepare_tether --batch' (atom-index anchors)\n";
			mout << std::fixed << std::setprecision(3);
			sz j = 0;
			for (sz i = 0; i < bm.size(); ++i) {
				if (bm[i] < 0) continue;
				if (j >= best_rs.size()) break;
				mout << i << " " << bm[i] << " "
				     << best_rs[j][0] << " " << best_rs[j][1] << " " << best_rs[j][2] << "\n";
				++j;
			}
		}
	}

	// RESOLUTION FORECAST. At dock time the engine maps every reference coordinate
	// to its nearest MOVABLE ligand atom and refuses that atom if the distance
	// exceeds --tether_resolve_tol; if the two nearest atoms are within
	// --tether_ambiguity_tol of each other it reports "ambiguous" instead. The same
	// arithmetic can be done HERE, because the aligned analog and the reference that
	// was just written are both in hand. Why it matters: 105 of 301 cells in arm D
	// and 15 of 70 in arm C were refused at dock time with that message, and prep
	// could have said so up front. The forecast was cross-checked against an
	// independent implementation over 63 ligands.
	if (worst_d1_out || min_margin_out) {
		const sz NONE = analog.atoms.size();
		fl worst = 0, minmar = max_fl;
		bool have_second = false, nearest_h = false;
		std::string worst_atom, mar_a, mar_b;
		for (sz i = 0; i < best_rs.size(); ++i) {
			fl d1 = max_fl, d2 = max_fl;
			sz j1 = NONE, j2 = NONE;
			for (sz j = 0; j < analog.atoms.size(); ++j) {
				if (!pt_is_movable_candidate(analog, j)) continue;   // the set the engine sees
				fl dx = analog.atoms[j].coord[0] - best_rs[i][0];
				fl dy = analog.atoms[j].coord[1] - best_rs[i][1];
				fl dz = analog.atoms[j].coord[2] - best_rs[i][2];
				fl d = std::sqrt(dx * dx + dy * dy + dz * dz);
				if (d < d1) { d2 = d1; j2 = j1; d1 = d; j1 = j; }
				else if (d < d2) { d2 = d; j2 = j; }
			}
			if (j1 == NONE) continue;              // no candidate at all for this reference atom
			if (d1 > worst) { worst = d1; worst_atom = analog.atoms[j1].name; }
			if (pt_is_hydrogen_el(analog.atoms[j1].element)) nearest_h = true;
			if (j2 != NONE && (d2 - d1) < minmar) {
				minmar = d2 - d1;
				have_second = true;
				mar_a = analog.atoms[j1].name;
				mar_b = analog.atoms[j2].name;
			}
		}
		if (worst_d1_out) *worst_d1_out = worst;
		if (min_margin_out) *min_margin_out = have_second ? minmar : 0;
		if (margin_valid_out) *margin_valid_out = have_second;
		if (nearest_is_h_out) *nearest_is_h_out = nearest_h;
		if (worst_atom_out) *worst_atom_out = worst_atom;
		if (margin_a_out) *margin_a_out = mar_a;
		if (margin_b_out) *margin_b_out = mar_b;
	}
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
		// Reference ligand heavy atoms, for the symmetry gate's context criterion.
		const std::vector<vec> ref_heavy = pt_heavy_coords(ref);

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
		std::map<std::string, int> seen_ids;
		// Collect the alignment residuals so the batch can report an OUTLIER.
		// Why: in the cdk8 cluster six members had a scaffold RMSD of 0.0336-0.0501 A
		// while lig_21 had 0.5583 A, sixteen times worse, and this tool still printed
		// `[ok]`. The failure surfaced seven steps later, during docking, as a
		// TOLERANCE message of the form "reference atom 1 has no movable ligand atom
		// within 0.300 A". The tolerance was not the cause: the permissive matcher
		// mapped one of the scaffold's 11 atoms to the WRONG atom in lig_21 and
		// shifted the whole superposition by about 0.5 A. With --scaffold_strict that
		// atom is left unmatched (partial 10/11), the same ligand aligns at 0.0338 A,
		// resolves at the DEFAULT tolerance, and docks to 1.06 A RMSD with contact
		// recovery 1.00. The information was already here; it was simply not reported.
		std::vector<fl> batch_rmsd;
		std::vector<std::pair<std::string, fl> > batch_rows;
		std::vector<pt_resolve_row> resolve_rows;
		for (sz i = 0; i < analogs.size(); ++i) {
			std::string base_id = pt_safe_id(analogs[i].mol_name, i);
			int count = ++seen_ids[base_id];
			std::string id = base_id;
			if (count > 1) {
				std::ostringstream dis; dis << base_id << "_" << count;
				id = dis.str();
				std::cerr << "WARNING: duplicate molecule name '" << base_id
				          << "' at index " << i << "; renamed to '" << id << "'\n";
			}
			std::string out_ligand = opt.out_dir + "/" + id + ".mol2";
			std::string out_ref    = opt.out_dir + "/" + id + "_ref.txt";
			fl rmsd = 0;
			sz matched_atoms = 0;
			std::string err;
			fl worst_d1 = 0, min_margin = 0;
			bool margin_valid = false, nearest_is_h = false;
			std::string worst_atom, margin_a, margin_b;
			pt_match_choice choice;
			if (pt_align_one(ref_scaffold, ref_heavy, query, mode, opt.min_scaffold_frac,
			                 analogs[i], out_ligand, out_ref, rmsd, matched_atoms, err,
			                 &worst_d1, &min_margin, &margin_valid, &nearest_is_h,
			                 &worst_atom, &margin_a, &margin_b, &choice)) {
				++ok;
				batch_rmsd.push_back(rmsd);
				batch_rows.push_back(std::make_pair(id, rmsd));
				resolve_rows.push_back(pt_resolve_row(id, worst_d1, min_margin, margin_valid,
				                                      nearest_is_h, worst_atom, margin_a, margin_b));
				std::cout << std::fixed << std::setprecision(4)
				          << "  [ok]   " << id << "  scaffold RMSD " << rmsd << " A";
				if (matched_atoms < query.atoms.size())
					std::cout << " (partial " << matched_atoms << "/" << query.atoms.size() << ")";
				std::cout << "  -> " << id << ".mol2, " << id << "_ref.txt\n";
				// SYMMETRY GATE REPORT. Staying silent was the defect itself: the old tool
				// reported its arbitrary choice as `[ok] scaffold RMSD 0.0056 A`.
				if (choice.gate_used && choice.changed)
					std::cout << std::fixed << std::setprecision(4)
					          << "  [sym]  " << id << "  symmetric scaffold: " << choice.band
					          << " candidate matches within " << PT_SYM_EPS
					          << " A of the best scaffold RMSD; RMSD alone would have taken"
					             " match #" << (choice.rmsd_idx + 1)
					          << ", substituent context took #" << (choice.idx + 1)
					          << " (context " << choice.ctx_best << " vs next "
					          << choice.ctx_second << ")\n";
			} else {
				++fail;
				std::cout << "  [skip] " << id << "  " << err << "\n";
			}
		}
		std::cout << "batch done: " << ok << " aligned, " << fail << " skipped, of "
		          << analogs.size() << " members.\n";
		// OUTLIER ALIGNMENT WARNING. An absolute threshold is no use here: a good batch
		// sits around 0.03 A and a weak one around 0.3 A. The criterion is the ratio
		// WITHIN the batch, more than 5 times the median AND above 0.20 A. The second
		// condition stops a harmless member being flagged in a batch with a tiny median.
		if (ok >= 3) {
			std::vector<fl> srt = batch_rmsd;
			std::sort(srt.begin(), srt.end());
			fl med = (srt.size() % 2) ? srt[srt.size() / 2]
			                          : 0.5 * (srt[srt.size() / 2 - 1] + srt[srt.size() / 2]);
			bool any = false;
			for (sz k = 0; k < batch_rows.size(); ++k) {
				if (batch_rows[k].second > 0.20 && med > 0 && batch_rows[k].second > 5.0 * med) {
					if (!any) {
						std::cout << "\nWARNING: scaffold alignment outlier(s) in this batch"
						          << " (batch median " << std::fixed << std::setprecision(4)
						          << med << " A):\n";
						any = true;
					}
					std::cout << "  " << batch_rows[k].first << "  RMSD "
					          << std::fixed << std::setprecision(4) << batch_rows[k].second
					          << " A = " << std::setprecision(1)
					          << (batch_rows[k].second / med) << "x the batch median\n";
				}
			}
			if (any) {
				std::cout << "  A reference transferred from an outlying alignment typically does NOT\n"
				             "  resolve at dock time: the engine reports it per atom as\n"
				             "  \"no movable ligand atom within <tol> A\" or \"is ambiguous\", which looks\n"
				             "  like a tolerance problem but is not. The usual cause is the relaxed\n"
				             "  matcher mapping a scaffold atom that has no counterpart in that analog.\n"
				             "  Try --scaffold_strict (it may align fewer atoms, which is correct), and\n"
				             "  see benchmark/HEADLINE.md 9.6.2 for the measured case.\n";
			}
		}
		// RESOLUTION FORECAST REPORT. The two refusal classes are named SEPARATELY,
		// because their remedies differ and confusing them was a measured mistake here:
		//   worst_d1 > resolve_tol, margin LARGE -> tolerance too tight, raise --tether_resolve_tol
		//   margin SMALL (< ambiguity_tol)       -> tolerance will NOT help; the match is
		//                                           wrong, use --scaffold_strict
		// The thresholds are the USER's values, or the engine defaults (0.3 / 0.5).
		{
			// Thresholds are the USER's values, falling back to the engine defaults.
			// Hard-coding 0.3/0.5 here would silently ignore the flags the user passed.
			const fl DEF_RESOLVE = opt.resolve_tol, DEF_AMBIG = opt.ambiguity_tol;
			bool hdr = false;
			for (sz k = 0; k < resolve_rows.size(); ++k) {
				const pt_resolve_row& r = resolve_rows[k];
				bool tight = (r.worst_d1 > DEF_RESOLVE);
				// NOT `r.min_margin > 0`: d1 == d2, two coincident candidates with a
				// margin of 0.000 A, is the highest possible ambiguity, and that guard
				// silenced exactly that case. Whether d2 was assigned is now a separate flag.
				bool ambig = (r.margin_valid && r.min_margin < DEF_AMBIG);
				if (!tight && !ambig && !r.nearest_is_h) continue;
				if (!hdr) {
					// The header has to state the threshold that was APPLIED. It used to
					// say "at the default" and print 0.3 unconditionally, so a user who
					// passed 0.50 still read 0.3.
					std::cout << "\nNOTE: reference(s) that will not resolve at"
					          << (std::fabs(DEF_RESOLVE - 0.3) < 1e-9 ? " the default" : " your")
					          << " --tether_resolve_tol (" << std::fixed << std::setprecision(2)
					          << DEF_RESOLVE << " A, ambiguity " << DEF_AMBIG << " A):\n";
					hdr = true;
				}
				std::cout << std::fixed << std::setprecision(3)
				          << "  " << r.id << "  worst reference atom " << r.worst_d1
				          << " A from its nearest movable ligand atom";
				if (!r.worst_atom.empty()) std::cout << " (" << r.worst_atom << ")";
				if (r.margin_valid) {
					std::cout << ", smallest separation " << r.min_margin << " A";
					if (!r.margin_a.empty())
						std::cout << " (" << r.margin_a << " vs " << r.margin_b << ")";
				}
				std::cout << "\n";
				// Resolving onto a polar hydrogen is a SILENT error: the engine does not
				// refuse, it ties the restraint to the H. The user has to be told.
				if (r.nearest_is_h)
					std::cout << "      -> RESOLVES ONTO A POLAR HYDROGEN: the engine tethers the nearest\n"
					             "         MOVABLE atom, and PDBQT keeps polar H (type HD) movable. The\n"
					             "         restraint would act on the hydrogen, not its heavy atom.\n"
					             "         Fix the scaffold match (--scaffold_strict) rather than the tolerance.\n";
				if (ambig)
					std::cout << "      -> AMBIGUOUS MATCH: two candidate ligand atoms are closer to each\n"
					             "         other than --tether_ambiguity_tol (" << std::setprecision(1) << DEF_AMBIG
					          << " A). Raising --tether_resolve_tol will NOT\n"
					             "         help -- the engine will refuse on ambiguity instead, correctly.\n"
					             "         Use --scaffold_strict.\n";
				else if (tight)
					std::cout << "      -> TOLERANCE TOO TIGHT for this member, but the match is unambiguous.\n"
					             "         Pass --tether_resolve_tol " << std::setprecision(2)
					          << pt_suggest_tol(r.worst_d1) << " or larger when docking it.\n";
			}
		}
		if (ok > 0)
			std::cout << "Next: prepare each " << opt.out_dir << "/<id>.mol2 with Meeko, then dock with"
			             " --tether_reference " << opt.out_dir << "/<id>_ref.txt.\n";
		return ok > 0 ? 0 : 1;
	} catch (const std::exception& e) {
		std::cerr << "ERROR (prepare_tether batch): " << e.what() << "\n";
		return 1;
	}
}
