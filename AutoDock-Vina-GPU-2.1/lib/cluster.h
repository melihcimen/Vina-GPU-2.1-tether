#ifndef VINA_CLUSTER_H
#define VINA_CLUSTER_H

#include <string>

// --cluster_ligands: a NON-DOCKING mode that groups a multi-molecule mol2 database
// by shared rigid scaffold, entirely in C++ (no Python, no RDKit).
//
// For every ligand it perceives rings, reduces the heavy-atom graph to its
// Bemis-Murcko framework (ring systems + the linkers between them) via iterative
// pruning of terminal atoms, keys clusters by a canonical core signature, and
// confirms each bucket with the existing VF2 subgraph matcher (an isomorphism of
// the cores). It reuses mol2.{h,cpp} and subgraph_match.{h,cpp}; it does not touch
// the docking path.
//
// SMILES is NOT parsed in-engine (2D->3D embedding is out of scope); the database
// must be 3D mol2 with explicit bonds + aromaticity. Stated openly per the advisor's
// zero-Python rule.

struct cluster_options {
	std::string database;      // input: multi-molecule Tripos mol2 (3D, explicit bonds)
	std::string out_clusters;  // output: clusters.txt
	std::string core_dir;      // optional: directory to write per-cluster core mol2 files (for --prepare_tether --scaffold_mol2); empty = skip
	int         min_core;      // minimum core heavy-atom count for a ligand to be clusterable
	int         max_core;      // maximum core heavy-atom count (guards against huge fused systems)
	double      sim;           // minimum shared-core fraction to merge near-scaffolds; 1.0 = exact isomorphism only
	bool        strict_bonds;  // also require bond order/aromatic in core matching (default: element + connectivity)
	bool        rigid_core;    // also derive+emit a RIGID aromatic/sp2 sub-core (drops sp3 flexible linkers) per cluster

	cluster_options()
		: min_core(3), max_core(64), sim(1.0), strict_bonds(false), rigid_core(false) {}
};

// Runs --cluster_ligands. Returns 0 on success, non-zero on error (message to std::cerr).
int run_cluster_ligands(const cluster_options& opt);

#endif
