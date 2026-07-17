#ifndef VINA_PREPARE_TETHER_H
#define VINA_PREPARE_TETHER_H

#include <string>

// --prepare_tether: a NON-DOCKING chemistry-prep mode that folds the scaffold
// alignment step (previously an external Python/RDKit script) into Vina's C++.
//
// It reads a reference ligand and an analog (both 3D mol2, with chemistry), matches
// a user-specified scaffold in both, rigidly superimposes the analog onto the
// reference over the scaffold, and writes (a) the aligned analog as mol2 and (b) a
// reference-coordinate file directly consumable by --tether_reference.
//
// This code path is completely separate from docking and must not alter it.

struct prepare_tether_options {
	std::string ref_file;        // reference ligand (docked 3D pose), mol2
	std::string analog_file;     // analog to be docked (any 3D conformer), mol2
	std::string scaffold_mol2;   // scaffold fragment as mol2 (Stage 1)
	std::string scaffold_smarts; // scaffold as SMARTS (Stage 2; not yet available)
	std::string out_ligand;      // output: aligned analog, mol2
	std::string out_ref;         // output: reference scaffold coords for --tether_reference
	bool        strict_bonds;    // also require bond order/aromatic to match (default: element+connectivity)

	prepare_tether_options() : strict_bonds(false) {}
};

// Runs the pipeline. Returns 0 on success, non-zero on error (message to std::cerr).
int run_prepare_tether(const prepare_tether_options& opt);

#endif
