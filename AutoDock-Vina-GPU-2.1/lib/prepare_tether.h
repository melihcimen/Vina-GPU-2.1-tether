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
	std::string analog_file;     // analog to be docked (any 3D conformer), mol2 [single-pair mode]
	std::string scaffold_mol2;   // scaffold fragment as mol2 (Stage 1)
	std::string scaffold_smarts; // scaffold as SMARTS (Stage 2)
	std::string out_ligand;      // output: aligned analog, mol2 [single-pair mode]
	std::string out_ref;         // output: reference scaffold coords for --tether_reference
	bool        strict_bonds;    // also require bond order/aromatic to match (default: element+connectivity)

	// --- Batch mode (STEP 3 of the screening pipeline) ---
	bool        batch;           // loop the alignment over every molecule in a multi-mol2
	std::string analogs_file;    // input: multi-molecule mol2 of cluster members (batch)
	std::string out_dir;         // output directory for <id>.mol2 + <id>_ref.txt (batch)

	prepare_tether_options() : strict_bonds(false), batch(false) {}
};

// Runs the single-pair prep. Returns 0 on success, non-zero on error (to std::cerr).
int run_prepare_tether(const prepare_tether_options& opt);

// Runs batch prep: aligns every molecule in `analogs_file` onto the reference scaffold
// and writes, per member, an aligned <id>.mol2 and an <id>_ref.txt into `out_dir`. A
// per-member match/align failure is reported and skipped; the batch never aborts.
// Returns 0 if at least one member succeeded, non-zero otherwise.
int run_prepare_tether_batch(const prepare_tether_options& opt);

#endif
