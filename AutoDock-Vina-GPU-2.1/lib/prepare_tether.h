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
	bool        batch;             // loop the alignment over every molecule in a multi-mol2
	std::string analogs_file;      // input: multi-molecule mol2 of cluster members (batch)
	std::string out_dir;           // output directory for <id>.mol2 + <id>_ref.txt (batch)
	double      min_scaffold_frac; // minimum connected query-atom fraction when full match fails (default 0.7 in batch, 1.0 in single-pair)

	// RESOLUTION THRESHOLDS. The diagnostic has to use the values the USER passed.
	// Until an audit found it, prepare_tether.cpp held 0.3 and 0.5 FIXED, so in
	// `--prepare_tether --prepare_batch ... --tether_resolve_tol 0.50` the flag was
	// accepted without error and then SILENTLY ignored: the tool told a user who had
	// already passed 0.50 that the reference "will not resolve at the default 0.3, pass
	// --tether_resolve_tol 0.50".
	// These affect the DIAGNOSTIC ONLY. The files that get written, the aligned analog
	// and `_ref.txt`, are INDEPENDENT of them: the alignment is Kabsch and the reference
	// coordinates come from the match, and the thresholds are read only by the warning
	// block below. That matters because the benchmark's `sweep.sh` SHARES one prep
	// directory across five tolerance values, and that sharing has to stay valid.
	double      resolve_tol;       // --tether_resolve_tol (engine default 0.3)
	double      ambiguity_tol;     // --tether_ambiguity_tol (motor varsayilani 0.5)

	prepare_tether_options()
	    : strict_bonds(false), batch(false), min_scaffold_frac(0.7),
	      resolve_tol(0.3), ambiguity_tol(0.5) {}
};

// Runs the single-pair prep. Returns 0 on success, non-zero on error (to std::cerr).
int run_prepare_tether(const prepare_tether_options& opt);

// Runs batch prep: aligns every molecule in `analogs_file` onto the reference scaffold
// and writes, per member, an aligned <id>.mol2 and an <id>_ref.txt into `out_dir`. A
// per-member match/align failure is reported and skipped; the batch never aborts.
// Returns 0 if at least one member succeeded, non-zero otherwise.
int run_prepare_tether_batch(const prepare_tether_options& opt);

#endif
