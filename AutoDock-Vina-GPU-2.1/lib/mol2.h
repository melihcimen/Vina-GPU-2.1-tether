#ifndef VINA_MOL2_H
#define VINA_MOL2_H

#include <string>
#include <vector>
#include <utility>
#include "common.h"

// Minimal Tripos mol2 reader/writer for the --prepare_tether (non-docking) mode.
// mol2 is chosen because it carries elements, 3D coordinates, EXPLICIT bonds with
// orders, and EXPLICIT aromaticity (bond type "ar"), so no aromaticity perception
// is needed here -- the chemical graph is read straight from the file.
//
// This is deliberately independent of the docking path (parse_pdbqt): it must not
// touch or alter how ligands are loaded for docking.

struct mol2_atom {
	int         id;        // original mol2 atom id (1-based, as written in the file)
	std::string name;      // atom name, e.g. "C1"
	vec         coord;     // x, y, z
	std::string sybyl;     // full Sybyl atom type, e.g. "C.ar", "N.3", "Cl"
	std::string element;   // element symbol derived from sybyl (token before '.')
	std::string rest;      // trailing columns after the type (subst_id subst_name charge ...), preserved verbatim
	sz          raw_line;  // index into raw_lines of the record this atom came from (for faithful rewriting)
};

struct mol2_bond {
	int         a;         // 0-based atom index (endpoint 1)
	int         b;         // 0-based atom index (endpoint 2)
	std::string type;      // raw bond type token: "1","2","3","ar","am","du",...
	int         order;     // 1/2/3 for single/double/triple; 1 for "am"; 0 for aromatic/other
	bool        aromatic;  // type == "ar"
};

struct mol2_molecule {
	std::string             mol_name;  // the @<TRIPOS>MOLECULE name line (ligand id); "" if none
	std::vector<mol2_atom>  atoms;
	std::vector<mol2_bond>  bonds;
	// Every line of the source file, kept verbatim so the writer can reproduce
	// everything (MOLECULE block, SUBSTRUCTURE, comments, ...) untouched and only
	// substitute the coordinates on ATOM records.
	std::vector<std::string> raw_lines;

	// adjacency for graph matching: adj[i] = list of (neighbor_atom_index, bond_index)
	std::vector<std::vector<std::pair<int, int> > > adj;

	// Returns the bond index between atoms i and j, or -1 if they are not bonded.
	int bond_between(int i, int j) const;
	// (Re)builds `adj` from `bonds`. Called by read_mol2 after parsing.
	void build_adjacency();
};

// Reads a mol2 file. Throws std::runtime_error naming the problem on malformed input.
// If the file contains several @<TRIPOS>MOLECULE blocks, only the first is returned.
mol2_molecule read_mol2(const std::string& filename);

// Reads a multi-molecule mol2 file: every @<TRIPOS>MOLECULE block becomes one
// mol2_molecule (with its mol_name populated from the block's name line). Blocks that
// fail to parse (no ATOM records, malformed) are skipped and their 1-based index is
// appended to `skipped` (if non-null); the read never aborts on a single bad block.
std::vector<mol2_molecule> read_multi_mol2(const std::string& filename,
                                           std::vector<int>* skipped = 0);

// Writes `mol` to `filename`, reproducing the source file verbatim except that each
// ATOM record's coordinates are replaced by the (possibly transformed) coords in
// `mol.atoms`. Coordinates are written with enough precision to preserve 3 decimals.
void write_mol2(const mol2_molecule& mol, const std::string& filename);

// Derives an element symbol from a Sybyl atom type: the substring before the first
// '.', or the whole token if there is none. e.g. "C.ar"->"C", "N.3"->"N", "Cl"->"Cl".
std::string element_from_sybyl(const std::string& sybyl);

#endif
