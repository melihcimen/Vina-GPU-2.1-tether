#ifndef VINA_SUBGRAPH_MATCH_H
#define VINA_SUBGRAPH_MATCH_H

#include <string>
#include <vector>
#include <utility>
#include "mol2.h"

// Subgraph (monomorphism) matcher for scaffold matching in --prepare_tether.
//
// Given a query graph (the scaffold fragment) and a target molecule, it returns
// ALL mappings query-atom -> target-atom, including symmetry-equivalent ones.
//
// Matching rule:
//   - atoms match by ELEMENT (a query element of "*" or "" matches any element);
//   - bonds match by CONNECTIVITY (each query bond must map to an existing target
//     bond); MATCH_STRICT_BONDS additionally requires bond order / aromatic flag
//     to agree. Default (element + connectivity) is the robust rule that avoids
//     Kekule/aromatic mismatch problems.
// It is a monomorphism, not an induced-subgraph match: the target may have extra
// bonds among mapped atoms.
//
// Stage 2 (SMARTS) enriches the query with per-atom aromaticity / ring / charge
// predicates and per-bond predicates. The mol2 path (query_graph_from_mol2) leaves
// all of these at their "don't care" defaults, so its matching results are
// unchanged. The VF2 algorithm itself is reused as-is; only predicate evaluation
// grew richer.

// Per-atom aromaticity requirement.
enum atom_arom { AROM_ANY, AROM_ALIPHATIC, AROM_AROMATIC };
// Per-atom ring-membership requirement ([R]/[r] -> RING_REQUIRED).
enum atom_ring { RING_ANY, RING_REQUIRED };

struct query_atom {
	std::string element;          // element to match; "*" or "" means "any element"
	atom_arom   arom;             // aromaticity requirement (default: any)
	atom_ring   ring;             // ring-membership requirement (default: any)
	bool        charge_set;       // whether a formal charge is required
	int         charge;           // required formal charge (only if charge_set)
	int         hcount;           // parsed H count for [nH]; -1 = unspecified (see note)

	query_atom() : arom(AROM_ANY), ring(RING_ANY), charge_set(false), charge(0), hcount(-1) {}
};

// Per-bond predicate. BOND_PRED_NONE means "fall back to the match_mode" (used by
// the mol2 path); the rest are SMARTS bond primitives.
enum bond_pred {
	BOND_PRED_NONE,            // no explicit predicate: obey match_mode
	BPRED_ANY,                 // ~   any bond
	BPRED_SINGLE,              // -   single
	BPRED_DOUBLE,              // =   double
	BPRED_TRIPLE,              // #   triple
	BPRED_AROMATIC,            // :   aromatic
	BPRED_SINGLE_OR_AROMATIC   // default SMARTS bond: single OR aromatic
};

struct query_bond {
	int       a;         // 0-based query atom index (endpoint 1)
	int       b;         // 0-based query atom index (endpoint 2)
	int       order;     // bond order (only consulted in MATCH_STRICT_BONDS)
	bool      aromatic;  // aromatic flag (only consulted in MATCH_STRICT_BONDS)
	bond_pred pred;      // SMARTS per-bond predicate; NONE = obey match_mode

	query_bond() : a(0), b(0), order(0), aromatic(false), pred(BOND_PRED_NONE) {}
};

struct query_graph {
	std::vector<query_atom> atoms;
	std::vector<query_bond> bonds;
	std::vector<std::vector<std::pair<int, int> > > adj; // adj[i] = (neighbor, bond_index)
	void build_adjacency();
};

enum match_mode {
	MATCH_ELEMENT_CONNECTIVITY, // default: element on nodes, connectivity on bonds
	MATCH_STRICT_BONDS          // also require bond order / aromatic flag to match
};

// Builds a query graph from a scaffold read as a mol2 molecule (Stage 1).
query_graph query_graph_from_mol2(const mol2_molecule& scaffold);

// Returns every mapping (query atom index -> target atom index). Empty if none.
std::vector<std::vector<int> > find_subgraph_matches(const query_graph& q,
                                                     const mol2_molecule& target,
                                                     match_mode mode);

// Diagnostic for a failed match: the largest number of query atoms (as a connected
// prefix of the match order) that can be simultaneously, consistently mapped into
// the target. Equals q.atoms.size() iff a full match exists. Bounded search, so it
// is cheap even when no full match is possible.
sz max_partial_match(const query_graph& q, const mol2_molecule& target, match_mode mode);

// Finds the largest connected subset of query atoms that can be mapped injectively
// to the target. All query bonds between selected atoms must match; extra target
// bonds are allowed, just as in the full matcher. Returns up to 256 maximum-size
// mappings (-1 marks omitted atoms) when the maximum reaches min_atoms.
// matched_out holds the maximum even when it is below min_atoms. Throws if the
// search-state limit is reached before completing the search.
std::vector<std::vector<int> > find_partial_subgraph_matches(const query_graph& q,
                                                             const mol2_molecule& target,
                                                             match_mode mode,
                                                             sz min_atoms,
                                                             sz& matched_out);

#endif
