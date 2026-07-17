#ifndef VINA_SMARTS_H
#define VINA_SMARTS_H

#include <string>
#include "subgraph_match.h"

// Restricted SMARTS front-end for --scaffold_smarts. Compiles a SMARTS string into
// the SAME query_graph the Stage-1 subgraph matcher consumes, so the matcher (and
// the downstream symmetry / lowest-RMSD selection) is reused unchanged.
//
// SUPPORTED SUBSET (documented; anything else is a parse error):
//   atoms:
//     - aliphatic organic:  C N O S P F Cl Br I   (element + must be ALIPHATIC)
//     - aromatic lowercase:  c n o s              (element + must be AROMATIC)
//     - any atom:            *
//     - bracket atoms:       [#6] (by atomic number), [n], [nH], [N+], [O-],
//                            [R] / [r] (ring membership)
//   bonds:
//     - -  single      =  double     #  triple
//     - :  aromatic    ~  any        (default bond = single-or-aromatic)
//   structure:
//     - branches ( )
//     - ring-closure digits, including two-digit %nn
//
// OUT OF SCOPE (clear parse error): recursive SMARTS $(...), logical operators
// , ; & !, atom maps [C:1], reaction '>>', and H-count specs other than [nH].
//
// Note: [nH] parses to (aromatic N, hcount=1); the H count is recorded but not
// enforced during matching, because reliable H perception is unavailable from a
// heavy-atom mol2 target -- so [nH] effectively matches like [n].

// Parses `smarts` into a query_graph. Throws std::runtime_error with a clear,
// specific message on any unsupported construct or malformed input.
query_graph parse_smarts(const std::string& smarts);

#endif
