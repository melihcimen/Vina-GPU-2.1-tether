#ifndef VINA_TETHER_H
#define VINA_TETHER_H

#include "common.h"

struct tether_restraint {
	sz atom;      // index into the model's movable coords array (0-based)
	vec ref;      // reference coordinate (x, y, z)
	fl k;         // force constant (kcal/mol/Angstrom^2)
	fl tol;       // tolerance radius in Angstrom; no penalty within this distance
};

// Computes flat-bottom quadratic penalty energy for all restraints,
// and accumulates the penalty gradient into minus_forces (which holds +dE/dx).
// Returns the total penalty energy to be added to the system energy.
fl eval_tether_deriv(const std::vector<tether_restraint>& tethers,
                     const vecv& coords,
                     vecv& minus_forces);

#endif
