#ifndef VINA_DIHEDRAL_TETHER_H
#define VINA_DIHEDRAL_TETHER_H

#include "common.h"

// Dihedral (torsion-angle) tether: a flat-bottom quadratic restraint that
// biases a ligand rotatable-bond torsion toward a reference value. This is
// the angular counterpart of the Cartesian position tether (tether.h).
//
// Design notes (see also the dihedral-tethering-feasibility project memory):
//  - Vina carries each torsion as a first-class search variable, stored as a
//    DEVIATION from the input pose (get_initial_conf -> torsions = 0). So
//    ref = 0 means "hold this torsion at the input-pose conformation", which
//    is the primary use case and matches rDock's tethered dihedral mode.
//  - Unlike rDock (which HARD-CLAMPS the torsion gene inside its genetic
//    algorithm), this is a SOFT penalty. A clamp would inject a gradient
//    discontinuity that fights Vina's continuous BFGS optimizer; the soft
//    flat-bottom penalty is the consistent match, exactly as for the
//    position tether.
//  - All angles are in RADIANS internally. The penalty acts on the wrapped
//    deviation normalized_angle(theta - ref) so the +/-pi seam is handled.
struct dihedral_restraint {
	sz torsion_index; // index into the primary ligand's torsions vector (0-based, DFS/BRANCH order)
	fl ref;           // reference torsion value (radians); 0 = hold at input pose
	fl k;             // force constant (kcal/mol/rad^2)
	fl tol;           // tolerance (radians); no penalty within this angular deviation
};

// Computes the flat-bottom quadratic penalty energy over all dihedral
// restraints, and accumulates the penalty gradient dE/dtheta into
// torsion_gradient (which, like Vina's own torsion gradient slot, holds
// +dE/dtheta). Returns the total penalty energy to add to the system energy.
//
// torsions and torsion_gradient are the primary ligand's torsion value and
// gradient vectors (conf.ligands[0].torsions and change.ligands[0].torsions).
fl eval_dihedral_tether_deriv(const std::vector<dihedral_restraint>& tethers,
                              const flv& torsions,
                              flv& torsion_gradient);

#endif
