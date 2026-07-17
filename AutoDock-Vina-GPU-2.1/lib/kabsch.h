#ifndef VINA_KABSCH_H
#define VINA_KABSCH_H

#include <vector>
#include "common.h"

// Rigid-body superposition (Kabsch) for --prepare_tether. Independent of the
// docking path. Applied as y = R*x + t.
struct rigid_transform {
	mat R; // rotation (proper, det = +1)
	vec t; // translation (applied after rotation)
	vec apply(const vec& x) const { return R * x + t; }
};

// Optimal least-squares rigid transform mapping `source` onto `target`
// (Horn's quaternion method; always yields a proper rotation, never a reflection).
// `source` and `target` must be non-empty and the same length; >=3 non-collinear
// points are needed to fully determine orientation.
rigid_transform kabsch_superpose(const std::vector<vec>& source,
                                 const std::vector<vec>& target);

// Plain RMSD between two equal-length point sets (no fitting).
fl point_set_rmsd(const std::vector<vec>& a, const std::vector<vec>& b);

#endif
