#include "dihedral_tether.h"

fl eval_dihedral_tether_deriv(const std::vector<dihedral_restraint>& tethers,
                              const flv& torsions,
                              flv& torsion_gradient) {
	fl total = 0;
	VINA_FOR_IN(i, tethers) {
		const dihedral_restraint& t = tethers[i];
		if (t.torsion_index >= torsions.size()) continue; // out of range: ignore defensively

		// Wrapped angular deviation from the reference, in [-pi, pi].
		// normalized_angle handles the +/-pi seam (same helper Vina uses for
		// its own torsion increments), so a torsion at +179 deg and a ref of
		// -179 deg are correctly 2 deg apart, not 358 deg.
		fl delta = normalized_angle(torsions[t.torsion_index] - t.ref);
		fl ad = std::abs(delta);
		if (ad <= t.tol) continue; // inside the flat bottom: no penalty, no gradient

		fl excess = ad - t.tol;
		total += t.k * excess * excess; // flat-bottom quadratic energy

		// E = k*(|delta| - tol)^2
		// dE/dtheta = 2*k*excess * d|delta|/dtheta
		//   d(delta)/dtheta = 1 (normalized_angle is locally the identity,
		//                        derivative 1, away from the measure-zero seam)
		//   d|delta|/dtheta = sign(delta)
		// The gradient slot holds +dE/dtheta (same convention as the position
		// tether's minus_forces holding +dE/dx), so ADD. This makes BFGS,
		// which descends -gradient, PULL the torsion back toward ref.
		fl grad = 2.0 * t.k * excess * ((delta > 0) ? 1.0 : -1.0);
		torsion_gradient[t.torsion_index] += grad;
	}
	return total;
}
