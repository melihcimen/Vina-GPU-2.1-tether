#include "tether.h"

fl eval_tether_deriv(const std::vector<tether_restraint>& tethers,
                     const vecv& coords,
                     vecv& minus_forces) {
	fl total = 0;
	VINA_FOR_IN(i, tethers) {
		const tether_restraint& t = tethers[i];
		vec u = coords[t.atom] - t.ref;
		fl d = u.norm();
		if (d <= t.tol) continue; // inside tolerance: no penalty, no gradient
		fl excess = d - t.tol;
		total += t.k * excess * excess; // flat-bottom quadratic energy

		// gradient: dE/d(coords[t.atom]) = 2*k*excess * (u / d)
		// minus_forces holds +dE/dx, so ADD this vector
		fl scale = 2.0 * t.k * excess / d; // d > tol > 0, so d is safely nonzero
		minus_forces[t.atom] += scale * u;
	}
	return total;
}
