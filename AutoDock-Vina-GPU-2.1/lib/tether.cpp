#include "tether.h"

fl eval_tether_deriv(const std::vector<tether_restraint>& tethers,
                     const vecv& coords,
                     vecv& minus_forces) {
	fl total = 0;
	VINA_FOR_IN(i, tethers) {
		const tether_restraint& t = tethers[i];
		if (t.atom >= coords.size() || t.k <= 0) continue;

		// Enforce at most one restraint per movable atom even if the caller
		// bypassed Vina::add_tether (audit finding C-2).
		bool duplicate = false;
		for (sz j = 0; j < i; ++j) {
			if (tethers[j].atom == t.atom) { duplicate = true; break; }
		}
		if (duplicate) continue;

		// Clamp negative tolerance to 0 and guard d == 0 so 0/0 = NaN is
		// structurally impossible (audit finding C-3).
		fl tol = (t.tol > 0) ? t.tol : fl(0);
		vec u = coords[t.atom] - t.ref;
		fl d = u.norm();
		if (d <= tol || d == 0) continue; // inside tolerance: no penalty, no gradient
		fl excess = d - tol;
		total += t.k * excess * excess; // flat-bottom quadratic energy

		// gradient: dE/d(coords[t.atom]) = 2*k*excess * (u / d)
		// minus_forces holds +dE/dx, so ADD this vector
		fl scale = 2.0 * t.k * excess / d; // d > tol >= 0 and d > 0, so d is safely nonzero
		minus_forces[t.atom] += scale * u;
	}
	return total;
}
