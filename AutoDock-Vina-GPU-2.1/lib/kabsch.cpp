#include "kabsch.h"

#include <cmath>
#include <stdexcept>

// Cyclic Jacobi eigensolver for a small symmetric matrix. `a` (n x n, n <= 4) is
// overwritten; on return `eval[i]` are the eigenvalues and column i of `evec`
// (evec[row][i]) is the corresponding unit eigenvector. Robust and self-contained
// so the Kabsch routine needs no external linear-algebra dependency.
static void jacobi_symmetric(double a[4][4], int n, double eval[4], double evec[4][4]) {
	for (int i = 0; i < n; ++i)
		for (int j = 0; j < n; ++j)
			evec[i][j] = (i == j) ? 1.0 : 0.0;

	const int max_sweeps = 100;
	for (int sweep = 0; sweep < max_sweeps; ++sweep) {
		double off = 0.0;
		double diag_norm = 0.0;
		for (int p = 0; p < n; ++p) {
			diag_norm += std::fabs(a[p][p]);
			for (int q = p + 1; q < n; ++q)
				off += std::fabs(a[p][q]);
		}
		double tol = 1e-15 * diag_norm;
		if (tol < 1e-18) tol = 1e-18;
		if (off <= tol)
			break;

		for (int p = 0; p < n; ++p) {
			for (int q = p + 1; q < n; ++q) {
				if (std::fabs(a[p][q]) < 1e-300)
					continue;
				// Angle that zeroes a[p][q] under A -> J^T A J.
				double phi = 0.5 * std::atan2(2.0 * a[p][q], a[q][q] - a[p][p]);
				double c = std::cos(phi);
				double s = std::sin(phi);
				// Right-multiply by J (rotate columns p, q).
				for (int k = 0; k < n; ++k) {
					double akp = a[k][p], akq = a[k][q];
					a[k][p] = c * akp - s * akq;
					a[k][q] = s * akp + c * akq;
				}
				// Left-multiply by J^T (rotate rows p, q).
				for (int k = 0; k < n; ++k) {
					double apk = a[p][k], aqk = a[q][k];
					a[p][k] = c * apk - s * aqk;
					a[q][k] = s * apk + c * aqk;
				}
				// Accumulate the eigenvector rotation.
				for (int k = 0; k < n; ++k) {
					double vkp = evec[k][p], vkq = evec[k][q];
					evec[k][p] = c * vkp - s * vkq;
					evec[k][q] = s * vkp + c * vkq;
				}
			}
		}
	}
	for (int i = 0; i < n; ++i)
		eval[i] = a[i][i];
}

static vec centroid(const std::vector<vec>& p) {
	vec c(0, 0, 0);
	for (sz i = 0; i < p.size(); ++i)
		c += p[i];
	c *= fl(1) / fl(p.size());
	return c;
}

fl point_set_rmsd(const std::vector<vec>& a, const std::vector<vec>& b) {
	if (a.size() != b.size())
		throw std::runtime_error("point_set_rmsd: mismatched point-set sizes");
	if (a.empty())
		return 0;
	fl s = 0;
	for (sz i = 0; i < a.size(); ++i)
		s += vec_distance_sqr(a[i], b[i]);
	return std::sqrt(s / fl(a.size()));
}

rigid_transform kabsch_superpose(const std::vector<vec>& source,
                                 const std::vector<vec>& target) {
	if (source.size() != target.size())
		throw std::runtime_error("kabsch_superpose: mismatched point-set sizes");
	if (source.empty())
		throw std::runtime_error("kabsch_superpose: empty point sets");

	vec cs = centroid(source);
	vec ct = centroid(target);

	// Correlation matrix S(a,b) = sum over points of x_a * y_b, with x = centered
	// source and y = centered target.
	double S[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
	for (sz i = 0; i < source.size(); ++i) {
		vec x = source[i] - cs;
		vec y = target[i] - ct;
		for (int a = 0; a < 3; ++a)
			for (int b = 0; b < 3; ++b)
				S[a][b] += x[a] * y[b];
	}

	const double Sxx = S[0][0], Sxy = S[0][1], Sxz = S[0][2];
	const double Syx = S[1][0], Syy = S[1][1], Syz = S[1][2];
	const double Szx = S[2][0], Szy = S[2][1], Szz = S[2][2];

	// Horn's 4x4 symmetric key matrix; its largest-eigenvalue eigenvector is the
	// unit quaternion (w, x, y, z) of the optimal rotation mapping source -> target.
	double N[4][4];
	N[0][0] = Sxx + Syy + Szz;
	N[0][1] = Syz - Szy;
	N[0][2] = Szx - Sxz;
	N[0][3] = Sxy - Syx;
	N[1][0] = N[0][1]; N[1][1] = Sxx - Syy - Szz; N[1][2] = Sxy + Syx; N[1][3] = Szx + Sxz;
	N[2][0] = N[0][2]; N[2][1] = N[1][2]; N[2][2] = -Sxx + Syy - Szz; N[2][3] = Syz + Szy;
	N[3][0] = N[0][3]; N[3][1] = N[1][3]; N[3][2] = N[2][3]; N[3][3] = -Sxx - Syy + Szz;

	double eval[4], evec[4][4];
	jacobi_symmetric(N, 4, eval, evec);

	int best = 0;
	for (int i = 1; i < 4; ++i)
		if (eval[i] > eval[best])
			best = i;

	double w = evec[0][best], x = evec[1][best], y = evec[2][best], z = evec[3][best];
	double norm = std::sqrt(w * w + x * x + y * y + z * z);
	if (norm < 1e-12) { w = 1; x = y = z = 0; norm = 1; } // degenerate guard
	w /= norm; x /= norm; y /= norm; z /= norm;

	// Unit quaternion (w, x, y, z) -> rotation matrix (active rotation).
	rigid_transform tf;
	tf.R = mat(
		w * w + x * x - y * y - z * z, 2 * (x * y - w * z),           2 * (x * z + w * y),
		2 * (x * y + w * z),           w * w - x * x + y * y - z * z, 2 * (y * z - w * x),
		2 * (x * z - w * y),           2 * (y * z + w * x),           w * w - x * x - y * y + z * z);
	tf.t = ct - tf.R * cs;
	return tf;
}
