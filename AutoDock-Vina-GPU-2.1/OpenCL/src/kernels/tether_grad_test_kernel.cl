// OpenCL in-kernel finite-difference gradient verification for position & dihedral tethers (Audit O-6).
// Appended after code_head.cl + mutate_conf.cl + matrix.cl + quasi_newton.cl and executed on the OpenCL GPU.

void zero_change_cl(change_cl* c) {
	for (int i = 0; i < 3; i++) {
		c->position[i] = 0.0f;
		c->orientation[i] = 0.0f;
	}
	for (int i = 0; i < MAX_NUM_OF_LIG_TORSION; i++) c->lig_torsion[i] = 0.0f;
	for (int i = 0; i < MAX_NUM_OF_FLEX_TORSION; i++) c->flex_torsion[i] = 0.0f;
}

void record_check_cl(
	__global int* out_counts,
	__global float* out_max_errs,
	int cid,
	int comp,
	float analytic,
	float fd,
	float abs_tol,
	float rel_tol
) {
	float abs_err = fabs(analytic - fd);
	float denom = fmax(fabs(analytic), fabs(fd));
	float rel_err = (denom > 1e-4f) ? (abs_err / denom) : abs_err;
	out_counts[0]++;
	if (abs_err > out_max_errs[0]) out_max_errs[0] = abs_err;
	if (rel_err > out_max_errs[1]) out_max_errs[1] = rel_err;
	bool ok = (abs_err <= abs_tol) || (rel_err <= rel_tol);
	if (!ok) {
		out_counts[1]++;
		printf("[FAIL] OpenCL_m_eval_deriv | case=%d comp=%d: analytic=%+.6f fd=%+.6f abs_err=%.2e rel_err=%.2e\n",
		       cid, comp, analytic, fd, abs_err, rel_err);
	} else {
		printf("[PASS] OpenCL_m_eval_deriv | case=%d comp=%d: analytic=%+.6f fd=%+.6f abs_err=%.2e rel_err=%.2e\n",
		       cid, comp, analytic, fd, abs_err, rel_err);
	}
}

void configure_case_cl(m_cl* m, output_type_cl* x, int case_id) {
	x->position[0] = 1.25f;
	x->position[1] = -0.80f;
	x->position[2] = 2.10f;
	x->orientation[0] = 0.9238795f;
	x->orientation[1] = 0.2209424f;
	x->orientation[2] = -0.1841187f;
	x->orientation[3] = 0.2577661f;
	quaternion_normalize_approx(x->orientation, 1e-6f);
	for (int i = 0; i < MAX_NUM_OF_LIG_TORSION; i++) x->lig_torsion[i] = 0.0f;
	x->lig_torsion[0] = 0.45f;
	x->lig_torsion[1] = -0.70f;

	m->num_tethers = 0;
	m->num_dihedral_tethers = 0;

	if (case_id == 0) {
		set(x, &m->ligand.rigid, &m->m_coords, m->atoms, m->m_num_movable_atoms, 1e-6f);
		m->num_tethers = 2;
		m->tether_atom[0] = 1;
		m->tether_ref[0][0] = m->m_coords.coords[1][0] + 0.10f;
		m->tether_ref[0][1] = m->m_coords.coords[1][1] - 0.10f;
		m->tether_ref[0][2] = m->m_coords.coords[1][2] + 0.05f;
		m->tether_k[0] = 12.0f;
		m->tether_tol[0] = 0.50f;

		m->tether_atom[1] = 5;
		m->tether_ref[1][0] = m->m_coords.coords[5][0] - 0.12f;
		m->tether_ref[1][1] = m->m_coords.coords[5][1] + 0.08f;
		m->tether_ref[1][2] = m->m_coords.coords[5][2] - 0.06f;
		m->tether_k[1] = 15.0f;
		m->tether_tol[1] = 0.40f;
	} else if (case_id == 1) {
		m->num_tethers = 3;
		m->tether_atom[0] = 1;
		m->tether_ref[0][0] = 0.20f;
		m->tether_ref[0][1] = -1.50f;
		m->tether_ref[0][2] = 1.10f;
		m->tether_k[0] = 10.0f;
		m->tether_tol[0] = 0.30f;

		m->tether_atom[1] = 3;
		m->tether_ref[1][0] = 2.80f;
		m->tether_ref[1][1] = 0.60f;
		m->tether_ref[1][2] = 3.20f;
		m->tether_k[1] = 8.5f;
		m->tether_tol[1] = 0.25f;

		m->tether_atom[2] = 6;
		m->tether_ref[2][0] = -0.50f;
		m->tether_ref[2][1] = 2.40f;
		m->tether_ref[2][2] = 0.75f;
		m->tether_k[2] = 6.0f;
		m->tether_tol[2] = 0.20f;
	} else if (case_id == 2) {
		m->num_dihedral_tethers = 2;
		m->dihedral_torsion[0] = 0;
		m->dihedral_ref[0] = 0.40f;
		m->dihedral_k[0] = 20.0f;
		m->dihedral_tol[0] = 0.20f;

		m->dihedral_torsion[1] = 1;
		m->dihedral_ref[1] = -0.62f;
		m->dihedral_k[1] = 25.0f;
		m->dihedral_tol[1] = 0.20f;
	} else if (case_id == 3) {
		m->num_dihedral_tethers = 2;
		m->dihedral_torsion[0] = 0;
		m->dihedral_ref[0] = -0.15f;
		m->dihedral_k[0] = 14.0f;
		m->dihedral_tol[0] = 0.10f;

		m->dihedral_torsion[1] = 1;
		m->dihedral_ref[1] = 0.20f;
		m->dihedral_k[1] = 18.0f;
		m->dihedral_tol[1] = 0.15f;
	} else if (case_id == 4) {
		const float deg2rad = 3.14159265358979323846f / 180.0f;
		x->lig_torsion[0] = 179.0f * deg2rad;
		x->lig_torsion[1] = -179.0f * deg2rad;
		m->num_dihedral_tethers = 2;
		m->dihedral_torsion[0] = 0;
		m->dihedral_ref[0] = -179.0f * deg2rad;
		m->dihedral_k[0] = 50.0f;
		m->dihedral_tol[0] = 0.5f * deg2rad;

		m->dihedral_torsion[1] = 1;
		m->dihedral_ref[1] = 179.0f * deg2rad;
		m->dihedral_k[1] = 40.0f;
		m->dihedral_tol[1] = 0.5f * deg2rad;
	} else if (case_id == 5) {
		m->num_tethers = 2;
		m->tether_atom[0] = 2;
		m->tether_ref[0][0] = 0.10f;
		m->tether_ref[0][1] = -2.10f;
		m->tether_ref[0][2] = 1.40f;
		m->tether_k[0] = 9.0f;
		m->tether_tol[0] = 0.15f;

		m->tether_atom[1] = 6;
		m->tether_ref[1][0] = 2.90f;
		m->tether_ref[1][1] = 1.70f;
		m->tether_ref[1][2] = -0.30f;
		m->tether_k[1] = 7.5f;
		m->tether_tol[1] = 0.20f;

		m->num_dihedral_tethers = 2;
		m->dihedral_torsion[0] = 0;
		m->dihedral_ref[0] = -0.25f;
		m->dihedral_k[0] = 12.0f;
		m->dihedral_tol[0] = 0.10f;

		m->dihedral_torsion[1] = 1;
		m->dihedral_ref[1] = 0.10f;
		m->dihedral_k[1] = 16.0f;
		m->dihedral_tol[1] = 0.12f;
	}
}

__kernel void verify_tether_gradients_cl(
	__global m_cl* m_work,
	__constant pre_cl* pre,
	__constant grids_cl* grids,
	__global const float* v_global,
	__global int* out_counts,
	__global float* out_max_errs
) {
	if (get_global_id(0) != 0) return;

	const float eps = 1e-6f;
	const int n_tors = 2;
	const int n_dim = 6 + n_tors;
	const float h = 1e-3f;

	for (int cid = 0; cid < 6; cid++) {
		output_type_cl x_base;
		configure_case_cl(m_work, &x_base, cid);

		change_cl g_anal;
		zero_change_cl(&g_anal);
		float e_plus[8];
		float e_minus[8];

		// Single m_eval_deriv callsite across base + 2*n_dim perturbations to keep stack minimal
		for (int step = 0; step < 1 + 2 * n_dim; step++) {
			output_type_cl x_eval = x_base;
			change_cl g_eval;
			zero_change_cl(&g_eval);

			if (step > 0) {
				int k = (step - 1) / 2;
				int is_plus = ((step - 1) % 2 == 0);
				change_cl unit_k;
				zero_change_cl(&unit_k);
				find_change_index_write(&unit_k, k, 1.0f, n_tors);
				output_type_cl_increment(&x_eval, &unit_k, is_plus ? (+h) : (-h), eps, n_tors);
			}

			float e_val = m_eval_deriv(&x_eval, &g_eval, m_work, pre, grids, v_global, eps);

			if (step == 0) {
				g_anal = g_eval;
				// Verify per-atom Cartesian forces against per-atom central finite differences
				if (cid == 0 || cid == 1 || cid == 5) {
					for (int ti = 0; ti < m_work->num_tethers; ti++) {
						int idx = m_work->tether_atom[ti];
						for (int axis = 0; axis < 3; axis++) {
							float orig_c = m_work->m_coords.coords[idx][axis];
							float ep_a = 0.0f, em_a = 0.0f;
							for (int sgn = -1; sgn <= 1; sgn += 2) {
								float c_xyz[3] = {
									m_work->m_coords.coords[idx][0],
									m_work->m_coords.coords[idx][1],
									m_work->m_coords.coords[idx][2]
								};
								c_xyz[axis] = orig_c + sgn * h;
								float ux = c_xyz[0] - m_work->tether_ref[ti][0];
								float uy = c_xyz[1] - m_work->tether_ref[ti][1];
								float uz = c_xyz[2] - m_work->tether_ref[ti][2];
								float d = sqrt(ux * ux + uy * uy + uz * uz);
								float tol = (m_work->tether_tol[ti] > 0.0f) ? m_work->tether_tol[ti] : 0.0f;
								float val = 0.0f;
								if (d > tol && d > 0.0f) {
									float ex = d - tol;
									val = m_work->tether_k[ti] * ex * ex;
								}
								if (sgn > 0) ep_a = val; else em_a = val;
							}
							float fd_atom = (ep_a - em_a) / (2.0f * h);
							record_check_cl(out_counts, out_max_errs, cid * 10 + 1, ti * 3 + axis,
							                m_work->minus_forces.coords[idx][axis], fd_atom, 2.5e-2f, 5e-3f);
						}
					}
				}
			} else {
				int k = (step - 1) / 2;
				int is_plus = ((step - 1) % 2 == 0);
				if (is_plus) e_plus[k] = e_val;
				else e_minus[k] = e_val;
			}
		}

		for (int k = 0; k < n_dim; k++) {
			float fd_k = (e_plus[k] - e_minus[k]) / (2.0f * h);
			float anal_k = find_change_index_read(&g_anal, k, n_tors);
			record_check_cl(out_counts, out_max_errs, cid, k, anal_k, fd_k, 2.5e-2f, 5e-3f);
		}
	}
}
