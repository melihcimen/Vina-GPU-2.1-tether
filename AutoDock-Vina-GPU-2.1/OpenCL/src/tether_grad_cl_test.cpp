// Host driver for OpenCL in-kernel finite-difference tether gradient verification (Audit O-6).
// Compiles OpenCL/src/kernels/{code_head.cl, mutate_conf.cl, matrix.cl, quasi_newton.cl, tether_grad_test_kernel.cl}
// and runs verify_tether_gradients_cl on the OpenCL GPU device.

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include "wrapcl.h"
#include "kernel2.h"

static void build_test_model_host(m_cl* m, pre_cl* pre, grids_cl* grids) {
    memset(m, 0, sizeof(m_cl));
    memset(pre, 0, sizeof(pre_cl));
    memset(grids, 0, sizeof(grids_cl));

    grids->atu = 1; // AD_TYPE_SIZE
    grids->slope = 0.0f;
    for (int i = 0; i < GRIDS_SIZE; i++) {
        grids->grids[i].m_i = 2;
        grids->grids[i].m_j = 2;
        grids->grids[i].m_k = 2;
        for (int n = 0; n < 3; n++) {
            grids->grids[i].m_init[n] = -100.0f;
            grids->grids[i].m_range[n] = 200.0f;
            grids->grids[i].m_factor[n] = 1.0f / 200.0f;
            grids->grids[i].m_factor_inv[n] = 200.0f;
            grids->grids[i].m_dim_fl_minus_1[n] = 1.0f;
        }
    }

    m->m_num_movable_atoms = 7;
    m->ligand.begin = 0;
    m->ligand.end = 7;
    m->ligand.pairs.num_pairs = 0;

    const float local_coords[7][3] = {
        { 0.0f,  0.0f,  0.0f},
        { 1.40f, 0.20f, -0.30f},
        {-0.80f, 1.10f,  0.50f},
        { 0.60f, -0.40f, 0.90f},
        { 1.50f,  0.75f, 1.20f},
        {-0.50f,  0.95f, -0.70f},
        { 0.85f, -1.25f,  1.10f}
    };
    for (int i = 0; i < 7; i++) {
        m->atoms[i].types[0] = 1;
        m->atoms[i].types[1] = AD_TYPE_SIZE; // t >= nat in ig_eval_deriv -> zeroes minus_forces without reading 1.2 GB grid
        m->atoms[i].types[2] = 0;
        m->atoms[i].types[3] = 0;
        for (int j = 0; j < 3; j++) {
            m->atoms[i].coords[j] = local_coords[i][j];
            m->m_coords.coords[i][j] = local_coords[i][j];
        }
    }

    m->ligand.rigid.num_children = 2;
    m->ligand.rigid.atom_range[0][0] = 0;
    m->ligand.rigid.atom_range[0][1] = 3;
    m->ligand.rigid.parent[0] = 0;
    m->ligand.rigid.orientation_q[0][0] = 1.0f;
    m->ligand.rigid.orientation_m[0][0] = 1.0f;
    m->ligand.rigid.orientation_m[0][4] = 1.0f;
    m->ligand.rigid.orientation_m[0][8] = 1.0f;

    m->ligand.rigid.atom_range[1][0] = 3;
    m->ligand.rigid.atom_range[1][1] = 5;
    m->ligand.rigid.parent[1] = 0;
    m->ligand.rigid.relative_origin[1][0] = 1.5f;
    m->ligand.rigid.relative_origin[1][1] = 0.0f;
    m->ligand.rigid.relative_origin[1][2] = 0.0f;
    m->ligand.rigid.relative_axis[1][0] = 1.0f;
    m->ligand.rigid.relative_axis[1][1] = 0.0f;
    m->ligand.rigid.relative_axis[1][2] = 0.0f;

    m->ligand.rigid.atom_range[2][0] = 5;
    m->ligand.rigid.atom_range[2][1] = 7;
    m->ligand.rigid.parent[2] = 1;
    m->ligand.rigid.relative_origin[2][0] = 0.5f;
    m->ligand.rigid.relative_origin[2][1] = 1.2f;
    m->ligand.rigid.relative_origin[2][2] = -0.4f;
    m->ligand.rigid.relative_axis[2][0] = 0.0f;
    m->ligand.rigid.relative_axis[2][1] = 1.0f;
    m->ligand.rigid.relative_axis[2][2] = 0.0f;

    m->ligand.rigid.children_map[0][1] = true;
    m->ligand.rigid.children_map[1][2] = true;
}

int main() {
    cl_int err;
    cl_platform_id* platforms = nullptr;
    cl_device_id* devices = nullptr;
    cl_context context;
    cl_command_queue queue;
    cl_int gpu_platform_id = 0;

    printf("=== Running In-Kernel OpenCL Tether Gradient Finite-Difference Verification (O-6) ===\n");
    SetupPlatform(&platforms, &gpu_platform_id);
    SetupDevice(platforms, &devices, gpu_platform_id);
    SetupContext(platforms, devices, &context, 1, gpu_platform_id);
    SetupQueue(&queue, context, devices);

    const int n_files = 5;
    char* prog_files[n_files];
    size_t prog_sizes[n_files];
    std::string paths[n_files] = {
        "./OpenCL/src/kernels/code_head.cl",
        "./OpenCL/src/kernels/mutate_conf.cl",
        "./OpenCL/src/kernels/matrix.cl",
        "./OpenCL/src/kernels/quasi_newton.cl",
        "./OpenCL/src/kernels/tether_grad_test_kernel.cl"
    };
    read_n_file(prog_files, prog_sizes, paths, n_files);

    std::string final_file;
    for (int i = 0; i < n_files; i++) {
        if (i == 0) final_file = prog_files[0];
        else final_file = final_file + '\n' + std::string(prog_files[i]);
    }
    const char* src_ptr = final_file.c_str();
    size_t src_len = final_file.size();

    cl_program program = clCreateProgramWithSource(context, 1, &src_ptr, &src_len, &err);
    checkErr(err);
    SetupBuildProgramWithSource(program, NULL, devices, "./OpenCL/inc", "");
    SaveProgramToBinary(program, "TetherGradTest_Opt.bin");
    cl_program bin_prog = SetupBuildProgramWithBinary(context, devices, "TetherGradTest_Opt.bin");
    remove("TetherGradTest_Opt.bin");

    cl_kernel kernel = clCreateKernel(bin_prog, "verify_tether_gradients_cl", &err);
    checkErr(err);

    m_cl* h_m = (m_cl*)malloc(sizeof(m_cl));
    pre_cl* h_pre = (pre_cl*)malloc(sizeof(pre_cl));
    grids_cl* h_grids = (grids_cl*)malloc(sizeof(grids_cl));
    build_test_model_host(h_m, h_pre, h_grids);

    float h_v[3] = {1000.0f, 1000.0f, 1000.0f};
    int h_counts[2] = {0, 0};
    float h_max_errs[2] = {0.0f, 0.0f};

    cl_mem d_m, d_pre, d_grids, d_v, d_counts, d_max_errs;
    CreateDeviceBuffer(&d_m, CL_MEM_READ_WRITE, sizeof(m_cl), context);
    CreateDeviceBuffer(&d_pre, CL_MEM_READ_ONLY, 256, context);
    CreateDeviceBuffer(&d_grids, CL_MEM_READ_ONLY, 256, context);
    CreateDeviceBuffer(&d_v, CL_MEM_READ_ONLY, sizeof(h_v), context);
    CreateDeviceBuffer(&d_counts, CL_MEM_READ_WRITE, sizeof(h_counts), context);
    CreateDeviceBuffer(&d_max_errs, CL_MEM_READ_WRITE, sizeof(h_max_errs), context);

    checkErr(clEnqueueWriteBuffer(queue, d_m, CL_TRUE, 0, sizeof(m_cl), h_m, 0, NULL, NULL));
    checkErr(clEnqueueWriteBuffer(queue, d_pre, CL_TRUE, 0, 256, h_pre, 0, NULL, NULL));
    checkErr(clEnqueueWriteBuffer(queue, d_grids, CL_TRUE, 0, 256, h_grids, 0, NULL, NULL));
    checkErr(clEnqueueWriteBuffer(queue, d_v, CL_TRUE, 0, sizeof(h_v), h_v, 0, NULL, NULL));
    checkErr(clEnqueueWriteBuffer(queue, d_counts, CL_TRUE, 0, sizeof(h_counts), h_counts, 0, NULL, NULL));
    checkErr(clEnqueueWriteBuffer(queue, d_max_errs, CL_TRUE, 0, sizeof(h_max_errs), h_max_errs, 0, NULL, NULL));

    SetKernelArg(kernel, 0, sizeof(cl_mem), &d_m);
    SetKernelArg(kernel, 1, sizeof(cl_mem), &d_pre);
    SetKernelArg(kernel, 2, sizeof(cl_mem), &d_grids);
    SetKernelArg(kernel, 3, sizeof(cl_mem), &d_v);
    SetKernelArg(kernel, 4, sizeof(cl_mem), &d_counts);
    SetKernelArg(kernel, 5, sizeof(cl_mem), &d_max_errs);

    cl_uint num_args = 0;
    clGetKernelInfo(kernel, CL_KERNEL_NUM_ARGS, sizeof(num_args), &num_args, NULL);
    size_t wg_size = 0;
    cl_ulong priv_mem = 0, loc_mem = 0;
    clGetKernelWorkGroupInfo(kernel, devices[0], CL_KERNEL_WORK_GROUP_SIZE, sizeof(wg_size), &wg_size, NULL);
    clGetKernelWorkGroupInfo(kernel, devices[0], CL_KERNEL_PRIVATE_MEM_SIZE, sizeof(priv_mem), &priv_mem, NULL);
    clGetKernelWorkGroupInfo(kernel, devices[0], CL_KERNEL_LOCAL_MEM_SIZE, sizeof(loc_mem), &loc_mem, NULL);
    printf("Kernel info: num_args=%u max_wg=%zu priv_mem=%llu loc_mem=%llu\n",
           num_args, wg_size, (unsigned long long)priv_mem, (unsigned long long)loc_mem);

    size_t global_size[1] = {1};
    err = clEnqueueNDRangeKernel(queue, kernel, 1, NULL, global_size, NULL, 0, NULL, NULL);
    if (err != CL_SUCCESS) {
        printf("clEnqueueNDRangeKernel failed with err=%d\n", err);
    }
    checkErr(err);
    checkErr(clFinish(queue));

    checkErr(clEnqueueReadBuffer(queue, d_counts, CL_TRUE, 0, sizeof(h_counts), h_counts, 0, NULL, NULL));
    checkErr(clEnqueueReadBuffer(queue, d_max_errs, CL_TRUE, 0, sizeof(h_max_errs), h_max_errs, 0, NULL, NULL));

    printf("\n=== OpenCL Summary: total_checks=%d failed=%d max_abs_err=%.6e max_rel_err=%.6e ===\n",
           h_counts[0], h_counts[1], h_max_errs[0], h_max_errs[1]);

    free(h_m);
    free(h_pre);
    free(h_grids);

    return (h_counts[1] == 0 && h_counts[0] > 0) ? 0 : 1;
}
