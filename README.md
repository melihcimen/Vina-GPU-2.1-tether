<div align="center">

# Vina-GPU 2.1 with Scaffold Restraints (`Vina-GPU-2.1-tether`)

**OpenCL GPU port of flat-bottom position & dihedral scaffold tethering — 8,000+ parallel search lanes with full CLI parity to `AutoDock-Vina-tether`.**

[![License](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)
[![Backend](https://img.shields.io/badge/Backend-OpenCL_(NVIDIA_%2F_AMD_%2F_Intel)-10B981.svg)](#build--quickstart-linux)
[![Main Hub](https://img.shields.io/badge/Main_Hub-AutoDock--Vina--tether-0EA5E9.svg)](https://github.com/melihcimen/AutoDock-Vina-tether)
[![CUDA Port](https://img.shields.io/badge/CUDA_Port-Vina--CUDA--tether-A855F7.svg)](https://github.com/melihcimen/Vina-CUDA-tether)

[Overview](#overview) • [How It Works](#how-the-restraint-works-on-opencl-gpu) • [Ecosystem](#three-engine-ecosystem) • [Build & Quickstart](#build--quickstart-linux) • [Tether CLI Reference](#tether-cli-reference) • [Upstream Docs](#upstream-vina-gpu-21-documentation)

</div>

---

## Overview

This repository is the **OpenCL GPU port** of the scaffold-restrained docking engine developed in **[`AutoDock-Vina-tether`](https://github.com/melihcimen/AutoDock-Vina-tether)**, built on top of [Vina-GPU 2.1](https://github.com/DeltaGroupNJUPT/Vina-GPU-2.1).

It lets you hold a shared congeneric-series scaffold near 3D template coordinates (or restrain selected torsion angles) directly inside the GPU's BFGS / RILC-BFGS optimization kernels, while searching the rest of the ligand across thousands of parallel OpenCL threads—and reporting clean, penalty-free Vina affinities alongside per-atom `REMARK TETHER DEV` audits.

<p align="center">
  <img src="docs/media/blind_vs_tethered.gif" alt="Blind Docking vs. Scaffold-Tethered Docking" width="92%">
</p>

> [!NOTE]
> **[`AutoDock-Vina-tether`](https://github.com/melihcimen/AutoDock-Vina-tether)** is the main project hub for the full scientific methodology, benchmark ledger ([`HEADLINE.md`](https://github.com/melihcimen/AutoDock-Vina-tether/blob/vs-screen/benchmark/HEADLINE.md)), audit checklist, and limitations. This repository provides the drop-in OpenCL engine with identical tether flags and defaults.
>
> **Scope:** Scaffold tethering is ported into `AutoDock-Vina-GPU-2.1/`. (`QuickVina2-GPU-2.1/` and `QuickVina-W-GPU-2.1/` remain upstream.)

---

## How the Restraint Works on OpenCL GPU

Inside `AutoDock-Vina-GPU-2.1/OpenCL/src/kernels/quasi_newton.cl`, every OpenCL search thread evaluates the smooth $C^1$ **flat-bottom quadratic restraint** alongside Vina's physical energy and gradient:

$$E_{\text{pos}} = \sum_i k \cdot \max\!\left(0,\; \|\mathbf{r}_i - \mathbf{r}_{\text{ref},i}\| - \text{tol}\right)^2, \qquad E_{\text{dih}} = \sum_j k_{\text{dih}} \cdot \max\!\left(0,\; \left|\operatorname{wrap}(\theta_j - \theta_{\text{ref},j})\right| - \text{tol}_{\text{dih}}\right)^2$$

<p align="center">
  <img src="docs/media/flat_bottom_potential.gif" alt="Flat-Bottom Quadratic Restraint Potential" width="92%">
</p>

- **Zero penalty inside `tol` (`0.5 Å` / `10°`):** Core atoms relax freely inside the flat bottom; restoring forces act smoothly only beyond `tol`.
- **Clean final affinities:** Final scores in `REMARK VINA RESULT` are always evaluated penalty-free; restraint deviations and penalties are audited in `REMARK TETHER DEV`.
- **Upstream defect fixed during porting:** `AutoDock-Vina-GPU-2.1/lib/main_procedure_cl.cpp` previously passed a zero sentinel instead of the real movable-atom count to the device, causing uninitialized device reads. It now passes the true movable-atom count.

---

## Three-Engine Ecosystem

All three repositories share the exact same tether flags, default constants (`k = 5.0`, `tol = 0.5 Å`), and C++ scaffold-prep modules (`--cluster_ligands`, `--prepare_tether`):

<p align="center">
  <img src="docs/media/ecosystem_pipeline.png" alt="Three-Engine Ecosystem and Workflow" width="96%">
</p>

<details>
<summary><b>Decision Guide: When to Use Scaffold-Tethered Docking (and When NOT to Use It)</b></summary>
<br>
<p align="center">
  <img src="docs/media/when_to_use_guide.png" alt="When to Use Scaffold-Tethered Docking" width="96%">
</p>
</details>

---

## Build & Quickstart (Linux)

### 1. Build `AutoDock-Vina-GPU-2.1` from Source

> [!TIP]
> Ensure at least an 8 MB stack size (`ulimit -s 8192` or `ulimit -s unlimited`) before running the OpenCL binary. Check your OpenCL version with `clinfo` (`-DOPENCL_3_0` is recommended on modern Linux drivers).

```bash
git clone https://github.com/melihcimen/Vina-GPU-2.1-tether.git
cd Vina-GPU-2.1-tether/AutoDock-Vina-GPU-2.1

# Adjust BOOST_LIB_PATH / OPENCL_LIB_PATH / GPU_PLATFORM (-DNVIDIA_PLATFORM or -DAMD_PLATFORM) in Makefile if needed
make clean
make source -j8   # First build: compiles Kernel1_Opt.bin and Kernel2_Opt.bin on first run
```

After one successful run generates `Kernel1_Opt.bin` and `Kernel2_Opt.bin` for your GPU, switch to the fast binary-kernel build:

```bash
make clean
make -j8          # Reuses Kernel1_Opt.bin / Kernel2_Opt.bin on subsequent runs
```

### 2. Single-Ligand Tethered Docking

```bash
ulimit -s unlimited

# (Optional) Step 1: Align an analog onto a crystallized template and write anchor coords
./AutoDock-Vina-GPU-2-1 --prepare_tether \
    --ref template.mol2 --analog analog.mol2 \
    --scaffold_mol2 core.mol2 \
    --out_ligand aligned.mol2 --out_ref analog_ref.txt

# Step 2: Convert aligned.mol2 -> aligned.pdbqt (Meeko) and dock on GPU
./AutoDock-Vina-GPU-2-1 \
    --receptor receptor.pdbqt \
    --ligand aligned.pdbqt \
    --out docked.pdbqt \
    --center_x 10.0 --center_y 20.0 --center_z 15.0 \
    --size_x 18.0 --size_y 18.0 --size_z 18.0 \
    --thread 8000 --rilc_bfgs 0 --seed 42 \
    --opencl_binary_path . \
    --tether_reference analog_ref.txt --tether_k 5.0 --tether_tol 0.5
```

### 3. High-Throughput Batch Screening (`--ligand_directory` + `--ref_dir`)

Pair every `<stem>.pdbqt` inside `--ligand_directory` automatically with its matching `<stem>_ref.txt` inside `--ref_dir`:

```bash
./AutoDock-Vina-GPU-2-1 \
    --receptor receptor.pdbqt \
    --ligand_directory ./ligands_pdbqt \
    --output_directory ./docked_out \
    --ref_dir ./tether_refs \
    --out_table results_summary.csv \
    --center_x 10.0 --center_y 20.0 --center_z 15.0 \
    --size_x 18.0 --size_y 18.0 --size_z 18.0 \
    --thread 8000 --rilc_bfgs 0 --seed 42 \
    --opencl_binary_path . \
    --tether_k 5.0 --tether_tol 0.5
```

> [!WARNING]
> **Two Important Safety Notes:**
> 1. **`--tether_file` uses Vina's internal movable atom order**, NOT PDBQT file line numbers (see [`AutoDock-Vina-tether` — A trap in `--tether_file`](https://github.com/melihcimen/AutoDock-Vina-tether#important-a-trap-in---tether_file)). Always generate `--tether_file` via `benchmark/make_tether_file.py` in the CPU repository.
> 2. **Use `--tether_rank clean` (default)** if you need identical pose-filtering semantics with CPU `AutoDock-Vina-tether` (see [Limitation #8](https://github.com/melihcimen/AutoDock-Vina-tether#limitations-and-negative-results)).

---

## Tether CLI Reference

| Flag | Default | Description |
| :--- | :---: | :--- |
| `--tether_reference <file>` | — | Coordinate-based scaffold anchors (`x y z`); resolved internally against loaded ligand coords |
| `--tether_file <file>` | — | Atom-indexed anchors (`atom x y z tol`) using Vina's internal movable atom indices |
| `--tether_k <float>` | `5.0` | Position tether force constant (`kcal/mol/Å²`); `0` disables restraint |
| `--tether_tol <float>` | `0.5` | Flat-bottom tolerance radius (`Å`) with zero penalty |
| `--tether_resolve_tol <float>` | `0.3` | Coordinate-matching refusal radius for `--tether_reference` (`Å`) |
| `--tether_ambiguity_tol <float>` | `0.5` | Minimum gap between nearest and second-nearest atom matches (`Å`) |
| `--tether_rank <mode>` | `clean` | Output ranking mode: `clean`, `penalized`, `filtered`, `deviation` |
| `--dihedral_tether_file <file>` | — | Torsion-angle tether file (`torsion_index ref_deg [tol_deg]`) |
| `--dihedral_tether_k <float>` | `5.0` | Dihedral tether force constant (`kcal/mol/rad²`) |
| `--dihedral_tether_tol <float>` | `10.0` | Default dihedral flat-bottom tolerance (`degrees`) |
| `--ref_dir <dir>` | — | Batch mode directory of `<stem>_ref.txt` files paired with `--ligand_directory` |
| `--out_table <csv>` | — | Batch CSV summary (`id, tethered, affinity, num_modes, status`) |
| `--prepare_tether` / `--cluster_ligands` | `off` | Built-in C++ scaffold clustering, subgraph matching & Kabsch alignment tools |

What is upstream vs. added is documented file-by-file in [`CHANGES.md`](CHANGES.md).

---

## Upstream Vina-GPU 2.1 Documentation

<details>
<summary><b>Click to expand the original upstream Vina-GPU 2.1 documentation (Windows/Linux build, Large Box, Usage & Architecture)</b></summary>

<br>

# Vina-GPU 2.1
Vina-GPU 2.1 further improves the virtual screening runtime and accuracy with the novel RILC-BFGS and GCS methods based on Vina-GPU 2.0.
Vina-GPU 2.1 includes AutoDock-Vina-GPU 2.1, QuickVina 2-GPU 2.1 and QuickVina-W-GPU 2.1.

![Vina-GPU2 1-arch](https://github.com/DeltaGroupNJUPT/Vina-GPU-2.1/assets/48940269/3b42ed59-01ce-449a-b203-deea1f0d0a36)

## Virtual Screening Results
* Runtime comparison of Vina-GPU 2.1 on Drugbank library (partial)
![runtime_all_drugbank](https://github.com/DeltaGroupNJUPT/Vina-GPU-2.1/assets/48940269/d728fee5-d4a6-4a16-bbde-cec06a81e38d)

* Accuracy comparison of Vina-GPU 2.1 on Drugbank library (partial)
![vs_accuracy_all_drugbank](https://github.com/DeltaGroupNJUPT/Vina-GPU-2.1/assets/48940269/eacffd1d-cb2a-40d9-9a74-4e8d071aac7b)

## Compiling and Running
### Windows
> Visual Studio 2019 is recommended to build Vina-GPU 2.1 from source.
1. Install [Boost](https://www.boost.org/) (tested upstream with 1.77.0).
2. Install [CUDA Toolkit](https://developer.nvidia.com/cuda-downloads) (for NVIDIA GPUs) or AMD OpenCL driver SDK.
3. Add `$(METHOD)/lib`, `$(METHOD)/OpenCL/inc`, `$(BOOST_PATH)`, `$(BOOST_PATH)/boost`, and the OpenCL include directory to Include Directories.
4. Add `$(BOOST_PATH)/stage/lib` and the OpenCL library path to Library Directories; link `OpenCL.lib`.
5. Add preprocessor definitions `NVIDIA_PLATFORM`, `OPENCL_3_0`, `WINDOWS` (and `BUILD_KERNEL_FROM_SOURCE` for on-the-fly kernel compilation).
6. Build & run with `--config=$(METHOD)/input_file_example/2bm2_config.txt`.

### Linux
**Note:** At least 8M stack size is needed (`ulimit -s 8192`).
1. Install Boost and OpenCL headers/runtime (for NVIDIA GPUs, typically in `/usr/local/cuda` or system `/usr/lib`).
2. `cd` into `AutoDock-Vina-GPU-2.1` (or another variant directory).
3. Update `BOOST_LIB_PATH`, `OPENCL_LIB_PATH`, `GPU_PLATFORM` (`-DNVIDIA_PLATFORM` / `-DAMD_PLATFORM`), and `OPENCL_VERSION` (`-DOPENCL_3_0` recommended; check via `clinfo`) in `Makefile`.
4. Run `make clean && make source` to compile kernels on first run, then `make clean && make` to reuse `Kernel1_Opt.bin` / `Kernel2_Opt.bin`.

| Compile Option | Description |
| :--- | :--- |
| `-g` | Debug symbols |
| `-DTIME_ANALYSIS` | Output runtime analysis in `gpu_runtime.log` |
| `-DDISPLAY_ADDITION_INFO` | Print additional device diagnostics |

## Enlarge the Docking Box
1. Change `-DSMALL_BOX` to `-DLARGE_BOX` in `Makefile`.
2. Run `make source` and execute a docking run to regenerate `Kernel1_Opt.bin` and `Kernel2_Opt.bin`.
3. Run `make clean && make`.

## Upstream Usage & Limitations
| Argument | Description | Default / Limit |
| :--- | :--- | :--- |
| `--config` | Config file (`.txt`) | — |
| `--receptor` | Receptor `.pdbqt` | — |
| `--ligand_directory` | Input ligands directory (`.pdbqt`) | — |
| `--output_directory` | Output directory | — |
| `--rilc_bfgs` | `0` = BFGS, `1` = RILC-BFGS | `1` |
| `--thread` | Parallel search lanes | `8000` (preferably `< 10000`) |
| `--search_depth` | Search iterations per lane | heuristic |
| `--center_x/y/z`, `--size_x/y/z` | Search box center & dimensions | `< 100×100×100` (AutoDock-Vina-GPU 2.1) |
| `--opencl_binary_path` | Directory holding `Kernel1/2_Opt.bin` | — |

</details>

---

## License & Citations

Distributed under the **Apache License 2.0** (`LICENSE` unchanged). See [`CHANGES.md`](CHANGES.md) for upstream attribution.

* Tang, S. et al. *"Vina-GPU 2.1: towards further optimizing docking speed and precision of AutoDock Vina and its derivatives."* IEEE/ACM TCBB (2024).
* Ding, J. et al. *"Vina-GPU 2.0: further accelerating AutoDock Vina and its derivatives with graphics processing units."* J. Chem. Inf. Model. 63.7 (2023): 1982–1998.
* Tang, S. et al. *"Accelerating AutoDock Vina with GPUs."* Molecules 27.9 (2022): 3041.
* Trott, O. & Olson, A. J. *"AutoDock Vina: improving the speed and accuracy of docking with a new scoring function, efficient optimization, and multithreading."* J. Comput. Chem. 31.2 (2010): 455–461.
* Hassan, N. M. et al. *"Protein-Ligand Blind Docking Using QuickVina-W With Inter-Process Spatio-Temporal Integration."* Scientific Reports 7.1 (2017): 15451.
* Alhossary, A. et al. *"Fast, accurate, and reliable molecular docking with QuickVina 2."* Bioinformatics (2015): 2214–2216.
