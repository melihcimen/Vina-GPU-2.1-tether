# Vina-GPU 2.1 with scaffold restraints (OpenCL)

[![build](https://github.com/melihcimen/Vina-GPU-2.1-tether/actions/workflows/tether-ci.yml/badge.svg?branch=vs-screen)](https://github.com/melihcimen/Vina-GPU-2.1-tether/actions/workflows/tether-ci.yml)

An OpenCL GPU fork of [Vina-GPU 2.1](https://github.com/DeltaGroupNJUPT/Vina-GPU-2.1) that adds flat-bottom scaffold restraints: part of a ligand can be kept near reference 3D coordinates (or restrained on selected torsion angles) while the rest of the molecule is searched normally across thousands of GPU threads.

This repository is the **OpenCL port** of the feature developed in **[AutoDock-Vina-tether](https://github.com/melihcimen/AutoDock-Vina-tether)**, which is the main project hub for the method, benchmark ledger ([`HEADLINE.md`](https://github.com/melihcimen/AutoDock-Vina-tether/blob/vs-screen/benchmark/HEADLINE.md)), audit checklist, and limitations. The sibling NVIDIA CUDA port is in **[Vina-CUDA-tether](https://github.com/melihcimen/Vina-CUDA-tether)**. All three engines share the same tether flags and defaults (`k = 5.0`, `tol = 0.5 Å`).

![Blind docking vs. scaffold-tethered docking](docs/media/blind_vs_tethered.gif)

> [!NOTE]
> Scaffold restraints are ported into `AutoDock-Vina-GPU-2.1/`. (`QuickVina2-GPU-2.1/` and `QuickVina-W-GPU-2.1/` remain upstream.)

## How the restraint works on OpenCL

Inside `AutoDock-Vina-GPU-2.1/OpenCL/src/kernels/quasi_newton.cl`, each GPU thread evaluates a smooth flat-bottom quadratic penalty alongside Vina's physical energy and gradient:

```math
E_{\mathrm{pos}} = \sum_{i} k \cdot \max\left(0,\; \|\mathbf{r}_i - \mathbf{r}_{\mathrm{ref},i}\| - \mathrm{tol}\right)^2
```

```math
E_{\mathrm{dih}} = \sum_{j} k_{\mathrm{dih}} \cdot \max\left(0,\; \left|\mathrm{wrap}(\theta_j - \theta_{\mathrm{ref},j})\right| - \mathrm{tol}_{\mathrm{dih}}\right)^2
```

![Flat-bottom quadratic restraint curve and spring model](docs/media/flat_bottom_potential.gif)

- Inside `tol` (default `0.5 Å` or `10°`), the penalty is zero so the core relaxes freely under Vina's scoring function.
- Final binding affinities (`REMARK VINA RESULT`) are scored **without** the tether penalty; per-atom deviations and total penalty are reported separately in `REMARK TETHER DEV`.
- **Upstream fix included:** `AutoDock-Vina-GPU-2.1/lib/main_procedure_cl.cpp` previously passed a zero sentinel instead of the real movable-atom count to the device, causing uninitialized reads. It now passes the true count.

## Build and quickstart (Linux)

```bash
git clone https://github.com/melihcimen/Vina-GPU-2.1-tether.git
cd Vina-GPU-2.1-tether/AutoDock-Vina-GPU-2.1

# Adjust BOOST_LIB_PATH, OPENCL_LIB_PATH, and GPU_PLATFORM (-DNVIDIA_PLATFORM / -DAMD_PLATFORM) in Makefile if needed
make clean
make source -j8    # First build: compiles Kernel1_Opt.bin and Kernel2_Opt.bin on first run
```

After one successful run builds `Kernel1_Opt.bin` and `Kernel2_Opt.bin` for your GPU, rebuild with `make clean && make -j8` to reuse the compiled kernels directly.

### Single-ligand tethered docking

```bash
ulimit -s unlimited

# 1. Align an analog onto a known template and write anchor coordinates
./AutoDock-Vina-GPU-2-1 --prepare_tether \
    --ref template.mol2 --analog analog.mol2 \
    --scaffold_mol2 core.mol2 \
    --out_ligand aligned.mol2 --out_ref analog_ref.txt

# 2. Convert aligned.mol2 -> aligned.pdbqt (Meeko) and dock on GPU
./AutoDock-Vina-GPU-2-1 \
    --receptor receptor.pdbqt --ligand aligned.pdbqt --out docked.pdbqt \
    --center_x 10.0 --center_y 20.0 --center_z 15.0 \
    --size_x 18.0 --size_y 18.0 --size_z 18.0 \
    --thread 8000 --rilc_bfgs 0 --seed 42 --opencl_binary_path . \
    --tether_reference analog_ref.txt --tether_k 5.0 --tether_tol 0.5
```

### Batch screening (`--ligand_directory` + `--ref_dir`)

Each `<stem>.pdbqt` in `--ligand_directory` is paired automatically with `<stem>_ref.txt` in `--ref_dir`:

```bash
./AutoDock-Vina-GPU-2-1 \
    --receptor receptor.pdbqt \
    --ligand_directory ./ligands_pdbqt --output_directory ./docked_out \
    --ref_dir ./tether_refs --out_table results.csv \
    --center_x 10.0 --center_y 20.0 --center_z 15.0 \
    --size_x 18.0 --size_y 18.0 --size_z 18.0 \
    --thread 8000 --rilc_bfgs 0 --seed 42 --opencl_binary_path . \
    --tether_k 5.0 --tether_tol 0.5
```

> [!WARNING]
> 1. **`--tether_file` uses Vina's internal movable-atom numbering**, not PDBQT line numbers. Use `benchmark/make_tether_file.py` in [`AutoDock-Vina-tether`](https://github.com/melihcimen/AutoDock-Vina-tether#a-trap-in---tether_file) instead of writing indices by hand.
> 2. **Use `--tether_rank clean` (default)** when you need identical mode filtering across CPU and GPU engines (see [Limitation 8](https://github.com/melihcimen/AutoDock-Vina-tether#limitations-and-negative-results)).

## Tether CLI flags

| Flag | Default | Description |
| :--- | :---: | :--- |
| `--tether_reference <file>` | — | Coordinate-based anchors (`x y z`), resolved internally to ligand atoms |
| `--tether_file <file>` | — | Atom-indexed anchors (`atom x y z tol`) in Vina internal movable-atom order |
| `--tether_k <float>` | `5.0` | Position tether force constant (`kcal/mol/Å²`); `0` disables restraint |
| `--tether_tol <float>` | `0.5` | Flat-bottom tolerance radius (`Å`) |
| `--tether_resolve_tol <float>` | `0.3` | Matching radius for `--tether_reference` (`Å`) |
| `--tether_ambiguity_tol <float>` | `0.5` | Minimum gap to second-nearest atom match (`Å`) |
| `--tether_rank <mode>` | `clean` | Pose ranking: `clean`, `penalized`, `filtered`, or `deviation` |
| `--dihedral_tether_file <file>` | — | Torsion-angle tether file (`torsion_index ref_deg [tol_deg]`) |
| `--dihedral_tether_k <float>` | `5.0` | Dihedral force constant (`kcal/mol/rad²`) |
| `--dihedral_tether_tol <float>` | `10.0` | Default dihedral tolerance (`degrees`) |
| `--ref_dir <dir>` | — | Batch directory of `<stem>_ref.txt` files paired with `--ligand_directory` |
| `--out_table <csv>` | — | Batch results CSV (`id, tethered, affinity, num_modes, status`) |
| `--prepare_tether` / `--cluster_ligands` | `off` | Built-in C++ scaffold clustering, subgraph matching, and Kabsch alignment |

Added and modified files are listed in [`CHANGES.md`](CHANGES.md).

## Upstream Vina-GPU 2.1 documentation

<details>
<summary>Expand original upstream Vina-GPU 2.1 documentation (Windows/Linux build, large box, usage)</summary>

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
2. Install [CUDA Toolkit](https://developer.nvidia.com/cuda-downloads) (for NVIDIA GPUs) or the AMD OpenCL driver SDK.
3. Add `$(METHOD)/lib`, `$(METHOD)/OpenCL/inc`, `$(BOOST_PATH)`, `$(BOOST_PATH)/boost`, and the OpenCL include directory to Include Directories.
4. Add `$(BOOST_PATH)/stage/lib` and the OpenCL library path to Library Directories; link `OpenCL.lib`.
5. Add preprocessor definitions `NVIDIA_PLATFORM`, `OPENCL_3_0`, `WINDOWS` (and `BUILD_KERNEL_FROM_SOURCE` for on-the-fly kernel compilation).
6. Build and run with `--config=$(METHOD)/input_file_example/2bm2_config.txt`.

### Linux
**Note:** At least 8M stack size is needed (`ulimit -s 8192`).
1. Install Boost and OpenCL headers/runtime (usually under `/usr/local/cuda` or `/usr/lib`).
2. `cd` into `AutoDock-Vina-GPU-2.1` (or another variant directory).
3. Set `BOOST_LIB_PATH`, `OPENCL_LIB_PATH`, `GPU_PLATFORM` (`-DNVIDIA_PLATFORM` / `-DAMD_PLATFORM`), and `OPENCL_VERSION` (`-DOPENCL_3_0` recommended; check with `clinfo`) in `Makefile`.
4. Run `make clean && make source` for the first run, then `make clean && make` to reuse `Kernel1_Opt.bin` and `Kernel2_Opt.bin`.

| Compile Option | Description |
| :--- | :--- |
| `-g` | Debug symbols |
| `-DTIME_ANALYSIS` | Output runtime analysis in `gpu_runtime.log` |
| `-DDISPLAY_ADDITION_INFO` | Print additional device diagnostics |

## Enlarge the Docking Box
1. Change `-DSMALL_BOX` to `-DLARGE_BOX` in `Makefile`.
2. Run `make source` and run a docking job to regenerate `Kernel1_Opt.bin` and `Kernel2_Opt.bin`.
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

## License and citations

Distributed under the Apache License 2.0 (`LICENSE` unchanged). See [`CHANGES.md`](CHANGES.md) for upstream attribution.

* Tang, S. et al. "Vina-GPU 2.1: towards further optimizing docking speed and precision of AutoDock Vina and its derivatives." *IEEE/ACM TCBB* (2024).
* Ding, J. et al. "Vina-GPU 2.0: further accelerating AutoDock Vina and its derivatives with graphics processing units." *J. Chem. Inf. Model.* 63.7 (2023): 1982–1998.
* Tang, S. et al. "Accelerating AutoDock Vina with GPUs." *Molecules* 27.9 (2022): 3041.
* Trott, O. & Olson, A. J. "AutoDock Vina: improving the speed and accuracy of docking with a new scoring function, efficient optimization, and multithreading." *J. Comput. Chem.* 31.2 (2010): 455–461.
* Hassan, N. M. et al. "Protein-Ligand Blind Docking Using QuickVina-W With Inter-Process Spatio-Temporal Integration." *Scientific Reports* 7.1 (2017): 15451.
* Alhossary, A. et al. "Fast, accurate, and reliable molecular docking with QuickVina 2." *Bioinformatics* (2015): 2214–2216.
