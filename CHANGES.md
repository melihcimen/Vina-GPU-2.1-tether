# Changes relative to upstream

This repository is a fork of [Vina-GPU 2.1](https://github.com/DeltaGroupNJUPT/Vina-GPU-2.1),
distributed by its authors under the Apache License 2.0. `LICENSE` is unchanged. Upstream
copyright is held by those authors; the AutoDock Vina source headers retain the copyright
of Dr. Oleg Trott and The Scripps Research Institute.

This file exists to satisfy Apache License 2.0 section 4(a). Anything not listed is
upstream.

This fork is the OpenCL port of the restrained-docking feature developed in
[AutoDock-Vina-tether](https://github.com/melihcimen/AutoDock-Vina-tether), which is the
entry point for the method, the benchmark and the results.

## Added

`AutoDock-Vina-GPU-2.1/lib/` gains `tether.cpp/.h`, `dihedral_tether.cpp/.h`,
`prepare_tether.cpp/.h`, `cluster.cpp/.h`, `kabsch.cpp/.h`, `subgraph_match.cpp/.h`,
`smarts.cpp/.h`, `mol2.cpp/.h`. These are the same sources as in the CPU fork; the
non-docking subcommands produce byte-identical output across the three engines, which
the CPU fork's `test/engine_checks.sh` (E1, E2) checks.

`paper/` holds a small three-case comparison and its scripts.

## Modified upstream files

| File | Change |
|---|---|
| `AutoDock-Vina-GPU-2.1/OpenCL/src/kernels/quasi_newton.cl` | Tether energy and gradient in the kernel |
| `AutoDock-Vina-GPU-2.1/OpenCL/inc/kernel2.h` | Kernel signature for the tether arrays |
| `AutoDock-Vina-GPU-2.1/OpenCL/src/wrapcl.cpp` | Tether buffers created and passed |
| `AutoDock-Vina-GPU-2.1/lib/main_procedure_cl.cpp` | Tether data uploaded to the device; the real movable-atom count is used instead of a zero sentinel |
| `AutoDock-Vina-GPU-2.1/lib/model.cpp`, `model.h` | Tether lists carried on the model |
| `AutoDock-Vina-GPU-2.1/main/main.cpp` | Command-line flags, kept identical to the CPU fork; the tethered pose window and the far-anchor warning are ported from the CPU engine |

## Note on committed binaries

Upstream tracks compiled binaries and precompiled kernels in this tree
(`AutoDock-Vina-GPU-2-1`, `Kernel1_Opt.bin`, `Kernel2_Opt.bin`), so they remain tracked.
Where one differs from upstream it is a local build of the modified source and is not
evidence of anything; rebuild from source.
