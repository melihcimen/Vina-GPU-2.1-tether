# Milestone 4 — ssBind GPU tether sweep

**Question:** on which systems does scaffold tethering actually *change* the docking outcome
(not just "it runs")? Both arms run on the GPU (MEDIUM_BOX build, RTX 4050), same box /
ligand / receptor / seed (12345); the only difference is `--tether_reference ref.txt
--tether_k 10 --tether_tol 0.5`.

## Aggregate
- Systems with a `tether/<id>.mol2` **and** ligandA/ligandB/pdbA: **40** (3wax-pl excluded, no ligands).
- Ran **both arms end-to-end: 35 / 40**. Failed/incomplete: **5** (see below).
- Total GPU sweep time: **608 s** for 78 docks (39 systems × 2 arms). Per-dock: min 0 s,
  median 4 s, mean 7.7 s, max 27 s. Kernel JIT is one-time (MEDIUM `Kernel2_Opt.bin` cached);
  the sweep is not dominated by compiles.
- Scaffolds: 5–17 atoms, all ≤ MAX_NUM_OF_TETHERS (32). No tether-table overflow.
- Boxes (ligand extent + 20 Å): 27.9–36.2 Å. 33/40 exceed the SMALL_BOX ~30 limit → the whole
  sweep used a **MEDIUM_BOX** build (grid 128, relation 8000). Stock LARGE_BOX is unbuildable
  here (its arrays exceed MSVC's 2 GB limit and the 6 GB VRAM).

## The 2×2 that matters

| quadrant | tethered recovers B | untethered recovers B | count | systems |
|---|:---:|:---:|:---:|---|
| (1) non-discriminating | ✅ | ✅ | 6 | 2r3f, 3sx4, 4o1z, 5sg1, 8ea7, 8zyo |
| **(2) RESCUE** | **✅** | **❌** | **4** | **3upi, 5gsp, 5si4, 8b1n** |
| (3) HURT | ❌ | ✅ | 2 | 3fvn, 7t2g |
| (4) neither | ❌ | ❌ | 23 | 1y3u 2p8s 3d52 3fzl 3q6y 3ru1 4b82 4btu 4crg 4iwv 4l7h 5m7u 5seu 5sfe 6eqp 6piq 7gd7 7tjp 7zll 8eab 8p42 8p70 8p77 |

recover-B = (RMSD-to-B < 1.0 Å) **and** (RMSD-to-B < RMSD-to-A / 2). RMSD is symmetry-corrected,
in-place, heavy-atom (obrms default; verified to reproduce the ssBind csv A–B RMSD).

## Quadrant 2 — the cases worth a figure (verified independently)

| system | tethered aff | →A | →B | untethered aff | →A | →B | note |
|---|---:|---:|---:|---:|---:|---:|---|
| **5si4** | −9.7 | 2.79 | **0.66** | −9.8 | 6.11 | **6.36** | untethered lands 6.4 Å from B (wrong pose); tether recovers B. Strong. |
| **8b1n** | −9.6 | 1.60 | **0.60** | −8.9 | **0.83** | 1.20 | untethered goes to the *other* basin (A); tether recovers B. Clean. |
| **5gsp** | −7.3 | 1.78 | **0.55** | −7.1 | 2.73 | **1.66** | untethered misses B by 1.7 Å; tether recovers. Clean. |
| 3upi | −11.3 | 1.49 | **0.25** | −10.5 | 1.55 | **0.90** | **marginal**: untethered nearly recovers B (0.90) but fails the A/2 test. |

**3 clean rescues (5si4, 8b1n, 5gsp) + 1 marginal (3upi).** All penalty-free affinities; the
tether held (scaffold-to-ref RMSD 0.09–0.35 Å, within tol 0.5).

## Quadrant 3 — HURT, honestly
- **7t2g** — a *real* tether-induced failure. Untethered recovers B cleanly (0.59 Å, −8.9);
  tethered collapses to a single clashing pose (**affinity +87.1**, scaffold at 0.91 Å, outside
  tol). Pinning the scaffold to ligandA's frame conflicts with this system's pocket. Genuine and
  worth noting.
- **3fvn** — a **threshold artifact, not a real hurt**. Both arms land ~0.5 Å from B (tethered
  0.57, untethered 0.45); tethered only "fails" because 0.57 > RMSD-to-A/2 = 0.485. Both
  effectively recover B.

## Failed / incomplete (5)
| system | stage | reason |
|---|---|---|
| 3wc7 | Meeko | RDKit rejects the ligand: "Explicit valence for P (6) greater than permitted" |
| 2zq2 | GPU parse | Meeko emits `CG0` (macrocycle pseudo-atom); Vina-GPU 2.1 parser rejects it |
| 4y71 | GPU parse | same `CG0` incompatibility |
| 3wax | GPU parse | Meeko emits `B` (boron); Vina-GPU parser rejects it |
| 7c92 | tether resolve | ambiguity guard fired: two scaffold atoms 0.010 & 0.315 Å from one reference |

The three `CG0`/`B` cases are a **Meeko ↔ Vina-GPU-2.1 atom-typing incompatibility** (newer Meeko
macrocycle/boron types the older parser doesn't know), not a tether bug.

## Reading the whole table
Tethering is **not globally helpful** — 4 rescue vs 2 hurt vs 6 non-discriminating vs 23 neither.
It helps decisively where untethered docking lands in the wrong basin but the scaffold frame is
shared between A and B (5si4, 8b1n, 5gsp). It hurts where B's true scaffold pose differs from
A's, so pinning to A's frame fights the pocket (7t2g). Many "neither" cases are systems where
tethering pulls the pose toward **A** (its reference frame) rather than B — correct behavior, just
not a B-recovery (e.g. 3ru1 →A 0.69, 1y3u →A 0.54, 7zll →A 0.56).

Full per-system numbers: `/home/melih/vinagpu_work/sweep/sweep_results.txt`.
