# Milestone 5 — an a priori decision rule, seed-hardened

**Goal:** turn the M4 discrimination result into a rule you can apply *before* docking, harden
the quadrants against seed variance, and characterize the 23-system "neither" quadrant honestly.
All analysis reuses the M4 poses on disk; only STEP 4 ran new docks (48 of them).

**Ground rules held:** no tether/kernel/CLI/parser code touched; `k`, `tol`, box, and the M4 seed
(12345) unchanged. New seeds 54321 / 99999 used only for the STEP-4 robustness check.

---

## STEP 0 — durability

- `gh` is **not installed** on this machine, and the GPU repo's `origin` is the **upstream**
  `DeltaGroupNJUPT/Vina-GPU-2.1` (not a personal fork); the CPU fork has **no remote**. So a
  private-repo push is not possible without setup.
- **What's needed to enable off-machine backup:** install GitHub CLI and `gh auth login` (or a
  PAT), then `gh repo create <you>/vina-tether --private` and add it as `origin` to both repos.
- **Auth-free fallback done:** all five bundles copied to **`/mnt/c/vinagpu_backups/`** (Windows
  side — survives a WSL/Linux reap). 8.1 MB each, one Windows-side copy verified
  ("records a complete history"). Plus the new `vinagpu-m5.bundle` (below).

---

## STEP 1 — predictor features (35 runnable systems)

`AB_rmsd` = in-place heavy-atom RMSD between ligandA and ligandB (the A–B *pose* gap).
`scaf_frac` = scaffold heavy atoms / ligandB heavy atoms. `scaf_rotb` = rotatable bonds inside
the scaffold (RDKit). `prep_rmsd` = scaffold-alignment residual. **`untet_scaf_disp`** = how far
the *untethered* pose's scaffold drifted from the reference (the key cheap predictor).

| system | quadrant | AB_rmsd | scaf_frac | scaf_rotb | prep_rmsd | untet_scaf_disp |
|---|---|--:|--:|--:|--:|--:|
| 5si4 | rescue | 2.89 | 0.21 | 0 | 0.007 | **5.56** |
| 5gsp | rescue | 1.76 | 0.46 | 0 | 0.011 | 0.91 |
| 3upi | rescue | 1.46 | 0.36 | 0 | 0.021 | 0.65 |
| 8b1n | rescue | 1.45 | 0.37 | 0 | 0.002 | **0.11** |
| 7t2g | hurt | 2.36 | 0.23 | 0 | 0.028 | 1.89 |
| 3fvn | hurt | 1.04 | 0.26 | 1 | 0.000 | 0.30 |
| 8zyo | non-disc | 3.88 | 0.24 | 1 | 0.024 | 1.77 |
| 8ea7 | non-disc | 0.96 | 0.39 | 2 | 0.001 | 1.01 |
| 2r3f | non-disc | 1.71 | 0.36 | 0 | 0.000 | 0.42 |
| 5sg1 | non-disc | 2.19 | 0.23 | 0 | 0.003 | 0.31 |
| 4o1z | non-disc | 0.93 | 0.26 | 0 | 0.008 | 0.30 |
| 3sx4 | non-disc | 2.41 | 0.28 | 0 | 0.004 | 0.22 |
| 3fzl | neither | 1.18 | 0.26 | 0 | 0.000 | 12.80 |
| 2p8s | neither | 2.02 | 0.31 | 0 | 0.010 | 12.31 |
| 3q6y | neither | 2.85 | 0.15 | 0 | 0.000 | 11.99 |
| 7gd7 | neither | 2.30 | 0.26 | 0 | 0.002 | 9.51 |
| 6piq | neither | 3.76 | 0.31 | 1 | 0.020 | 9.42 |
| 8p77 | neither | 2.68 | 0.31 | 0 | 0.003 | 7.32 |
| 4b82 | neither | 1.54 | 0.28 | 2 | 0.019 | 6.58 |
| 8p70 | neither | 0.96 | 0.35 | 0 | 0.005 | 4.30 |
| 3ru1 | neither | 5.60 | 0.48 | 0 | 0.005 | 4.12 |
| 6eqp | neither | 1.46 | 0.64 | 0 | 0.000 | 3.68 |
| 4l7h | neither | 2.00 | 0.31 | 0 | 0.003 | 2.36 |
| 7tjp | neither | 1.76 | 0.22 | 0 | 0.009 | 2.35 |
| 7zll | neither | 3.13 | 0.61 | 0 | 0.036 | 1.84 |
| 4crg | neither | 1.86 | 0.45 | 1 | 0.014 | 1.08 |
| 4btu | neither | 2.36 | 0.15 | 0 | 0.001 | 0.81 |
| 8p42 | neither | 0.69 | 0.18 | 0 | 0.002 | 0.63 |
| 3d52 | neither | 3.83 | 0.48 | 1 | 0.000 | 0.58 |
| 5m7u | neither | 2.72 | 0.19 | 1 | 0.016 | 0.45 |
| 8eab | neither | 1.51 | 0.24 | 1 | 0.090 | 0.43 |
| 5sfe | neither | 1.26 | 0.30 | 0 | 0.022 | 0.42 |
| 4iwv | neither | 1.32 | 0.27 | 0 | 0.007 | 0.40 |
| 5seu | neither | 1.47 | 0.23 | 0 | 0.032 | 0.37 |
| 1y3u | neither | 3.31 | 0.26 | 1 | 0.000 | 0.34 |

---

## STEP 2 — separation analysis: **no clean a priori separator**

Per-feature ranges per quadrant `[min / median / max]`:

| feature | rescue (n=4) | hurt (n=2) | non-disc (n=6) | neither (n=23) |
|---|---|---|---|---|
| AB_rmsd | 1.45 / 1.61 / 2.89 | 1.04 / 1.70 / 2.36 | 0.93 / 1.95 / 3.88 | 0.69 / 2.00 / 5.60 |
| scaf_frac | 0.21 / 0.37 / 0.46 | 0.23 / 0.25 / 0.26 | 0.23 / 0.27 / 0.39 | 0.15 / 0.28 / 0.64 |
| scaf_rotb | 0 / 0 / 0 | 0 / 0.5 / 1 | 0 / 0 / 2 | 0 / 0 / 2 |
| prep_rmsd | 0.00 / 0.01 / 0.02 | 0.00 / 0.01 / 0.03 | 0.00 / 0.00 / 0.02 | 0.00 / 0.01 / 0.09 |
| untet_scaf_disp | 0.11 / 0.78 / 5.56 | 0.30 / 1.10 / 1.89 | 0.22 / 0.37 / 1.77 | 0.34 / 2.35 / 12.80 |

Every feature's rescue range sits **inside** the neither range. The hypothesized rule *"tether
helps when the untethered search misses the scaffold (`untet_scaf_disp` high) and A shares B's
frame (`AB_rmsd` low)"* was grid-searched for the best F1:

> **Best rule:** `untet_scaf_disp > 0.5 AND AB_rmsd < 2.0`
> Confusion vs "rescue" (n=35): **TP=2, FP=8, TN=23, FN=2** — precision 0.20, recall 0.50, F1 0.29.

It flags 10 systems as rescue; only 2 actually are (3upi, 5gsp). It **misses 5si4** (excluded by
`AB_rmsd=2.89 > 2.0`) and **misses 8b1n** (excluded by `untet_scaf_disp=0.11 < 0.5` — its
untethered scaffold was *already* at the reference, yet tethering still rescued B). And it
false-positives 8 "neither" systems that have a badly-displaced untethered scaffold with low
`AB_rmsd` but still don't rescue.

**Honest conclusion — no clean separator.** With only 4 rescue + 2 hurt cases this is
hypothesis-generating, not a classifier. The one robust *necessary* condition: every rescue has
`scaf_rotb = 0` (a rigid scaffold) — but that is necessary, not sufficient (many non-rescues are
rigid too). The reason `untet_scaf_disp` fails to separate is exactly what STEP 3 shows: many
"neither" systems ALSO have a badly-displaced untethered scaffold; what differs is whether pinning
the scaffold to A's frame *yields* B, which these cheap features don't capture.

---

## STEP 3 — the "neither" quadrant is working-as-designed, not tether failure

For each of the 23 "neither" systems: did the tether **hold** (scaffold-held RMSD ≤ 1.5·tol =
0.75 Å)? and is the **tethered pose closer to A** than the untethered pose (i.e. the tether pulled
toward its A-frame reference)?

| split | count | systems |
|---|---|---|
| **held + moved toward A** (working-as-designed; wrong target because A≠B) | **20 / 23** | 1y3u 2p8s 3fzl 3q6y 3ru1 4b82 4btu 4crg 4l7h 5seu 5sfe 6eqp 6piq 7gd7 7tjp 7zll 8eab 8p42 8p70 8p77 |
| held but not closer to A (untethered scaffold already near ref → little to pull) | 3 / 23 | 3d52 4iwv 5m7u |
| **did not hold** (real mechanical failure) | **0 / 23** | — |

**The tether held in 23/23 — zero mechanical failures.** In 20 of them it demonstrably pulled the
pose toward A, sometimes enormously (2p8s: RMSD-to-A 9.90 → 2.06; 8p77: 9.32 → 2.44; 7gd7:
5.99 → 0.81; 8p70: 6.35 → 1.08). These are "neither" only because A≠B — the tether faithfully
delivered the A-frame pose it was asked for; recover-B just isn't achievable when B's pose differs
from the frame you pin to. The 3 exceptions (3d52, 4iwv, 5m7u) had `untet_scaf_disp` ≤ 0.58, i.e.
the untethered pose already sat near the reference, so the tether had nothing to correct.

**Reframe:** the 23 "neither" is not 23 tether failures. It is ~20 correct-mechanism / wrong-target
cases plus 3 already-satisfied cases, and 0 mechanical failures.

---

## STEP 4 — seed robustness (the 12 discriminating + boundary systems, 3 seeds)

Re-ran both arms at seeds 54321 and 99999 (M4 was 12345) for the 4 rescue + 2 hurt + 6 non-disc.
48 new docks, 405 s. recover-B per arm per seed → quadrant per seed → stable or flip.

| system | M4 quad | seed 12345 | seed 54321 | seed 99999 | verdict |
|---|---|---|---|---|---|
| **3upi** | rescue | rescue | rescue | rescue | ✅ **stable rescue** |
| **5si4** | rescue | rescue | rescue | rescue | ✅ **stable rescue** |
| 5gsp | rescue | rescue | non-disc | non-disc | ⚠️ flip → downgrade |
| 8b1n | rescue | rescue | non-disc | rescue | ⚠️ flip → downgrade |
| **7t2g** | hurt | hurt | hurt | hurt | ✅ **stable hurt (real)** |
| 3fvn | hurt | hurt | neither | hurt | ⚠️ flip → confirmed artifact |
| 2r3f | non-disc | non-disc | non-disc | non-disc | ✅ stable |
| 3sx4 | non-disc | non-disc | non-disc | non-disc | ✅ stable |
| 4o1z | non-disc | non-disc | non-disc | non-disc | ✅ stable |
| 5sg1 | non-disc | non-disc | non-disc | non-disc | ✅ stable |
| 8ea7 | non-disc | non-disc | non-disc | non-disc | ✅ stable |
| 8zyo | non-disc | non-disc | non-disc | non-disc | ✅ stable |

**9/12 hold their quadrant across all 3 seeds.** rescue 2/4 stable, hurt 1/2 stable, non-disc 6/6.

### Why the flips happen — and the real headline finding

In **every** flip, the tethered arm is rock-stable; the variance is **entirely in the untethered
control**. RMSD-to-B spread across the 3 seeds:

| | 3upi | 5gsp | 5si4 | 8b1n | 3fvn | 7t2g | median (all 12) |
|---|--:|--:|--:|--:|--:|--:|--:|
| **tethered** spread | 0.00 | 0.11 | 0.01 | 0.03 | 0.01 | 0.02 | **0.02 Å** |
| **untethered** spread | 0.33 | **1.03** | 0.02 | **1.32** | 0.24 | 0.10 | **0.10 Å** |

**Tethering makes the outcome nearly deterministic** — a ~5× smaller seed spread overall, and
>10× on the flipped cases (5gsp 0.11 vs 1.03; 8b1n 0.03 vs 1.32). The two flipped "rescues" are
cases where the *tether* reliably recovers B every seed, but the untethered control is a coin-flip
that happened to fail at seed 12345. So they are downgraded from "rescue" (the control isn't
reliably failing) — but the tether's own behavior is not seed-luck; it is the *most* reproducible
arm in the study.

### Survivors and downgrades
- **Real, seed-stable rescues (figure-worthy): `3upi`, `5si4`.** 5si4 is the strongest — tethered
  ~0.65 Å every seed, untethered ~6.4 Å every seed (catastrophic, reliably).
- **5gsp, 8b1n: downgraded.** The tether reliably gets B; the untethered control sometimes does
  too, so they are not clean rescues under seed variation.
- **7t2g: real, seed-stable hurt.** Tethered fails at ~8.7 Å every seed (the +87 clash reproduces
  exactly); untethered recovers B every seed. A genuine tether-induced failure.
- **3fvn: confirmed artifact.** Flips hurt↔neither; both arms hover ~0.5 Å from B — threshold noise.
- **All 6 non-discriminating are rock-solid** across seeds.

---

## Bottom line

There is **no cheap a priori rule** (on n=35, 4 rescues) that predicts when the tether helps — the
feature ranges overlap and the best candidate rule scores F1 0.29. But two robust qualitative
findings survive seed hardening:

1. **The "neither" quadrant is not failure.** The tether held in 23/23 and correctly pulled toward
   its reference frame in 20/23; those systems miss B only because A≠B.
2. **The tether's dominant, reproducible effect is variance reduction.** Across seeds the tethered
   RMSD-to-B is ~5× more stable than untethered. Even where it doesn't change the median outcome,
   it makes the result deterministic — and the seed-stable rescues (3upi, 5si4) plus the seed-stable
   hurt (7t2g) are the honest, defensible cases.

Data: features `m5_tmp/features_full.json`; per-seed poses `sweep/<id>/{teth,untet}_s<seed>.pdbqt`;
scripts in the job tmp dir. Seed runs: 405 s on the RTX 4050 (MEDIUM build).
