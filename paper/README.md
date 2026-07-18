# Paper-grade evidence package — scaffold tethering in Vina-GPU

Assembled at Milestone 6. Everything here is reproducible from `METHODS.md` alone.

## The claims, and where the evidence is

1. **Tethering makes GPU docking nearly deterministic w.r.t. seed** — the headline.
   Across 16 systems × 7 seeds, the best-pose RMSD-to-B seed **std drops ~10×**: median
   **0.014 Å tethered vs 0.141 Å untethered**. The effect is **general**, not confined to the
   "helpful" cases — it is strongest on the "neither" systems (median std 0.012 vs 1.602 Å, ~130×),
   where the untethered search wanders a large pocket while the tether pins it.
   → `figures/variance_reduction.png` (money figure) · `tables/variance_7seed_16.*`
   Honest caveat: n=16 curated systems; a few untethered arms are *deterministically wrong*
   (5si4 lands 6.4 Å off every seed), so read the median-of-per-arm-std, not any single ratio.

2. **Seed-stable outcomes** (the defensible cases for a figure):
   - RESCUE, stable across seeds: **3upi** (tethered→B 0.25 Å every seed; untethered 0% recover-B)
     and **5si4** (tethered 0.66 Å; untethered 6.4 Å). `cases/3upi/`, `cases/5si4/`.
   - HURT, real and reproducible: **7t2g** — tethering forces a +87 kcal clash 8.7 Å from B every
     seed, while the untethered control recovers B. `cases/7t2g/`.
   - `5gsp`, `8b1n` were downgraded from "rescue": the tether reliably delivers B (100% of seeds),
     but the untethered control is a coin-flip, so the *contrast* is seed-dependent.
   → `tables/seed_hardened_2x2.*`

3. **The "neither" quadrant is working-as-designed, not failure.** In all 23, the tether *held*
   (scaffold-to-ref ≤ 1.5·tol); in 20 it pulled the pose toward its A-frame reference (e.g. 2p8s
   RMSD-to-A 9.90 → 2.06). They miss B only because A≠B. → `tables/neither_split_23.*`

4. **The one a priori signal is rigidity, and it is weak.** `scaf_rotb = 0` (a rigid scaffold) is
   **necessary** for every stable rescue but not sufficient (25/35 systems are rigid; only 2 are
   stable rescues). No cheap feature cleanly predicts the quadrant at n=4 rescue.
   → `tables/rigidity_relation.*`, `tables/feature_table_35.*`

## Comparability to the reference paper

The reference benchmark (Kubincová, Çınaroğlu et al.) and its **exact success metric are the same
as ours** — our `recover-B` is their Eq. 4 criterion for the alternative mode, verbatim, and both
use in-place symmetry-corrected RMSD. Our 35 systems are a subset of their 60. See the M6 report /
memory for the alignment needed to place Vina+tether alongside their rDock/PLANTS/AutoDock rows
(chiefly: match their best-of-N-poses success to our top-1, and re-score with spyrmsd for tool
parity). Our tethered arm ≈ their "seeded" protocols; untethered ≈ their "direct" protocols.

## Rendering the case figures

```
cd cases/5si4 && pymol 5si4_view.pml
```
green = target mode B · yellow = mode A · cyan = tethered dock · salmon = untethered dock.
