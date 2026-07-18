# Paper-grade evidence package — scaffold tethering in Vina-GPU

Assembled at Milestone 6, extended at Milestone 7 with the benchmark placement. Everything here
is reproducible from `METHODS.md` alone.

## The claims, and where the evidence is

0. **Vina + scaffold tether is competitive with the reference tools on the ssBind benchmark.**
   Re-scored with the paper's own tool (spyrmsd) and its exact success metric (Eq.4 = our
   recover-B; parity vs obrms verified to **0.000 Å**), on the shared **35/60-system subset**
   (our no_flex portion): at a matched batch of 5 poses, **Vina+tether = 46%**, **tying the
   paper's best protocol (PLANTS+RDKit seeding, 46%)** and above the 30-46% band of the other
   5-pose protocols. Untethered (direct-analog) = 37%, within the paper's direct range. Top-1:
   tethered 29% vs untethered 23%; best-of-9 (our default): 49% vs 40%.
   → `figures/benchmark_placement.png` · `tables/benchmark_comparison.*` · `tables/coverage_60.*`
   Caveats (stated on the figure): 35-system subset not the full 60; our tethered arm ≈ their
   *seeded* protocols, untethered ≈ *direct*; we cannot reach their 1000-pose protocol (48-66%);
   a true per-tool head-to-head on the identical 35 needs the paper's **SI Section 4** per-system
   table (not on disk). The tethered success **rate is seed-stable** (top-1 = 62% at every one of
   7 seeds on the 16-system panel) while the untethered rate wobbles — the rate-level echo of the
   variance finding below.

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

## Comparability to the reference paper (resolved at M7)

The reference benchmark (Kubincová, Çınaroğlu et al., chemRxiv 2026, `MobleyLab/ssBind`) and its
**exact success metric are the same as ours** — `recover-B` is their Eq. 4 criterion for the
alternative mode, verbatim, both in-place symmetry-corrected RMSD. At M7 we installed their tool
(**spyrmsd 0.9.0**) and re-scored every mode of every pose: it matches obrms to **0.000 Å** on the
parity set and across all 1842 modes it could load (96%; the 4% RDKit could not sanitize used the
obrms value, identical by construction). So all our numbers are on the paper's tool and metric.

**Coverage:** structures.csv lists 62 of the paper's ~60 complexes; **35 ran both arms** (our
evaluable subset), **5 excluded** by pipeline reasons (Meeko CG0 ×2, boron, P-valence, tether
ambiguity), **22 not evaluated** because they are **flex-receptor systems** (we used the no_flex
subset). See `tables/coverage_60.*`.

**Placement:** `tables/benchmark_comparison.*` and `figures/benchmark_placement.png`. Vina+tether
≈ their *seeded* protocols; untethered ≈ their *direct*. A true per-tool head-to-head on the exact
35 needs the paper's **SI Section 4** per-system success table (their per-complex results, Fig. 3),
which is not on disk — with it, subset their four tools to our 35 and the comparison is exact.

**Sampling depth (M7 verdict, no re-dock).** Their small protocol selects **5 poses**; our
`--num_modes` default returns up to **9**, so best-of-modes already meets/exceeds their N=5 — we
report a matched best-of-5 (46%) directly from the existing modes, no new docking. We deliberately
do **not** attempt their **1000-pose** protocol (100 runs × 10, impractical here); that gap is an
explicit caveat, and it only makes our single-run number a *conservative* placement.

## Rendering the case figures

```
cd cases/5si4 && pymol 5si4_view.pml
```
green = target mode B · yellow = mode A · cyan = tethered dock · salmon = untethered dock.
