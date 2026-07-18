# Paper-grade evidence package — scaffold tethering in Vina-GPU

Assembled at Milestone 6, extended at Milestone 7 with the benchmark placement. Everything here
is reproducible from `METHODS.md` alone.

## The claims, and where the evidence is

> **Statistical hardening (M8).** All numbers below are re-scored with the paper's own tool
> (spyrmsd; parity vs obrms **0.000 Å**) and its exact metric (Eq.4). Placement uses Wilson +
> bootstrap CIs and the paired **McNemar exact** test; variance uses the paired **Wilcoxon
> signed-rank** test. Full numbers: `tables/stats_hardening.*`.

1. **PRIMARY — tethering makes GPU docking reproducible across seeds** (paired, significant).
   Across 16 systems × 7 seeds, the per-system top-1 RMSD-to-B seed **std drops ~10×**: median
   **0.013 Å tethered vs 0.131 Å untethered, ratio 9.9× [3.0, 27.7] (bootstrap 95% CI)**, paired
   **Wilcoxon W=10, p=0.0013** (one-sided p=0.00066). The effect is **general** — on the 12
   discriminating systems ratio 7× (p=0.011); on the 4 "neither" systems ratio 133× (p=0.0625,
   which is the *floor* p for n=4, i.e. maximal effect but underpowered on that subset alone). The
   rate-level echo: the tethered top-1 success rate is **62% at every one of the 7 seeds (std 0)**
   while untethered wobbles 50–56% (std 2.8). This is the strongest claim in the package — paired,
   significant, and reproducible — and is recommended as the paper's headline.
   → `figures/variance_reduction.png` (Wilcoxon annotation on-figure) · `tables/variance_7seed_16.*`
   Caveat: n=16 curated systems; a few untethered arms are *deterministically wrong* (5si4 lands
   6.4 Å off every seed), so read the median-of-per-arm-std, not any single ratio.

0. **SECONDARY — Vina+tether is *competitive with* (not proven better than) the reference tools.**
   On the shared **35/60-system subset** (no_flex portion), at a matched batch of 5 poses,
   **Vina+tether = 46% [95% CI 30–62]**, whose point estimate matches the paper's best 5-pose
   protocol (PLANTS+RDKit, 46%); untethered (direct-analog) = 37% [23–54]. **But** tethered vs
   untethered CIs **overlap at every depth**, and the paired **McNemar exact test is not
   significant** (top-1 p=0.69, best-of-5/9 p=0.51; tether wins 6 systems, loses 3). So the tether
   shows a **directional trend** toward better placement, **not a significant improvement at n=35**,
   and "ties/beats PLANTS" is *not* supported — only "indistinguishable from, on our subset". Top-1:
   29% [16–45] vs 23% [12–39]; best-of-9: 49% [33–64] vs 40% [26–56].
   → `figures/benchmark_placement.png` (95% CI error bars) · `tables/benchmark_comparison.*` ·
   `tables/coverage_60.*` · `tables/stats_hardening.*`
   Blockers to a true head-to-head: the 35-vs-60 subset, our tethered≈seeded / untethered≈direct
   pairing, the unreached 1000-pose protocol (48–66%), and above all the paper's **SI Section 4**
   per-complex success table (not on disk) — with it, subset their four tools to our exact 35 and
   run the same paired test.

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

## Power statement (what this evidence supports, and what it does not)

Two sample sizes bound every claim here: **n=35** protein–ligand systems for placement (single
seed, all share seed 12345), and **n=16 systems × 7 seeds** for variance. Neither is large; we
state each result at the strength its sample supports.

- **Powered and significant:** the **reproducibility/variance** result. It is a *paired* comparison
  (same box/ligand/receptor/seed per arm), the effect is large (median std ratio ~10×), and the
  paired Wilcoxon test is significant (p=0.0013) with a bootstrap CI that excludes 1× by a wide
  margin [3.0–27.7]. The deterministic-rate corollary (tethered top-1 rate std = 0 across 7 seeds)
  is a direct, assumption-free observation. **This is the claim to lead with.**
- **Exploratory / directional only:** the **placement** advantage of tethered over untethered. The
  point estimates favour the tether at every depth (+6 to +9 points), but the 95% CIs overlap and
  the paired McNemar exact test is non-significant (p=0.51–0.69) — with only 9 discordant systems
  (6 tether-wins, 3 untether-wins) at n=35 there is not enough signal to call it. Report it as a
  *trend*, never as "beats" or "ties".
- **On the comparison to the paper's tools:** our best-of-5 point estimate (46%) coincides with
  PLANTS+RDKit (46%), but a *formal* test against any of their four tools is **impossible from the
  data on disk** — it needs the paper's **SI Section 4** per-complex success table so their tools
  can be subset to our exact 35 systems and run through the same paired test. Until then the honest
  phrasing is "competitive with / indistinguishable from the best 5-pose protocol on our subset".
- **Recommended framing for the paper:** lead with reproducibility (primary, significant); present
  benchmark placement as competitive-and-promising secondary evidence; name the SI as the single
  unblock to a rigorous head-to-head.

## Other findings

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
