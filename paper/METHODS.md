# Methods — reproducing a scaffold-tethered GPU dock

A referee should be able to reproduce any case in `cases/` from this file alone. All paths are on
the machine used; substitute your own. The tether feature and its validation are unchanged from
Milestones 1–3; this file documents the exact pipeline used for the M4–M6 benchmark.

## 0. Software

| tool | version | role |
|---|---|---|
| AutoDock-Vina-GPU 2.1 + scaffold tether | branch `gpu-tether`, MEDIUM_BOX build | docking |
| Meeko | 0.7.1 (rdkit 2026.03.4, scipy, gemmi) | ligand mol2 → pdbqt |
| OpenBabel | 3.1.1 (`obabel`, `obrms`) | receptor prep + RMSD |
| GPU | NVIDIA RTX 4050 Laptop (Windows OpenCL; WSL has none) | device |

The docking binary is the Windows build `AutoDock-Vina-GPU-2-1-MED.exe`, driven from WSL over
`/mnt/c`. It compiles the OpenCL kernel from source on first run (`BUILD_KERNEL_FROM_SOURCE`);
delete `Kernel*_Opt.bin` to force a rebuild, keep it to reuse (warm).

**Why MEDIUM_BOX.** The benchmark boxes (below) are 28–36 Å. SMALL_BOX (≤30 Å) overflows its
szv-cell relation table ("Relation too large") on most of them; stock LARGE_BOX is unbuildable
here (its arrays exceed MSVC's 2 GB per-array limit and the 6 GB VRAM). MEDIUM_BOX keeps the
energy grid at 128 (covers ~48 Å) and only raises the relation cap to 8000 — a single 256 MB
allocation. Build it with `MSBuild AutoDock-Vina-GPU-2-1.vcxproj -p:BoxSize=MEDIUM_BOX`.

## 1. Dataset

The benchmark is the **ssBind alternative-binding-mode set** (MobleyLab/ssBind; Kubincová,
Çınaroğlu et al., "Benchmarking docking protocols on predicting alternative binding modes",
chemRxiv 2026 — 60 PDB complexes whose ligand is deposited in two alternate locations A and B).
On disk: `~/ssbind_data/structures/no_flex/{ligandA,ligandB,tether,pdbA}/<id>.mol2|.pdb`.
`ligandA` and `ligandB` are usually the **same molecule** in two poses; `tether/<id>.mol2` is the
shared scaffold fragment. We used the 40 systems that have all four files; 35 docked end-to-end.

## 2. Per-system pipeline (one system `<id>`)

```bash
S=~/ssbind_data/structures/no_flex
VINA=~/AutoDock-Vina/build/linux/release/vina          # CPU fork, for prepare_tether (byte-identical to GPU)

# (a) align analog onto reference over the scaffold + write the coordinate reference
$VINA --prepare_tether \
      --ref $S/ligandA/<id>.mol2 --analog $S/ligandB/<id>.mol2 \
      --scaffold_mol2 $S/tether/<id>.mol2 \
      --out_ligand B_aligned.mol2 --out_ref ref.txt
#   -> ref.txt = the scaffold coordinates the tether pulls toward (A's frame)

# (b) ligand + receptor to pdbqt
~/meekoenv/bin/python ~/meekoenv/bin/mk_prepare_ligand.py -i B_aligned.mol2 -o B.pdbqt
obabel $S/pdbA/<id>.pdb -O receptor.pdbqt -xr
```

**Box** (cubic): centre = geometric (min–max) midpoint of `B_aligned.mol2`; size = longest atom
extent + 20 Å (i.e. 10 Å padding each side). This reproduces the M4 box for 2r3f exactly (size
30.459, centre 1.901 28.174 8.530).

```bash
# (c) tethered dock (the treatment arm)
AutoDock-Vina-GPU-2-1-MED.exe \
  --receptor receptor.pdbqt --ligand B.pdbqt \
  --center_x <cx> --center_y <cy> --center_z <cz> \
  --size_x <s> --size_y <s> --size_z <s> \
  --tether_reference ref.txt --tether_k 10 --tether_tol 0.5 \
  --seed <seed> --thread 8000 --opencl_binary_path . --out teth.pdbqt

# (d) untethered control (identical box/ligand/receptor/seed, no tether flags)
AutoDock-Vina-GPU-2-1-MED.exe \
  --receptor receptor.pdbqt --ligand B.pdbqt \
  --center_x <cx> --center_y <cy> --center_z <cz> \
  --size_x <s> --size_y <s> --size_z <s> \
  --seed <seed> --thread 8000 --opencl_binary_path . --out untet.pdbqt
```

`k=10`, `tol=0.5`, `thread=8000` fixed for the whole study (never tuned). Seeds used: 12345
(M4), 54321 & 99999 (M5), 11111 22222 33333 77777 (M6).

## 3. Scoring

```bash
# best pose = MODEL 1; strip H from BOTH sides; in-place symmetry-corrected heavy-atom RMSD
obabel <ref>.mol2 -O ref_h.mol2 -d
obabel best_pose.pdbqt -O pose_h.mol2 -d
obrms -f ref_h.mol2 pose_h.mol2            # last field = RMSD
```

- **`obrms` default is IN-PLACE** (no superposition) and symmetry-corrected — it reproduces the
  ssBind csv's own A–B RMSD exactly. Do **NOT** pass `-m` (that adds superposition and can mask a
  real failure on flexible/pseudo-symmetric ligands).
- **recover-B** (identical to the reference paper's Eq. 4 success criterion for the alternative
  mode): `RMSD_to_B < 1.0 Å  AND  RMSD_to_B < RMSD_to_A / 2`.
- The reference paper computes symmetry RMSD with **spyrmsd** (also in-place); obrms is a
  different implementation of the same idea. For a formal cross-tool comparison, re-score with
  spyrmsd; our internal comparisons all use obrms consistently.

## 4. Two gotchas that bite

1. **Movable-atom index ≠ Nth ATOM record.** Vina reorders movable atoms internally, so the
   `REMARK TETHER atom <i>` index is *not* the i-th ATOM line in the output PDBQT. To map a
   tethered index to an output record, match each reference coordinate against the **input**
   ligand (where the scaffold sits at ~0 Å from ref by construction), then apply that map to the
   docked pose. Assuming identity gives spurious "scaffold escaped" numbers.
2. **A and B are usually the same molecule.** 2D fingerprint similarity is uninformative; the real
   axis is the A–B *pose* RMSD (`AB_rmsd`). A pose can be scored against both A and B with the
   same atom graph.

## 4b. Benchmark placement scoring (M7)

To place Vina+tether next to the reference paper on its own terms:

```bash
# spyrmsd = the paper's RMSD tool (reuses the Meeko env's RDKit)
~/meekoenv/bin/pip install spyrmsd            # 0.9.0
```

- **Parity first.** On 2r3f/3upi/5si4/7t2g, spyrmsd (in-place, `minimize=False`, symmetry) equals
  obrms to **0.000 Å** for RMSD-to-A and -B. spyrmsd is then the reference for all placement numbers.
- **Loader gotcha.** Convert poses to **SDF** (`obabel pose.pdbqt -O x.sdf -d`), *not* mol2:
  obabel writes aromatic (`ar`) bonds in mol2 that trip RDKit's kekulizer on H-stripped docked
  poses. SDF carries explicit Kekulé bonds. A residual ~4% of modes still fail RDKit sanitization
  (over-valent N from geometric bond perception); for those the obrms value is used (identical to
  spyrmsd where both run, so this does not bias the rates).
- **Metric.** recover-B = their Eq. 4: `RMSD_to_B < 1.0 Å AND RMSD_to_B < RMSD_to_A / 2`.
- **Best-of-N.** The paper scores success as *any* of N sampled poses meeting Eq. 4 (N = 5 selected,
  or ~1000 all). We report **top-1**, **best-of-5** (matched to their small protocol), and
  best-of-9 (our `--num_modes` default). Our ≤9 modes come from one Vina-GPU run (thread 8000
  internally samples heavily, then clusters to ≤9 output modes) — analogous to their 5-pose batch.
- **Sampling caveat.** We do not reproduce their 1000-pose protocol; our single-run best-of-5 is
  therefore a *conservative* placement, not an inflated one.
- **Pairing.** Our **tethered** arm ≈ their **seeded** protocols (both start from a
  reference-informed pose); our **untethered** arm ≈ their **direct/de-novo** protocols.

## 4c. Statistical tests (M8)

All tests reuse the M7 per-mode spyrmsd scores; no new docking. `scipy` + `statsmodels` in the
Meeko env (`pip install statsmodels`). Seed for all bootstraps: 20260718; 10,000 resamples.

- **Success-rate CIs (placement, n=35):** 95% **Wilson score** interval for the binomial
  proportion (`statsmodels proportion_confint(method="wilson")`), cross-checked against a paired
  10k-**bootstrap** percentile CI (they agree to ≤2 points). Two arms' CIs are read as
  *overlap → indistinguishable*.
- **Paired significance (placement):** **McNemar exact** test on the 2×2 discordant table of
  (tethered recover-B) × (untethered recover-B) over the 35 systems, per depth. Reported as
  b (tether-only wins), c (untether-only wins), and the exact binomial p over b+c. Effect size =
  paired difference in success rate with a bootstrap 95% CI. McNemar is the correct test because
  the two arms are the *same* systems (paired binary outcomes), not two independent samples.
- **Variance (n=16):** per system, the std of the top-1 pose's RMSD-to-B across the 7 seeds, per
  arm. Paired **Wilcoxon signed-rank** test (tethered std vs untethered std), two- and one-sided.
  Effect = median-untethered-std / median-tethered-std with a bootstrap 95% CI on the ratio (paired
  system resample). Note: for the 4-system "neither" subset the minimum attainable one-sided
  Wilcoxon p is 0.0625, so a maximal effect there still cannot reach p<0.05 — significance comes
  from the pooled 16 and the 12 discriminating systems.
- **Power caveat:** n=35 (placement) and n=16×7 (variance) are small. The variance result is
  significant and paired; the placement advantage is a non-significant directional trend. A formal
  head-to-head with the paper's four tools requires their SI Section 4 per-complex success data.

## 5. Analysis scripts (in the job scratchpad, copied alongside)

`m5_features.py` (predictor features) · `m5_separation.py` (rule search + neither split) ·
`m6_variance.py` (7-seed variance) · `figures/make_variance_figure.py` (the figure) ·
`m6_tables.py` (these tables). Seeds and system lists are hard-coded at the top of each.
