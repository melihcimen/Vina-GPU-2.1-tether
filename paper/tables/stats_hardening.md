### Placement — rates, CIs, paired McNemar (35 systems, seed 12345)

| depth | tethered | 95% CI | untethered | 95% CI | CIs | McNemar b/c | exact p | paired diff [95% CI] | verdict |
|---|---|---|---|---|---|---|---|---|---|
| top-1 | 29% | [16,45] | 23% | [12,39] | overlap | 4/2 | 0.688 | +6% [-9,20] | trend, ns |
| best-of-5 | 46% | [30,62] | 37% | [23,54] | overlap | 6/3 | 0.508 | +9% [-9,26] | trend, ns |
| best-of-9 | 49% | [33,64] | 40% | [26,56] | overlap | 6/3 | 0.508 | +9% [-9,26] | trend, ns |

### Variance — paired Wilcoxon (16 systems × 7 seeds, top-1 RMSD-to-B std)

| median teth std | median untet std | ratio | ratio 95% CI | Wilcoxon W | two-sided p | one-sided p |
|---|---|---|---|---|---|---|
| 0.013 A | 0.131 A | 9.9× | [3.0, 27.7] | 10 | 0.0013 | 0.00066 |
