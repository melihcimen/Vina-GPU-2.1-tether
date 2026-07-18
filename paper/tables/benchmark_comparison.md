| protocol | class | success% (alt pose, Eq.4) | N poses | system set | source |
|---|---|---|---|---|---|
| Vina + scaffold tether | seeded-analog | 46% | 5 (best-of) | 35 (no_flex subset) | this work, spyrmsd |
| Vina + scaffold tether | seeded-analog | 49% | 9 (best-of, our default) | 35 | this work, spyrmsd |
| Vina + scaffold tether | seeded-analog | 29% | 1 (top-ranked) | 35 | this work, spyrmsd |
| Vina, untethered (control) | direct-analog | 37% | 5 (best-of) | 35 | this work, spyrmsd |
| Vina, untethered (control) | direct-analog | 23% | 1 (top-ranked) | 35 | this work, spyrmsd |
| PLANTS + RDKit seeding | seeded | 46% | 5 (selected) | 60 | paper (their best tool) |
| rDock / PLANTS / AutoDock (5-pose) | direct+seeded | 30-46% | 5 (selected) | 60 | paper (range, per-tool in SI) |
| rDock / PLANTS / AutoDock (1000-pose) | direct+seeded | 48-66% | ~1000 | 60 | paper (range) |
