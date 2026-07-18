#!/usr/bin/env python3
"""M6 variance-reduction figure: best-pose RMSD-to-B across 7 seeds, tethered vs
untethered, per system. Ordered by untethered spread so the collapse is visible.
Reads figure_data.json (16 systems x 2 arms x 7 seeds)."""
import json, os, statistics as st
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE=os.path.dirname(os.path.abspath(__file__))
DATA=os.environ.get("FIGDATA", f"{HERE}/figure_data.json")
d=json.load(open(DATA))
seeds=d["seeds"]; quad=d["quad"]; data=d["data"]

TETH="#0E7C86"; UNTET="#C2603A"   # teal vs terracotta
def spread(v):
    v=[x for x in v if x is not None]; return (max(v)-min(v)) if len(v)>1 else 0.0

ids=sorted(data.keys(), key=lambda i: spread(data[i]["u"]), reverse=True)  # widest untethered first
n=len(ids)

fig,ax=plt.subplots(figsize=(11,6.2))
for k,id in enumerate(ids):
    ut=[x for x in data[id]["u"] if x is not None]
    te=[x for x in data[id]["t"] if x is not None]
    # untethered spread bar
    ax.plot([k-0.16]*len(ut), ut, "o", color=UNTET, ms=4.5, alpha=.55, zorder=2)
    ax.plot([k-0.16,k-0.16],[min(ut),max(ut)], "-", color=UNTET, lw=1, alpha=.5, zorder=1)
    # tethered spread bar
    ax.plot([k+0.16]*len(te), te, "o", color=TETH, ms=4.5, alpha=.7, zorder=3)
    ax.plot([k+0.16,k+0.16],[min(te),max(te)], "-", color=TETH, lw=1.4, alpha=.7, zorder=2)

ax.axhline(1.0, color="#888", ls="--", lw=.9, zorder=0)
ax.text(n-0.5, 1.05, "recover-B threshold (1.0 A)", ha="right", va="bottom", fontsize=8.5, color="#555")

ax.set_xticks(range(n))
ax.set_xticklabels([f"{i}\n({quad[i][:4]})" for i in ids], fontsize=8.5)
ax.set_ylabel("best-pose RMSD to alternative mode B  (A)", fontsize=11)
ax.set_xlabel("system (ordered by untethered spread) — 7 seeds per arm", fontsize=10.5)
ax.set_title("Tethering collapses seed-to-seed variance in the docked pose",
             fontsize=13, fontweight="bold", pad=12)
ax.set_ylim(-0.3, max(3.5, ax.get_ylim()[1]))
ax.grid(axis="y", ls=":", alpha=.35)
for s in ("top","right"): ax.spines[s].set_visible(False)

mt=st.median([st.pstdev([x for x in data[i]['t'] if x is not None]) for i in ids])
mu=st.median([st.pstdev([x for x in data[i]['u'] if x is not None]) for i in ids])
leg=[Line2D([0],[0],marker="o",color=UNTET,lw=1,label=f"untethered (median std {mu:.2f} A)"),
     Line2D([0],[0],marker="o",color=TETH,lw=1.4,label=f"tethered (median std {mt:.2f} A)")]
ax.legend(handles=leg, loc="upper left", frameon=False, fontsize=10)

plt.tight_layout()
out=f"{HERE}/variance_reduction.png"
plt.savefig(out, dpi=170); print("wrote", out)
