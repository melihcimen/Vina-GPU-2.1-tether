#!/usr/bin/env python3
# M8 STEP 5: stats table + error-bar figures. Analysis + rendering only.
import json, csv, numpy as np
from scipy import stats
from statsmodels.stats.contingency_tables import mcnemar
from statsmodels.stats.proportion import proportion_confint
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

TMP="$HOME/.claude/jobs/db59c8aa/tmp/m7_tmp"; P="$HOME/Vina-GPU-2.1/paper"
scores=json.load(open(f"{TMP}/spyrmsd_scores.json"))
DOCKFAIL={"2zq2","3wax","4y71","7c92"}
runnable=[x for x in open("$HOME/vinagpu_work/sweep/runnable.txt").read().split() if x not in DOCKFAIL]
SEED16=["3upi","5gsp","5si4","8b1n","3fvn","7t2g","2r3f","3sx4","4o1z","5sg1","8ea7","8zyo","2p8s","8p77","7gd7","4b82"]
SEEDS=["12345","54321","99999","11111","22222","33333","77777"]
rng=np.random.default_rng(20260718)
def recB(a,b): return b<1.0 and b<a/2.0
def bestofN(m,N): return any(recB(x["rmsdA"],x["rmsdB"]) for x in m[:N])
def outcomes(arm,N): return np.array([1 if bestofN(scores[id]["12345"][arm],N) else 0 for id in runnable])
def boot_diff(a,b,B=10000):
    d=a-b; n=len(d); return np.percentile([d[rng.integers(0,n,n)].mean() for _ in range(B)],[2.5,97.5])

DEPTHS=[("top-1",1),("best-of-5",5),("best-of-9",9)]
rateinfo={}
strows=[]
for dl,N in DEPTHS:
    t=outcomes("t",N); u=outcomes("u",N)
    rt,ru=t.mean(),u.mean()
    wtl,wth=proportion_confint(t.sum(),len(t),method="wilson")
    wul,wuh=proportion_confint(u.sum(),len(u),method="wilson")
    b=int(((t==1)&(u==0)).sum()); c=int(((u==1)&(t==0)).sum())
    both=int(((t==1)&(u==1)).sum()); neither=int(((t==0)&(u==0)).sum())
    pmc=mcnemar([[both,b],[c,neither]],exact=True).pvalue
    dl_,dh_=boot_diff(t,u)
    overlap = not (wtl>wuh or wul>wth)
    rateinfo[dl]=dict(rt=rt,ru=ru,wt=(wtl,wth),wu=(wul,wuh))
    strows.append([dl, f"{100*rt:.0f}%", f"[{100*wtl:.0f},{100*wth:.0f}]", f"{100*ru:.0f}%",
                   f"[{100*wul:.0f},{100*wuh:.0f}]", "overlap" if overlap else "disjoint",
                   f"{b}/{c}", f"{pmc:.3f}", f"{100*(rt-ru):+.0f}% [{100*dl_:.0f},{100*dh_:.0f}]",
                   "trend, ns" if pmc>=0.05 else "significant"])

# variance stats
def top1B(arm,id,s): return scores[id][s][arm][0]["rmsdB"]
tvals=np.array([np.std([top1B("t",id,s) for s in SEEDS]) for id in SEED16])
uvals=np.array([np.std([top1B("u",id,s) for s in SEEDS]) for id in SEED16])
W,p2=stats.wilcoxon(tvals,uvals); _,p1=stats.wilcoxon(tvals,uvals,alternative="less")
medt,medu=np.median(tvals),np.median(uvals); ratio=medu/medt
rr=[]
for _ in range(10000):
    idx=rng.integers(0,16,16); mt=np.median(tvals[idx])
    if mt>0: rr.append(np.median(uvals[idx])/mt)
rlo,rhi=np.percentile(rr,[2.5,97.5])

# ---- stats table ----
with open(f"{P}/tables/stats_hardening.csv","w",newline="") as f:
    cw=csv.writer(f, lineterminator='\n')
    cw.writerow(["PLACEMENT (35 systems, seed 12345, spyrmsd, Eq.4)"])
    cw.writerow(["depth","teth_rate","teth_95CI","untet_rate","untet_95CI","CI_verdict",
                 "McNemar_b/c","McNemar_exact_p","paired_diff_95CI","verdict"])
    for r in strows: cw.writerow(r)
    cw.writerow([])
    cw.writerow(["VARIANCE (16 systems x 7 seeds, top-1 RMSD-to-B std)"])
    cw.writerow(["median_teth_std_A","median_untet_std_A","ratio","ratio_95CI",
                 "Wilcoxon_W","two_sided_p","one_sided_p"])
    cw.writerow([f"{medt:.3f}",f"{medu:.3f}",f"{ratio:.1f}x",f"[{rlo:.1f},{rhi:.1f}]",
                 f"{W:.0f}",f"{p2:.4f}",f"{p1:.5f}"])
with open(f"{P}/tables/stats_hardening.md","w") as f:
    f.write("### Placement — rates, CIs, paired McNemar (35 systems, seed 12345)\n\n")
    f.write("| depth | tethered | 95% CI | untethered | 95% CI | CIs | McNemar b/c | exact p | paired diff [95% CI] | verdict |\n")
    f.write("|"+"---|"*10+"\n")
    for r in strows: f.write("| "+" | ".join(r)+" |\n")
    f.write("\n### Variance — paired Wilcoxon (16 systems × 7 seeds, top-1 RMSD-to-B std)\n\n")
    f.write("| median teth std | median untet std | ratio | ratio 95% CI | Wilcoxon W | two-sided p | one-sided p |\n")
    f.write("|---|---|---|---|---|---|---|\n")
    f.write(f"| {medt:.3f} A | {medu:.3f} A | {ratio:.1f}× | [{rlo:.1f}, {rhi:.1f}] | {W:.0f} | {p2:.4f} | {p1:.5f} |\n")
print("wrote tables/stats_hardening.{csv,md}")

# ---- benchmark figure with error bars ----
TEAL="#0E7C86"; TERRA="#C2603A"; GREY="#8895A7"
labels=["Vina+tether\n(best-5)","Vina+tether\n(top-1)","Vina untet\n(best-5)","Vina untet\n(top-1)","PLANTS+RDKit\n(5, paper)"]
pts=[rateinfo["best-of-5"]["rt"],rateinfo["top-1"]["rt"],rateinfo["best-of-5"]["ru"],rateinfo["top-1"]["ru"],0.46]
cis=[rateinfo["best-of-5"]["wt"],rateinfo["top-1"]["wt"],rateinfo["best-of-5"]["wu"],rateinfo["top-1"]["wu"],None]
colors=[TEAL,TEAL,TERRA,TERRA,GREY]; alphas=[1,.6,1,.6,.9]
vals=[100*x for x in pts]
err=[[100*(p-ci[0]) if ci else 0 for p,ci in zip(pts,cis)],[100*(ci[1]-p) if ci else 0 for p,ci in zip(pts,cis)]]
fig,ax=plt.subplots(figsize=(9,5.6))
bars=ax.bar(range(5),vals,color=colors,width=.62,yerr=err,capsize=5,error_kw=dict(ecolor="#333",lw=1.2))
for b,a in zip(bars,alphas): b.set_alpha(a)
for i,v in enumerate(vals):
    off=err[1][i] if err[1][i] else 2
    ax.text(i,v+off+2,f"{v:.0f}%",ha="center",fontsize=11,fontweight="bold")
ax.axhspan(30,46,color=GREY,alpha=.10,zorder=0); ax.text(4.4,44,"paper 5-pose range",ha="right",fontsize=8.5,color="#667")
ax.axhspan(48,66,color="#5DBE8B",alpha=.10,zorder=0); ax.text(4.4,64,"paper 1000-pose range",ha="right",fontsize=8.5,color="#4a8")
ax.set_xticks(range(5)); ax.set_xticklabels(labels,fontsize=9.5)
ax.set_ylabel("success rate — alternative mode B (Eq.4)",fontsize=10.5); ax.set_ylim(0,75)
ax.set_title("Vina + tether is competitive with the paper's best 5-pose protocol",fontsize=12.5,fontweight="bold",pad=10)
for s in ("top","right"): ax.spines[s].set_visible(False)
ax.grid(axis="y",ls=":",alpha=.35)
fig.text(0.5,-0.03,
  "35/60-system subset (no_flex), spyrmsd + Eq.4 (identical to paper). Error bars = 95% Wilson CI. "
  "Tethered vs untethered CIs OVERLAP at every depth (paired McNemar p=0.51-0.69): a directional "
  "trend, NOT a significant difference at n=35. vs PLANTS: point estimates match; formal test needs SI Section 4.",
  ha="center",fontsize=7.6,color="#666",wrap=True)
plt.tight_layout(); plt.savefig(f"{P}/figures/benchmark_placement.png",dpi=170,bbox_inches="tight")
print("wrote figures/benchmark_placement.png (with CIs)")

# ---- variance figure annotation (reuse existing data, add stats box) ----
fd=json.load(open(f"{P}/figures/figure_data.json"))
seeds=fd["seeds"]; quad=fd["quad"]; data=fd["data"]
def spread(v): v=[x for x in v if x is not None]; return (max(v)-min(v)) if len(v)>1 else 0.0
ids=sorted(data.keys(), key=lambda i: spread(data[i]["u"]), reverse=True)
fig,ax=plt.subplots(figsize=(11,6.4))
for k,id in enumerate(ids):
    ut=[x for x in data[id]["u"] if x is not None]; te=[x for x in data[id]["t"] if x is not None]
    ax.plot([k-0.16]*len(ut),ut,"o",color=TERRA,ms=4.5,alpha=.55,zorder=2)
    ax.plot([k-0.16,k-0.16],[min(ut),max(ut)],"-",color=TERRA,lw=1,alpha=.5,zorder=1)
    ax.plot([k+0.16]*len(te),te,"o",color=TEAL,ms=4.5,alpha=.7,zorder=3)
    ax.plot([k+0.16,k+0.16],[min(te),max(te)],"-",color=TEAL,lw=1.4,alpha=.7,zorder=2)
ax.axhline(1.0,color="#888",ls="--",lw=.9,zorder=0)
ax.text(len(ids)-0.5,1.05,"recover-B threshold (1.0 A)",ha="right",va="bottom",fontsize=8.5,color="#555")
ax.set_xticks(range(len(ids))); ax.set_xticklabels([f"{i}\n({quad[i][:4]})" for i in ids],fontsize=8.5)
ax.set_ylabel("best-pose RMSD to alternative mode B (A)",fontsize=11)
ax.set_xlabel("system (ordered by untethered spread) — 7 seeds per arm",fontsize=10.5)
ax.set_title("Tethering collapses seed-to-seed variance in the docked pose",fontsize=13,fontweight="bold",pad=12)
ax.set_ylim(-0.3,max(3.5,ax.get_ylim()[1])); ax.grid(axis="y",ls=":",alpha=.35)
for s in ("top","right"): ax.spines[s].set_visible(False)
from matplotlib.lines import Line2D
leg=[Line2D([0],[0],marker="o",color=TERRA,lw=1,label=f"untethered (median std {medu:.2f} A)"),
     Line2D([0],[0],marker="o",color=TEAL,lw=1.4,label=f"tethered (median std {medt:.2f} A)")]
ax.legend(handles=leg,loc="upper left",frameon=False,fontsize=10)
ax.text(0.985,0.80,f"paired Wilcoxon (n=16)\nstd ratio {ratio:.1f}x  [{rlo:.1f}, {rhi:.1f}]\np = {p2:.4f}",
        transform=ax.transAxes,ha="right",va="top",fontsize=9.5,
        bbox=dict(boxstyle="round,pad=0.5",fc="#F0F4F3",ec="#0E7C86",lw=1))
plt.tight_layout(); plt.savefig(f"{P}/figures/variance_reduction.png",dpi=170)
print("wrote figures/variance_reduction.png (with Wilcoxon annotation)")
print(f"\nSUMMARY: variance p={p2:.4f} ratio {ratio:.1f}x[{rlo:.1f},{rhi:.1f}] | placement McNemar all ns, CIs overlap")
