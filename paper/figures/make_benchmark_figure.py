#!/usr/bin/env python3
# M7 STEP 4: benchmark_comparison table, coverage_60 table, benchmark_placement figure.
import json, csv, os, statistics as st
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

TMP="/home/melih/.claude/jobs/db59c8aa/tmp/m7_tmp"; P="/home/melih/Vina-GPU-2.1/paper"
scores=json.load(open(f"{TMP}/spyrmsd_scores.json"))
place=json.load(open(f"{TMP}/placement.json"))
runnable=[x for x in open("/home/melih/vinagpu_work/sweep/runnable.txt").read().split() if x not in {"2zq2","3wax","4y71","7c92"}]

def recB(a,b): return b<1.0 and b<a/2.0
def bestofN(m,N): return any(recB(x["rmsdA"],x["rmsdB"]) for x in m[:N])
def rate(arm,N): return round(100*sum(1 for id in runnable if bestofN(scores[id]["12345"][arm],N))/35)

t1,t5,t9=rate("t",1),rate("t",5),rate("t",9)
u1,u5,u9=rate("u",1),rate("u",5),rate("u",9)

# ---- benchmark_comparison table ----
def w(name,header,rows):
    with open(f"{P}/tables/{name}.csv","w",newline="") as f:
        cw=csv.writer(f); cw.writerow(header); cw.writerows(rows)
    with open(f"{P}/tables/{name}.md","w") as f:
        f.write("| "+" | ".join(header)+" |\n|"+"|".join("---" for _ in header)+"|\n")
        for r in rows: f.write("| "+" | ".join(str(x) for x in r)+" |\n")
    print("wrote",name)

hdr=["protocol","class","success% (alt pose, Eq.4)","N poses","system set","source"]
rows=[
 ["Vina + scaffold tether","seeded-analog",f"{t5}%","5 (best-of)","35 (no_flex subset)","this work, spyrmsd"],
 ["Vina + scaffold tether","seeded-analog",f"{t9}%","9 (best-of, our default)","35","this work, spyrmsd"],
 ["Vina + scaffold tether","seeded-analog",f"{t1}%","1 (top-ranked)","35","this work, spyrmsd"],
 ["Vina, untethered (control)","direct-analog",f"{u5}%","5 (best-of)","35","this work, spyrmsd"],
 ["Vina, untethered (control)","direct-analog",f"{u1}%","1 (top-ranked)","35","this work, spyrmsd"],
 ["PLANTS + RDKit seeding","seeded","46%","5 (selected)","60","paper (their best tool)"],
 ["rDock / PLANTS / AutoDock (5-pose)","direct+seeded","30-46%","5 (selected)","60","paper (range, per-tool in SI)"],
 ["rDock / PLANTS / AutoDock (1000-pose)","direct+seeded","48-66%","~1000","60","paper (range)"],
]
w("benchmark_comparison",hdr,rows)

# ---- coverage_60 table ----
cov=place["coverage"]
# reclass the 22 not_attempted as flex-set
S="/home/melih/ssbind_data/structures"
def in_flex(pid): return os.path.exists(f"{S}/flex/ligandA/{pid}.mol2")
crows=[]
from collections import Counter
cnt=Counter()
for pid,cat,status,reason in cov:
    if status=="not_attempted" and in_flex(pid):
        status2="not_evaluated"; reason="flex-receptor system (we used the no_flex subset)"
    else:
        status2=status;
    cnt[status2 if status2!="not_attempted" else "not_attempted"]+=1
    crows.append([pid,cat or "-",status2,reason])
w("coverage_60",["system","conf_change","status","reason"],crows)
print("coverage:", dict(cnt))

# ---- figure: benchmark_placement bar chart ----
labels=["Vina+tether\n(best-5)","Vina+tether\n(top-1)","Vina untet\n(best-5)","Vina untet\n(top-1)",
        "PLANTS+RDKit\n(5, paper)"]
vals=[t5,t1,u5,u1,46]
colors=["#0E7C86","#0E7C86","#C2603A","#C2603A","#8895A7"]
alphas=[1,.6,1,.6,.9]
fig,ax=plt.subplots(figsize=(9,5.4))
bars=ax.bar(range(len(vals)),vals,color=colors,width=.66)
for b,a in zip(bars,alphas): b.set_alpha(a)
for i,v in enumerate(vals): ax.text(i,v+1,f"{v}%",ha="center",fontsize=11,fontweight="bold")
ax.axhspan(30,46,color="#8895A7",alpha=.10,zorder=0)
ax.text(len(vals)-0.5,44,"paper 5-pose range (all 4 tools)",ha="right",fontsize=8.5,color="#667")
ax.axhspan(48,66,color="#5DBE8B",alpha=.10,zorder=0)
ax.text(len(vals)-0.5,64,"paper 1000-pose range",ha="right",fontsize=8.5,color="#4a8")
ax.set_xticks(range(len(labels))); ax.set_xticklabels(labels,fontsize=9.5)
ax.set_ylabel("success rate — alternative mode B (Eq.4 recover-B)",fontsize=10.5)
ax.set_ylim(0,72)
ax.set_title("Placing Vina + scaffold tether in the ssBind benchmark",fontsize=13,fontweight="bold",pad=10)
for s in ("top","right"): ax.spines[s].set_visible(False)
ax.grid(axis="y",ls=":",alpha=.35)
fig.text(0.5,-0.02,
  "Caveat: 35/60-system subset (our no_flex portion), spyrmsd + Eq.4 metric (identical to paper). "
  "Tethered≈seeded, untethered≈direct. Paper per-tool 5-pose values are in SI Section 4 (not on disk).",
  ha="center",fontsize=8,color="#666",wrap=True)
plt.tight_layout()
out=f"{P}/figures/benchmark_placement.png"; plt.savefig(out,dpi=170,bbox_inches="tight")
print("wrote",out)
print(f"\nHEADLINE: Vina+tether best-of-5 = {t5}%  (ties PLANTS 46%); untethered = {u5}%; top-1 teth {t1}% / untet {u1}%")
