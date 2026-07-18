#!/usr/bin/env python3
# M7 STEP 2: coverage vs the paper's 60, and success rates (spyrmsd + Eq.4 recover-B),
# tethered vs untethered, top-1 and best-of-modes, with seed robustness.
import os, csv, json, statistics as st

SW="/home/melih/vinagpu_work/sweep"; S="/home/melih/ssbind_data/structures/no_flex"
TMP="/home/melih/.claude/jobs/db59c8aa/tmp/m7_tmp"
scores=json.load(open(f"{TMP}/spyrmsd_scores.json"))
DOCKFAIL={"2zq2":"Meeko CG0 macrocycle pseudo-atom (parser rejects)",
          "4y71":"Meeko CG0 macrocycle pseudo-atom (parser rejects)",
          "3wax":"Meeko boron 'B' atom type (parser rejects)",
          "7c92":"tether ambiguity guard (2 scaffold atoms 0.01 & 0.315 A from one ref)"}
MEEKO_FAIL={"3wc7":"RDKit rejects ligand (P valence 6 > permitted)"}
runnable=[x for x in open(f"{SW}/runnable.txt").read().split() if x not in DOCKFAIL]  # 35
SEED16=set(["3upi","5gsp","5si4","8b1n","3fvn","7t2g","2r3f","3sx4","4o1z","5sg1","8ea7","8zyo",
            "2p8s","8p77","7gd7","4b82"])

# ---------- STEP 2.1 coverage vs the paper's benchmark (structures.csv = their dataset) ----------
paper=[]
for row in csv.DictReader(open(f"{S}/../structures.csv")):
    pid=(row.get("PDB ID") or "").strip().lower()
    if pid: paper.append((pid,row.get("Category of conformational change","")))
paper_ids=[p for p,_ in paper]

def has(sub,id): return os.path.exists(f"{S}/{sub}/{id}.mol2") or os.path.exists(f"{S}/{sub}/{id}.pdb")
cov=[]
for pid,cat in paper:
    tether=os.path.exists(f"{S}/tether/{pid}.mol2")
    la=os.path.exists(f"{S}/ligandA/{pid}.mol2"); lb=os.path.exists(f"{S}/ligandB/{pid}.mol2")
    pa=os.path.exists(f"{S}/pdbA/{pid}.pdb")
    if pid in runnable: status,reason="ran_both",""
    elif pid in DOCKFAIL: status,reason="excluded",DOCKFAIL[pid]
    elif pid in MEEKO_FAIL: status,reason="excluded",MEEKO_FAIL[pid]
    elif not (tether and la and lb and pa): status,reason="not_attempted","missing "+",".join(
        [n for n,v in [("tether",tether),("ligandA",la),("ligandB",lb),("pdbA",pa)] if not v])
    else: status,reason="not_attempted","present but not in our run set"
    cov.append((pid,cat,status,reason))

from collections import Counter
sc=Counter(c[2] for c in cov)
print("="*74); print("STEP 2.1 — coverage vs the paper benchmark (structures.csv)"); print("="*74)
print(f"paper benchmark systems in structures.csv: {len(paper_ids)}")
print(f"  ran both arms (our evaluable subset): {sc['ran_both']}")
print(f"  excluded in our pipeline:             {sc['excluded']}")
print(f"  not attempted:                        {sc['not_attempted']}")
print("\nexcluded/not-attempted breakdown:")
for pid,cat,status,reason in cov:
    if status!="ran_both": print(f"  {pid:6s} {status:13s} {reason}")

# ---------- STEP 2.2/2.3 success rates ----------
def recB(a,b):
    return (b is not None and a is not None and b<1.0 and b<a/2.0)
def top1(modes): return recB(modes[0]["rmsdA"],modes[0]["rmsdB"]) if modes else False
def bestof(modes): return any(recB(m["rmsdA"],m["rmsdB"]) for m in modes)

def rate(ids, seed, arm, fn):
    hit=0; n=0
    for id in ids:
        m=scores.get(id,{}).get(seed,{}).get(arm)
        if m is None: continue
        n+=1; hit+= 1 if fn(m) else 0
    return hit,n

print("\n"+"="*74); print("STEP 2.2 — success rate (Eq.4 recover-B, spyrmsd), 35 systems, seed 12345"); print("="*74)
for label,fn in [("TOP-1 pose",top1),("BEST-OF-modes (<=9)",bestof)]:
    ht,nt=rate(runnable,"12345","t",fn); hu,nu=rate(runnable,"12345","u",fn)
    print(f"  {label:22s}  tethered {ht}/{nt} = {100*ht/nt:4.0f}%   untethered {hu}/{nu} = {100*hu/nu:4.0f}%")

print("\n"+"="*74); print("STEP 2.3 — seed robustness of the rate (16 systems, 7 seeds)"); print("="*74)
SEEDS=["12345","54321","99999","11111","22222","33333","77777"]
for label,fn in [("TOP-1",top1),("BEST-OF-modes",bestof)]:
    for arm,nm in (("t","tethered"),("u","untethered")):
        rates=[]
        for seed in SEEDS:
            h,n=rate(sorted(SEED16),seed,arm,fn)
            if n: rates.append(100*h/n)
        print(f"  {label:14s} {nm:11s}: mean {st.mean(rates):4.0f}%  range [{min(rates):.0f},{max(rates):.0f}]%  per-seed {[round(x) for x in rates]}")

# per-system table (seed 12345)
print("\n"+"="*74); print("per-system recover-B (seed 12345): 1=top-1, B=best-of-modes"); print("="*74)
print("%-6s | teth_top teth_best | untet_top untet_best" % "sys")
rows=[]
for id in sorted(runnable):
    mt=scores[id]["12345"].get("t"); mu=scores[id]["12345"].get("u")
    tt=top1(mt) if mt else None; tb=bestof(mt) if mt else None
    ut=top1(mu) if mu else None; ub=bestof(mu) if mu else None
    rows.append((id,tt,tb,ut,ub))
    print("%-6s |   %-6s %-8s |   %-7s %-6s" % (id, "Y" if tt else "n", "Y" if tb else "n",
                                                 "Y" if ut else "n", "Y" if ub else "n"))
json.dump({"coverage":cov,"persystem":rows}, open(f"{TMP}/placement.json","w"), default=str)
