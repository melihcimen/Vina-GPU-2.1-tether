#!/usr/bin/env python3
# M8: statistical hardening of placement (STEP 1-2) and variance (STEP 3). Analysis only.
import json, numpy as np
from scipy import stats
from statsmodels.stats.contingency_tables import mcnemar
from statsmodels.stats.proportion import proportion_confint

TMP="/home/melih/.claude/jobs/db59c8aa/tmp/m7_tmp"
scores=json.load(open(f"{TMP}/spyrmsd_scores.json"))
DOCKFAIL={"2zq2","3wax","4y71","7c92"}
runnable=[x for x in open("/home/melih/vinagpu_work/sweep/runnable.txt").read().split() if x not in DOCKFAIL]  # 35
SEED16=["3upi","5gsp","5si4","8b1n","3fvn","7t2g","2r3f","3sx4","4o1z","5sg1","8ea7","8zyo",
        "2p8s","8p77","7gd7","4b82"]
NEITHER4=["2p8s","8p77","7gd7","4b82"]; DISCR12=[x for x in SEED16 if x not in NEITHER4]
SEEDS=["12345","54321","99999","11111","22222","33333","77777"]
rng=np.random.default_rng(20260718)

def recB(a,b): return (b<1.0) and (b<a/2.0)
def bestofN(modes,N): return any(recB(m["rmsdA"],m["rmsdB"]) for m in modes[:N])
def outcomes(arm,N,seed="12345",ids=runnable):
    return np.array([1 if bestofN(scores[id][seed][arm],N) else 0 for id in ids])

def boot_ci_mean(x,B=10000):
    x=np.asarray(x); bs=[rng.choice(x,len(x),replace=True).mean() for _ in range(B)]
    return np.percentile(bs,[2.5,97.5])
def boot_ci_diff(a,b,B=10000):  # paired
    a=np.asarray(a); b=np.asarray(b); d=a-b; n=len(d)
    bs=[d[rng.integers(0,n,n)].mean() for _ in range(B)]
    return np.percentile(bs,[2.5,97.5])

print("="*82); print("STEP 1 — success rates with 95% CIs (35 systems, seed 12345)"); print("="*82)
print("%-6s %-8s | %5s | %-18s | %-18s" % ("depth","arm","rate","Wilson 95% CI","bootstrap 95% CI"))
print("-"*82)
DEPTHS=[("top-1",1),("best-of-5",5),("best-of-9",9)]
rate_ci={}
for dl,N in DEPTHS:
    for arm in ("t","u"):
        o=outcomes(arm,N); k=o.sum(); n=len(o); r=k/n
        wl,wh=proportion_confint(k,n,method="wilson")
        bl,bh=boot_ci_mean(o)
        rate_ci[(dl,arm)]=(r,(wl,wh),(bl,bh))
        print("%-6s %-8s | %4.0f%% | [%4.0f, %4.0f]%%       | [%4.0f, %4.0f]%%" % (
            dl,"teth" if arm=="t" else "untet",100*r,100*wl,100*wh,100*bl,100*bh))
    # overlap verdict
    (rt,(wtl,wth),_),(ru,(wul,wuh),_)=rate_ci[(dl,"t")],rate_ci[(dl,"u")]
    overlap = not (wtl>wuh or wul>wth)
    print("   -> tethered vs untethered Wilson CIs %s\n" % ("OVERLAP (indistinguishable)" if overlap else "DISJOINT"))

print("="*82); print("STEP 2 — paired McNemar (tethered vs untethered), 35 systems, seed 12345"); print("="*82)
for dl,N in DEPTHS:
    t=outcomes("t",N); u=outcomes("u",N)
    b=int(((t==1)&(u==0)).sum())   # tether-only win
    c=int(((u==1)&(t==0)).sum())   # untether-only win
    both=int(((t==1)&(u==1)).sum()); neither=int(((t==0)&(u==0)).sum())
    res=mcnemar([[both,b],[c,neither]], exact=True)   # table layout arbitrary; exact uses b,c
    diff=t.mean()-u.mean(); dl_,dh_=boot_ci_diff(t,u)
    sig = res.pvalue<0.05
    verdict=("SIGNIFICANT improvement" if sig and diff>0 else
             "SIGNIFICANT (favours untethered)" if sig and diff<0 else
             "trend (not significant)" if b!=c else "indistinguishable")
    print("%-9s: b(tether-only)=%d  c(untether-only)=%d  both=%d  neither=%d" % (dl,b,c,both,neither))
    print("           McNemar exact p=%.4f | paired diff=%+.1f%% [%.1f, %.1f]%% | -> %s" % (
        res.pvalue,100*diff,100*dl_,100*dh_,verdict))
print()

print("="*82); print("STEP 3 — variance hardening (16 systems x 7 seeds)"); print("="*82)
def best_rmsdB(modes): return min(m["rmsdB"] for m in modes)   # best-pose-to-B = min over modes? use top-1?
# NB: "best-pose RMSD-to-B" in M6 = the top-1 (rank-1) pose's RMSD-to-B. Keep that definition.
def top1_rmsdB(arm,id,seed): return scores[id][seed][arm][0]["rmsdB"]
def per_system_std(arm,ids):
    out={}
    for id in ids:
        v=[top1_rmsdB(arm,id,s) for s in SEEDS]
        out[id]=(np.std(v,ddof=0), max(v)-min(v))
    return out
tstd=per_system_std("t",SEED16); ustd=per_system_std("u",SEED16)
tvals=np.array([tstd[i][0] for i in SEED16]); uvals=np.array([ustd[i][0] for i in SEED16])
# Wilcoxon signed-rank (paired), one-sided tethered<untethered
W,p_two=stats.wilcoxon(tvals,uvals)
W1,p_one=stats.wilcoxon(tvals,uvals,alternative="less")
medt,medu=np.median(tvals),np.median(uvals); ratio=medu/medt
# bootstrap CI on the median ratio (paired resample of systems)
def boot_ratio(tv,uv,B=10000):
    n=len(tv); out=[]
    for _ in range(B):
        idx=rng.integers(0,n,n)
        mt=np.median(tv[idx]); mu=np.median(uv[idx])
        if mt>0: out.append(mu/mt)
    return np.percentile(out,[2.5,97.5])
rlo,rhi=boot_ratio(tvals,uvals)
print("per-system best-pose(top-1) RMSD-to-B std across 7 seeds:")
print("  median tethered std = %.3f A ; median untethered std = %.3f A ; ratio = %.1fx [%.1f, %.1f]" % (
    medt,medu,ratio,rlo,rhi))
print("  Wilcoxon signed-rank (paired, n=16): W=%.1f  two-sided p=%.5f  one-sided(teth<untet) p=%.5f" % (W,p_two,p_one))
print()
# general vs discriminating split
for label,ids in [("DISCRIMINATING (12)",DISCR12),("NEITHER (4)",NEITHER4)]:
    tv=np.array([tstd[i][0] for i in ids]); uv=np.array([ustd[i][0] for i in ids])
    mt,mu=np.median(tv),np.median(uv)
    try:
        w,pp=stats.wilcoxon(tv,uv,alternative="less"); ptxt="p=%.4f"%pp
    except Exception as e: ptxt="(n too small / ties)"
    print("  %-20s median std teth %.3f vs untet %.3f (ratio %.0fx)  Wilcoxon %s" % (label,mt,mu,mu/mt if mt else 0,ptxt))
print()
# rate stability across seeds (top-1) on the 16
print("STEP 3c — top-1 success rate per seed over the 16 systems:")
for arm,nm in (("t","tethered"),("u","untethered")):
    rr=[]
    for s in SEEDS:
        o=np.array([1 if recB(scores[id][s][arm][0]["rmsdA"],scores[id][s][arm][0]["rmsdB"]) else 0 for id in SEED16])
        rr.append(100*o.mean())
    print("  %-11s per-seed rate: %s  mean %.1f%% range [%.0f,%.0f] std %.2f" % (
        nm,[round(x) for x in rr],np.mean(rr),min(rr),max(rr),np.std(rr)))

json.dump({"rate_ci":{f"{d}|{a}":[rate_ci[(d,a)][0],list(rate_ci[(d,a)][1]),list(rate_ci[(d,a)][2])]
                      for d,_ in DEPTHS for a in ("t","u")}},
          open(f"{TMP}/m8_stats.json","w"), default=float)
