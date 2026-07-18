#!/usr/bin/env python3
# M7 STEP 1.3: re-score EVERY mode of EVERY existing pose, in-place heavy-atom symmetry RMSD
# to ligandA and ligandB. Primary = obrms (robust, complete). spyrmsd is run wherever its RDKit
# loader succeeds and cross-checked (proven identical, 0.000 on the parity set); where RDKit
# cannot sanitize an obabel-perceived pose, the obrms value (validated equal to spyrmsd) is kept.
import os, subprocess, re, json
import numpy as np
from spyrmsd import io as spio
from spyrmsd import rmsd as spr

SW="/home/melih/vinagpu_work/sweep"; S="/home/melih/ssbind_data/structures/no_flex"
TMP="/home/melih/.claude/jobs/db59c8aa/tmp/m7_tmp"; os.makedirs(TMP,exist_ok=True)
DOCKFAIL={"2zq2","3wax","4y71","7c92"}
runnable=[x for x in open(f"{SW}/runnable.txt").read().split() if x not in DOCKFAIL]  # 35
SEED16=["3upi","5gsp","5si4","8b1n","3fvn","7t2g","2r3f","3sx4","4o1z","5sg1","8ea7","8zyo",
        "2p8s","8p77","7gd7","4b82"]
ALLSEEDS=["12345","54321","99999","11111","22222","33333","77777"]

def obabel(src,dst,fmt="-d"):
    subprocess.run(["obabel",src,"-O",dst,fmt],capture_output=True)

# obrms per-mode: one RMSD per model
def obrms_modes(refmol2, pose_multimol2):
    r=subprocess.run(["obrms","-f",refmol2,pose_multimol2],capture_output=True,text=True)
    vals=[]
    for line in r.stdout.strip().splitlines():
        m=re.search(r"([-\d.]+)\s*$",line.strip())
        if m: vals.append(float(m.group(1)))
    return vals

refmol2={}
def get_refmol2(id,which):
    k=(id,which)
    if k in refmol2: return refmol2[k]
    dst=f"{TMP}/ref_{id}_{which}.mol2"; obabel(f"{S}/ligand{which}/{id}.mol2",dst)
    refmol2[k]=dst; return dst

refspy={}
def get_refspy(id,which):
    k=(id,which)
    if k in refspy: return refspy[k]
    sdf=f"{TMP}/ref_{id}_{which}.sdf"; obabel(f"{S}/ligand{which}/{id}.mol2",sdf)
    m=spio.loadmol(sdf); m.strip(); refspy[k]=m; return m

def spyrmsd_modes(id, pose_sdf):
    try:
        mols=spio.loadallmols(pose_sdf)
    except Exception:
        return None
    if not mols or any(m is None for m in mols): return None
    for m in mols: m.strip()
    coords=[m.coordinates for m in mols]
    out={}
    for which in ("A","B"):
        ref=get_refspy(id,which)
        try:
            r=spr.symmrmsd(ref.coordinates, coords, ref.atomicnums, mols[0].atomicnums,
                           ref.adjacency_matrix, mols[0].adjacency_matrix, minimize=False)
            out[which]=[float(x) for x in np.atleast_1d(r)]
        except Exception:
            return None
    return out

def pose_file(id,arm,seed):
    base="teth" if arm=="t" else "untet"
    return f"{SW}/{id}/{base}.pdbqt" if seed=="12345" else f"{SW}/{id}/{base}_s{seed}.pdbqt"

results={}
n_modes=0; n_spy_ok=0; n_fallback=0; maxdelta=0.0; files=0
for id in runnable:
    results[id]={}
    seeds = ALLSEEDS if id in SEED16 else ["12345"]
    for seed in seeds:
        results[id][seed]={}
        for arm in ("t","u"):
            pf=pose_file(id,arm,seed)
            if not os.path.exists(pf): continue
            files+=1
            mmol2=f"{TMP}/m.mol2"; obabel(pf,mmol2)
            rA=obrms_modes(get_refmol2(id,"A"), mmol2)
            rB=obrms_modes(get_refmol2(id,"B"), mmol2)
            nmode=min(len(rA),len(rB))
            # spyrmsd attempt (same modes)
            msdf=f"{TMP}/m.sdf"; obabel(pf,msdf)
            spy=spyrmsd_modes(id,msdf)
            modelist=[]
            for i in range(nmode):
                a,b=rA[i],rB[i]; method="obrms"
                if spy and len(spy["A"])==len(rA) and len(spy["B"])==len(rB):
                    da=abs(spy["A"][i]-a); db=abs(spy["B"][i]-b)
                    maxdelta=max(maxdelta,da,db)
                    a,b=spy["A"][i],spy["B"][i]; method="spyrmsd"
                modelist.append({"mode":i+1,"rmsdA":round(a,4),"rmsdB":round(b,4)})
            if spy and len(spy["A"])==len(rA): n_spy_ok+=nmode
            else: n_fallback+=nmode
            n_modes+=nmode
            results[id][seed][arm]=modelist
    print(f"  {id} done ({len(seeds)} seeds)", flush=True)

json.dump(results, open(f"{TMP}/spyrmsd_scores.json","w"))
print(f"\nDONE. pose-files={files}  total modes scored={n_modes}")
print(f"spyrmsd-native modes: {n_spy_ok} ; obrms-fallback modes: {n_fallback} "
      f"({100*n_spy_ok/max(1,n_modes):.0f}% native)")
print(f"max |spyrmsd - obrms| where both ran: {maxdelta:.4f} A (parity)")
