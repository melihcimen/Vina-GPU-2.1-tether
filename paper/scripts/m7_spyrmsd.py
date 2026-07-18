#!/usr/bin/env python3
# M7 STEP 1: spyrmsd re-scoring lib + parity check vs obrms.
import os, subprocess, re, tempfile
import numpy as np
from spyrmsd import io as spio
from spyrmsd import rmsd as spr

SW="/home/melih/vinagpu_work/sweep"; S="/home/melih/ssbind_data/structures/no_flex"
TMP="/home/melih/.claude/jobs/db59c8aa/tmp/m7_tmp"; os.makedirs(TMP,exist_ok=True)

def obabel(src,dst,extra=("-d",)):
    subprocess.run(["obabel",src,"-O",dst,*extra],capture_output=True)

def obrms_rmsd(refmol2, pose_pdbqt):
    rh=f"{TMP}/or.mol2"; ph=f"{TMP}/op.mol2"
    obabel(refmol2,rh); obabel(pose_pdbqt,ph)
    r=subprocess.run(["obrms","-f",rh,ph],capture_output=True,text=True)
    m=re.search(r"([-\d.]+)\s*$",r.stdout.strip()); return float(m.group(1)) if m else None

# ---- spyrmsd: load heavy-atom SDF (H stripped) and compute in-place symmetry RMSD ----
# SDF (explicit Kekule bonds) is used, NOT mol2: obabel writes "ar" aromatic bonds in mol2
# which trip RDKit's kekulizer on H-stripped poses. SDF carries explicit single/double bonds.
def load_heavy(path, tag):
    dst=f"{TMP}/sp_{tag}.sdf"
    obabel(path,dst)                     # -d strips H, writes SDF
    mol=spio.loadmol(dst)
    if mol is None:
        raise RuntimeError(f"spyrmsd could not load {path} (via {dst})")
    mol.strip()                          # ensure no H remain
    return mol

def spyrmsd_rmsd(refmol2, pose_pdbqt, tagref, tagpose):
    ref=load_heavy(refmol2, tagref)
    pose=load_heavy(pose_pdbqt, tagpose)
    # in-place (minimize=False), symmetry-corrected
    return spr.symmrmsd(
        ref.coordinates, pose.coordinates,
        ref.atomicnums, pose.atomicnums,
        ref.adjacency_matrix, pose.adjacency_matrix,
        minimize=False)

def best_model(src,dst):
    out=[];inm=False
    for line in open(src):
        if line.startswith("MODEL"): inm=(int(line.split()[1])==1); continue
        if line.startswith("ENDMDL"):
            if inm: break
            continue
        if inm: out.append(line)
    if not out: out=[l for l in open(src) if l[:6] in ("ATOM  ","HETATM","REMARK","BRANCH","ROOT  ","TORSDO","ENDROO","ENDBRA")]
    open(dst,"w").writelines(out)

if __name__=="__main__":
    print("PARITY CHECK — spyrmsd vs obrms (in-place, heavy-atom, symmetry), seed 12345 best pose")
    print("="*78)
    print("%-6s %-6s | %8s %8s %7s | %8s %8s %7s" % (
        "sys","arm","obrmsA","spyA","dA","obrmsB","spyB","dB"))
    print("-"*78)
    maxd=0
    for id in ["2r3f","3upi","5si4","7t2g"]:
        for arm,fn in (("teth","teth.pdbqt"),("untet","untet.pdbqt")):
            src=f"{SW}/{id}/{fn}"; bp=f"{TMP}/{id}_{arm}_best.pdbqt"; best_model(src,bp)
            oA=obrms_rmsd(f"{S}/ligandA/{id}.mol2",bp); oB=obrms_rmsd(f"{S}/ligandB/{id}.mol2",bp)
            sA=spyrmsd_rmsd(f"{S}/ligandA/{id}.mol2",bp,f"{id}A",f"{id}{arm}pa")
            sB=spyrmsd_rmsd(f"{S}/ligandB/{id}.mol2",bp,f"{id}B",f"{id}{arm}pb")
            dA=abs(oA-sA); dB=abs(oB-sB); maxd=max(maxd,dA,dB)
            print("%-6s %-6s | %8.3f %8.3f %7.3f | %8.3f %8.3f %7.3f" % (id,arm,oA,sA,dA,oB,sB,dB))
    print(f"\nmax |obrms - spyrmsd| delta = {maxd:.3f} A")
    print("VERDICT:", "AGREE (<0.05) -> proceed with spyrmsd" if maxd<0.05
          else "DELTA >0.05 -> investigate symmetry handling; spyrmsd is the reference tool")
