#!/usr/bin/env python3
# M5 STEP 1: predictor features for the 35 runnable ssBind systems (analysis only).
import os, math, subprocess, re, sys

SW = "/home/melih/vinagpu_work/sweep"
S  = "/home/melih/ssbind_data/structures/no_flex"
TMP= "/home/melih/.claude/jobs/db59c8aa/tmp/m5_tmp"; os.makedirs(TMP, exist_ok=True)

# quadrant labels from M4 (seed 12345)
RESCUE   = ["3upi","5gsp","5si4","8b1n"]
HURT     = ["3fvn","7t2g"]
NONDISC  = ["2r3f","3sx4","4o1z","5sg1","8ea7","8zyo"]
def quad(id):
    if id in RESCUE: return "rescue"
    if id in HURT: return "hurt"
    if id in NONDISC: return "nondisc"
    return "neither"

# the 35 that docked both arms = runnable minus 4 dock-failures
DOCK_FAIL = {"2zq2","3wax","4y71","7c92"}
runnable = [x for x in open(f"{SW}/runnable.txt").read().split() if x not in DOCK_FAIL]

# prep_rmsd + scaffold heavy count from prepare recon
prep = {}
for l in open(f"{SW}/prepare_recon.txt"):
    p = l.split()
    if len(p) >= 4 and p[3] == "OK":
        prep[p[0]] = (int(p[1]), float(p[2]))   # (scaf_heavy, prep_rmsd)

def read_atoms_pdbqt(fn):
    out=[]; inm=False
    for line in open(fn):
        if line.startswith("MODEL"):
            inm=(int(line.split()[1])==1); continue
        if line.startswith("ENDMDL"):
            if inm: break
            continue
        if line.startswith(("ATOM","HETATM")) and inm:
            out.append((float(line[30:38]),float(line[38:46]),float(line[46:54])))
    if not out:  # single-model file
        out=[(float(l[30:38]),float(l[38:46]),float(l[46:54]))
             for l in open(fn) if l.startswith(("ATOM","HETATM"))]
    return out

def tether_refs(teth):
    refs={}; tol=None
    for line in open(teth):
        if line.startswith("REMARK TETHER atom"):
            p=line.split(); refs[int(p[3])]=(float(p[5]),float(p[6]),float(p[7])); tol=float(p[9])
        if line.startswith("MODEL") and int(line.split()[1])>1: break
    return refs, tol

def index_to_record_map(refs, input_pdbqt):
    """internal tether index -> output record, via the INPUT (scaffold ~= ref there)."""
    inp = read_atoms_pdbqt(input_pdbqt)
    mp={}; used=set()
    for idx in refs:
        cand = sorted((math.dist(inp[j],refs[idx]),j) for j in range(len(inp)) if j not in used)
        if not cand or cand[0][0] > 0.35: return None
        d,j=cand[0]; mp[idx]=j; used.add(j)
    return mp

def scaf_disp(pose_pdbqt, refs, mp):
    pose = read_atoms_pdbqt(pose_pdbqt)
    ds=[math.dist(pose[mp[i]], refs[i]) for i in refs]
    return math.sqrt(sum(d*d for d in ds)/len(ds)), max(ds)

def heavy_count_mol2(fn):
    n=0; inatom=False
    for l in open(fn):
        if l.startswith("@<TRIPOS>ATOM"): inatom=True; continue
        if l.startswith("@<TRIPOS>") and inatom: break
        if inatom:
            p=l.split()
            if len(p)>=6:
                el=p[5].split(".")[0]
                if el.upper()!="H": n+=1
    return n

def ab_rmsd(id):
    a=f"{TMP}/a.mol2"; b=f"{TMP}/b.mol2"
    subprocess.run(["obabel",f"{S}/ligandA/{id}.mol2","-O",a,"-d"],capture_output=True)
    subprocess.run(["obabel",f"{S}/ligandB/{id}.mol2","-O",b,"-d"],capture_output=True)
    r=subprocess.run(["obrms","-f",a,b],capture_output=True,text=True)
    m=re.search(r"([-\d.]+)\s*$", r.stdout.strip())
    return float(m.group(1)) if m else None

def scaf_rotb(id):
    """rotatable bonds INSIDE the scaffold fragment (tether mol2): single, acyclic,
       both endpoints non-terminal heavy atoms. Manual + RDKit ring perception, robust
       to unsanitizable fragments."""
    from rdkit import Chem
    m = Chem.MolFromMol2File(f"{S}/tether/{id}.mol2", sanitize=False, removeHs=True)
    if m is None: return None
    try: Chem.GetSymmSSSR(m)          # ring perception without full sanitize
    except Exception: pass
    # heavy-neighbor degree
    def heavy_deg(a): return sum(1 for nb in a.GetNeighbors() if nb.GetAtomicNum()>1)
    n=0
    for b in m.GetBonds():
        if b.GetBondType()!=Chem.BondType.SINGLE: continue
        if b.IsInRing(): continue
        a1,a2=b.GetBeginAtom(),b.GetEndAtom()
        if a1.GetAtomicNum()<=1 or a2.GetAtomicNum()<=1: continue
        if heavy_deg(a1)<2 or heavy_deg(a2)<2: continue   # skip terminal / cut-point bonds
        n+=1
    return n

rows=[]
for id in runnable:
    d=f"{SW}/{id}"
    refs,tol = tether_refs(f"{d}/teth.pdbqt")
    mp = index_to_record_map(refs, f"{d}/B.pdbqt")
    usd,_ = scaf_disp(f"{d}/untet.pdbqt", refs, mp) if mp else (None,None)
    tsd,_ = scaf_disp(f"{d}/teth.pdbqt",  refs, mp) if mp else (None,None)  # tethered scaffold-held (for STEP 3)
    scaf_heavy, prmsd = prep.get(id,(len(refs),None))
    ligB_heavy = heavy_count_mol2(f"{S}/ligandB/{id}.mol2")
    rows.append({
        "id":id, "quad":quad(id),
        "AB_rmsd": ab_rmsd(id),
        "scaf_frac": scaf_heavy/ligB_heavy if ligB_heavy else None,
        "scaf_rotb": scaf_rotb(id),
        "prep_rmsd": prmsd,
        "untet_scaf_disp": usd,
        "teth_scaf_held": tsd,
        "ntether": len(refs), "tol": tol,
    })

# emit TSV + pretty table
import json
json.dump(rows, open(f"{TMP}/features.json","w"), indent=1)

order={"rescue":0,"hurt":1,"nondisc":2,"neither":3}
rows.sort(key=lambda r:(order[r["quad"]], -(r["untet_scaf_disp"] or 0)))
def f(x,p=2):
    return f"{x:.{p}f}" if isinstance(x,(int,float)) and x is not None else "  -"
print("%-6s %-8s %6s %6s %5s %6s %8s %8s" % ("id","quad","AB","scafFr","rotb","prep","untScaf","tethHeld"))
print("-"*62)
for r in rows:
    print("%-6s %-8s %6s %6s %5s %6s %8s %8s" % (
        r["id"], r["quad"], f(r["AB_rmsd"]), f(r["scaf_frac"]),
        f(r["scaf_rotb"],0), f(r["prep_rmsd"],3), f(r["untet_scaf_disp"]), f(r["teth_scaf_held"])))
print(f"\n{len(rows)} systems")
