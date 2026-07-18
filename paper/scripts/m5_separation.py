#!/usr/bin/env python3
# M5 STEP 2 (separation) + STEP 3 (neither characterization). Analysis only.
import os, math, subprocess, re, json, statistics as st

SW="/home/melih/vinagpu_work/sweep"; S="/home/melih/ssbind_data/structures/no_flex"
TMP="/home/melih/.claude/jobs/db59c8aa/tmp/m5_tmp"; os.makedirs(TMP,exist_ok=True)
rows={r["id"]:r for r in json.load(open(f"{TMP}/features.json"))}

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

def obrms_heavy(refmol2, pose_pdbqt):
    ph=f"{TMP}/p.mol2"; rh=f"{TMP}/r.mol2"
    subprocess.run(["obabel",refmol2,"-O",rh,"-d"],capture_output=True)
    subprocess.run(["obabel",pose_pdbqt,"-O",ph,"-d"],capture_output=True)
    r=subprocess.run(["obrms","-f",rh,ph],capture_output=True,text=True)
    m=re.search(r"([-\d.]+)\s*$",r.stdout.strip())
    return float(m.group(1)) if m else None

# compute tA,tB,uA,uB for all 35
for id,r in rows.items():
    d=f"{SW}/{id}"
    bt=f"{d}/best_teth.pdbqt"; bu=f"{d}/best_untet.pdbqt"
    best_model(f"{d}/teth.pdbqt",bt); best_model(f"{d}/untet.pdbqt",bu)
    r["tA"]=obrms_heavy(f"{S}/ligandA/{id}.mol2",bt)
    r["tB"]=obrms_heavy(f"{S}/ligandB/{id}.mol2",bt)
    r["uA"]=obrms_heavy(f"{S}/ligandA/{id}.mol2",bu)
    r["uB"]=obrms_heavy(f"{S}/ligandB/{id}.mol2",bu)

json.dump(list(rows.values()), open(f"{TMP}/features_full.json","w"), indent=1)

# ---------------- STEP 2: per-feature per-quadrant ranges ----------------
FEATS=["AB_rmsd","scaf_frac","scaf_rotb","prep_rmsd","untet_scaf_disp"]
QORDER=["rescue","hurt","nondisc","neither"]
byq={q:[r for r in rows.values() if r["quad"]==q] for q in QORDER}

print("="*74)
print("STEP 2 — feature ranges per quadrant   [min / median / max]")
print("="*74)
for feat in FEATS:
    print(f"\n{feat}")
    for q in QORDER:
        vals=[r[feat] for r in byq[q] if r[feat] is not None]
        if vals:
            print("  %-8s n=%-2d  %6.2f / %6.2f / %6.2f" % (q,len(vals),min(vals),st.median(vals),max(vals)))

# ---------------- candidate rule: tether HELPS when untet_scaf_disp>X AND AB_rmsd<Y ----------------
print("\n" + "="*74)
print("STEP 2 — candidate rule: predict RESCUE if untet_scaf_disp > X AND AB_rmsd < Y")
print("="*74)
ids=list(rows.values())
best=None
for X in [i*0.1 for i in range(3,60)]:
    for Y in [i*0.25 for i in range(4,24)]:
        tp=fp=tn=fn=0
        for r in ids:
            if r["untet_scaf_disp"] is None or r["AB_rmsd"] is None: continue
            pred = (r["untet_scaf_disp"]>X) and (r["AB_rmsd"]<Y)
            act  = (r["quad"]=="rescue")
            if pred and act: tp+=1
            elif pred and not act: fp+=1
            elif not pred and not act: tn+=1
            else: fn+=1
        # score: maximize tp, then minimize fp
        prec = tp/(tp+fp) if (tp+fp) else 0
        rec  = tp/(tp+fn) if (tp+fn) else 0
        f1 = 2*prec*rec/(prec+rec) if (prec+rec) else 0
        if best is None or (f1,tp,-fp)>(best[0],best[1],-best[2]):
            best=(f1,tp,fp,tn,fn,X,Y,prec,rec)
f1,tp,fp,tn,fn,X,Y,prec,rec=best
print(f"best-F1 rule: untet_scaf_disp > {X:.1f} AND AB_rmsd < {Y:.2f}")
print(f"  confusion (rescue vs rest, n=35):  TP={tp}  FP={fp}  TN={tn}  FN={fn}")
print(f"  precision={prec:.2f}  recall={rec:.2f}  F1={f1:.2f}")
print("  systems predicted rescue:")
for r in ids:
    if r["untet_scaf_disp"] is not None and r["untet_scaf_disp"]>X and r["AB_rmsd"]<Y:
        mark="<-- actual rescue" if r["quad"]=="rescue" else f"(actually {r['quad']})"
        print("    %-6s untScaf=%5.2f AB=%4.2f  %s" % (r["id"],r["untet_scaf_disp"],r["AB_rmsd"],mark))

# ---------------- STEP 3: characterize NEITHER ----------------
print("\n" + "="*74)
print("STEP 3 — the 23 NEITHER systems: mechanical success vs wrong-target")
print("="*74)
print("held = teth scaffold-held <= 1.5*tol ; movedA = tethered pose closer to A than untethered")
neither=[r for r in rows.values() if r["quad"]=="neither"]
print("\n%-6s %7s %7s %6s %6s %6s %6s  %-5s %-6s" % ("id","tethHeld","untScaf","tA","uA","tB","uB","held","movedA"))
print("-"*72)
held_movedA=[]; held_notA=[]; notheld=[]
for r in sorted(neither,key=lambda r:r["id"]):
    tol=r["tol"] or 0.5
    held = r["teth_scaf_held"] is not None and r["teth_scaf_held"] <= 1.5*tol
    movedA = (r["tA"] is not None and r["uA"] is not None and r["tA"] < r["uA"] - 0.001)
    print("%-6s %7.2f %7.2f %6.2f %6.2f %6.2f %6.2f  %-5s %-6s" % (
        r["id"], r["teth_scaf_held"] or -1, r["untet_scaf_disp"] or -1,
        r["tA"] or -1, r["uA"] or -1, r["tB"] or -1, r["uB"] or -1,
        "yes" if held else "NO", "yes" if movedA else "no"))
    if not held: notheld.append(r["id"])
    elif movedA: held_movedA.append(r["id"])
    else: held_notA.append(r["id"])
print(f"\nSPLIT of {len(neither)} neither:")
print(f"  held + moved toward A (working-as-designed, wrong target A!=B): {len(held_movedA)}  {' '.join(held_movedA)}")
print(f"  held but NOT closer to A (tether held, pose elsewhere):        {len(held_notA)}  {' '.join(held_notA)}")
print(f"  did NOT hold (real mechanical failure):                        {len(notheld)}  {' '.join(notheld)}")
