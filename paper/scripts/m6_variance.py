#!/usr/bin/env python3
# M6 STEP 1 analysis: powered variance (7 seeds), tethered vs untethered.
import os, subprocess, re, statistics as st, json

SW="/home/melih/vinagpu_work/sweep"; S="/home/melih/ssbind_data/structures/no_flex"
TMP="/home/melih/.claude/jobs/db59c8aa/tmp/m6_tmp"; os.makedirs(TMP,exist_ok=True)
SEEDS=["12345","54321","99999","11111","22222","33333","77777"]
DISCR=["3upi","5gsp","5si4","8b1n","3fvn","7t2g","2r3f","3sx4","4o1z","5sg1","8ea7","8zyo"]
NEITHER=["2p8s","8p77","7gd7","4b82"]
SYS=DISCR+NEITHER
M4QUAD={**{k:"rescue" for k in ["3upi","5gsp","5si4","8b1n"]},
        **{k:"hurt" for k in ["3fvn","7t2g"]},
        **{k:"nondisc" for k in ["2r3f","3sx4","4o1z","5sg1","8ea7","8zyo"]},
        **{k:"neither" for k in NEITHER}}

def pose(id,arm,seed):
    base="teth" if arm=="t" else "untet"
    return f"{SW}/{id}/{base}.pdbqt" if seed=="12345" else f"{SW}/{id}/{base}_s{seed}.pdbqt"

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

def obrms(refmol2,pose_pdbqt):
    ph=f"{TMP}/p.mol2"; rh=f"{TMP}/r.mol2"
    subprocess.run(["obabel",refmol2,"-O",rh,"-d"],capture_output=True)
    subprocess.run(["obabel",pose_pdbqt,"-O",ph,"-d"],capture_output=True)
    r=subprocess.run(["obrms","-f",rh,ph],capture_output=True,text=True)
    m=re.search(r"([-\d.]+)\s*$",r.stdout.strip()); return float(m.group(1)) if m else None

def affinity(p):
    for l in open(p):
        if l.startswith("REMARK VINA RESULT:"): return float(l.split(":")[1].split()[0])
    return None

def recB(rA,rB):
    return None if (rA is None or rB is None) else (rB<1.0 and rB<rA/2.0)

data={}
for id in SYS:
    data[id]={"t":{"rB":[],"aff":[],"rec":[]},"u":{"rB":[],"aff":[],"rec":[]}}
    for arm in ("t","u"):
        for seed in SEEDS:
            src=pose(id,arm,seed)
            if not os.path.exists(src): continue
            dst=f"{TMP}/{id}_{arm}_{seed}.pdbqt"; best_model(src,dst)
            rA=obrms(f"{S}/ligandA/{id}.mol2",dst); rB=obrms(f"{S}/ligandB/{id}.mol2",dst)
            data[id][arm]["rB"].append(rB); data[id][arm]["aff"].append(affinity(pose(id,arm,seed)))
            data[id][arm]["rec"].append(recB(rA,rB))

def stats(v):
    v=[x for x in v if x is not None]
    if len(v)<2: return (None,None,None)
    return (st.stdev(v), max(v)-min(v), st.median(v))

print("STEP 1 — POWERED VARIANCE (7 seeds), best-pose RMSD-to-B")
print("="*96)
print("%-6s %-8s | %5s %5s %5s %5s | %5s %5s %5s %5s" % (
    "id","quad","t_std","t_rng","t_med","t_rec","u_std","u_rng","u_med","u_rec"))
print("-"*96)
tstds=[];ustds=[];rows=[]
for id in SYS:
    ts=stats(data[id]["t"]["rB"]); us=stats(data[id]["u"]["rB"])
    trec=sum(1 for x in data[id]["t"]["rec"] if x)/max(1,len([x for x in data[id]["t"]["rec"] if x is not None]))
    urec=sum(1 for x in data[id]["u"]["rec"] if x)/max(1,len([x for x in data[id]["u"]["rec"] if x is not None]))
    if ts[0] is not None: tstds.append(ts[0])
    if us[0] is not None: ustds.append(us[0])
    rows.append((id,M4QUAD[id],ts,us,trec,urec,data[id]))
    print("%-6s %-8s | %5.2f %5.2f %5.2f %4.0f%% | %5.2f %5.2f %5.2f %4.0f%%" % (
        id,M4QUAD[id],ts[0] or -1,ts[1] or -1,ts[2] or -1,trec*100, us[0] or -1,us[1] or -1,us[2] or -1,urec*100))

print("\n" + "="*96)
print("AGGREGATE — per-arm RMSD-to-B std across seeds")
print("="*96)
disc_ids=set(DISCR); neither_ids=set(NEITHER)
def med(ids,arm_stds):
    v=[s for id,s in arm_stds if id in ids]
    return st.median(v) if v else None
tarm=[(id,stats(data[id]["t"]["rB"])[0]) for id in SYS if stats(data[id]["t"]["rB"])[0] is not None]
uarm=[(id,stats(data[id]["u"]["rB"])[0]) for id in SYS if stats(data[id]["u"]["rB"])[0] is not None]
print(f"ALL 16 systems:")
print(f"  median tethered  RMSD-to-B std = {st.median([s for _,s in tarm]):.3f} A")
print(f"  median untethered RMSD-to-B std = {st.median([s for _,s in uarm]):.3f} A")
print(f"  ratio (untet/teth) = {st.median([s for _,s in uarm])/st.median([s for _,s in tarm]):.1f}x")
for label,ids in [("DISCRIMINATING+boundary (12)",disc_ids),("NEITHER generality (4)",neither_ids)]:
    tv=[s for id,s in tarm if id in ids]; uv=[s for id,s in uarm if id in ids]
    print(f"\n{label}:")
    print(f"  median tethered std = {st.median(tv):.3f} A ;  median untethered std = {st.median(uv):.3f} A ;  ratio = {st.median(uv)/st.median(tv):.1f}x")

# full distribution
print("\nDISTRIBUTION of RMSD-to-B std (sorted):")
print("  tethered  :", " ".join(f"{s:.2f}" for _,s in sorted(tarm,key=lambda x:x[1])))
print("  untethered:", " ".join(f"{s:.2f}" for _,s in sorted(uarm,key=lambda x:x[1])))

json.dump({id:{arm:data[id][arm]["rB"] for arm in ("t","u")} for id in SYS},
          open(f"{TMP}/variance.json","w"), indent=1)
# also dump per-seed rB for the figure
json.dump({"seeds":SEEDS,"quad":M4QUAD,
           "data":{id:{"t":data[id]["t"]["rB"],"u":data[id]["u"]["rB"]} for id in SYS}},
          open(f"{TMP}/figure_data.json","w"), indent=1)
print("\nwrote figure_data.json")
