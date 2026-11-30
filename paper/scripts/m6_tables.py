#!/usr/bin/env python3
# M6 STEP 4c: emit paper tables (CSV + markdown) from on-disk analysis JSON.
import json, csv, os, statistics as st

T="$HOME/Vina-GPU-2.1/paper/tables"; os.makedirs(T,exist_ok=True)
feat={r["id"]:r for r in json.load(open("$HOME/.claude/jobs/db59c8aa/tmp/m5_tmp/features_full.json"))}
var=json.load(open("$HOME/.claude/jobs/db59c8aa/tmp/m6_tmp/figure_data.json"))
SEEDS=var["seeds"]; QUAD=var["quad"]; VD=var["data"]

def w(name, header, rows):
    with open(f"{T}/{name}.csv","w",newline="") as f:
        cw=csv.writer(f, lineterminator='\n'); cw.writerow(header); cw.writerows(rows)
    with open(f"{T}/{name}.md","w") as f:
        f.write("| "+" | ".join(header)+" |\n")
        f.write("|"+"|".join("---" for _ in header)+"|\n")
        for r in rows: f.write("| "+" | ".join(str(x) for x in r)+" |\n")
    print(f"wrote {name}.csv + .md ({len(rows)} rows)")

def num(x,p=2): return "" if x is None else f"{x:.{p}f}"

# ---- 1) feature table (35) ----
order={"rescue":0,"hurt":1,"nondisc":2,"neither":3}
rows=[]
for r in sorted(feat.values(), key=lambda r:(order[r["quad"]], -(r["untet_scaf_disp"] or 0))):
    rows.append([r["id"],r["quad"],num(r["AB_rmsd"]),num(r["scaf_frac"]),r["scaf_rotb"],
                 num(r["prep_rmsd"],3),num(r["untet_scaf_disp"]),num(r["teth_scaf_held"]),
                 num(r["tA"]),num(r["tB"]),num(r["uA"]),num(r["uB"]),r["ntether"]])
w("feature_table_35", ["system","quadrant","AB_rmsd","scaf_frac","scaf_rotb","prep_rmsd",
   "untet_scaf_disp","teth_scaf_held","teth_to_A","teth_to_B","untet_to_A","untet_to_B","n_tether"], rows)

# ---- 2) variance table (16, 7 seeds) ----
def arm_stats(v):
    v=[x for x in v if x is not None]
    return (st.pstdev(v) if len(v)>1 else 0.0, (max(v)-min(v)) if v else 0.0, st.median(v) if v else None)
def rec_rate(id,arm):  # recompute from RMSD not stored; approximate via <1.0 on B is insufficient -> use feature best? Instead recompute rate from variance json is not possible (no A). Use precomputed in m6_variance? store here:
    return None
rows=[]
for id in sorted(VD, key=lambda i:-(max([x for x in VD[i]["u"] if x is not None])-min([x for x in VD[i]["u"] if x is not None]))):
    ts=arm_stats(VD[id]["t"]); us=arm_stats(VD[id]["u"])
    rows.append([id,QUAD[id],len([x for x in VD[id]["t"] if x is not None]),
                 num(ts[2]),num(ts[0]),num(ts[1]), num(us[2]),num(us[0]),num(us[1]),
                 num(us[0]/ts[0]) if ts[0] else ""])
w("variance_7seed_16", ["system","quadrant","n_seeds","teth_medB","teth_stdB","teth_rangeB",
   "untet_medB","untet_stdB","untet_rangeB","std_ratio_untet_over_teth"], rows)

# ---- 3) seed-hardened 2x2 (from M5 seedstab + note) ----
# reuse M5 3-seed stability labels
stab={"3upi":"stable-rescue","5si4":"stable-rescue","5gsp":"flip(rescue<->nondisc)",
      "8b1n":"flip(rescue<->nondisc)","7t2g":"stable-hurt","3fvn":"flip-artifact(hurt<->neither)",
      "2r3f":"stable-nondisc","3sx4":"stable-nondisc","4o1z":"stable-nondisc","5sg1":"stable-nondisc",
      "8ea7":"stable-nondisc","8zyo":"stable-nondisc"}
rows=[]
for id in ["3upi","5si4","5gsp","8b1n","7t2g","3fvn","2r3f","3sx4","4o1z","5sg1","8ea7","8zyo"]:
    # recover-B rate over the available seeds for both arms, using best-pose to B only <1.0 is not the full criterion;
    # keep it honest: report median RMSD-to-B and the M4 quadrant + 3-seed stability verdict.
    tmed=st.median([x for x in VD[id]["t"] if x is not None]) if id in VD else None
    umed=st.median([x for x in VD[id]["u"] if x is not None]) if id in VD else None
    rows.append([id,QUAD[id],stab[id], num(tmed), num(umed)])
w("seed_hardened_2x2", ["system","M4_quadrant","3seed_stability","teth_medianB","untet_medianB"], rows)

# ---- 4) neither split (from M5 STEP3) ----
held_movedA="1y3u 2p8s 3fzl 3q6y 3ru1 4b82 4btu 4crg 4l7h 5seu 5sfe 6eqp 6piq 7gd7 7tjp 7zll 8eab 8p42 8p70 8p77".split()
held_notA="3d52 4iwv 5m7u".split()
rows=[]
for id in sorted(feat):
    if feat[id]["quad"]!="neither": continue
    cat=("held+moved-to-A" if id in held_movedA else "held,not-toward-A" if id in held_notA else "?")
    r=feat[id]
    rows.append([id, cat, num(r["teth_scaf_held"]), num(r["untet_scaf_disp"]),
                 num(r["tA"]), num(r["uA"]), num(r["tB"]), num(r["uB"])])
w("neither_split_23", ["system","category","teth_scaf_held","untet_scaf_disp",
   "teth_to_A","untet_to_A","teth_to_B","untet_to_B"], rows)

# ---- 5) rigidity relation (all 35, grouped) ----
rows=[]
byrot={}
for r in feat.values(): byrot.setdefault(r["scaf_rotb"],[]).append(r)
for k in sorted(byrot):
    g=byrot[k]
    held=[x["teth_scaf_held"] for x in g if x["teth_scaf_held"] is not None]
    pull=[(x["uA"]-x["tA"]) for x in g if x["uA"] is not None and x["tA"] is not None]
    nresc=sum(1 for x in g if x["quad"]=="rescue")
    rows.append([k,len(g),nresc,num(min(held)),num(st.median(held)),num(max(held)),
                 num(min(pull)),num(st.median(pull)),num(max(pull))])
w("rigidity_relation", ["scaf_rotb","n_systems","n_rescue","held_min","held_med","held_max",
   "pull_min","pull_med","pull_max"], rows)
print("\nall tables ->", T)
