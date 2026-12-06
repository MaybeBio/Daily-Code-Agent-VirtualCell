
"""Cheap sweep on the v6.5 evidence table (complete knockout coverage). Evaluation-only references.
Writes out/v6.5/experiments/sweep.csv. Nothing else is modified."""
import itertools
import numpy as np
import pandas as pd
import target_pipeline_v6_5  # noqa: F401  (points the pipeline at out/v6.5)
import target_pipeline_v6 as p
import target_pipeline_v6_3 as q
import target_pipeline_v6_4 as v4

c = v4.table(0.80)
R = q.reference_sets()
clin = pd.read_csv("data/ot_clinical_targets.csv", index_col=0); ap = set(clin.index[clin.lvl >= 4])
t = pd.read_csv(p.v3.OT_TSV, sep="\t", na_values=["No data"], low_memory=False).groupby("symbol").max(numeric_only=True)
ibd = list(pd.read_csv("data/ot_live_MONDO_0005265.csv").gene)
d = 1 / np.log2(np.arange(2, 102))
def ndcg(L, ref): rs = set(ref[:100]); return float((np.array([g in rs for g in L], float) * d).sum() / d.sum())
base = pd.read_csv("out/v6.5/final_top100.csv").gene.tolist()
data_ev = c.eligible.astype(bool) | (c.reg_score > 0) | (c.pert >= .5) | (c.cci >= .5)
lig = c.reg_role == "ligand"
gexc = (c.genetics >= p.EXPR_EXCEPTION_GENETICS) & c.eligible
# genetics without ClinVar/UniProt-only rare-variant calls (curated panels + burden kept)
rare_strict = t[["geneBurden", "genomicsEngland", "gene2Phenotype", "orphanet", "clingen"]].max(axis=1).reindex(c.index).fillna(0)
GEN = {"as is": c.genetics,
       "no ClinVar/UniProt-only": np.maximum(np.maximum(c.gwas, rare_strict), 0.6 * c.mouse_ko)}

def expr(det=.05, ratio=.15):
    return ((c.max_det_focus >= det) & (c.det_ratio >= ratio)) | lig | gexc

def build(w, anchor, ok, gen, a_det=0.0, a_ratio=0.0):
    s = sum(w[k] * (gen if k == "genetics" else c[k]) for k in w)
    A = ok & (gen >= anchor) & (c.max_det_focus >= a_det) & ((c.det_ratio >= a_ratio) | lig)
    a = s[A].sort_values(ascending=False, kind="stable").index[:100]
    gate = ok & (c.drug >= p.MIN_DRUG) & ~c.index.isin(a)
    b = s[gate].sort_values(ascending=False, kind="stable").index[:100 - len(a)]
    return list(s[list(a) + list(b)].sort_values(ascending=False, kind="stable").index)

W0 = dict(v4.W)
WV = {"v6.5": W0,
      "pert .10": dict(W0, pert=.10, genetics=.40),
      "pert .15": dict(W0, pert=.15, genetics=.40, drug=.10),
      "fm .05": dict(W0, fm=.05, genetics=.50),
      "fm .15": dict(W0, fm=.15, genetics=.40),
      "drug .10": dict(W0, drug=.10, genetics=.50),
      "drug .20": dict(W0, drug=.20, genetics=.40),
      "reg .25": dict(W0, reg_score=.25, genetics=.35),
      "de .10": dict(W0, de_pct=.10, genetics=.40),
      "cci .10": dict(W0, cci=.10, genetics=.40),
      "gen .55": dict(W0, genetics=.55, reg_score=.10, fm=.05)}
rows = []
for (wn, w), anchor, (det, ratio), gn, (adet, aratio) in itertools.product(
        WV.items(), (.75, .78, .80, .82, .85), ((.05, .15), (.05, .25), (.10, .15), (.02, .10)), GEN,
        ((0, 0), (.10, 0), (0, .30), (.10, .30))):
    ok = expr(det, ratio)
    L = build(w, anchor, ok, GEN[gn], adet, aratio)
    T = set(L); x = c.loc[L]
    rows.append(dict(weights=wn, anchor=anchor, det=det, ratio=ratio, genetics=gn, anchor_det=adet, anchor_ratio=aratio,
                     file=len(T & R["OT file top100"]), ibd=len(T & R["OT live IBD top100"]), cd=len(T & R["OT live Crohn top100"]),
                     ph2=len(T & R["clinical ph2+"]), ph3=len(T & R["clinical ph3+"]), approved=len(T & ap),
                     ndcg_ibd=round(ndcg(L, ibd), 3), genetics_only=int((~data_ev[L]).sum()), tract_open=int((x.drug < .25).sum()),
                     low_focus=int((x.max_det_focus < .10).sum()), changed=len(T - set(base)),
                     has=" ".join(g for g in ("IL23A", "OSM", "PTGS2", "STAT3", "IL1B", "ATG16L1") if g in T)))
r = pd.DataFrame(rows)
r["ot_mean"] = ((r.file + r.ibd + r.cd) / 3).round(1)
r.to_csv("out/v6.5/experiments/sweep.csv", index=False)
pd.set_option("display.width", 260); pd.set_option("display.max_columns", 30)
cols = ["weights", "anchor", "det", "ratio", "genetics", "anchor_det", "anchor_ratio", "file", "ibd", "cd", "ot_mean", "ph2", "ph3",
        "approved", "ndcg_ibd", "genetics_only", "tract_open", "low_focus", "changed", "has"]
print(f"{len(r)} variants")
print("\nv6.5 itself:"); print(r[(r.weights == "v6.5") & (r.anchor == .80) & (r.det == .05) & (r.ratio == .15) & (r.genetics == "as is") & (r.anchor_det == 0) & (r.anchor_ratio == 0)][cols].to_string(index=False))
print("\nPareto front: best OT mean for each clinical ph2+ level")
fr = []
for ph in sorted(r.ph2.unique(), reverse=True):
    fr.append(r[r.ph2 >= ph].sort_values(["ot_mean", "ndcg_ibd"], ascending=False).iloc[0])
print(pd.DataFrame(fr).drop_duplicates("ot_mean")[cols].to_string(index=False))
print("\nEffect of each factor (mean over the rest of the grid):")
for f in ("weights", "anchor", "genetics"):
    print(r.groupby(f)[["file", "ibd", "cd", "ph2", "approved", "ndcg_ibd", "genetics_only", "tract_open", "low_focus"]].mean().round(1).to_string(), "\n")
print(r.groupby(["det", "ratio"])[["file", "ibd", "cd", "ph2", "low_focus"]].mean().round(1).to_string(), "\n")
print(r.groupby(["anchor_det", "anchor_ratio"])[["file", "ibd", "cd", "ph2", "low_focus", "genetics_only"]].mean().round(1).to_string())
