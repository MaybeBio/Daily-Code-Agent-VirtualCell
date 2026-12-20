"""Causal external validation of steering against Schmidt et al. 2022 (CRISPRa/i screens + CRISPRa Perturb-seq
in primary human T cells). Nothing here was used to fit, select or tune anything.

For each tier-1 direction at its selected alpha (fold A: alpha chosen on val donor, delta measured on test donor):
  delta = steering-induced change in scGPT decoder-predicted expression (gene panel).

(1) Perturb-seq similarity: Spearman(delta, CRISPRa-induced logFC of target t under restimulation) for each of
    the ~71 perturbed genes (target gene itself removed from the profile). If steering toward "activated" is
    causally meaningful, it should resemble over-expression of POSITIVE regulators of T-cell cytokine production
    more than that of negative regulators: we test this as the Spearman correlation, across targets, between the
    similarity and the target's genome-wide CRISPRa screen score (IL-2, IFN-g, TNF-a).
(2) Screen-hit readout: do genes whose over-expression increases cytokine production (CRISPRa hits, FDR < 0.05,
    lfc > 0) or whose knock-down reduces it (CRISPRi, lfc < 0) get up-regulated by steering more than other
    genes?  AUROC of delta for hits vs non-hits (0.5 = no relation). Regulators need not change at mRNA level,
    so this is a weak test and is reported for completeness.
"""
import argparse
import json
import os

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score

from scsteer import data as D

p = argparse.ArgumentParser()
p.add_argument("--run", default="tcell_scgpt")
p.add_argument("--layer", type=int, default=9)
p.add_argument("--root", default="results")
p.add_argument("--tag", default="", help="suffix of the steering/eval run (e.g. _native); default \"\" = unchanged")
p.add_argument("--dataset", default="tcell", help="dataset of --run for the measured reference row (scsteer.common.DATASETS); "
               "default tcell = Cano-Gamez (unchanged); e.g. --run soskic5d_scgpt --dataset soskic5d")
a = p.parse_args()


def label(name):
    if ":" not in name:
        return name
    d, k = name.split(":", 1)
    return "random" if d.startswith("random") else f"{d.split('_s')[0]}:{k}"


sdir = f"{a.root}/steer/{a.run}/L{a.layer}_token{a.tag}"
R = np.load(f"{sdir}/steer_tier1.npz", allow_pickle=True)
info = json.load(open(f"{sdir}/directions_tier1.json"))
sel = pd.read_parquet(f"{a.root}/eval/{a.run}/L{a.layer}_token{a.tag}_tier1_selected.parquet").set_index("name")["alpha"]
panel = np.array(R["panel_genes"])
alphas = list(R["alphas"])
delta = {d["name"]: R["preds_test_src"][i, alphas.index(float(sel[d["name"]]))] - R["pred_test_src"]
         for i, d in enumerate(info)}
# measured reference: real activated - resting on the same test donor (model-free upper reference for (1))
import scipy.sparse as sp
from scsteer.common import load_dataset
meta = pd.read_parquet(f"{a.root}/acts/{a.run}/meta.parquet")
ad = load_dataset(a.dataset)
X = ad[:, list(panel)].X[meta["adata_idx"].values].tocsr().astype(np.float32)
lib = np.asarray(ad.X[meta["adata_idx"].values].sum(1)).ravel()
X = sp.diags(1e4 / np.maximum(lib, 1)) @ X
X.data = np.log1p(X.data)
delta["MEASURED (test donor)"] = (np.asarray(X[R["rows_test_tgt"]].mean(0)).ravel()
                                  - np.asarray(X[R["rows_test_src"]].mean(0)).ravel())

# ---- (1) perturb-seq
P = D.load_schmidt_perturbseq("restim").dropna(how="all")
common = [g for g in panel if g in P.columns]
gi = {g: i for i, g in enumerate(panel)}
ci = np.array([gi[g] for g in common])
Pm = P[common]
screens = {}
for cyt, mod in (("il2", "crispra"), ("ifng", "crispra"), ("tnfa", "crispra"), ("il2", "crispri"), ("ifng", "crispri")):
    s = D.load_schmidt_screen(cyt, mod).drop_duplicates("gene").set_index("gene")
    screens[f"{cyt}_{mod}"] = s
rows, sims = [], {}
for name, dv in delta.items():
    d = dv[ci]
    sim = {}
    for t in Pm.index:
        prof = Pm.loc[t].values.astype(float)
        ok = np.isfinite(prof) & np.isfinite(d) & (np.array(common) != t)
        sim[t] = stats.spearmanr(d[ok], prof[ok])[0]
    sim = pd.Series(sim)
    sims[name] = sim
    r = dict(name=name, method=label(name), n_targets=len(sim), mean_sim=sim.mean(),
             top5=",".join(sim.sort_values(ascending=False).index[:5]),
             bottom5=",".join(sim.sort_values().index[:5]))
    for k in ("il2_crispra", "ifng_crispra", "tnfa_crispra"):
        s = screens[k]["lfc"].reindex(sim.index).dropna()
        rho, pv = stats.spearmanr(sim[s.index], s)
        r.update({f"rho_{k}": rho, f"p_{k}": pv, f"n_{k}": len(s)})
    rows.append(r)
ps = pd.DataFrame(rows)

# ---- (2) screen hits
rows2 = []
for name, dv in delta.items():
    r = dict(name=name, method=label(name))
    for k, s in screens.items():
        s = s.reindex(panel)
        ok = s["fdr"].notna().values & np.isfinite(dv)
        pos = ((s["fdr"] < 0.05) & ((s["lfc"] > 0) if k.endswith("crispra") else (s["lfc"] < 0))).values
        if pos[ok].sum() >= 10:
            r[f"auroc_posreg_{k}"] = roc_auc_score(pos[ok], dv[ok])
            r[f"n_posreg_{k}"] = int(pos[ok].sum())
        neg = ((s["fdr"] < 0.05) & ((s["lfc"] < 0) if k.endswith("crispra") else (s["lfc"] > 0))).values
        if neg[ok].sum() >= 10:
            r[f"auroc_negreg_{k}"] = roc_auc_score(neg[ok], dv[ok])
            r[f"n_negreg_{k}"] = int(neg[ok].sum())
    rows2.append(r)
hs = pd.DataFrame(rows2)

out = f"{a.root}/report"
os.makedirs(out, exist_ok=True)
num = [c for c in ps.columns if c not in ("name", "method", "top5", "bottom5")]
psm = ps.groupby("method")[num].mean().join(ps.groupby("method")[["top5", "bottom5"]].first())
psm.to_csv(f"{out}/{a.run}{a.tag}_L{a.layer}_schmidt_perturbseq.csv")
hsm = hs.groupby("method").mean(numeric_only=True)
hsm.to_csv(f"{out}/{a.run}{a.tag}_L{a.layer}_schmidt_screens.csv")
pd.DataFrame(sims).to_csv(f"{out}/{a.run}{a.tag}_L{a.layer}_schmidt_perturbseq_similarity_by_target.csv")
pd.set_option("display.width", 250)
print(f"common genes {len(common)}; targets {len(Pm)}")
print(psm[["n_targets", "mean_sim", "rho_il2_crispra", "p_il2_crispra", "n_il2_crispra", "rho_ifng_crispra", "p_ifng_crispra",
           "rho_tnfa_crispra", "p_tnfa_crispra", "top5", "bottom5"]].round(3).to_string())
print(hsm.round(3).T.to_string())
