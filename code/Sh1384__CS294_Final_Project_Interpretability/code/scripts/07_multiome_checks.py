"""Multiome aim, robustness checks (light CPU) on top of 07_multiome_link.py outputs:
  1. per-timepoint within-donor Spearman of each dictionary's top activation feature (sign-adjusted) with the AP-1
     (BATF MA1634.2) and FOXO1::ELK3 motif deviations and the NFATC2 / STAT5A regulon scores -- is the within-stratum
     link present in resting (0 h) nuclei, i.e. without any stimulation heterogeneity? Also after partialling out the
     continuous naive-minus-memory score.
  2. diversity of the annotation: which motif is the best (max |rho_within|) link of each alive feature; share of
     features whose best motif is an AP-1-site motif; number of distinct best motifs / TF regulons per dictionary.
  3. top-10 selected activation features vs all other alive features of the same dictionary: |rho_within| with AP-1.
Writes results/multiome/L<layer>/{check_by_timepoint.csv, check_annotation_diversity.csv}.
"""
import argparse
import json
import re

import numpy as np
import pandas as pd
from scipy import stats

p = argparse.ArgumentParser()
p.add_argument("--layer", type=int, default=7)
p.add_argument("--run", default="tcell_scgpt")
p.add_argument("--root", default="results")
p.add_argument("--out_tag", default=None, help="output dir = results/multiome/<out_tag>_L<layer>; default: "
               "L<layer> for --run tcell_scgpt (original scGPT paths), <run>_L<layer> for any other run")
a = p.parse_args()
tag = a.out_tag if a.out_tag is not None else ("" if a.run == "tcell_scgpt" else a.run)
pre = f"{tag}_" if tag else ""
src = f"{a.root}/multiome/{pre}L{a.layer}"
chrom = f"{a.root}/multiome/chromatin"
sel = json.load(open(f"{a.root}/dicts/{a.run}/L{a.layer}_token/selection.json"))
obs = pd.read_parquet(f"{src}/obs.parquet")
ai = obs["adata_idx"].values
tp, donor = obs["timepoint"].astype(str).values, obs["donor"].astype(str).values
nm = obs["naive_minus_memory_z"].values if "naive_minus_memory_z" in obs.columns else None
mo = pd.read_csv(f"{chrom}/motif_meta.csv")
Z = np.load(f"{chrom}/motif_z.npy")
tfn = json.load(open(f"{chrom}/tf_names.json"))
TF = np.load(f"{chrom}/tf_atac.npy")[ai]
scores = {"motif BATF MA1634.2 (AP-1 site)": Z[:, list(mo.motif_id).index("MA1634.2")],
          "motif FOXO1::ELK3 MA1955.2": Z[:, list(mo.motif_id).index("MA1955.2")],
          "regulon NFATC2": TF[:, tfn.index("NFATC2")], "regulon STAT5A": TF[:, tfn.index("STAT5A")]}
order = ["pca", "ica"] + [f"sae_s{i}" for i in range(5)] + ["diffmeans", "probe", "random", "random_cov"]


def within(x, y, mask, cov=None):
    """donor-stratified Spearman (ranks inside donor), optionally partialling out cov (ranked inside donor)."""
    xs, ys = [], []
    for d in np.unique(donor):
        m = mask & (donor == d)
        rx, ry = stats.zscore(stats.rankdata(x[m])), stats.zscore(stats.rankdata(y[m]))
        if cov is not None:
            rc = stats.zscore(stats.rankdata(cov[m]))
            rx, ry = rx - rc * (rx @ rc) / len(rc), ry - rc * (ry @ rc) / len(rc)
        xs.append(rx)
        ys.append(ry)
    return float(np.corrcoef(np.concatenate(xs), np.concatenate(ys))[0, 1])


rows = []
for name in order:
    t = sel[name]["top"][0]
    x = np.load(f"{src}/act_{name}.npy", mmap_mode="r")[:, t["feature"]] * t["sign"]
    x = np.asarray(x)
    for sn, y in scores.items():
        r = dict(dict=name, feature=t["feature"], sign=t["sign"], score=sn)
        for tt in ["0h", "2.5h", "5h", "15h"]:
            m = tp == tt
            r[f"rho_{tt}"] = within(x, y, m)
            r[f"n_{tt}"] = int(m.sum())
            if nm is not None:
                r[f"rho_{tt}_adj_naive_memory"] = within(x, y, m, nm)
        rows.append(r)
bt = pd.DataFrame(rows)
bt.to_csv(f"{src}/check_by_timepoint.csv", index=False)
pd.set_option("display.width", 250, "display.max_columns", 40)
print(bt.round(3).to_string())

AP1 = re.compile(r"FOS|JUN|BATF|BACH|NFE2|MAF[^A-Z]?|BNC2|ATF3", re.I)
rows = []
for name in order:
    fs = pd.read_parquet(f"{src}/features/{name}.parquet")
    best = fs["motif_best"].str.split("|").str[0]
    isap = best.str.contains(AP1)
    top = set(t["feature"] for t in sel[name]["top"])
    lk = pd.read_parquet(f"{src}/links/{name}.parquet", columns=["feature", "name", "rho_within"])
    ap = lk[lk.name == "BATF|MA1634.2"].set_index("feature")["rho_within"].abs()
    it = ap.index.isin(top)
    rows.append(dict(dict=name, n_alive=len(fs), frac_best_motif_AP1site=float(isap.mean()),
                     n_distinct_best_motifs=int(fs["motif_best"].nunique()), n_distinct_best_regulons=int(fs["tf_best"].nunique()),
                     top3_best_motifs="; ".join(f"{k} ({v})" for k, v in fs["motif_best"].value_counts().head(3).items()),
                     top3_best_regulons="; ".join(f"{k} ({v})" for k, v in fs["tf_best"].value_counts().head(3).items()),
                     absrho_AP1_selected_top_median=float(ap[it].median()), n_selected=int(it.sum()),
                     absrho_AP1_other_median=float(ap[~it].median()) if (~it).any() else np.nan,
                     frac_absrho_AP1_ge_0p1=float((ap >= 0.1).mean())))
dv = pd.DataFrame(rows)
dv.to_csv(f"{src}/check_annotation_diversity.csv", index=False)
print(dv.round(3).to_string())
