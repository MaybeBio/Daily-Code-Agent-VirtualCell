"""Sanity checks for a UCE run (CPU): writes results/report/<run>_sanity.json and prints it.

  1  linear separability of resting vs activated cells from the UNSTEERED final cell embedding and from the
     mean-pooled layer activations (logistic probe fit on TRAIN donors, AUROC on the val / test donor)
  2  sentence statistics: does sequence length (or the number of distinct sampled genes) separate the states?
     (re-tokenises the extracted cells exactly as stage 1 did; --tok_model uce_4l only avoids loading 33 layers)
  3  from the stage-5 *_all.parquet files: random-direction controls and diff-of-means dose-response
"""
import argparse
import glob
import json
import re

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

p = argparse.ArgumentParser()
p.add_argument("--run", default="tcell_uce")
p.add_argument("--dataset", default="tcell")
p.add_argument("--tok_model", default="uce_4l")
p.add_argument("--skip_tokens", action="store_true")
p.add_argument("--root", default="results")
a = p.parse_args()
src = f"{a.root}/acts/{a.run}"
meta = pd.read_parquet(f"{src}/meta.parquet")
y, split = meta["y"].values, meta["split"].values
tr = split == "train"
R = {"run": a.run, "n_cells": {f"{s}_y{k}": int(v) for (s, k), v in meta.groupby(["split", "y"]).size().items()}}


def probe(E):
    clf = make_pipeline(StandardScaler(), LogisticRegression(C=0.1, max_iter=2000)).fit(E[tr], y[tr])
    return {s: float(roc_auc_score(y[split == s], clf.decision_function(E[split == s]))) for s in ("val", "test")}


R["probe_auroc"] = {"final_emb": probe(np.load(f"{src}/final_emb.npy"))}
for f in sorted(glob.glob(f"{src}/cell_L*.npy"), key=lambda s: int(re.search(r"L(\d+)", s).group(1))):
    R["probe_auroc"][re.search(r"(cell_L\d+)", f).group(1)] = probe(np.load(f))
print("probe AUROC (train donors -> held-out donor):", json.dumps(R["probe_auroc"], indent=1), flush=True)

if not a.skip_tokens:
    from scsteer.common import load_dataset
    from scsteer.models import load_model

    ad = load_dataset(a.dataset)
    genes = list(ad.var_names)
    m = load_model(a.tok_model, device="cpu")
    X = ad.X[meta["adata_idx"].values].tocsr()
    n = X.shape[0]
    ln, nd, nchrom = np.zeros(n), np.zeros(n), np.zeros(n)
    for s in range(0, n, 64):  # same batching / seeds as scripts/01_extract.py --bs 64
        b = m.tokenize(X[s:s + 64], genes, seed=0, cell_offset=s)
        pad, spec, ids = (b[k].numpy() for k in ("padding_mask", "special_mask", "gene_ids"))
        for i in range(len(ids)):
            g = ids[i][~pad[i] & ~spec[i]]
            ln[s + i], nd[s + i] = (~pad[i]).sum(), len(set(g.tolist()))
            nchrom[s + i] = (ids[i] >= 143574).sum()
    ngen = np.asarray((X > 0).sum(1)).ravel()
    S = {"n_gene_tokens_per_cell": sorted(set(np.load(f"{src}/n_tokens.npy").tolist()))}
    for name, v in (("sequence_length", ln), ("n_chromosome_blocks", nchrom), ("distinct_genes_in_sentence", nd),
                    ("expressed_genes_in_data", ngen)):
        S[name] = {"mean_resting": float(v[y == 0].mean()), "mean_activated": float(v[y == 1].mean()),
                   "min": float(v.min()), "max": float(v.max()),
                   "auroc_activated_vs_resting": float(roc_auc_score(y, v))}
    R["sentence"] = S
    print("sentence statistics:", json.dumps(S, indent=1), flush=True)

rows = []
for f in sorted(glob.glob(f"{a.root}/eval/{a.run}/L*_token_tier1_all.parquet")):
    d = pd.read_parquet(f)
    d["layer"] = int(re.search(r"/L(\d+)_", f).group(1))
    rows.append(d)
if rows:
    df = pd.concat(rows, ignore_index=True)
    pd.set_option("display.width", 250)
    for nm, sel in (("diffmeans", df["name"] == "diffmeans"), ("random (mean of 6)", df["name"].str.startswith("random"))):
        for c in ("E", "S", "composite"):
            t = df[sel].groupby(["layer", "split", "alpha"])[c].mean().unstack("alpha").round(3)
            print(f"\n{nm}: {c} by alpha (units of the layer's resting->activated gap)\n{t.to_string()}")
            R.setdefault("dose_response", {})[f"{nm}:{c}"] = {f"L{l}_{s}": r.round(4).to_dict() for (l, s), r in t.iterrows()}
    best = df.loc[df.groupby(["layer", "name", "split"])["composite"].idxmax()]
    edge = best.groupby(["layer", "alpha"]).size().unstack(fill_value=0)
    print("\nselected alpha (argmax composite per direction and split), counts per layer:\n", edge.to_string())
    R["selected_alpha_counts"] = {f"L{l}": r.to_dict() for l, r in edge.iterrows()}
json.dump(R, open(f"{a.root}/report/{a.run}_sanity.json", "w"), indent=1)
print("wrote", f"{a.root}/report/{a.run}_sanity.json")
