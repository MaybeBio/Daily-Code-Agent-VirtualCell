"""TranscriptFormer-specific verification (GPU):
  A. fidelity to upstream: the wrapper's cell embeddings for upstream's test file (test/data/human_val.h5ad, 1000
     cells) vs the reference embeddings shipped in the upstream repo
     (test/data/reference_embeddings/embeddings_sapiens_human.h5ad), tokenised exactly as upstream
     (truncate="head", per-cell assay token, Ensembl ids);
  B. pbmc3k cell-type structure for the wrapper's pooling / assay options;
  C. T-cell activation data: gene mapping rate, sequence lengths, resting-vs-activated separability of the
     final embedding under both poolings, effect of the truncation rule.
    python scripts/slurm/tf_verify_extra.py --out logs/tf_verify_extra.json
"""
import argparse
import json
import time
import warnings

import numpy as np
import scipy.sparse as sp
import torch

warnings.filterwarnings("ignore")
REPO = "/home/sgoudarzi/CS294_Final_Project_Interpretability"
p = argparse.ArgumentParser()
p.add_argument("--out", default=None)
p.add_argument("--bs", type=int, default=16)
args = p.parse_args()

import anndata
import scanpy as sc
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, silhouette_score
from sklearn.model_selection import StratifiedKFold, cross_val_score
from sklearn.neighbors import KNeighborsClassifier

from scsteer.common import load_dataset
from scsteer.models import load_model

R = {}
m = load_model("transcriptformer", device="cuda")
print("load report:", m.load_report, flush=True)
R["load_report"] = m.load_report


def embed(X, genes, amp=False, bs=args.bs, assay=None, offset=0):
    out, nt = [], []
    for s in range(0, X.shape[0], bs):
        b = m.tokenize(X[s:s + bs], genes, max_len=2047, cell_offset=offset + s,
                       assay=None if assay is None else assay[s:s + bs])
        out.append(m.forward(b, return_expr=False, amp=amp)["cell_emb"].float().cpu().numpy())
        nt.append((~b["padding_mask"]).sum(1).cpu().numpy())
    return np.concatenate(out), np.concatenate(nt)


def cosrow(A, B):
    return np.sum(A * B, 1) / (np.linalg.norm(A, axis=1) * np.linalg.norm(B, axis=1))


def knn_acc(E, y, k=15):
    return float(cross_val_score(KNeighborsClassifier(n_neighbors=k, metric="cosine"), E, y,
                                 cv=StratifiedKFold(5, shuffle=True, random_state=0)).mean())


# ---------------- A. upstream reference embeddings ----------------
a = anndata.read_h5ad(f"{REPO}/models/transcriptformer/ref/human_val.h5ad")
ref = anndata.read_h5ad(f"{REPO}/models/transcriptformer/ref/embeddings_sapiens_human.h5ad").obsm["embeddings"]
X = sp.csr_matrix(a.X)
genes = [g.split(".")[0] for g in a.var["ensembl_id"].astype(str)]
assay = list(a.obs["assay"].astype(str).values)
m.truncate, m.pool = "head", "upstream"
fid = {"n_cells": int(X.shape[0]), "assays": {k: int(v) for k, v in a.obs["assay"].value_counts().items()},
       "genes_in_vocab": int((m.gene_ids(genes) >= 0).sum()), "n_genes": len(genes)}
for name, kw in (("fp32", dict(amp=False)), ("amp_fp16", dict(amp=True))):
    E, nt = embed(X, genes, assay=assay, **kw)
    c = cosrow(E, ref)
    rel = np.linalg.norm(E - ref, axis=1) / np.linalg.norm(ref, axis=1)
    fid[name] = {"cos_min": float(c.min()), "cos_mean": float(c.mean()), "max_abs_diff": float(np.abs(E - ref).max()),
                 "rel_l2_err_mean": float(rel.mean()), "rel_l2_err_max": float(rel.max()),
                 "ref_abs_mean": float(np.abs(ref).mean())}
    print(f"A. wrapper ({name}) vs upstream reference embeddings, {X.shape[0]} cells:", fid[name], flush=True)
fid["tokens_per_cell_pct_0_50_100"] = [float(x) for x in np.percentile(nt, [0, 50, 100])]
fid["frac_cells_truncated"] = float((np.asarray((X[:, m.gene_ids(genes) >= 0] > 0).sum(1)).ravel() > 2046).mean())
# controls: what the agreement looks like when one preprocessing choice is wrong
Eu, _ = embed(X, genes, assay=["unknown"] * X.shape[0])
fid["control_assay_unknown_cos_mean"] = float(cosrow(Eu, ref).mean())
m.truncate = "random"
Er, _ = embed(X, genes, assay=assay)
fid["control_random_truncation_cos_mean"] = float(cosrow(Er, ref).mean())
perm = np.random.default_rng(0).permutation(X.shape[0])
fid["control_shuffled_cells_cos_mean"] = float(cosrow(E[perm], ref).mean())
print("A. controls:", {k: v for k, v in fid.items() if k.startswith("control")}, flush=True)
R["fidelity"] = fid

# ---------------- B. pbmc3k: pooling / assay options ----------------
sc.settings.datasetdir = f"{REPO}/models/verify_data"
raw = sc.datasets.pbmc3k()
proc = sc.datasets.pbmc3k_processed()
raw = raw[proc.obs_names].copy()
labels = proc.obs["louvain"].astype(str).values
Xp, gp = sp.csr_matrix(raw.X), list(raw.var_names)
R["pbmc3k_mapping"] = m.mapping_report(gp, Xp)
print("B. pbmc3k symbol->Ensembl mapping:", R["pbmc3k_mapping"], flush=True)
bio = {}
for pool in ("upstream", "mean"):
    for asy in ("unknown", "10x 3' v1", "10x 3' v2"):
        m.pool = pool
        t = time.time()
        E, nt = embed(Xp, gp, amp=True, assay=[asy] * Xp.shape[0])
        bio[f"pool={pool}|assay={asy}"] = {"knn_acc": knn_acc(E, labels),
                                           "silhouette_cos": float(silhouette_score(E, labels, metric="cosine")),
                                           "cells_per_s": Xp.shape[0] / (time.time() - t)}
        print(f"  pool={pool:8s} assay={asy:10s}", bio[f"pool={pool}|assay={asy}"], flush=True)
R["pbmc3k"] = bio

# ---------------- C. T-cell activation data ----------------
ad = load_dataset("tcell")
gt = list(ad.var_names)
rng = np.random.default_rng(0)
idx = np.sort(np.concatenate([rng.choice(np.where(ad.obs["y"].values == y)[0], 1500, replace=False) for y in (0, 1)]))
Xt, y = ad.X[idx].tocsr(), ad.obs["y"].values[idx]
R["tcell_mapping"] = m.mapping_report(gt, ad.X)
print("C. tcell symbol->Ensembl mapping (all cells):", R["tcell_mapping"], flush=True)
tc = {}
for pool in ("upstream", "mean"):
    m.pool, m.truncate = pool, "random"
    E, nt = embed(Xt, gt, amp=True)
    auc = cross_val_score(LogisticRegression(C=1.0, max_iter=2000), (E - E.mean(0)) / (E.std(0) + 1e-8), y,
                          cv=StratifiedKFold(5, shuffle=True, random_state=0), scoring="roc_auc").mean()
    nrm = np.linalg.norm(E, axis=1)
    tc[pool] = {"probe_auroc_cv": float(auc), "auroc_of_embedding_norm": float(roc_auc_score(y, nrm)),
                "norm_rest_act": [float(nrm[y == 0].mean()), float(nrm[y == 1].mean())],
                "corr_norm_ntokens": float(np.corrcoef(nrm, nt)[0, 1])}
    if pool == "mean":
        m.truncate = "head"
        Eh, _ = embed(Xt, gt, amp=True)
        tc["mean_pool_random_vs_head_truncation_cos"] = [float(cosrow(E, Eh)[y == 0].mean()),
                                                         float(cosrow(E, Eh)[y == 1].mean())]
        m.truncate = "random"
tc["tokens_rest_act_median"] = [float(np.median(nt[y == 0])), float(np.median(nt[y == 1]))]
tc["frac_at_cap_rest_act"] = [float((nt[y == 0] >= 2047).mean()), float((nt[y == 1] >= 2047).mean())]
tc["auroc_of_n_tokens"] = float(roc_auc_score(y, nt))
print("C. tcell:", json.dumps(tc, indent=1), flush=True)
R["tcell"] = tc
if args.out:
    json.dump(R, open(args.out, "w"), indent=1)
print("TF_VERIFY_EXTRA_DONE")
