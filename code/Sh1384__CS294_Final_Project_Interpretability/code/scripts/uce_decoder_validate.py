"""Validate UCE's binary expression decoder (UCEWrapper.predict_from_cell_emb) as an expression readout, on
UNSTEERED real cells (GPU). Writes results/report/uce_decoder_validation.json.

 0  checkpoint: binary_decoder / gene_embedding_layer weights present, zero missing / unexpected keys; the
    factorised implementation equals upstream ``model.predict`` on explicit (cell, gene) pairs
 a  pbmc3k: marker-gene AUROC of the logit vs true cell type; per-cell AUROC expressed vs non-expressed genes;
    per-gene AUROC across cells
 b  Cano-Gamez T cells (the cells stage 4 uses): Spearman(mean logit activated - mean logit resting, measured
    logFC) on the val / test donor = ceiling of the validity metric V
Four input conventions are scored (cell embedding always the unit-norm X_uce): input layout [gene ; cell]
(wrapper default) or [cell ; gene] (literal upstream ``model.predict``) x gene token embedding raw (default) or
L2-normalised. scripts/uce_decoder_diag.py covers a wider grid.
"""
import argparse
import json

import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch
from scipy import stats
from sklearn.metrics import roc_auc_score

from scsteer.common import iter_batches, load_dataset
from scsteer.models import load_model

p = argparse.ArgumentParser()
p.add_argument("--run", default="tcell_uce")
p.add_argument("--layer", type=int, default=22)
p.add_argument("--bs", type=int, default=64)
p.add_argument("--root", default="results")
a = p.parse_args()

m = load_model("uce", device="cuda")
net = m.model
R = {"load_report": {k: v for k, v in m.load_report.items()}}
sd = torch.load(m.load_report["weights"], weights_only=True, map_location="cpu", mmap=True)
dk = sorted(k for k in sd if k.startswith(("binary_decoder", "gene_embedding_layer")))
R["decoder_keys"] = {k: list(sd[k].shape) for k in dk}
own = {k for k in net.state_dict() if k.startswith(("binary_decoder", "gene_embedding_layer"))}
R["decoder_keys_all_loaded"] = bool(own == set(dk)) and not m.load_report["missing_keys"] and not m.load_report["unexpected_keys"]
R["decoder_max_abs_diff_vs_ckpt"] = float(max((net.state_dict()[k].cpu().float() - sd[k].float()).abs().max() for k in dk))
del sd
print("load:", R["load_report"]["missing_keys"], R["load_report"]["unexpected_keys"], R["load_report"]["n_tensors"])
print("decoder tensors:", R["decoder_keys"], "| all loaded:", R["decoder_keys_all_loaded"], flush=True)
VARIANTS = [(gn, gf) for gf in (True, False) for gn in (False, True)]  # first = wrapper default
vname = lambda gn, gf: f"{'[gene;cell]' if gf else '[cell;gene](upstream predict)'}|gene_{'l2' if gn else 'raw'}"


def logits(X, genes, ids, offsets):
    """{variant: [N, G] logits} for raw-count rows X."""
    out = {v: np.zeros((X.shape[0], len(ids)), np.float32) for v in VARIANTS}
    L = m.n_layers - 1
    for s, e in iter_batches(X.shape[0], a.bs):
        batch = m.tokenize(X[s:e], genes, seed=0, cell_offset=int(offsets[s]))
        o = m.forward(batch, capture_layers=[L], amp=True)
        unit = o["cell_emb"].float()
        for gn, gf in VARIANTS:
            out[(gn, gf)][s:e] = m.predict_from_cell_emb(unit, ids, gene_norm=gn, gene_first=gf).cpu().numpy()
    return out, unit


# ---------------------------------------------------------------- (0) equivalence with upstream predict
import scanpy as sc

raw = sc.read_h5ad("models/verify_data/pbmc3k_raw.h5ad")
proc = sc.read_h5ad("models/verify_data/pbmc3k_processed.h5ad")
raw = raw[proc.obs_names].copy()
lab = proc.obs["louvain"].astype(str).values
X = sp.csr_matrix(raw.X)
genes = list(raw.var_names)
gid = m.gene_ids(genes)
det = np.asarray((X > 0).mean(0)).ravel()
panel = np.where((det >= 0.01) & (gid >= 0))[0]
ids = torch.as_tensor(gid[panel], device="cuda")
b = m.tokenize(X[:8], genes, seed=0, cell_offset=0)
ce = m.forward(b, amp=True)["cell_emb"].float()
with torch.no_grad():
    ge = torch.nn.functional.normalize(net.pe_embedding(ids[:300]).float(), dim=1)
    ref = torch.stack([net.predict(ce[i:i + 1].expand(len(ge), -1), ge).squeeze(-1) for i in range(len(ce))])
    gr = net.gene_embedding_layer(net.pe_embedding(ids[:300]).float())
    ref2 = torch.stack([net.binary_decoder(torch.hstack((gr, ce[i:i + 1].expand(len(gr), -1)))).squeeze(-1) for i in range(len(ce))])
mine = m.predict_from_cell_emb(ce, ids[:300], gene_norm=True, gene_first=False)
R["max_abs_diff_vs_upstream_predict"] = float((ref - mine).abs().max())
R["default_wiring"] = dict(gene_norm=m.decoder_gene_norm, gene_first=m.decoder_gene_first)
R["max_abs_diff_default_vs_explicit_hstack_gene_cell"] = float((ref2 - m.predict_from_cell_emb(ce, ids[:300])).abs().max())
print("default wiring", R["default_wiring"], "vs explicit binary_decoder(hstack((gene, cell))): max abs diff",
      R["max_abs_diff_default_vs_explicit_hstack_gene_cell"])
print("factorised vs upstream model.predict (8 cells x 300 genes): max abs diff", R["max_abs_diff_vs_upstream_predict"],
      "| logit range", float(ref.min()), float(ref.max()), flush=True)

# ---------------------------------------------------------------- (a) pbmc3k
Lg, _ = logits(X, genes, ids, np.arange(X.shape[0]))
Y = np.asarray((X[:, panel] > 0).todense())
pg = [genes[i] for i in panel]
MARK = {"CD79A": ["B cells"], "MS4A1": ["B cells"], "LYZ": ["CD14+ Monocytes", "FCGR3A+ Monocytes", "Dendritic cells"],
        "CD14": ["CD14+ Monocytes"], "FCGR3A": ["FCGR3A+ Monocytes", "NK cells"], "NKG7": ["NK cells", "CD8 T cells"],
        "GNLY": ["NK cells"], "CD3E": ["CD4 T cells", "CD8 T cells"], "CD3D": ["CD4 T cells", "CD8 T cells"],
        "IL7R": ["CD4 T cells"], "CD8A": ["CD8 T cells"], "CD8B": ["CD8 T cells"], "PPBP": ["Megakaryocytes"],
        "FCER1A": ["Dendritic cells"], "CST3": ["CD14+ Monocytes", "FCGR3A+ Monocytes", "Dendritic cells"]}
R["pbmc3k"] = {"n_cells": int(X.shape[0]), "n_panel_genes": int(len(panel)), "frac_expressed": float(Y.mean())}
for v in VARIANTS:
    Lv = Lg[v]
    r = {}
    r["per_cell_auroc_mean"] = float(np.mean([roc_auc_score(Y[i], Lv[i]) for i in range(0, len(Y), 5)]))
    # cell-independent baseline: the mean logit of each gene over all OTHER cells cannot know the cell
    mu = Lv.mean(0)
    r["per_cell_auroc_baseline_mean_logit"] = float(np.mean([roc_auc_score(Y[i], mu) for i in range(0, len(Y), 5)]))
    ok = np.where((Y.mean(0) > 0.05) & (Y.mean(0) < 0.95))[0]
    ga = np.array([roc_auc_score(Y[:, j], Lv[:, j]) for j in ok])
    r["per_gene_auroc_across_cells"] = {"n_genes": int(len(ok)), "median": float(np.median(ga)), "mean": float(ga.mean()),
                                        "frac_gt_0.6": float((ga > 0.6).mean())}
    # same, but against sequencing depth alone (number of detected genes) to see what is beyond depth
    ng = np.asarray((X > 0).sum(1)).ravel()
    gd = np.array([roc_auc_score(Y[:, j], ng) for j in ok])
    r["per_gene_auroc_depth_only_median"] = float(np.median(gd))
    mk = {}
    for g_, types in MARK.items():
        if g_ in pg:
            j = pg.index(g_)
            mk[g_] = {"types": "+".join(types), "auroc_logit_vs_celltype": float(roc_auc_score(np.isin(lab, types), Lv[:, j])),
                      "auroc_logit_vs_detected": float(roc_auc_score(Y[:, j], Lv[:, j])) if 0 < Y[:, j].mean() < 1 else None,
                      "auroc_measured_vs_celltype": float(roc_auc_score(np.isin(lab, types), np.asarray(X[:, panel[j]].todense()).ravel()))}
    r["markers"] = mk
    r["marker_auroc_mean"] = float(np.mean([x["auroc_logit_vs_celltype"] for x in mk.values()]))
    R["pbmc3k"][vname(*v)] = r
    print(f"\n(a) pbmc3k {vname(*v)}: per-cell AUROC {r['per_cell_auroc_mean']:.3f} (cell-independent baseline "
          f"{r['per_cell_auroc_baseline_mean_logit']:.3f}); per-gene AUROC across cells median "
          f"{r['per_gene_auroc_across_cells']['median']:.3f} (depth only {r['per_gene_auroc_depth_only_median']:.3f}); "
          f"marker mean {r['marker_auroc_mean']:.3f}")
    print(pd.DataFrame(mk).T.round(3).to_string(), flush=True)
del Lg, Y

# ---------------------------------------------------------------- (b) T cells: ceiling of V
S = np.load(f"{a.root}/steer/{a.run}/L{a.layer}_token/steer_tier1.npz", allow_pickle=True)
meta = pd.read_parquet(f"{a.root}/acts/{a.run}/meta.parquet")
ad = load_dataset("tcell")
genes = list(ad.var_names)
panel_genes = list(S["panel_genes"])
ids = torch.as_tensor(m.gene_ids(panel_genes), device="cuda")
assert (ids >= 0).all()
Xl = ad[:, panel_genes].X[meta["adata_idx"].values].tocsr().astype(np.float32)
lib = np.asarray(ad.X[meta["adata_idx"].values].sum(1)).ravel()
Xn = sp.diags(1e4 / np.maximum(lib, 1)) @ Xl
Xn.data = np.log1p(Xn.data)
R["tcell"] = {"n_panel_genes": len(panel_genes)}
mean_logit = {}
for k in ("val_src", "val_tgt", "test_src", "test_tgt"):
    rws = S[f"rows_{k}"]
    Lg, _ = logits(ad.X[meta.loc[rws, "adata_idx"].values].tocsr(), genes, ids, rws)
    for v in VARIANTS:
        mean_logit[(k, v)] = Lg[v].astype(np.float64).mean(0)
    if k == "test_src":  # per-cell AUROC on T cells too
        Yt = np.asarray((Xl[rws] > 0).todense())
        R["tcell"]["per_cell_auroc_test_src"] = {vname(*v): float(np.mean([roc_auc_score(Yt[i], Lg[v][i]) for i in range(0, len(Yt), 5)]))
                                                 for v in VARIANTS}
    del Lg
    print(k, "done", flush=True)
for sp_ in ("val", "test"):
    rt, rs = S[f"rows_{sp_}_tgt"], S[f"rows_{sp_}_src"]
    lfc = np.asarray(Xn[rt].mean(0)).ravel() - np.asarray(Xn[rs].mean(0)).ravel()
    ddet = np.asarray((Xl[rt] > 0).mean(0)).ravel() - np.asarray((Xl[rs] > 0).mean(0)).ravel()
    up = lfc > np.quantile(lfc, 0.9)
    for v in VARIANTS:
        d = mean_logit[(f"{sp_}_tgt", v)] - mean_logit[(f"{sp_}_src", v)]
        r = dict(spearman_vs_logFC=float(stats.spearmanr(d, lfc)[0]), pearson_vs_logFC=float(stats.pearsonr(d, lfc)[0]),
                 spearman_vs_detection_diff=float(stats.spearmanr(d, ddet)[0]),
                 auroc_top10pct_up=float(roc_auc_score(up, d)),
                 spearman_base_logit_vs_detection=float(stats.spearmanr(mean_logit[(f"{sp_}_src", v)],
                                                                         np.asarray((Xl[rs] > 0).mean(0)).ravel())[0]))
        R["tcell"][f"{sp_}|{vname(*v)}"] = r
        print(f"(b) tcell {sp_} {vname(*v)}:", {k_: round(x, 3) for k_, x in r.items()}, flush=True)
json.dump(R, open(f"{a.root}/report/uce_decoder_validation.json", "w"), indent=1)
print("DONE", flush=True)
