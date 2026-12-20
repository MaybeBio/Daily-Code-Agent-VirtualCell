"""Statistical tests of the input wiring of UCE's binary expression decoder (GPU). Complements
scripts/uce_decoder_validate.py; does not touch the wrapper. Writes results/report/uce_decoder_wiring_provenance.json
(key "tests"; an existing "public_record" key is preserved).

Wirings scored (cell vector always the unit-norm X_uce): input order {[gene;cell] (wrapper), [cell;gene] (literal
upstream model.predict)} x gene vector {gene_embedding_layer(pe) ("after"), encoder(pe) (the transformer's input
token MLP, the only other 5120->1280 map in the checkpoint)} x token embedding {raw, L2-normalised}. The protein
embedding BEFORE gene_embedding_layer is 5120-d and cannot enter the decoder (first Linear takes 1280 + 1280), so
"before" is recorded as dimensionally impossible rather than scored.

 1  permutation null (200 draws, each wiring): permute which panel gene each decoder column is assigned to, recompute
    (i) pbmc3k mean marker AUROC (ii) T-cell ceiling Spearman(activated - resting mean logit, measured logFC), val
    and test donor. Also a stricter null that permutes only among genes of the same detection-rate decile.
 2  the same two statistics for all wirings on both checkpoints.
 3  pbmc3k per-cell AUROC of the logit for expressed vs non-expressed panel genes against cell-independent priors:
    leave-one-cell-out pbmc3k detection frequency (in-distribution oracle prior), detection frequency in an unrelated
    dataset (the T cells), and the wiring's own mean logit over the other cells.
"""
import itertools
import json
import os

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import torch
from scipy import stats
from sklearn.metrics import roc_auc_score

from scsteer.common import iter_batches, load_dataset
from scsteer.models import load_model

OUT = "results/report/uce_decoder_wiring_provenance.json"
NPERM = 200
ORDERS = ("gene;cell", "cell;gene")
MLPS = ("gene_embedding_layer", "encoder")
NORMS = ("raw", "l2")
WIRINGS = list(itertools.product(ORDERS, MLPS, NORMS))
wname = lambda w: f"[{w[0]}]|{w[1]}|pe_{w[2]}"
DEFAULT = ("gene;cell", "gene_embedding_layer", "raw")
LITERAL = ("cell;gene", "gene_embedding_layer", "l2")  # upstream predict as fed by upstream conventions (l2 tokens)
MARK = {"CD79A": ["B cells"], "MS4A1": ["B cells"], "LYZ": ["CD14+ Monocytes", "FCGR3A+ Monocytes", "Dendritic cells"],
        "CD14": ["CD14+ Monocytes"], "FCGR3A": ["FCGR3A+ Monocytes", "NK cells"], "NKG7": ["NK cells", "CD8 T cells"],
        "GNLY": ["NK cells"], "CD3E": ["CD4 T cells", "CD8 T cells"], "CD3D": ["CD4 T cells", "CD8 T cells"],
        "IL7R": ["CD4 T cells"], "CD8A": ["CD8 T cells"], "CD8B": ["CD8 T cells"], "PPBP": ["Megakaryocytes"],
        "FCER1A": ["Dendritic cells"], "CST3": ["CD14+ Monocytes", "FCGR3A+ Monocytes", "Dendritic cells"]}


def cell_embs(m, X, genes, offsets, bs=64):
    out = []
    for s, e in iter_batches(X.shape[0], bs):
        b = m.tokenize(X[s:e], genes, seed=0, cell_offset=int(offsets[s]))
        out.append(m.forward(b, amp=True)["cell_emb"].float())
    return torch.cat(out)


@torch.no_grad()
def decode(net, ce, ids, w, reduce=None, chunk=512):
    """logits [cells, genes] (or their mean over cells if reduce == 'mean') for wiring w, by explicit hstack."""
    order, mlp, norm = w
    pe = net.pe_embedding(ids).float()
    if norm == "l2":
        pe = torch.nn.functional.normalize(pe, dim=1)
    ge = getattr(net, mlp)(pe)  # [G, 1280]
    blk0, rest = net.binary_decoder[0], net.binary_decoder[1:]
    lin, dc = blk0[0], ce.shape[1]
    Wc, Wg = (lin.weight[:, :dc], lin.weight[:, dc:]) if order == "cell;gene" else (lin.weight[:, ge.shape[1]:], lin.weight[:, :ge.shape[1]])
    hg = ge @ Wg.t()
    out = []
    for s in range(0, len(ce), 64):
        hc = ce[s:s + 64] @ Wc.t() + lin.bias
        out.append(torch.cat([rest(blk0[1:](hc[:, None] + hg[None, g:g + chunk])).squeeze(-1) for g in range(0, len(ids), chunk)], 1).double())
    L = torch.cat(out)
    return L.mean(0).cpu().numpy() if reduce == "mean" else L.float().cpu().numpy()


def null_summary(obs, null):
    null = np.asarray(null)
    return dict(observed=float(obs), null_mean=float(null.mean()), null_sd=float(null.std()), null_min=float(null.min()),
                null_p99=float(np.quantile(null, 0.99)), null_max=float(null.max()),
                empirical_p=float((1 + (null >= obs).sum()) / (1 + len(null))), n_perm=int(len(null)),
                z=float((obs - null.mean()) / max(null.std(), 1e-12)))


def strat_perm(rng, bins):
    """permutation of range(len(bins)) that only exchanges indices within the same bin"""
    p = np.arange(len(bins))
    for b in np.unique(bins):
        ix = np.where(bins == b)[0]
        p[ix] = rng.permutation(ix)
    return p


def per_cell_auroc(Y, score):
    """AUROC per row of Y [cells, genes] with per-row scores [cells, genes] (rank-based, exact with ties)."""
    r = stats.rankdata(score, axis=1)
    n1 = Y.sum(1)
    n0 = Y.shape[1] - n1
    return ((r * Y).sum(1) - n1 * (n1 + 1) / 2) / (n1 * n0)


# ---------------------------------------------------------------- data
raw = sc.read_h5ad("models/verify_data/pbmc3k_raw.h5ad")
proc = sc.read_h5ad("models/verify_data/pbmc3k_processed.h5ad")
raw = raw[proc.obs_names].copy()
lab = proc.obs["louvain"].astype(str).values
Xp = sp.csr_matrix(raw.X)
genes_p = list(raw.var_names)

S = np.load("results/steer/tcell_uce/L22_token/steer_tier1.npz", allow_pickle=True)
meta = pd.read_parquet("results/acts/tcell_uce/meta.parquet")
ad = load_dataset("tcell")
genes_t = list(ad.var_names)
panel_t = list(S["panel_genes"])
Xl = ad[:, panel_t].X[meta["adata_idx"].values].tocsr().astype(np.float32)
lib = np.asarray(ad.X[meta["adata_idx"].values].sum(1)).ravel()
Xn = sp.diags(1e4 / np.maximum(lib, 1)) @ Xl
Xn.data = np.log1p(Xn.data)
# external (not pbmc3k) gene-frequency prior: detection rate over the T-cell dataset
tdet = pd.Series(np.asarray((ad.X > 0).mean(0)).ravel(), index=[g.upper() for g in genes_t])
tdet = tdet[~tdet.index.duplicated()]
LFC, DETT = {}, {}
for sp_ in ("val", "test"):
    rt, rs = S[f"rows_{sp_}_tgt"], S[f"rows_{sp_}_src"]
    LFC[sp_] = np.asarray(Xn[rt].mean(0)).ravel() - np.asarray(Xn[rs].mean(0)).ravel()
    DETT[sp_] = np.asarray((Xl[np.concatenate([rt, rs])] > 0).mean(0)).ravel()

R = {"n_perm": NPERM, "default_wiring": wname(DEFAULT), "literal_upstream_wiring": wname(LITERAL),
     "before_gene_embedding_layer": "not scorable: pe_embedding rows are 5120-d, binary_decoder[0] takes 1280 (cell) + 1280 (gene)",
     "checkpoints": {}}
for variant in ("uce", "uce_4l"):
    try:
        m = load_model(variant, device="cuda")
    except FileNotFoundError as e:
        R["checkpoints"][variant] = {"skipped": str(e)}
        continue
    net = m.model
    rng = np.random.default_rng(0)
    C = {"decoder_first_linear_in": int(net.binary_decoder[0][0].weight.shape[1]), "pe_dim": int(net.pe_embedding.weight.shape[1]),
         "wirings": {}}
    # ---- pbmc3k
    gid = m.gene_ids(genes_p)
    det = np.asarray((Xp > 0).mean(0)).ravel()
    panel = np.where((det >= 0.01) & (gid >= 0))[0]
    pg = [genes_p[i] for i in panel]
    ids_p = torch.as_tensor(gid[panel], device="cuda")
    Y = np.asarray((Xp[:, panel] > 0).todense())
    n = Y.shape[0]
    ce_p = cell_embs(m, Xp, genes_p, np.arange(n))
    chk = float((torch.as_tensor(decode(net, ce_p[:16], ids_p[:500], DEFAULT), device="cuda") - m.predict_from_cell_emb(ce_p[:16], ids_p[:500])).abs().max())
    C["max_abs_diff_default_vs_wrapper"] = chk
    assert chk < 1e-3, chk
    mk_j = np.array([pg.index(g) for g in MARK if g in pg])
    mk_y = [np.isin(lab, MARK[g]) for g in MARK if g in pg]
    bins_p = np.searchsorted(np.quantile(Y.mean(0), np.linspace(0, 1, 11)[1:-1]), Y.mean(0))
    # priors (cell-independent): leave-one-cell-out detection frequency; T-cell-dataset detection frequency
    loo = (Y.sum(0)[None] - Y) / (n - 1)
    ext = tdet.reindex([g.upper() for g in pg]).fillna(0).values
    a_loo, a_ext = per_cell_auroc(Y, loo), per_cell_auroc(Y, np.broadcast_to(ext, Y.shape))
    C["pbmc3k"] = {"n_cells": int(n), "n_panel_genes": int(len(panel)), "n_markers": int(len(mk_j)),
                   "prior_per_cell_auroc_mean": {"loo_pbmc3k_detection_freq": float(a_loo.mean()),
                                                 "tcell_dataset_detection_freq": float(a_ext.mean())},
                   "frac_panel_genes_in_tcell_dataset": float(np.isin([g.upper() for g in pg], tdet.index).mean())}
    # ---- T cells
    ids_t = torch.as_tensor(m.gene_ids(panel_t), device="cuda")
    assert (ids_t >= 0).all()
    ce_t = {k: cell_embs(m, ad.X[meta.loc[S[f"rows_{k}"], "adata_idx"].values].tocsr(), genes_t, S[f"rows_{k}"])
            for k in ("val_src", "val_tgt", "test_src", "test_tgt")}
    bins_t = {s_: np.searchsorted(np.quantile(DETT[s_], np.linspace(0, 1, 11)[1:-1]), DETT[s_]) for s_ in LFC}
    perms_p = [rng.permutation(len(panel)) for _ in range(NPERM)]
    sperms_p = [strat_perm(rng, bins_p) for _ in range(NPERM)]
    perms_t = [rng.permutation(len(panel_t)) for _ in range(NPERM)]
    sperms_t = {s_: [strat_perm(rng, bins_t[s_]) for _ in range(NPERM)] for s_ in LFC}
    for w in WIRINGS:
        Lv = decode(net, ce_p, ids_p, w)
        marker = lambda cols: float(np.mean([roc_auc_score(y, Lv[:, j]) for y, j in zip(mk_y, cols)]))
        r = {"marker_auroc": null_summary(marker(mk_j), [marker(p[mk_j]) for p in perms_p]),
             "marker_auroc_detection_stratified_null": null_summary(marker(mk_j), [marker(p[mk_j]) for p in sperms_p])}
        # (3) per-cell AUROC vs priors
        a = per_cell_auroc(Y, Lv)
        own = (Lv.sum(0)[None] - Lv) / (n - 1)  # the wiring's own cell-independent part (mean logit of other cells)
        a_own = per_cell_auroc(Y, own)
        a_res = per_cell_auroc(Y, Lv - own)  # cell-specific part only
        r["per_cell_auroc"] = dict(mean=float(a.mean()), median=float(np.median(a)),
                                   vs_loo_pbmc3k_detection_freq=dict(prior_mean=float(a_loo.mean()), mean_diff=float((a - a_loo).mean()),
                                                                     frac_cells_decoder_gt_prior=float((a > a_loo).mean())),
                                   vs_tcell_dataset_detection_freq=dict(prior_mean=float(a_ext.mean()), mean_diff=float((a - a_ext).mean()),
                                                                        frac_cells_decoder_gt_prior=float((a > a_ext).mean())),
                                   vs_own_mean_logit_other_cells=dict(prior_mean=float(a_own.mean()), mean_diff=float((a - a_own).mean()),
                                                                      frac_cells_decoder_gt_prior=float((a > a_own).mean())),
                                   cell_specific_residual_auroc_mean=float(a_res.mean()),
                                   frac_cells_residual_auroc_gt_half=float((a_res > 0.5).mean()),
                                   spearman_mean_logit_vs_detection_freq=float(stats.spearmanr(Lv.mean(0), Y.mean(0))[0]))
        del Lv, own
        ml = {k: decode(net, ce_t[k], ids_t, w, reduce="mean") for k in ce_t}
        for s_ in ("val", "test"):
            d = ml[f"{s_}_tgt"] - ml[f"{s_}_src"]
            rd, rl = stats.rankdata(d), stats.rankdata(LFC[s_])
            obs = float(np.corrcoef(rd, rl)[0, 1])
            r[f"tcell_ceiling_spearman_{s_}"] = null_summary(obs, [np.corrcoef(rd[p], rl)[0, 1] for p in perms_t])
            r[f"tcell_ceiling_spearman_{s_}_detection_stratified_null"] = null_summary(
                obs, [np.corrcoef(rd[p], rl)[0, 1] for p in sperms_t[s_]])
        C["wirings"][wname(w)] = r
        pc = r["per_cell_auroc"]
        print(f"{variant} {wname(w):48s} marker {r['marker_auroc']['observed']:.3f} (null max {r['marker_auroc']['null_max']:.3f} "
              f"p {r['marker_auroc']['empirical_p']:.4f}) | rho val {r['tcell_ceiling_spearman_val']['observed']:.3f} test "
              f"{r['tcell_ceiling_spearman_test']['observed']:.3f} (null max {r['tcell_ceiling_spearman_test']['null_max']:.3f}) | "
              f"per-cell {pc['mean']:.3f} vs loo-freq {a_loo.mean():.3f} (frac> {pc['vs_loo_pbmc3k_detection_freq']['frac_cells_decoder_gt_prior']:.3f}) "
              f"ext-freq {a_ext.mean():.3f} (frac> {pc['vs_tcell_dataset_detection_freq']['frac_cells_decoder_gt_prior']:.3f}) "
              f"own {pc['vs_own_mean_logit_other_cells']['prior_mean']:.3f} (frac> {pc['vs_own_mean_logit_other_cells']['frac_cells_decoder_gt_prior']:.3f}) "
              f"resid {pc['cell_specific_residual_auroc_mean']:.3f}", flush=True)
    R["checkpoints"][variant] = C
    del m, net, ce_p, ce_t
    torch.cuda.empty_cache()

prev = json.load(open(OUT)) if os.path.exists(OUT) else {}
prev["tests"] = R
json.dump(prev, open(OUT, "w"), indent=1)
print("DONE", flush=True)
