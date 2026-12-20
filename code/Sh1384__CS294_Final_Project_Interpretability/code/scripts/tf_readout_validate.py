"""Validate candidate NATIVE expression readouts of TranscriptFormer on UNSTEERED real cells (GPU).

Heads in the tf-sapiens checkpoint: gene_id_head (h_j -> next-gene logits over the vocabulary) and the count head mu
(gene bias + MLP([h_j ; gene_emb(g)]) -> logit; softmax over the sentence x total count = mean count).

Candidates (per cell x panel gene):
  A   gene head on the mean-pooled final state (cell_emb): log-softmax over the vocabulary
  A2  gene head per position, log-prob averaged over the cell's valid positions (position-level, reference)
  A3  gene head at the cell's LAST valid position (next-gene distribution after the whole sentence)
  B   count head per position as pretrained: predicted mean count of each PRESENT gene (NaN where absent);
      Bl = log1p of it
  C   count head on (cell_emb, gene embedding of each panel gene): raw logit; Cs = log-softmax over the panel
(a) pbmc3k: marker AUROC (marker's cell types vs rest) + Spearman over panel genes between the readout's
    cell-type-vs-rest difference and the measured logFC.
(b) Cano-Gamez T cells: Spearman(mean readout activated - mean readout resting, measured logFC) on held-out
    donors = ceiling for V; at max_len 2047 and 768 (length-capped).
    PYTHONPATH=src python scripts/tf_readout_validate.py
"""
import argparse
import json

import anndata
import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch
from scipy import stats
from sklearn.metrics import roc_auc_score

from scsteer.common import iter_batches, load_dataset
from scsteer.models import load_model

p = argparse.ArgumentParser()
p.add_argument("--n", type=int, default=600)
p.add_argument("--bs", type=int, default=16)
p.add_argument("--out", default="results/report/tf_readout_validation.json")
a = p.parse_args()
m = load_model("transcriptformer", device="cuda")
net = m.model
CANDS = ["A", "A2", "A3", "B", "Bl", "C", "Cs"]
RES = {}


def lognorm(X):
    X = sp.csr_matrix(X).astype(np.float32)
    X = sp.diags(1e4 / np.maximum(np.asarray(X.sum(1)).ravel(), 1)) @ X
    X.data = np.log1p(X.data)
    return X


def readouts(X, genes, panel_cols, max_len, offsets=None):
    """X raw counts [N, G]; returns {cand: [N, P] float32} (NaN = undefined for that cell)."""
    gid = m.gene_ids(genes)
    pid = torch.as_tensor(gid[panel_cols], device="cuda")
    N, P = X.shape[0], len(panel_cols)
    col2p = np.full(len(genes) + 1, -1, np.int64)
    col2p[panel_cols] = np.arange(P)
    out = {k: np.full((N, P), np.nan, np.float32) for k in CANDS}
    for s, e in iter_batches(N, a.bs):
        batch = m.tokenize(X[s:e], genes, max_len=max_len, seed=0, cell_offset=int(s if offsets is None else offsets[s]))
        o = m.forward(batch, capture_layers=[m.n_layers - 1], return_expr=True, amp=True)
        ce = o["cell_emb"].float()
        h = o["acts"][m.n_layers - 1].float()  # [B, L, D] final states
        pad = batch["padding_mask"]
        out["A"][s:e] = m.gene_head_logprobs(ce, pid).cpu().numpy()
        lg = m.count_head_logits(ce, pid)
        out["C"][s:e] = lg.cpu().numpy()
        out["Cs"][s:e] = torch.log_softmax(lg, -1).cpu().numpy()
        if s == 0:  # the split first Linear must equal the literal mu.logits on the concatenation
            ref = net.mu.logits(torch.cat([ce[:2, None, :].expand(2, 64, -1),
                                           net.gene_embeddings(pid[:64])[None].expand(2, -1, -1).float()], -1), pid[:64])
            print("count_head_logits vs literal mu.logits max abs diff:", float((ref - lg[:2, :64]).abs().max()), flush=True)
        for i in range(e - s):
            v = ~pad[i]
            lp = m.gene_head_logprobs(h[i, v], pid)  # [n_valid, P]
            out["A2"][s + i] = lp.mean(0).cpu().numpy()
            out["A3"][s + i] = lp[-1].cpu().numpy()
        cols = batch["gene_cols"].cpu().numpy()
        pc = col2p[cols]
        rr, pp = np.nonzero(pc >= 0)
        ex = o["expr"].float().cpu().numpy()
        out["B"][s:e][rr, pc[rr, pp]] = ex[rr, pp]
        out["Bl"][s:e][rr, pc[rr, pp]] = np.log1p(ex[rr, pp])
    return out


def colmean(M):
    with np.errstate(invalid="ignore"):
        n = np.isfinite(M).sum(0)
        return np.where(n >= 5, np.nansum(M, 0) / np.maximum(n, 1), np.nan)


def spear(d, ref):
    ok = np.isfinite(d) & np.isfinite(ref)
    return float(stats.spearmanr(d[ok], ref[ok])[0]), int(ok.sum())


# ------------------------------------------------------------------ (a) pbmc3k
raw = anndata.read_h5ad("models/verify_data/pbmc3k_raw.h5ad")
proc = anndata.read_h5ad("models/verify_data/pbmc3k_processed.h5ad")
raw = raw[proc.obs_names].copy()
labels = proc.obs["louvain"].astype(str).values
X = sp.csr_matrix(raw.X)
genes = list(raw.var_names)
gid = m.gene_ids(genes)
det = np.asarray((X > 0).mean(0)).ravel()
T = ["CD4 T cells", "CD8 T cells"]
markers = {"CD79A": ["B cells"], "MS4A1": ["B cells"], "LYZ": ["CD14+ Monocytes", "FCGR3A+ Monocytes", "Dendritic cells"],
           "CD14": ["CD14+ Monocytes"], "CST3": ["CD14+ Monocytes", "FCGR3A+ Monocytes", "Dendritic cells"],
           "NKG7": ["NK cells", "CD8 T cells"], "GNLY": ["NK cells"], "CD3E": T, "CD3D": T, "IL7R": ["CD4 T cells"],
           "CD8A": ["CD8 T cells"], "FCGR3A": ["FCGR3A+ Monocytes", "NK cells"], "MS4A7": ["FCGR3A+ Monocytes"],
           "FCER1A": ["Dendritic cells"], "PPBP": ["Megakaryocytes"]}
panel = np.where((det >= 0.01) & (gid >= 0))[0]
pg = [genes[i] for i in panel]
gi = {g: i for i, g in enumerate(pg)}
print(f"pbmc3k {X.shape}; panel {len(panel)}; markers in panel {[g for g in markers if g in gi]}", flush=True)
RO = readouts(X, genes, panel, 2047)
Xl = lognorm(X)[:, panel].toarray()
RO["TRUE"] = Xl
pb = {}
for c in CANDS + ["TRUE"]:
    au = {}
    for g, pos in markers.items():
        if g not in gi:
            continue
        y = np.isin(labels, pos)
        v = RO[c][:, gi[g]]
        ok = np.isfinite(v)
        au[g] = float(roc_auc_score(y[ok], v[ok])) if ok.sum() > 20 and 0 < y[ok].sum() < ok.sum() else np.nan
    ct = {}
    for typ in ("B cells", "CD14+ Monocytes", "NK cells", "CD4 T cells"):
        y = labels == typ
        ct[typ] = spear(colmean(RO[c][y]) - colmean(RO[c][~y]), Xl[y].mean(0) - Xl[~y].mean(0))[0]
    pb[c] = dict(marker_auroc=au, marker_auroc_mean=float(np.nanmean(list(au.values()))),
                 n_markers_above_half=int(np.sum(np.array(list(au.values())) > 0.5)), n_markers=len(au),
                 celltype_vs_rest_spearman=ct, celltype_vs_rest_spearman_mean=float(np.mean(list(ct.values()))))
    print(f"pbmc3k {c:5s} marker AUROC mean {pb[c]['marker_auroc_mean']:.3f} ({pb[c]['n_markers_above_half']}/{len(au)} > 0.5) | "
          f"type-vs-rest Spearman {({k: round(v, 3) for k, v in ct.items()})}", flush=True)
    print("        ", {k: round(v, 3) for k, v in au.items()}, flush=True)
RES["pbmc3k"] = pb
del RO, Xl

# ------------------------------------------------------------------ (b) T cells: ceiling for V
ad = load_dataset("tcell")
genes = list(ad.var_names)
meta = pd.read_parquet("results/acts/tcell_transcriptformer/meta.parquet")
trn = meta.index[meta["split"] == "train"].values
det = np.asarray((ad.X[meta.loc[trn, "adata_idx"].values] > 0).mean(0)).ravel()
gid = m.gene_ids(genes)
panel = np.where((det >= 0.01) & (gid >= 0))[0]  # same panel as scripts/04_steer.py
print(f"tcell panel {len(panel)}", flush=True)
rng = np.random.default_rng(0)
Xall = ad.X[meta["adata_idx"].values].tocsr()
Xl = lognorm(Xall)[:, panel].tocsr()
tc = {}
for max_len in (2047, 768):
    for split in ("test", "val"):
        r0 = np.sort(rng.choice(meta.index[(meta["split"] == split) & (meta["y"] == 0)].values, a.n, replace=False))
        r1 = np.sort(rng.choice(meta.index[(meta["split"] == split) & (meta["y"] == 1)].values, a.n, replace=False))
        real = np.asarray(Xl[r1].mean(0)).ravel() - np.asarray(Xl[r0].mean(0)).ravel()
        R0 = readouts(Xall[r0], genes, panel, max_len, offsets=r0)
        R1 = readouts(Xall[r1], genes, panel, max_len, offsets=r1)
        for c in CANDS:
            rho, n = spear(colmean(R1[c]) - colmean(R0[c]), real)
            tc[f"{c}|len{max_len}|{split}"] = dict(spearman=rho, n_genes=n)
            print(f"tcell max_len {max_len} {split:4s} {c:3s} ceiling Spearman {rho:.3f} (n genes {n})", flush=True)
RES["tcell_ceiling"] = tc
json.dump(RES, open(a.out, "w"), indent=1)
print("DONE", a.out, flush=True)
