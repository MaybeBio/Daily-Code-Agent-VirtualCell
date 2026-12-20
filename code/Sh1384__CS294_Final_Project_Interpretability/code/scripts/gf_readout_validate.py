"""Validation of candidate NATIVE expression readouts for Geneformer on UNSTEERED real cells (GPU).

Candidates (pretrained MLM head, cls.predictions, used as is; logits of panel genes):
  A  cls      : head applied to the final-layer <cls> hidden state (= cell_emb)
  B  posmean  : head logits averaged over all gene positions of the final layer (exact: the decoder is linear, so
                this is decoder(mean over gene positions of transform(h)))
  Bh posmean_h: head applied to the MEAN final hidden state over gene positions (approximation of B that fits the
                predict_from_cell_emb(emb, gene_ids) interface)
(a) pbmc3k: marker AUROC vs cell type; per-cell Spearman(readout, actual median-normalised expression) on the panel.
(b) Cano-Gamez T cells: Spearman(mean readout real activated - mean readout real resting, measured logFC) on the
    val / test cells and gene panel used by stage 4 (ceiling for V).
No steering result is read or produced here.
"""
import argparse
import json
import warnings

import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch
from scipy import stats
from sklearn.metrics import roc_auc_score

warnings.filterwarnings("ignore")
REPO = "/home/sgoudarzi/CS294_Final_Project_Interpretability"
p = argparse.ArgumentParser()
p.add_argument("--run", default="tcell_geneformer")
p.add_argument("--max_len", type=int, default=2048)
p.add_argument("--bs", type=int, default=64)
p.add_argument("--out", default="results/report/tcell_geneformer_native_readout_validation.json")
a = p.parse_args()

from scsteer.common import iter_batches, load_dataset
from scsteer.models import load_model

m = load_model("geneformer", device="cuda")
LAST = m.n_layers - 1
CANDS = ("cls", "posmean", "posmean_h")


@torch.no_grad()
def readouts(X, genes, ids, offset_rows=None):
    """dict cand -> [N, n_genes] float32 logits of token ids ``ids`` for the cells of X (raw counts)."""
    ids_t = torch.as_tensor(ids, device="cuda")
    out = {c: np.zeros((X.shape[0], len(ids)), np.float32) for c in CANDS}
    for s, e in iter_batches(X.shape[0], a.bs):
        b = m.tokenize(X[s:e], genes, max_len=a.max_len, seed=0,
                       cell_offset=int(offset_rows[s]) if offset_rows is not None else s)
        o = m.forward(b, capture_layers=[LAST], return_expr=False, amp=True)
        h = o["acts"][LAST]
        assert torch.equal(h[:, 0], o["cell_emb"])
        with torch.autocast("cuda", dtype=torch.float16):
            w = m.gene_token_mask(b).unsqueeze(-1)
            den = w.sum(1).clamp(min=1)
            t = m.mlm_transform(h)
            out["cls"][s:e] = m.mlm_decode(t[:, 0].float(), ids_t).cpu().numpy()
            out["posmean"][s:e] = m.mlm_decode(((t.float() * w).sum(1) / den), ids_t).cpu().numpy()
            hm = (h.float() * w).sum(1) / den
            out["posmean_h"][s:e] = m.mlm_decode(m.mlm_transform(hm).float(), ids_t).cpu().numpy()
    return out


def norm_expr(X):
    lib = np.asarray(X.sum(1)).ravel()
    Xn = sp.diags(1e4 / np.maximum(lib, 1)) @ X.tocsr().astype(np.float32)
    Xn.data = np.log1p(Xn.data)
    return Xn


def rowwise_spearman(A, B):
    return np.array([stats.spearmanr(A[i], B[i])[0] for i in range(A.shape[0])])


RES = {}
# ------------------------------------------------------------------ (a) pbmc3k
import scanpy as sc

sc.settings.datasetdir = f"{REPO}/models/verify_data"
raw = sc.datasets.pbmc3k()
proc = sc.datasets.pbmc3k_processed()
raw = raw[proc.obs_names].copy()
lab = proc.obs["louvain"].astype(str).values
X = sp.csr_matrix(raw.X)
genes = list(raw.var_names)
gid = m._gene_map(genes).copy()
det = np.asarray((X > 0).mean(0)).ravel()
panel = np.where((det >= 0.01) & (gid >= 0))[0]
pg = [genes[i] for i in panel]
gi = {g: i for i, g in enumerate(pg)}
print(f"pbmc3k {X.shape}; panel {len(panel)}; labels {dict(pd.Series(lab).value_counts())}", flush=True)
RO = readouts(X, genes, gid[panel])
Xn = norm_expr(X)[:, panel].toarray()
# Geneformer's own input scale: counts / total * 1e4 / gene median
Xg = (sp.diags(1e4 / np.maximum(np.asarray(X.sum(1)).ravel(), 1)) @ X.astype(np.float32))[:, panel].toarray()
Xg = Xg / m._token_median[gid[panel]][None, :]
MARK = {"CD79A": ["B cells"], "MS4A1": ["B cells"], "LYZ": ["CD14+ Monocytes", "FCGR3A+ Monocytes", "Dendritic cells"],
        "CD14": ["CD14+ Monocytes"], "FCGR3A": ["FCGR3A+ Monocytes", "NK cells"], "NKG7": ["NK cells", "CD8 T cells"],
        "GNLY": ["NK cells"], "CD3E": ["CD4 T cells", "CD8 T cells"], "CD3D": ["CD4 T cells", "CD8 T cells"],
        "CD8A": ["CD8 T cells"], "IL7R": ["CD4 T cells"], "FCER1A": ["Dendritic cells"], "PPBP": ["Megakaryocytes"]}
rows = []
for g, pos in MARK.items():
    if g not in gi:
        continue
    y = np.isin(lab, pos)
    r = dict(gene=g, positive="+".join(pos), n_pos=int(y.sum()), auroc_measured=roc_auc_score(y, Xn[:, gi[g]]))
    for c in CANDS:
        r[f"auroc_{c}"] = roc_auc_score(y, RO[c][:, gi[g]])
        # control: the gene removed from the comparison of "is it just in the input": cells where gene has 0 counts
        z = Xn[:, gi[g]] == 0
        r[f"auroc_{c}_zero_cells"] = (roc_auc_score(y[z], RO[c][z, gi[g]])
                                      if 5 <= y[z].sum() < z.sum() - 5 else np.nan)
    rows.append(r)
mk = pd.DataFrame(rows)
pd.set_option("display.width", 250)
print(mk.round(3).to_string(), flush=True)
RES["pbmc3k"] = dict(n_cells=int(X.shape[0]), n_panel=len(panel), markers=mk.to_dict("records"))
for c in CANDS:
    R_ = RO[c]
    sp_cell = rowwise_spearman(R_, Xg)
    expd = Xg > 0
    sp_expr = np.array([stats.spearmanr(R_[i, expd[i]], Xg[i, expd[i]])[0] for i in range(len(R_))])
    Rc, Xc = R_ - R_.mean(0), Xn - Xn.mean(0)  # gene-centred: cell-specific information only
    sp_cent = rowwise_spearman(Rc, Xc)
    sp_gene = np.array([stats.spearmanr(R_[:, j], Xn[:, j])[0] for j in range(R_.shape[1])])
    d = dict(mean_marker_auroc=float(mk[f"auroc_{c}"].mean()),
             mean_marker_auroc_zero_cells=float(mk[f"auroc_{c}_zero_cells"].mean()),
             percell_spearman_panel=float(np.nanmedian(sp_cell)),
             percell_spearman_expressed_genes=float(np.nanmedian(sp_expr)),
             percell_spearman_gene_centred=float(np.nanmedian(sp_cent)),
             pergene_spearman_across_cells_median=float(np.nanmedian(sp_gene)))
    RES["pbmc3k"][c] = d
    print("pbmc3k", c, {k: round(v, 3) for k, v in d.items()}, flush=True)
RES["pbmc3k"]["mean_marker_auroc_measured"] = float(mk["auroc_measured"].mean())

# ------------------------------------------------------------------ (b) T cells: ceiling for V
src = f"results/acts/{a.run}"
meta = pd.read_parquet(f"{src}/meta.parquet")
ad = load_dataset("tcell")
genes = list(ad.var_names)
S = np.load(f"results/steer/{a.run}/L5_token/steer_tier1.npz", allow_pickle=True)  # rows + panel of stage 4 only
panel_genes = list(S["panel_genes"])
ids = m.gene_ids(panel_genes)
assert (ids >= 0).all()
Xp = ad[:, panel_genes].X[meta["adata_idx"].values].tocsr().astype(np.float32)
lib = np.asarray(ad.X[meta["adata_idx"].values].sum(1)).ravel()
Xp = sp.diags(1e4 / np.maximum(lib, 1)) @ Xp
Xp.data = np.log1p(Xp.data)
RES["tcell"] = dict(n_panel=len(panel_genes))
mean_ro = {}
for sp_ in ("val", "test"):
    rs, rt = S[f"rows_{sp_}_src"], S[f"rows_{sp_}_tgt"]
    real = np.asarray(Xp[rt].mean(0)).ravel() - np.asarray(Xp[rs].mean(0)).ravel()
    ro = {}
    for k, rws in (("src", rs), ("tgt", rt)):
        ro[k] = readouts(ad.X[meta.loc[rws, "adata_idx"].values].tocsr(), genes, ids, offset_rows=rws)
    RES["tcell"][sp_] = dict(n_src=len(rs), n_tgt=len(rt))
    for c in CANDS:
        d = ro["tgt"][c].mean(0) - ro["src"][c].mean(0)
        rho = float(stats.spearmanr(d, real)[0])
        top = np.argsort(-np.abs(real))[:500]
        up = real > np.quantile(real, 0.9)
        RES["tcell"][sp_][c] = dict(ceiling_spearman=rho, pearson=float(np.corrcoef(d, real)[0, 1]),
                                    spearman_top500_absLFC=float(stats.spearmanr(d[top], real[top])[0]),
                                    auroc_top10pct_up=float(roc_auc_score(up, d)))
        mean_ro[(sp_, c)] = d
        print("tcell", sp_, c, {k: round(v, 3) for k, v in RES["tcell"][sp_][c].items()}, flush=True)
for c in CANDS:
    RES["tcell"][c] = dict(ceiling_spearman_mean=float(np.mean([RES["tcell"][s][c]["ceiling_spearman"] for s in ("val", "test")])),
                           delta_val_vs_test_spearman=float(stats.spearmanr(mean_ro[("val", c)], mean_ro[("test", c)])[0]))
    print("tcell", c, RES["tcell"][c], flush=True)
json.dump(RES, open(a.out, "w"), indent=1)
print("DONE", a.out, flush=True)
