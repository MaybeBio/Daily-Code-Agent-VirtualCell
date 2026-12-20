"""Diagnostic only (not used by the pipeline): does ANY plausible wiring of UCE's binary expression decoder give an
informative readout on pbmc3k?  Upstream ``model.predict`` fixes binary_decoder(hstack((cell, gene_embedding_layer(g))));
its training code is not public, so the normalisations are not documented. Grid:
  checkpoint {33l, 4l} x gene token embedding {l2, raw} x gene MLP {gene_embedding_layer (upstream), encoder}
  x cell vector {unit (upstream X_uce), unnorm decoder output, final CLS hidden state, mean-pooled gene-token
  decoder output (unit)} x order {cell;gene (upstream), gene;cell}
Reported per wiring: per-cell AUROC expressed vs not (and the cell-independent baseline = mean logit over cells),
median per-gene AUROC across cells, mean marker AUROC vs cell type. Writes results/report/uce_decoder_diag.csv."""
import itertools
import sys

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import torch
from sklearn.metrics import roc_auc_score

from scsteer.common import iter_batches
from scsteer.models import load_model

raw = sc.read_h5ad("models/verify_data/pbmc3k_raw.h5ad")
proc = sc.read_h5ad("models/verify_data/pbmc3k_processed.h5ad")
raw = raw[proc.obs_names].copy()
lab = proc.obs["louvain"].astype(str).values
rng = np.random.default_rng(0)
keep = np.sort(rng.choice(len(lab), 800, replace=False))
X = sp.csr_matrix(raw.X)[keep]
lab = lab[keep]
genes = list(raw.var_names)
MARK = {"CD79A": ["B cells"], "MS4A1": ["B cells"], "LYZ": ["CD14+ Monocytes", "FCGR3A+ Monocytes", "Dendritic cells"],
        "CD14": ["CD14+ Monocytes"], "NKG7": ["NK cells", "CD8 T cells"], "GNLY": ["NK cells"],
        "CD3E": ["CD4 T cells", "CD8 T cells"], "CD3D": ["CD4 T cells", "CD8 T cells"], "IL7R": ["CD4 T cells"],
        "CD8A": ["CD8 T cells"], "CST3": ["CD14+ Monocytes", "FCGR3A+ Monocytes", "Dendritic cells"]}
rows = []
for variant in ("uce", "uce_4l"):
    m = load_model(variant, device="cuda")
    net = m.model
    gid = m.gene_ids(genes)
    det = np.asarray((X > 0).mean(0)).ravel()
    panel = np.where((det >= 0.01) & (gid >= 0))[0]
    pg = [genes[i] for i in panel]
    ids = torch.as_tensor(gid[panel], device="cuda")
    Y = np.asarray((X[:, panel] > 0).todense())
    L = m.n_layers - 1
    cells = {k: [] for k in ("unit", "unnorm", "cls_hidden", "meanpool_unit")}
    for s, e in iter_batches(X.shape[0], 64):
        b = m.tokenize(X[s:e], genes, seed=0, cell_offset=int(keep[s]))
        o = m.forward(b, capture_layers=[L], amp=True)
        h = o["acts"][L].float()
        with torch.no_grad():
            go = net.decoder(h)
        w = (~b["padding_mask"] & ~b["special_mask"]).unsqueeze(-1).float()
        cells["unit"].append(o["cell_emb"].float())
        cells["unnorm"].append(go[:, 0])
        cells["cls_hidden"].append(h[:, 0])
        cells["meanpool_unit"].append(torch.nn.functional.normalize((go * w).sum(1) / w.sum(1), dim=1))
    cells = {k: torch.cat(v) for k, v in cells.items()}
    blk0, rest = net.binary_decoder[0], net.binary_decoder[1:]
    W, bias = blk0[0].weight, blk0[0].bias
    with torch.no_grad():
        pe = net.pe_embedding(ids).float()
        for gn, gmlp, cn, order in itertools.product(("l2", "raw"), ("gene_embedding_layer", "encoder"), cells,
                                                     ("cell;gene", "gene;cell")):
            ge = getattr(net, gmlp)(torch.nn.functional.normalize(pe, dim=1) if gn == "l2" else pe)
            Wc, Wg = (W[:, :1280], W[:, 1280:]) if order == "cell;gene" else (W[:, 1280:], W[:, :1280])
            hc, hg = cells[cn] @ Wc.t() + bias, ge @ Wg.t()
            Lv = torch.cat([rest(blk0[1:](hc[s:s + 32, None] + hg[None])).squeeze(-1) for s in range(0, len(hc), 32)]).cpu().numpy()
            ok = np.where((Y.mean(0) > 0.05) & (Y.mean(0) < 0.95))[0][::5]
            mk = [roc_auc_score(np.isin(lab, t), Lv[:, pg.index(g_)]) for g_, t in MARK.items() if g_ in pg]
            rows.append(dict(ckpt=variant, gene=gn, gene_mlp=gmlp, cell=cn, order=order,
                             per_cell_auroc=np.mean([roc_auc_score(Y[i], Lv[i]) for i in range(0, len(Y), 8)]),
                             per_cell_auroc_cell_indep=np.mean([roc_auc_score(Y[i], Lv.mean(0)) for i in range(0, len(Y), 8)]),
                             per_gene_auroc_median=np.median([roc_auc_score(Y[:, j], Lv[:, j]) for j in ok]),
                             marker_auroc_mean=np.mean(mk), marker_auroc_min=np.min(mk),
                             logit_mean=Lv.mean(), logit_sd_genes=Lv.mean(0).std(), logit_sd_cells=Lv.std(0).mean()))
    del m, net
    torch.cuda.empty_cache()
df = pd.DataFrame(rows)
df.to_csv("results/report/uce_decoder_diag.csv", index=False)
pd.set_option("display.width", 250)
print(df.round(3).to_string())
print("\nbest by per-cell AUROC:\n", df.sort_values("per_cell_auroc", ascending=False).head(5).round(3).to_string())
print("\nbest by marker AUROC:\n", df.sort_values("marker_auroc_mean", ascending=False).head(5).round(3).to_string())
print("DONE")
