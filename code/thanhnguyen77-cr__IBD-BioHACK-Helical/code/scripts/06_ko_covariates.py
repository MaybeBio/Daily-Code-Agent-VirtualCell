"""Per (cell type, gene): how prominent the gene is in the control cells that express it (covariate for the null model)."""
import sys, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
isp, res = sys.argv[1], sys.argv[2]
a = ad.read_h5ad(isp, backed='r'); o = a.obs
man = pd.read_csv(f'{res}/isp_manifest.csv'); rows = []
for ct in ['Fibroblast', 'Macrophage', 'Monocyte']:
    idx = np.where((o.perturbation == 'control') & (o.isp_cell_type == ct))[0]
    X = sp.csr_matrix(a.X[idx.min():idx.max() + 1]).tocsc()
    tot = np.asarray(X.sum(1)).ravel(); ng = np.asarray((X > 0).sum(1)).ravel()
    Xr = X.tocsr()
    for g in man[man.cell_type == ct].gene:
        j = a.var_names.get_loc(g); col = X[:, j]; r = col.nonzero()[0]; v = np.asarray(col[r].todense()).ravel()
        # within-cell rank percentile of the gene by raw count (1 = top expressed gene of the cell)
        pct = [1 - (Xr[i].data > vi).sum() / ng[i] for i, vi in zip(r, v)]
        rows.append(dict(cell_type=ct, gene=g, mean_count=v.mean(), mean_frac=(v / tot[r]).mean(), mean_rank_pct=float(np.mean(pct)), n_expr=len(r)))
pd.DataFrame(rows).to_csv(f'{res}/isp_covariates.csv', index=False)
print(pd.DataFrame(rows).groupby('cell_type')[['mean_count', 'mean_frac', 'mean_rank_pct', 'n_expr']].median())
