"""Chunked pass over the atlas: focus-cell subset, donor pseudobulks, per-label expression stats."""
import sys, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp, time
src, out = sys.argv[1], sys.argv[2]
t = time.time()
a = ad.read_h5ad(src, backed='r')
obs = a.obs.copy()
lab = obs['label'].astype(str)
def group(l):
    if l == 'Fibroblasts': return 'Fibroblast'
    if l.startswith('Macrophages'): return 'Macrophage'
    if l.startswith('Monocytes'): return 'Monocyte'
    return 'Other'
obs['focus'] = lab.map(group)
labels = sorted(lab.unique()); lcode = pd.Categorical(lab, categories=labels).codes
donors = sorted(obs['individual_id'].astype(str).unique()); dcode = pd.Categorical(obs['individual_id'].astype(str), categories=donors).codes
G = a.n_vars
mean = np.zeros((len(labels), G)); det = np.zeros((len(labels), G))
groups = ['Fibroblast', 'Macrophage', 'Monocyte']
pb = {g: np.zeros((len(donors), G)) for g in groups}
focus_parts = []
CH = 15000
for s in range(0, a.n_obs, CH):
    e = min(s + CH, a.n_obs)
    X = sp.csr_matrix(a.X[s:e])
    lib = np.asarray(X.sum(1)).ravel()
    Xn = sp.diags(1e4 / lib) @ X
    L = sp.csr_matrix((np.ones(e - s), (np.arange(e - s), lcode[s:e])), shape=(e - s, len(labels)))
    mean += (L.T @ Xn).toarray(); det += (L.T @ (X > 0).astype(np.float32)).toarray()
    f = obs['focus'].values[s:e]
    for g in groups:
        m = f == g
        if m.any():
            D = sp.csr_matrix((np.ones(m.sum()), (np.arange(m.sum()), dcode[s:e][m])), shape=(m.sum(), len(donors)))
            pb[g] += (D.T @ X[m]).toarray()
    m = f != 'Other'
    focus_parts.append(X[m])
    print(e, round(time.time() - t), 's', flush=True)
n = np.bincount(lcode, minlength=len(labels))
pd.DataFrame((mean / n[:, None]).T, index=a.var_names, columns=labels).to_parquet(f'{out}/label_mean_cp10k.parquet')
pd.DataFrame((det / n[:, None]).T, index=a.var_names, columns=labels).to_parquet(f'{out}/label_detfrac.parquet')
pd.Series(n, index=labels).to_csv(f'{out}/label_ncells.csv')
for g in groups:
    o = obs[obs.focus == g]
    meta = o.groupby('individual_id', observed=True).agg(condition=('condition', 'first'), sex=('sex', 'first'), cohort=('cohort', 'first'), age=('age_binned_10', 'first'), n_cells=('condition', 'size'))
    df = pd.DataFrame(pb[g], index=donors, columns=a.var_names).loc[meta.index.astype(str)].astype(np.int32)
    df.to_parquet(f'{out}/pb_{g}.parquet'); meta.to_csv(f'{out}/pbmeta_{g}.csv')
a.var.to_csv(f'{out}/var.csv')
fo = obs[obs.focus != 'Other']
F = ad.AnnData(X=sp.vstack(focus_parts).tocsr().astype(np.float32), obs=fo, var=a.var.copy())
F.write_h5ad(f'{out}/focus_cells.h5ad')
print('done', F.shape, round(time.time() - t), 's')
