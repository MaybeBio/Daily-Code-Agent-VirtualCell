"""Same as 01_prep but on QC-passed cells only, so that expression evidence and knockout scoring use the same cells.
QC per cell: <=20% mitochondrial counts, >=500 detected genes, not in the top 1% of total counts within its cell-type label."""
import sys, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp, time
src, out = sys.argv[1], sys.argv[2]
t = time.time(); a = ad.read_h5ad(src, backed='r'); obs = a.obs.copy(); lab = obs['label'].astype(str); vn = pd.Index(a.var_names)
mt = np.where(vn.str.startswith('MT-'))[0]; CH = 15000
tot = np.zeros(a.n_obs); ng = np.zeros(a.n_obs); mtc = np.zeros(a.n_obs)
for s in range(0, a.n_obs, CH):
    X = sp.csr_matrix(a.X[s:s + CH]); tot[s:s + CH] = np.asarray(X.sum(1)).ravel(); ng[s:s + CH] = np.asarray((X > 0).sum(1)).ravel(); mtc[s:s + CH] = np.asarray(X[:, mt].sum(1)).ravel()
obs['total'] = tot; obs['n_genes'] = ng; obs['pct_mt'] = 100 * mtc / tot
hi = obs.groupby('label', observed=True).total.transform(lambda x: x.quantile(.99))
obs['qc_pass'] = (obs.pct_mt <= 20) & (obs.n_genes >= 500) & (obs.total <= hi)
def group(l):
    if l == 'Fibroblasts': return 'Fibroblast'
    if l.startswith('Macrophages'): return 'Macrophage'
    if l.startswith('Monocytes'): return 'Monocyte'
    return 'Other'
obs['focus'] = lab.map(group)
print('QC pass rate overall %.3f' % obs.qc_pass.mean()); print(obs.groupby('focus').qc_pass.agg(['mean', 'sum', 'size']).round(3))
obs[['label', 'focus', 'condition', 'individual_id', 'total', 'n_genes', 'pct_mt', 'qc_pass']].to_csv(f'{out}/cell_qc_all.csv')
keep = obs.qc_pass.values
labels = sorted(lab.unique()); lcode = pd.Categorical(lab, categories=labels).codes
donors = sorted(obs['individual_id'].astype(str).unique()); dcode = pd.Categorical(obs['individual_id'].astype(str), categories=donors).codes
G = a.n_vars; mean = np.zeros((len(labels), G)); det = np.zeros((len(labels), G)); groups = ['Fibroblast', 'Macrophage', 'Monocyte']; pb = {g: np.zeros((len(donors), G)) for g in groups}
for s in range(0, a.n_obs, CH):
    e = min(s + CH, a.n_obs); k = keep[s:e]
    if not k.any(): continue
    X = sp.csr_matrix(a.X[s:e])[k]; lib = np.asarray(X.sum(1)).ravel(); Xn = sp.diags(1e4 / lib) @ X; n = k.sum()
    Lm = sp.csr_matrix((np.ones(n), (np.arange(n), lcode[s:e][k])), shape=(n, len(labels)))
    mean += (Lm.T @ Xn).toarray(); det += (Lm.T @ (X > 0).astype(np.float32)).toarray()
    f = obs['focus'].values[s:e][k]
    for g in groups:
        m = f == g
        if m.any():
            D = sp.csr_matrix((np.ones(m.sum()), (np.arange(m.sum()), dcode[s:e][k][m])), shape=(m.sum(), len(donors))); pb[g] += (D.T @ X[m]).toarray()
n = np.bincount(lcode[keep], minlength=len(labels))
pd.DataFrame((mean / n[:, None]).T, index=a.var_names, columns=labels).to_parquet(f'{out}/label_mean_cp10k.parquet')
pd.DataFrame((det / n[:, None]).T, index=a.var_names, columns=labels).to_parquet(f'{out}/label_detfrac.parquet')
pd.Series(n, index=labels).to_csv(f'{out}/label_ncells.csv')
for g in groups:
    o = obs[(obs.focus == g) & obs.qc_pass]
    meta = o.groupby('individual_id', observed=True).agg(condition=('condition', 'first'), sex=('sex', 'first'), cohort=('cohort', 'first'), age=('age_binned_10', 'first'), n_cells=('condition', 'size'))
    pd.DataFrame(pb[g], index=donors, columns=a.var_names).loc[meta.index.astype(str)].astype(np.int32).to_parquet(f'{out}/pb_{g}.parquet'); meta.to_csv(f'{out}/pbmeta_{g}.csv')
a.var.to_csv(f'{out}/var.csv'); print('done', round(time.time() - t), 's')
