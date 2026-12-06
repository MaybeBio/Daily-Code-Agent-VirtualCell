"""QC of the cells used in the knockout screen (reference + control), computed from raw counts."""
import sys, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
isp, res = sys.argv[1], sys.argv[2]
a = ad.read_h5ad(isp, backed='r'); o = a.obs
idx = np.where(o.perturbation.isin(['reference', 'control']))[0]
X = sp.csr_matrix(a.X[:idx.max() + 1])[idx] if False else sp.vstack([sp.csr_matrix(a.X[i:j]) for i, j in [(s, e + 1) for s, e in zip(idx[np.r_[True, np.diff(idx) > 1]], idx[np.r_[np.diff(idx) > 1, True]])]])
q = o.iloc[idx][['perturbation', 'isp_cell_type', 'source_cell', 'condition', 'label', 'individual_id']].copy()
vn = pd.Index(a.var_names)
q['total'] = np.asarray(X.sum(1)).ravel(); q['n_genes'] = np.asarray((X > 0).sum(1)).ravel()
q['pct_mt'] = 100 * np.asarray(X[:, np.where(vn.str.startswith('MT-'))[0]].sum(1)).ravel() / q.total
q['pct_ribo'] = 100 * np.asarray(X[:, np.where(vn.str.match(r'^RP[LS]\d'))[0]].sum(1)).ravel() / q.total
g = lambda genes: np.asarray(X[:, [vn.get_loc(x) for x in genes if x in vn]].sum(1)).ravel()
q['epi'] = g(['EPCAM', 'KRT8', 'KRT18', 'KRT19', 'KRT20']); q['imm'] = g(['PTPRC', 'CD3E', 'CD79A', 'MS4A1', 'JCHAIN']); q['strom'] = g(['COL1A1', 'COL1A2', 'COL3A1', 'DCN', 'LUM']); q['mye'] = g(['LYZ', 'CD68', 'CSF1R', 'TYROBP', 'AIF1'])
q.to_csv(f'{res}/isp_cell_qc.csv')
pd.set_option('display.width', 220)
print(q.groupby(['isp_cell_type', 'perturbation'])[['total', 'n_genes', 'pct_mt', 'pct_ribo']].describe(percentiles=[.05, .5, .95]).round(1).loc[:, (slice(None), ['5%', '50%', '95%'])].to_string())
for ct, d in q.groupby('isp_cell_type'):
    hi_mt = d.pct_mt > 20; low = d.n_genes < 500; hi = d.total > d.total.quantile(.99)
    dbl = ((d.epi / d.total > 0.02) | ((d.strom / d.total > 0.02) if ct != 'Fibroblast' else (d.mye / d.total > 0.01) | (d.imm / d.total > 0.01)))
    print(ct, 'n', len(d), '| pct_mt>20:', hi_mt.sum(), '| n_genes<500:', low.sum(), '| top 1% counts:', hi.sum(), '| off-lineage marker signal:', dbl.sum(), '| any flag:', (hi_mt | low | hi | dbl).sum(), 'by group', (hi_mt | low | hi | dbl).groupby(d.perturbation).sum().to_dict())
