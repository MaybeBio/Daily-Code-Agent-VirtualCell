"""In-silico OVEREXPRESSION screen (sufficiency test, complements the knockout = necessity test):
raise one gene at a time in HEALTHY fibroblasts / macrophages to its strongly-induced level and ask whether the cell moves toward the
inflamed state. A driver should push healthy cells toward disease; a passive response marker should not. Unlike a knockout this also
works for genes the cells barely express (IL23A, IL6, IL12B)."""
import sys, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
work, res, out, N = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
rng = np.random.default_rng(20261129)
a = ad.read_h5ad(f'{work}/focus_cells.h5ad'); vn = pd.Index(a.var_names)
q = pd.read_csv(f'{res}/isp_cell_qc.csv', index_col=0); ann = pd.read_csv(f'{res}/gene_annotation.csv', index_col=0)
comp = pd.read_csv(f'{res}/components.csv'); lit = pd.read_csv(f'{res}/literature_evidence.csv')
lit2 = pd.read_csv(f'{res}/literature_evidence_2.csv'); lit = pd.concat([lit2, lit[~lit.gene.isin(lit2.gene)]]).drop_duplicates('gene')
ranked = pd.read_csv(f'{res}/all_ranked_v7.csv'); NG = int(sys.argv[5])
genes = [g for g in dict.fromkeys(ranked.gene.head(NG).tolist()) if g in vn and bool(ann.eligible.get(g, False))]
# second kind of control (fix 1): genes that are up in disease but classed as passive responses with no causal evidence
resp = [g for g in lit[(lit.role == 'response') & (lit.evidence_type == 'none')].gene if g in vn and g not in genes]
tot = np.asarray(a.X.sum(1)).ravel(); blocks, obsb, man = [], [], []
for ct in ['Fibroblast', 'Macrophage']:
    d = q[q.isp_cell_type == ct]
    off = (d.epi / d.total > 0.02) | ((d.strom / d.total > 0.02) if ct != 'Fibroblast' else ((d.mye / d.total > 0.01) | (d.imm / d.total > 0.01)))
    ok = d[~((d.pct_mt > 20) | (d.n_genes < 500) | (d.total > d.total.quantile(.99)) | off)]
    ref = list(ok[ok.perturbation == 'reference'].source_cell); ctrl = list(ok[ok.perturbation == 'control'].source_cell)
    base = list(rng.permutation(ref)[:N])
    idx_b = a.obs_names.get_indexer(base); Xb = a.X[idx_b].tocsr(); depth = tot[idx_b]
    infl = np.where((a.obs.focus == ct).values & (a.obs.condition == 'CD_inflamed').values)[0]
    Xi = a.X[infl].tocsc(); ti = tot[infl]; allX = a.X.tocsc() if ct == 'Fibroblast' else allX
    c = comp[comp.cell_type == ct].set_index('gene')
    cand_det = c.det_frac.reindex(genes).fillna(0)
    pool = [g for g in c.index[(c.eligible) & (c.stat_inflamed.abs() < 1) & (c.drug_weight < 0.6)] if g not in genes and g in vn]
    nulls = []
    for lo, hi in zip(np.quantile(cand_det, np.linspace(0, 1, 16))[:-1], np.quantile(cand_det, np.linspace(0, 1, 16))[1:]):
        cc = [g for g in pool if lo <= c.det_frac[g] <= hi + 1e-9 and g not in nulls] or [g for g in pool if g not in nulls]
        nulls.append(cc[rng.integers(len(cc))])
    def add(X, names, src, pert):
        ob = a.obs.loc[src].copy(); ob['perturbation'] = pert; ob['isp_cell_type'] = ct; ob['source_cell'] = list(src); ob.index = names
        blocks.append(sp.csr_matrix(X)); obsb.append(ob)
    add(a.X[a.obs_names.get_indexer(ref)], [f'{x}__reference' for x in ref], ref, 'reference')
    add(a.X[a.obs_names.get_indexer(ctrl)], [f'{x}__control' for x in ctrl], ctrl, 'control')
    up = c.stat_inflamed.reindex(resp).dropna().sort_values(ascending=False); nulls_de = list(up.index[:15])
    for g in genes + nulls + nulls_de:
        j = vn.get_loc(g); col = Xi[:, j]; nz = col.nonzero()[0]
        if len(nz) >= 20: level = np.quantile(np.asarray(col[nz].todense()).ravel() / ti[nz] * 1e4, 0.99)
        else:
            ca = allX[:, j]; nza = ca.nonzero()[0]
            level = np.quantile(np.asarray(ca[nza].todense()).ravel() / tot[nza] * 1e4, 0.99) if len(nza) >= 20 else 10.0
        cur = np.asarray(Xb[:, j].todense()).ravel()
        new = np.maximum(np.maximum(np.ceil(level * depth / 1e4), 3), cur + 1)
        Xk = Xb.tolil(); Xk[:, j] = new.reshape(-1, 1); tag = f'OEnull_{g}' if g in nulls else f'OEresp_{g}' if g in nulls_de else f'OE_{g}'
        add(Xk.tocsr(), [f'{x}__{ct}__{tag}' for x in base], base, tag)
        man.append(dict(cell_type=ct, gene=g, kind='null' if g in nulls else 'response_control' if g in nulls_de else 'candidate', level_cp10k=level, mean_new_count=new.mean(), mean_old_count=cur.mean(), det_healthy=(cur > 0).mean(), n_inflamed_expressing=len(nz)))
    print(f'{ct}: base healthy cells {len(base)} ({a.obs.loc[base].individual_id.nunique()} donors), inflamed anchors {len(ctrl)}, genes {len(genes)}, expression-matched nulls {len(nulls)}, disease-up response controls {len(nulls_de)}')
obs = pd.concat(obsb)
for cc in obs.columns:
    if obs[cc].dtype == object: obs[cc] = obs[cc].astype(str)
A = ad.AnnData(X=sp.vstack(blocks).tocsr().astype(np.float32), obs=obs, var=a.var.copy()); assert A.obs_names.is_unique
A.write_h5ad(out, compression='gzip')
obs[['perturbation', 'isp_cell_type', 'source_cell', 'individual_id', 'condition', 'label']].to_csv(f'{res}/oe_obs.csv'); pd.DataFrame(man).to_csv(f'{res}/oe_manifest.csv', index=False)
print('wrote', A.shape, '| est. cost gf-12L-38M-i4096:', round(0.3 + A.n_obs * 9e-6, 2), '| scgpt:', round(0.4 + A.n_obs * 8e-6, 2))
m = pd.DataFrame(man); print(m[m.gene.isin(['IL23A', 'IL6', 'IL12B', 'TNF', 'JAK1', 'OSMR', 'OSM'])].round(2).to_string(index=False))
