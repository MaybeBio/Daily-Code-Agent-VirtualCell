"""Build one combined .h5ad for in-silico knockout:
reference (Healthy) + control (CD_inflamed) + one knockout block per candidate gene (only the control
cells that express the gene; cells with zero counts are unchanged by a knockout) + expression-matched null genes."""
import sys, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
work, res, out = sys.argv[1], sys.argv[2], sys.argv[3]
N_CTRL, N_REF, N_DE, N_DRUG, N_NULL, MIN_DET = int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7]), int(sys.argv[8]), 0.10
WRITE = len(sys.argv) > 9 and sys.argv[9] == 'write'
rng = np.random.default_rng(20261128)
a = ad.read_h5ad(f'{work}/focus_cells.h5ad')
ann = pd.read_csv(f'{res}/gene_annotation.csv', index_col=0)
# name-based receptor fallback (HGNC groups miss e.g. OSMR)
nm = ann.gene_name.fillna('')
fb = nm.str.contains(r'receptor', case=False) & ~nm.str.contains(r'associated|interacting|accessory|adaptor|coactivator|corepressor|substrate|binding|ligand|antagonist|like \d|kinase', case=False) & (ann.drug_weight < 1)
ann.loc[fb, ['drug_class', 'drug_weight']] = ['receptor', 1.0]
ann.to_csv(f'{res}/gene_annotation.csv')
sanity = 'TNF IL23A JAK1 JAK2 TYK2 OSM OSMR TNFSF15 IL1B IL6 ITGA4 ITGB7 S1PR1 IL12B NOD2 PDE4B STAT3 RIPK2 TNFRSF1A TNFRSF1B IL6ST IL1R1 IL13RA2 CSF1R TREM1 PTGS2 MMP3 IL11 CCL2 TLR4 NLRP3 CD14 CXCL8 IL10 TGFB1 PDGFRA FAP IL18 IL1A CSF2RB IL4R IL10RA IL23R IL12RB1 SMAD7 CARD9 LRRK2 PTPN22 ATG16L1 IRF5 NFKB1 RELA SOCS3 STAT1'.split()
a.obs['n_genes'] = np.asarray((a.X > 0).sum(1)).ravel()
def sample_cells(o, n):
    """donor-balanced round-robin sample"""
    o = o[o.n_genes >= 300]
    per = {d: list(rng.permutation(ix.values)) for d, ix in o.groupby('individual_id', observed=True).groups.items()}
    per = {d: list(rng.permutation(v)) for d, v in per.items()}
    picked, order = [], list(rng.permutation(list(per)))
    while len(picked) < n and any(per.values()):
        for d in order:
            if per[d] and len(picked) < n: picked.append(per[d].pop())
    return picked
blocks, obs_blocks, manifest = [], [], []
total = 0
for g in ['Fibroblast', 'Macrophage', 'Monocyte']:
    o = a.obs[a.obs.focus == g]
    ctrl = sample_cells(o[o.condition == 'CD_inflamed'], N_CTRL); ref = sample_cells(o[o.condition == 'Healthy'], N_REF)
    Xc = a[ctrl].X.tocsc(); Xr = a[ref].X
    det = pd.Series(np.asarray((Xc > 0).mean(0)).ravel(), index=a.var_names)
    de = pd.read_csv(f'{res}/de_{g}.csv', index_col=0)
    el = ann.index[ann.eligible & (det.reindex(ann.index).values >= MIN_DET)]
    stat = de.stat_inflamed.reindex(el)
    top_de = list(stat[(de.padj_inflamed.reindex(el) < 0.05)].sort_values(ascending=False).index[:N_DE])
    drug = [x for x in el if ann.drug_weight[x] >= 0.6 and x not in top_de]
    drug = list(stat.reindex(drug).fillna(0).sort_values(ascending=False).index[:N_DRUG])
    san = [x for x in sanity if x in a.var_names and det[x] >= 0.03 and x not in top_de and x not in drug]
    cand = top_de + drug + san
    # nulls: eligible, not candidate, not DE, not druggable; matched to the candidates' detection distribution
    pool = [x for x in el if x not in cand and ann.drug_weight[x] < 0.6 and abs(stat.get(x, np.nan)) < 1]
    q = np.quantile(det[cand], np.linspace(0, 1, N_NULL + 1)); nulls = []
    for lo, hi in zip(q[:-1], q[1:]):
        c = [x for x in pool if lo <= det[x] <= hi + 1e-9 and x not in nulls]
        if not c: c = sorted([x for x in pool if x not in nulls], key=lambda x: abs(det[x] - (lo + hi) / 2))[:5]
        nulls.append(c[rng.integers(len(c))])
    n_pert = sum(int(round(det[x] * len(ctrl))) for x in cand + nulls)
    print(f'{g}: ctrl {len(ctrl)} ({a.obs.loc[ctrl].individual_id.nunique()} donors) ref {len(ref)} ({a.obs.loc[ref].individual_id.nunique()} donors) | DE {len(top_de)} drug {len(drug)} sanity {len(san)} null {len(nulls)} | perturbed cells {n_pert} | median det {det[cand].median():.2f}')
    print('   sanity present:', [x for x in sanity if x in cand], '\n   sanity absent:', [x for x in sanity if x not in cand])
    total += len(ctrl) + len(ref) + n_pert
    for x in cand + nulls:
        manifest.append(dict(cell_type=g, gene=x, kind='null' if x in nulls else 'candidate', source='DE' if x in top_de else 'druggable' if x in drug else 'sanity' if x in san else 'null', det_ctrl=det[x], n_cells=int((Xc[:, a.var_names.get_loc(x)] > 0).sum())))
    if WRITE:
        def add(X, names, base_obs, pert):
            ob = base_obs.copy(); ob['perturbation'] = pert; ob['isp_cell_type'] = g; ob['source_cell'] = list(base_obs.index); ob.index = names
            blocks.append(sp.csr_matrix(X)); obs_blocks.append(ob)
        add(Xr, [f'{c}__reference' for c in ref], a.obs.loc[ref], 'reference')
        add(Xc.tocsr(), [f'{c}__control' for c in ctrl], a.obs.loc[ctrl], 'control')
        Xcsr = Xc.tocsr(); ctrl = np.array(ctrl)
        for x in cand + nulls:
            j = a.var_names.get_loc(x)
            rows = np.unique(Xc[:, j].nonzero()[0])
            Xk = Xcsr[rows].tolil(); Xk[:, j] = 0; Xk = Xk.tocsr(); Xk.eliminate_zeros()
            tag = x if x not in nulls else f'null_{x}'
            add(Xk, [f'{c}__{g}__{tag}' for c in ctrl[rows]], a.obs.loc[ctrl[rows]], tag)
print('TOTAL cells in combined file:', total)
for m, cpc, cpj in [('gf-6L-10M-i2048', 4e-6, .3), ('gf-12L-40M-i2048', 7e-6, .3), ('gf-12L-38M-i4096', 9e-6, .3), ('scgpt', 8e-6, .4), ('gf-12L-104M-i4096', 1.4e-5, .3)]:
    print(f'  est. {m}: {cpj + total * cpc:.2f} credits')
pd.DataFrame(manifest).to_csv(f'{res}/isp_manifest.csv', index=False)
if WRITE:
    obs = pd.concat(obs_blocks)
    for c in obs.columns:
        if obs[c].dtype == object: obs[c] = obs[c].astype(str)
    A = ad.AnnData(X=sp.vstack(blocks).tocsr().astype(np.float32), obs=obs, var=a.var.copy())
    assert A.obs_names.is_unique
    A.write_h5ad(out, compression='gzip')
    obs[['perturbation', 'isp_cell_type', 'source_cell', 'individual_id', 'condition', 'label']].to_csv(f'{res}/isp_obs.csv')
    print('wrote', A.shape, out)
