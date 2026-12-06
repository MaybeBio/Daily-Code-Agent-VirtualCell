"""Corrected screen v3. Fixes the coverage failure found by the evaluation: the first screen contained only 5 of 83
(fibroblast) and 9 of 88 (macrophage) established IBD targets, so the model was never shown the genes that matter.

This builds ONE file holding both perturbations on the SAME gene set, so every gene can be required to behave
consistently: knocking a driver out should move inflamed cells toward health AND raising it should move healthy cells
toward disease. A gene that scores the same way on both is showing an associational artifact, not causation.

Blocks, per cell type:
  reference    QC-passed healthy cells, unedited
  control      QC-passed inflamed cells, unedited
  KO_<g>       inflamed cells expressing <g>, with <g> set to 0
  OE_<g>       healthy base cells with <g> raised to its 99th percentile level in inflamed cells
  KOnull/OEnull_<g>   expression-matched genes unchanged in disease  -> the generic effect of any edit
  KOresp/OEresp_<g>   genes strongly UP in disease but known passive markers -> the hard baseline

Gene set: every gene that passes the ranking gates, plus every established (genetic/clinical) IBD target expressed
in that cell type.

Usage: 20_build_screen_v3.py <work_dir> <results_dir> <out.h5ad> <n_base_cells_for_OE>
"""
import os, sys, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp, warnings
warnings.filterwarnings('ignore')
work, res, out, NBASE = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
rng = np.random.default_rng(20261129)
a = ad.read_h5ad(f'{work}/focus_cells.h5ad'); vn = pd.Index(a.var_names)
tot = np.asarray(a.X.sum(1)).ravel()
q = pd.read_csv(f'{res}/isp_cell_qc.csv', index_col=0)
lit = pd.read_csv(f'{res}/literature_evidence_merged.csv').drop_duplicates('gene')
ranked = pd.read_csv(f'{res}/all_ranked_v8_lowmodel.csv')
comp = pd.read_csv(f'{res}/components.csv'); ann = pd.read_csv(f'{res}/gene_annotation.csv', index_col=0)
estab = set(lit[lit.evidence_type.isin(['genetic', 'clinical'])].gene)
cands = set(ranked.gene)
resp_pool = set(lit[(lit.role == 'response') & (lit.evidence_type == 'none')].gene)
for ct in ['Fibroblast', 'Macrophage']:
    blocks, obsb, man = [], [], []
    d = comp[comp.cell_type == ct].set_index('gene')
    qc = q[q.isp_cell_type == ct]
    off = (qc.epi / qc.total > 0.02) | ((qc.strom / qc.total > 0.02) if ct != 'Fibroblast' else ((qc.mye / qc.total > 0.01) | (qc.imm / qc.total > 0.01)))
    ok = qc[~((qc.pct_mt > 20) | (qc.n_genes < 500) | (qc.total > qc.total.quantile(.99)) | off)]
    ref = list(ok[ok.perturbation == 'reference'].source_cell)
    ctrl = list(ok[ok.perturbation == 'control'].source_cell)
    base = list(rng.permutation(ref)[:NBASE])

    import os
    if os.environ.get('DISCOVERY'):
        # discovery mode: druggable genes expressed in this cell type that were NOT already screened and have NO
        # literature entry -- so anything the consistency filter flags here is the model's own find, not a known target
        prev = set(pd.read_csv(f'{res}/v3_manifest.csv').query('cell_type == @ct').gene)
        allg = set(pd.read_csv(f'{res}/literature_evidence_merged.csv').gene)
        pool = d[d.eligible & d.stat_inflamed.notna() & (d.drug_weight >= 0.5) & (d.det_frac >= 0.05)
                 & ~d.index.isin(allg) & ~d.index.isin(prev)].copy()
        pool['rk'] = pool.stat_inflamed.rank(pct=True) + pool.specificity_log2.rank(pct=True) + pool.drug_weight
        want = sorted(pool.sort_values('rk', ascending=False).index[:int(os.environ.get('NGENES', 800))])
    else:
        want = sorted((cands | estab) & set(d.index[d.eligible & d.stat_inflamed.notna()]))
    # controls
    pool = [g for g in d.index[d.eligible & (d.stat_inflamed.abs() < 1) & (d.drug_weight < 0.6) & (d.det_frac >= 0.02)] if g not in want]
    det_t = d.det_frac.reindex(want).fillna(0)
    nulls = []
    for lo, hi in zip(np.quantile(det_t, np.linspace(0, 1, 31))[:-1], np.quantile(det_t, np.linspace(0, 1, 31))[1:]):
        cc = [g for g in pool if lo <= d.det_frac[g] <= hi + 1e-9 and g not in nulls] or [g for g in pool if g not in nulls]
        if cc: nulls.append(cc[rng.integers(len(cc))])
    rc = [g for g in resp_pool if g in d.index and g not in want and d.det_frac[g] >= 0.05]
    resps = list(d.stat_inflamed.reindex(rc).dropna().sort_values(ascending=False).index[:30])

    idx_c = a.obs_names.get_indexer(ctrl); Xc = a.X[idx_c].tocsc(); Xc_r = Xc.tocsr()
    idx_b = a.obs_names.get_indexer(base); Xb = a.X[idx_b].tocsr(); depth = tot[idx_b]
    infl = np.where((a.obs.focus == ct).values & (a.obs.condition == 'CD_inflamed').values)[0]
    Xi = a.X[infl].tocsc(); ti = tot[infl]
    ctrl_arr = np.array(ctrl)

    def add(X, names, src, pert):
        ob = a.obs.loc[src].copy(); ob['perturbation'] = pert; ob['isp_cell_type'] = ct; ob['source_cell'] = list(src); ob.index = names
        blocks.append(sp.csr_matrix(X)); obsb.append(ob)
    add(a.X[a.obs_names.get_indexer(ref)], [f'{x}__reference' for x in ref], ref, 'reference')
    add(Xc_r, [f'{x}__control' for x in ctrl], ctrl, 'control')

    nko = noe = 0
    for g in want + nulls + resps:
        kind = 'null' if g in nulls else 'response_control' if g in resps else 'candidate'
        j = vn.get_loc(g)
        # ---- knockout, only where the gene is actually expressed
        rows = np.unique(Xc[:, j].nonzero()[0])
        if len(rows) >= 10:
            Xk = Xc_r[rows].tolil(); Xk[:, j] = 0; Xk = Xk.tocsr(); Xk.eliminate_zeros()
            tag = {'null': 'KOnull_', 'response_control': 'KOresp_', 'candidate': 'KO_'}[kind] + g
            add(Xk, [f'{x}__{ct}__{tag}' for x in ctrl_arr[rows]], ctrl_arr[rows], tag); nko += len(rows)
        # ---- overexpression, in every healthy base cell
        col = Xi[:, j]; nz = col.nonzero()[0]
        if len(nz) >= 20:
            level = np.quantile(np.asarray(col[nz].todense()).ravel() / ti[nz] * 1e4, 0.99)
        else:
            ca = a.X[:, j]; nza = ca.nonzero()[0]
            level = np.quantile(np.asarray(ca[nza].todense()).ravel() / tot[nza] * 1e4, 0.99) if len(nza) >= 20 else 10.0
        cur = np.asarray(Xb[:, j].todense()).ravel()
        new = np.maximum(np.maximum(np.ceil(level * depth / 1e4), 3), cur + 1)
        Xo = Xb.tolil(); Xo[:, j] = new.reshape(-1, 1)
        tag = {'null': 'OEnull_', 'response_control': 'OEresp_', 'candidate': 'OE_'}[kind] + g
        add(Xo.tocsr(), [f'{x}__{ct}__{tag}' for x in base], base, tag); noe += len(base)
        man.append(dict(cell_type=ct, gene=g, kind=kind, established=g in estab, candidate=g in cands,
                        det_ctrl=float(d.det_frac[g]), n_ko_cells=int(len(rows)) if len(rows) >= 10 else 0,
                        level_cp10k=float(level), mean_new_count=float(new.mean()), mean_old_count=float(cur.mean()), det_healthy=float((cur > 0).mean())))
    print(f'{ct}: genes {len(want)} ({len(estab & set(want))} established, {len(cands & set(want))} gate-passing) + {len(nulls)} inert controls + {len(resps)} marker controls'
          f' | ref {len(ref)} ctrl {len(ctrl)} base {len(base)} | knockout cells {nko:,} overexpression cells {noe:,}')

    obs = pd.concat(obsb)
    for c in obs.columns:
        if obs[c].dtype == object: obs[c] = obs[c].astype(str)
    A = ad.AnnData(X=sp.vstack(blocks).tocsr().astype(np.float32), obs=obs, var=a.var.copy())
    assert A.obs_names.is_unique
    f = out.replace('.h5ad', f'_{ct}.h5ad')
    A.write_h5ad(f, compression='gzip')
    pre = 'disc_' if os.environ.get('DISCOVERY') else 'v3_'
    obs[['perturbation', 'isp_cell_type', 'source_cell', 'individual_id', 'condition', 'label']].to_csv(f'{res}/{pre}obs_{ct}.csv')
    pd.DataFrame(man).to_csv(f'{res}/{pre}manifest_{ct}.csv', index=False)
    print(f'  wrote {A.shape} -> {f} | Geneformer {0.3 + A.n_obs * 9e-6:.2f} | scGPT {0.4 + A.n_obs * 8e-6:.2f} credits')
    del A, blocks, obsb, Xc, Xc_r, Xb, Xi
