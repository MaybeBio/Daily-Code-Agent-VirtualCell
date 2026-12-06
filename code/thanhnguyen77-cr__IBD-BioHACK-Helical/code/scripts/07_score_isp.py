"""Score knockouts from a model's embeddings: shift of each knocked-out cell toward the healthy centroid,
calibrated against expression-matched null genes. Usage: 07_score_isp.py <emb.npy> <results_dir> <model_tag>"""
import sys, numpy as np, pandas as pd
emb_path, res, tag = sys.argv[1], sys.argv[2], sys.argv[3]
E = np.load(emb_path).astype(np.float64)
obs = pd.read_csv(f'{res}/isp_obs.csv', index_col=0)
assert E.shape[0] == len(obs), (E.shape, len(obs))
# QC (applied after embedding; each cell is embedded independently, so this equals filtering before the model):
# drop cells with >20% mitochondrial counts, <500 detected genes, top-1% total counts (doublet-like) or off-lineage marker signal
if len(sys.argv) > 4:
    q = pd.read_csv(sys.argv[4], index_col=0); bad = set()
    for ct, d in q.groupby('isp_cell_type'):
        off = (d.epi / d.total > 0.02) | ((d.strom / d.total > 0.02) if ct != 'Fibroblast' else ((d.mye / d.total > 0.01) | (d.imm / d.total > 0.01)))
        f = (d.pct_mt > 20) | (d.n_genes < 500) | (d.total > d.total.quantile(.99)) | off
        bad |= set(d.source_cell[f]); print(f'QC {ct}: dropped {int(f.sum())} of {len(d)} reference/control cells')
    keep = ~obs.source_cell.isin(bad).values
    E, obs = E[keep], obs[keep]; print('cells kept after QC:', len(obs))
man = pd.read_csv(f'{res}/isp_manifest.csv'); cov = pd.read_csv(f'{res}/isp_covariates.csv')
En = E / np.linalg.norm(E, axis=1, keepdims=True)
cts = ['Fibroblast', 'Macrophage', 'Monocyte']
pos = pd.Series(np.arange(len(obs)), index=obs.index)
cent = {}
for ct in cts:
    # note: using healthy macrophages as the monocyte reference was tested and rejected - it rewards loss of
    # monocyte/neutrophil identity genes (CXCR2, CXCR1) rather than a shift toward health
    ref_types = [ct]
    r = pos[(obs.perturbation == 'reference') & obs.isp_cell_type.isin(ref_types)].values
    c = pos[(obs.perturbation == 'control') & (obs.isp_cell_type == ct)].values
    H = En[r].mean(0); D = En[c].mean(0)
    cent[ct] = (H / np.linalg.norm(H), D / np.linalg.norm(D))
    print(f'{tag} {ct}: cos-dist healthy-vs-disease centroids {1 - cent[ct][0] @ cent[ct][1]:.4f}; mean d(ref,H) {np.mean(1 - En[r] @ cent[ct][0]):.4f}; mean d(ctrl,H) {np.mean(1 - En[c] @ cent[ct][0]):.4f}')
Hall = np.stack([cent[ct][0] for ct in cts])
rows = []
for ct in cts:
    H, D = cent[ct]
    o = obs[obs.isp_cell_type == ct]
    ctrl = o[o.perturbation == 'control']; cpos = pd.Series(pos[ctrl.index].values, index=ctrl.source_cell.values)
    axis = H - D; axis /= np.linalg.norm(axis)
    for p, grp in o[~o.perturbation.isin(['reference', 'control'])].groupby('perturbation', observed=True):
        k = pos[grp.index].values; c = cpos[grp.source_cell.values].values
        dc = 1 - En[c] @ H; dk = 1 - En[k] @ H
        shift = (dc - dk) / dc
        proj = (En[k] - En[c]) @ axis                       # movement along the disease->healthy axis
        ident = (np.argmax(En[k] @ Hall.T, 1) == cts.index(ct)).mean()
        ident0 = (np.argmax(En[c] @ Hall.T, 1) == cts.index(ct)).mean()
        moved = 1 - (En[k] * En[c]).sum(1)
        rows.append(dict(cell_type=ct, gene=p.replace('null_', ''), kind='null' if p.startswith('null_') else 'candidate', n_cells=len(k),
                         shift_expr=shift.mean(), shift_sem=shift.std(ddof=1) / np.sqrt(len(k)), frac_toward=(shift > 0).mean(), proj_expr=proj.mean(),
                         moved=moved.mean(), identity_kept=ident, identity_ctrl=ident0))
df = pd.DataFrame(rows).merge(cov, on=['cell_type', 'gene']).merge(man[['cell_type', 'gene', 'source', 'det_ctrl']], on=['cell_type', 'gene'])
# null calibration: expected shift as a function of how prominent the gene is in the cell
out = []
for ct, d in df.groupby('cell_type'):
    d = d.copy(); nl = d[d.kind == 'null']
    x = np.log10(nl.mean_frac.values); A = np.c_[np.ones(len(x)), x]
    for col in ['shift_expr', 'proj_expr']:
        beta, *_ = np.linalg.lstsq(A, nl[col].values, rcond=None)
        resid = nl[col].values - A @ beta; sd = resid.std(ddof=2)
        pred = beta[0] + beta[1] * np.log10(d.mean_frac.values)
        d[col + '_z'] = (d[col] - pred) / sd
        print(f'{tag} {ct} {col}: null mean {nl[col].mean():+.5f} sd {nl[col].std():.5f}; slope vs log10 frac {beta[1]:+.5f}; resid sd {sd:.5f}; candidates mean {d[d.kind=="candidate"][col].mean():+.5f}; cand z>2: {(d[d.kind=="candidate"][col+"_z"]>2).sum()} z<-2: {(d[d.kind=="candidate"][col+"_z"]<-2).sum()}')
    out.append(d)
df = pd.concat(out); df.to_csv(f'{res}/isp_scores_{tag}.csv', index=False)
for ct in cts:
    d = df[(df.cell_type == ct) & (df.kind == 'candidate')].sort_values('shift_expr_z', ascending=False)
    print(ct, 'top by shift z:', ', '.join(f'{g}({z:.1f})' for g, z in zip(d.gene[:25], d.shift_expr_z[:25])))
    print(ct, 'bottom:', ', '.join(f'{g}({z:.1f})' for g, z in zip(d.gene[-10:], d.shift_expr_z[-10:])))
