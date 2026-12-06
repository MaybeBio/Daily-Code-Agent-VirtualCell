"""Knockout scoring v2 (fixes 1-5 of the methodology review). Per cell type:
 - QC-passed cells only
 - subtype-matched reference: the healthy->disease direction is computed within each cell-type label when it has enough cells
 - two readouts: (a) movement along the centroid axis, (b) drop in a cross-fitted healthy-vs-inflamed classifier score
   (trained on other donors, on embeddings centred within label so it cannot use subtype identity)
 - donor-level averaging, calibration against expression-matched null genes, shrinkage by number of knocked-out cells
 - the part predicted by a plain expression baseline (DE statistic x expression level) is removed: the score keeps what the model adds
 - a gene is credited fully only when both readouts agree in sign
Usage: 16_score_ko_v2.py <emb.npy> <results_dir> <work_dir_with_pbmeta> <tag>"""
import sys, numpy as np, pandas as pd, warnings
warnings.filterwarnings('ignore')
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
emb, res, work, tag = sys.argv[1:5]
E = np.load(emb).astype(np.float64); obs = pd.read_csv(f'{res}/isp_obs.csv', index_col=0); assert len(obs) == E.shape[0]
obs['pos'] = np.arange(len(obs)); obs['label'] = obs.label.astype(str)
q = pd.read_csv(f'{res}/isp_cell_qc.csv', index_col=0); bad = set()
for ct, d in q.groupby('isp_cell_type'):
    off = (d.epi / d.total > 0.02) | ((d.strom / d.total > 0.02) if ct != 'Fibroblast' else ((d.mye / d.total > 0.01) | (d.imm / d.total > 0.01)))
    bad |= set(d.source_cell[(d.pct_mt > 20) | (d.n_genes < 500) | (d.total > d.total.quantile(.99)) | off])
obs = obs[~obs.source_cell.isin(bad)]
coh = pd.concat([pd.read_csv(f'{work}/pbmeta_{g}.csv', index_col=0).cohort for g in ['Fibroblast', 'Macrophage', 'Monocyte']]); coh = coh[~coh.index.duplicated()]
obs['cohort'] = obs.individual_id.map(coh).values
man = pd.read_csv(f'{res}/isp_manifest.csv'); cov = pd.read_csv(f'{res}/isp_covariates.csv')
comp = pd.read_csv(f'{res}/components.csv').set_index(['cell_type', 'gene'])
En = E / np.linalg.norm(E, axis=1, keepdims=True); MINL = 25; K_SHRINK = 20; out = []
for ct in ['Fibroblast', 'Macrophage', 'Monocyte']:
    o = obs[obs.isp_cell_type == ct]; ref = o[o.perturbation == 'reference']; ctrl = o[o.perturbation == 'control']; ko = o[~o.perturbation.isin(['reference', 'control'])]
    cpos = pd.Series(ctrl.pos.values, index=ctrl.source_cell.values); clab = pd.Series(ctrl.label.values, index=ctrl.source_cell.values); cdon = pd.Series(ctrl.individual_id.values, index=ctrl.source_cell.values)
    # ---- (a) subtype-matched centroid axis
    def axis_for(rr, cc):
        H = En[rr.pos.values].mean(0); D = En[cc.pos.values].mean(0); a = H - D; return a / np.linalg.norm(a), H / np.linalg.norm(H)
    pooled_axis, pooled_H = axis_for(ref, ctrl); axes = {}; used = []
    for l in ctrl.label.unique():
        r, c_ = ref[ref.label == l], ctrl[ctrl.label == l]
        if len(r) >= MINL and len(c_) >= MINL: axes[l] = axis_for(r, c_)[0]; used.append(f'{l} ({len(r)}/{len(c_)})')
    kc = cpos[ko.source_cell.values].values; kl = clab[ko.source_cell.values].values
    A = np.stack([axes.get(l, pooled_axis) for l in kl]); delta = En[ko.pos.values] - En[kc]
    proj = (delta * A).sum(1)
    # ---- (b) cross-fitted classifier on label-centred embeddings
    base = pd.concat([ref, ctrl]); mu = {l: E[base.pos[base.label == l].values].mean(0) for l in base.label.unique()}
    cen = lambda pos_arr, labs: E[pos_arr] - np.stack([mu[l] for l in labs])
    Xb = cen(base.pos.values, base.label.values); yb = (base.perturbation == 'control').astype(int).values; gb = base.individual_id.values
    clf_drop = np.full(len(ko), np.nan); kd = cdon[ko.source_cell.values].values; aucs = []
    from sklearn.metrics import roc_auc_score
    for tr, te in GroupKFold(5).split(Xb, yb, gb):
        m = make_pipeline(StandardScaler(), LogisticRegression(C=0.1, max_iter=3000)).fit(Xb[tr], yb[tr])
        if len(set(yb[te])) == 2: aucs.append(roc_auc_score(yb[te], m.decision_function(Xb[te])))
        held = np.isin(kd, np.unique(gb[te]))
        if held.any(): clf_drop[held] = m.decision_function(cen(kc[held], kl[held])) - m.decision_function(cen(ko.pos.values[held], kl[held]))
    ident = None
    cells = pd.DataFrame({'pert': ko.perturbation.values, 'donor': kd, 'cohort': ko.cohort.values, 'proj': proj, 'clf': clf_drop})
    # ---- donor-level averaging
    dm = cells.groupby(['pert', 'donor'])[['proj', 'clf']].mean().reset_index()
    g = dm.groupby('pert').agg(proj=('proj', 'mean'), clf=('clf', 'mean'), n_donors=('donor', 'size')).join(cells.groupby('pert').size().rename('n_cells'))
    for h in ['Discovery', 'Replication']:
        g[f'proj_{h[:4].lower()}'] = cells[cells.cohort == h].groupby(['pert', 'donor']).proj.mean().groupby('pert').mean()
    g = g.reset_index(); g['kind'] = np.where(g.pert.str.startswith('null_'), 'null', 'candidate'); g['gene'] = g.pert.str.replace('null_', '', regex=False); g['cell_type'] = ct
    g = g.merge(cov[cov.cell_type == ct][['gene', 'mean_frac', 'mean_rank_pct']], on='gene', how='left')
    nl = g[g.kind == 'null']; X0 = np.c_[np.ones(len(nl)), np.log10(nl.mean_frac)]
    for col in ['proj', 'clf']:
        beta, *_ = np.linalg.lstsq(X0, nl[col].values, rcond=None); sd = (nl[col].values - X0 @ beta).std(ddof=2)
        g[f'z_{col}'] = (g[col] - (beta[0] + beta[1] * np.log10(g.mean_frac))) / sd
    # ---- remove what a plain expression baseline predicts
    de = comp.xs(ct, level='cell_type').stat_inflamed if ct != 'Monocyte' else comp.xs('Monocyte', level='cell_type').stat_inflamed
    g['linear'] = g.gene.map(de).fillna(0) * np.log1p(g.mean_frac * 1e4)
    cm = g.kind == 'candidate'
    for col in ['z_proj', 'z_clf']:
        Xl = np.c_[np.ones(cm.sum()), g.linear[cm]]; b, *_ = np.linalg.lstsq(Xl, g.loc[cm, col].values, rcond=None)
        g[col + '_added'] = g[col] - b[1] * g.linear          # keep the intercept: null genes (linear ~ 0) stay centred
        g.attrs[col] = b[1]
    agree = np.sign(g.z_proj_added) == np.sign(g.z_clf_added)
    comb = (g.z_proj_added + g.z_clf_added) / 2
    g['readouts_agree'] = agree; g['ko_final_z'] = np.where(agree, comb, 0.25 * comb) * g.n_cells / (g.n_cells + K_SHRINK)
    g['ko_raw_z'] = (g.z_proj + g.z_clf) / 2
    c_ = g[cm]; sp = lambda a, b: round(a.corr(b, method='spearman'), 2)
    print(f'{tag} {ct}: QC cells ref {len(ref)} ctrl {len(ctrl)}; subtype-specific axes: {used or "none (pooled)"}; classifier AUC (held-out donors) {np.mean(aucs):.2f}')
    print(f'   readout agreement (axis vs classifier) {sp(c_.z_proj, c_.z_clf)} | raw score vs expression baseline {sp(c_.ko_raw_z, c_.linear)} -> after removal {sp(c_.ko_final_z, c_.linear)} | cohort reproducibility of axis readout {sp(c_.proj_disc, c_.proj_repl)} | both readouts agree for {int(c_.readouts_agree.sum())}/{len(c_)} | final z>2: {int((c_.ko_final_z > 2).sum())}, null genes z>2: {int((g[~cm].ko_final_z > 2).sum())}/{int((~cm).sum())}')
    t_ = c_.sort_values('ko_final_z', ascending=False); print('   top:', ', '.join(f'{a}({b:.1f})' for a, b in zip(t_.gene[:25], t_.ko_final_z[:25])))
    out.append(g)
pd.concat(out).drop(columns='pert').to_csv(f'{res}/ko_scores_{tag}.csv', index=False)
