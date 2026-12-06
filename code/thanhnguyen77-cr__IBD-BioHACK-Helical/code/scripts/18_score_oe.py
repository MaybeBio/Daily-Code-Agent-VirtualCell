"""Overexpression scoring (sufficiency test, mirror of 16_score_ko_v2.py).

Each candidate gene is raised in the SAME healthy base cells, so every gene has the same cells and donors - no
cell-count confound and an exact unedited twin for every edited cell.

Score = how far raising the gene pushes a healthy cell TOWARD the inflamed state, by two readouts:
  (a) projection on the healthy->disease centroid axis (subtype-matched where there are enough cells)
  (b) rise in a healthy-vs-inflamed classifier score, cross-fitted by donor, on label-centred embeddings
calibrated against TWO kinds of control gene:
  - expression-matched nulls: genes unchanged in disease, raised the same way -> the generic effect of any edit
  - response controls: genes strongly UP in disease but classed in the literature as passive responses, with no causal
    evidence -> the harder baseline. A gene only scores if it beats these, which is what separates a driver from a marker.
The covariate trend (edit size, baseline detection) is fitted on the control genes and removed, as is the part a plain
expression baseline predicts.

Usage: 18_score_oe.py <emb.npy> <results_dir> <work_dir_with_pbmeta> <tag>
Writes <results_dir>/oe_scores_<tag>.csv with column oe_final_z, consumed by 17_rank_final.py --oe
"""
import sys, numpy as np, pandas as pd, warnings
warnings.filterwarnings('ignore')
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.metrics import roc_auc_score

emb, res, work, tag = sys.argv[1:5]
E = np.load(emb).astype(np.float64)
obs = pd.read_csv(f'{res}/oe_obs.csv', index_col=0)
assert len(obs) == E.shape[0], (len(obs), E.shape)
obs['pos'] = np.arange(len(obs)); obs['label'] = obs.label.astype(str)
man = pd.read_csv(f'{res}/oe_manifest.csv')
comp = pd.read_csv(f'{res}/components.csv').set_index(['cell_type', 'gene'])
coh = pd.concat([pd.read_csv(f'{work}/pbmeta_{g}.csv', index_col=0).cohort for g in ['Fibroblast', 'Macrophage', 'Monocyte']])
coh = coh[~coh.index.duplicated()]
obs['cohort'] = obs.individual_id.map(coh).values
En = E / np.linalg.norm(E, axis=1, keepdims=True)
MINL = 25
out = []

for ct in [c for c in ['Fibroblast', 'Macrophage'] if (obs.isp_cell_type == c).any()]:
    o = obs[obs.isp_cell_type == ct]
    ref = o[o.perturbation == 'reference']          # healthy base cells, unedited
    ctrl = o[o.perturbation == 'control']           # inflamed anchor cells
    oe = o[~o.perturbation.isin(['reference', 'control'])]
    rpos = pd.Series(ref.pos.values, index=ref.source_cell.values)
    rlab = pd.Series(ref.label.values, index=ref.source_cell.values)
    rdon = pd.Series(ref.individual_id.values, index=ref.source_cell.values)

    # ---- (a) healthy -> disease axis, subtype-matched where possible
    def axis_for(hh, dd):
        H = En[hh.pos.values].mean(0); D = En[dd.pos.values].mean(0); a = D - H
        return a / np.linalg.norm(a)
    pooled = axis_for(ref, ctrl); axes = {}; used = []
    for l in ref.label.unique():
        h, d = ref[ref.label == l], ctrl[ctrl.label == l]
        if len(h) >= MINL and len(d) >= MINL:
            axes[l] = axis_for(h, d); used.append(f'{l} ({len(h)}/{len(d)})')
    twin = rpos[oe.source_cell.values].values
    labs = rlab[oe.source_cell.values].values
    A = np.stack([axes.get(l, pooled) for l in labs])
    proj = ((En[oe.pos.values] - En[twin]) * A).sum(1)

    # ---- (b) cross-fitted classifier, label-centred so it cannot use subtype identity
    base = pd.concat([ref, ctrl])
    mu = {l: E[base.pos[base.label == l].values].mean(0) for l in base.label.unique()}
    cen = lambda p, ls: E[p] - np.stack([mu[l] for l in ls])
    Xb = cen(base.pos.values, base.label.values)
    yb = (base.perturbation == 'control').astype(int).values     # 1 = inflamed
    gb = base.individual_id.values
    clf_rise = np.full(len(oe), np.nan); don = rdon[oe.source_cell.values].values; aucs = []
    for tr, te in GroupKFold(5).split(Xb, yb, gb):
        m = make_pipeline(StandardScaler(), LogisticRegression(C=0.1, max_iter=3000)).fit(Xb[tr], yb[tr])
        if len(set(yb[te])) == 2:
            aucs.append(roc_auc_score(yb[te], m.decision_function(Xb[te])))
        held = np.isin(don, np.unique(gb[te]))
        if held.any():
            clf_rise[held] = m.decision_function(cen(oe.pos.values[held], labs[held])) - m.decision_function(cen(twin[held], labs[held]))

    cells = pd.DataFrame({'pert': oe.perturbation.values, 'donor': don, 'cohort': oe.cohort.values, 'proj': proj, 'clf': clf_rise})
    dm = cells.groupby(['pert', 'donor'])[['proj', 'clf']].mean().reset_index()
    g = dm.groupby('pert').agg(proj=('proj', 'mean'), clf=('clf', 'mean'), n_donors=('donor', 'size')).join(cells.groupby('pert').size().rename('n_cells'))
    for h in ['Discovery', 'Replication']:
        g[f'proj_{h[:4].lower()}'] = cells[cells.cohort == h].groupby(['pert', 'donor']).proj.mean().groupby('pert').mean()
    g = g.reset_index()
    g['kind'] = np.where(g.pert.str.startswith('OEnull_'), 'null', np.where(g.pert.str.startswith('OEresp_'), 'response_control', 'candidate'))
    g['gene'] = g.pert.str.replace('OEnull_', '', regex=False).str.replace('OEresp_', '', regex=False).str.replace('OE_', '', regex=False)
    g['cell_type'] = ct
    g = g.merge(man[man.cell_type == ct][['gene', 'level_cp10k', 'mean_new_count', 'mean_old_count', 'det_healthy']], on='gene', how='left')

    # ---- calibration on BOTH control sets: remove the trend with edit size and baseline detection
    ctrls = g[g.kind != 'candidate']
    X0 = np.c_[np.ones(len(ctrls)), np.log10(ctrls.mean_new_count + 1), ctrls.det_healthy]
    Xa = np.c_[np.ones(len(g)), np.log10(g.mean_new_count + 1), g.det_healthy]
    for col in ['proj', 'clf']:
        b, *_ = np.linalg.lstsq(X0, ctrls[col].values, rcond=None)
        sd = (ctrls[col].values - X0 @ b).std(ddof=3)
        g[f'z_{col}'] = (g[col] - Xa @ b) / sd

    # ---- remove the part a plain expression baseline predicts
    de = comp.xs(ct, level='cell_type').stat_inflamed
    g['linear'] = g.gene.map(de).fillna(0) * np.log1p(g.level_cp10k)
    cm = g.kind == 'candidate'
    for col in ['z_proj', 'z_clf']:
        Xl = np.c_[np.ones(int(cm.sum())), g.linear[cm]]
        b, *_ = np.linalg.lstsq(Xl, g.loc[cm, col].values, rcond=None)
        g[col + '_added'] = g[col] - b[1] * g.linear

    agree = np.sign(g.z_proj_added) == np.sign(g.z_clf_added)
    comb = (g.z_proj_added + g.z_clf_added) / 2
    g['readouts_agree'] = agree
    g['oe_final_z'] = np.where(agree, comb, 0.25 * comb)
    g['oe_raw_z'] = (g.z_proj + g.z_clf) / 2

    c_, nl, rc = g[cm], g[g.kind == 'null'], g[g.kind == 'response_control']
    sp = lambda a, b: round(a.corr(b, method='spearman'), 2)
    print(f'{tag} {ct}: healthy base {len(ref)} cells / {ref.individual_id.nunique()} donors, inflamed anchors {len(ctrl)}; subtype axes: {used or "pooled"}; classifier AUC (held-out donors) {np.mean(aucs):.2f}')
    print(f'   readout agreement {sp(c_.z_proj, c_.z_clf)} | raw vs expression baseline {sp(c_.oe_raw_z, c_.linear)} -> added {sp(c_.oe_final_z, c_.linear)} | cohort reproducibility {sp(c_.proj_disc, c_.proj_repl)}')
    print(f'   PASS CHECK  candidates mean z {c_.oe_final_z.mean():+.2f} | expression-matched nulls {nl.oe_final_z.mean():+.2f} (sd {nl.oe_final_z.std():.2f}) | disease-up response controls {rc.oe_final_z.mean():+.2f} (sd {rc.oe_final_z.std():.2f}) | candidates z>2: {int((c_.oe_final_z > 2).sum())}/{len(c_)}, response controls z>2: {int((rc.oe_final_z > 2).sum())}/{len(rc)}')
    t_ = c_.sort_values('oe_final_z', ascending=False)
    print('   most driver-like (raising it pushes healthy cells toward disease):', ', '.join(f'{a}({b:.1f})' for a, b in zip(t_.gene[:20], t_.oe_final_z[:20])))
    print('   least:', ', '.join(f'{a}({b:.1f})' for a, b in zip(t_.gene[-10:], t_.oe_final_z[-10:])))
    out.append(g)

pd.concat(out).drop(columns='pert').to_csv(f'{res}/oe_scores_{tag}.csv', index=False)
print('wrote', f'{res}/oe_scores_{tag}.csv')
