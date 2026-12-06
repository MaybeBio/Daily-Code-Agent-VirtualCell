"""Score the paired knockout + overexpression screen from one embedding.

The new rule: a causal driver must behave CONSISTENTLY under opposite perturbations --
  knocking it out should move inflamed cells toward health   (ko_z > 0)
  raising it should move healthy cells toward disease        (oe_z > 0)
A gene that only scores on one side, or that scores the same way on both, is showing the model's
association between that gene and the disease signature, not a causal effect. The combined score is
therefore min(ko_z, oe_z): a gene is only as good as its weaker direction.

Both arms are calibrated against two control sets -- inert expression-matched genes and genes strongly up in
disease but known to be passive markers -- and the marker controls are reported separately as the hard baseline.

Usage: 21_score_v3.py <emb.npy> <results_dir> <work_dir_with_pbmeta> <model_tag>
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
CT = sys.argv[5]
obs = pd.read_csv(f'{res}/disc_obs_{CT}.csv', index_col=0)
assert len(obs) == E.shape[0], (len(obs), E.shape)
obs['pos'] = np.arange(len(obs)); obs['label'] = obs.label.astype(str)
man = pd.read_csv(f'{res}/disc_manifest_{CT}.csv')
comp = pd.read_csv(f'{res}/components.csv').set_index(['cell_type', 'gene'])
coh = pd.concat([pd.read_csv(f'{work}/pbmeta_{g}.csv', index_col=0).cohort for g in ['Fibroblast', 'Macrophage', 'Monocyte']])
coh = coh[~coh.index.duplicated()]
obs['cohort'] = obs.individual_id.map(coh).values
En = E / np.linalg.norm(E, axis=1, keepdims=True)
MINL, K_SHRINK = 25, 20
out = []

for ct in [CT]:
    o = obs[obs.isp_cell_type == ct]
    ref = o[o.perturbation == 'reference']; ctrl = o[o.perturbation == 'control']
    ko = o[o.perturbation.str.startswith(('KO_', 'KOnull_', 'KOresp_'))]
    oe = o[o.perturbation.str.startswith(('OE_', 'OEnull_', 'OEresp_'))]

    def axis(h, d, toward_health=True):
        H = En[h.pos.values].mean(0); D = En[d.pos.values].mean(0)
        a = (H - D) if toward_health else (D - H)
        return a / np.linalg.norm(a)
    pooled_h, pooled_d = axis(ref, ctrl, True), axis(ref, ctrl, False)
    ax_h, ax_d, used = {}, {}, []
    for l in set(ref.label) & set(ctrl.label):
        h, d = ref[ref.label == l], ctrl[ctrl.label == l]
        if len(h) >= MINL and len(d) >= MINL:
            ax_h[l], ax_d[l] = axis(h, d, True), axis(h, d, False); used.append(l)

    # cross-fitted classifier on label-centred embeddings: 1 = inflamed
    base = pd.concat([ref, ctrl])
    mu = {l: E[base.pos[base.label == l].values].mean(0) for l in base.label.unique()}
    cen = lambda p, ls: E[p] - np.stack([mu.get(l, np.zeros(E.shape[1])) for l in ls])
    Xb = cen(base.pos.values, base.label.values); yb = (base.perturbation == 'control').astype(int).values; gb = base.individual_id.values
    folds = list(GroupKFold(5).split(Xb, yb, gb)); aucs = []
    models = []
    for tr, te in folds:
        m = make_pipeline(StandardScaler(), LogisticRegression(C=0.1, max_iter=3000)).fit(Xb[tr], yb[tr])
        if len(set(yb[te])) == 2: aucs.append(roc_auc_score(yb[te], m.decision_function(Xb[te])))
        models.append((m, set(gb[te])))

    def arm(blk, twin_src, axes, pooled, sign):
        """sign +1: edited - twin projected on the given axis is the wanted direction"""
        tw = pd.Series(twin_src.pos.values, index=twin_src.source_cell.values)
        tl = pd.Series(twin_src.label.values, index=twin_src.source_cell.values)
        td = pd.Series(twin_src.individual_id.values, index=twin_src.source_cell.values)
        t = tw[blk.source_cell.values].values; labs = tl[blk.source_cell.values].values; don = td[blk.source_cell.values].values
        A = np.stack([axes.get(l, pooled) for l in labs])
        proj = ((En[blk.pos.values] - En[t]) * A).sum(1)
        clf = np.full(len(blk), np.nan)
        for m, te_g in models:
            held = np.isin(don, list(te_g))
            if held.any():
                clf[held] = sign * (m.decision_function(cen(blk.pos.values[held], labs[held])) - m.decision_function(cen(t[held], labs[held])))
        return pd.DataFrame({'pert': blk.perturbation.values, 'donor': don, 'cohort': blk.cohort.values, 'proj': proj, 'clf': clf})

    cells_ko = arm(ko, ctrl, ax_h, pooled_h, -1)     # knockout: classifier score should FALL (less inflamed)
    cells_oe = arm(oe, ref, ax_d, pooled_d, +1)      # overexpression: classifier score should RISE

    def collapse(cells, prefix, covs):
        dm = cells.groupby(['pert', 'donor'])[['proj', 'clf']].mean().reset_index()
        g = dm.groupby('pert').agg(proj=('proj', 'mean'), clf=('clf', 'mean'), n_donors=('donor', 'size')).join(cells.groupby('pert').size().rename('n_cells')).reset_index()
        for h in ['Discovery', 'Replication']:
            g[f'proj_{h[:4].lower()}'] = cells[cells.cohort == h].groupby(['pert', 'donor']).proj.mean().groupby('pert').mean().reindex(g.pert).values
        g['kind'] = np.where(g.pert.str.contains('null_'), 'null', np.where(g.pert.str.contains('resp_'), 'response_control', 'candidate'))
        g['gene'] = g.pert.str.split('_').str[-1]
        cols = list(dict.fromkeys(['gene'] + covs + ['established', 'candidate', 'det_ctrl']))
        g = g.merge(man[man.cell_type == ct][cols], on='gene', how='left')
        ctrls = g[g.kind != 'candidate']
        X0 = np.c_[np.ones(len(ctrls))] if not covs else np.c_[np.ones(len(ctrls)), *[np.log10(ctrls[c] + 1) if ctrls[c].max() > 1 else ctrls[c] for c in covs]]
        Xa = np.c_[np.ones(len(g))] if not covs else np.c_[np.ones(len(g)), *[np.log10(g[c] + 1) if g[c].max() > 1 else g[c] for c in covs]]
        for col in ['proj', 'clf']:
            b, *_ = np.linalg.lstsq(X0, ctrls[col].values, rcond=None)
            sd = (ctrls[col].values - X0 @ b).std(ddof=min(X0.shape[1], len(ctrls) - 2))
            g[f'z_{col}'] = (g[col] - Xa @ b) / max(sd, 1e-12)
        # remove what a plain expression baseline predicts
        de = comp.xs(ct, level='cell_type').stat_inflamed
        g['linear'] = g.gene.map(de).fillna(0) * np.log1p(g[covs[0]] * (1e4 if covs[0] == 'det_ctrl' else 1))
        cm = g.kind == 'candidate'
        for col in ['z_proj', 'z_clf']:
            Xl = np.c_[np.ones(int(cm.sum())), g.linear[cm]]
            b, *_ = np.linalg.lstsq(Xl, g.loc[cm, col].values, rcond=None)
            g[col + '_added'] = g[col] - b[1] * g.linear
        agree = np.sign(g.z_proj_added) == np.sign(g.z_clf_added)
        comb = (g.z_proj_added + g.z_clf_added) / 2
        g[prefix + '_z'] = np.where(agree, comb, 0.25 * comb) * (g.n_cells / (g.n_cells + K_SHRINK))
        g[prefix + '_agree'] = agree
        return g[['gene', 'kind', 'established', 'candidate', 'det_ctrl', 'n_cells', prefix + '_z', prefix + '_agree', 'proj_disc', 'proj_repl']].rename(columns={'n_cells': prefix + '_cells', 'proj_disc': prefix + '_disc', 'proj_repl': prefix + '_repl'})

    k = collapse(cells_ko, 'ko', ['det_ctrl'])
    e = collapse(cells_oe, 'oe', ['mean_new_count', 'det_healthy'])
    g = k.merge(e.drop(columns=['kind', 'established', 'candidate', 'det_ctrl']), on='gene', how='outer')
    g['kind'] = g.kind.fillna('candidate'); g['cell_type'] = ct
    # CONSISTENCY: a driver must score positive under BOTH opposite perturbations
    both = g.ko_z.notna() & g.oe_z.notna()
    g['consistent'] = both & (g.ko_z > 0) & (g.oe_z > 0)
    g['model_z'] = np.where(g.consistent, np.minimum(g.ko_z, g.oe_z), np.where(both, -np.abs(g.ko_z - g.oe_z) * 0.1, 0.0))
    c_, nl, rc = g[g.kind == 'candidate'], g[g.kind == 'null'], g[g.kind == 'response_control']
    sp = lambda x, y: round(pd.Series(x).corr(pd.Series(y), method='spearman'), 2)
    print(f'\n{tag} {ct}: ref {len(ref)} ctrl {len(ctrl)} | subtype axes {used or "pooled"} | classifier AUC (held-out donors) {np.mean(aucs):.2f}')
    print(f'  knockout:       candidates {c_.ko_z.mean():+.2f} | inert controls {nl.ko_z.mean():+.2f} | MARKER controls {rc.ko_z.mean():+.2f} | cohort reproducibility {sp(c_.ko_disc, c_.ko_repl)}')
    print(f'  overexpression: candidates {c_.oe_z.mean():+.2f} | inert controls {nl.oe_z.mean():+.2f} | MARKER controls {rc.oe_z.mean():+.2f} | cohort reproducibility {sp(c_.oe_disc, c_.oe_repl)}')
    print(f'  knockout vs overexpression correlation {sp(c_.ko_z, c_.oe_z)} (a shared artifact shows as positive; independent causal signal need not)')
    print(f'  CONSISTENT on both perturbations: candidates {int(c_.consistent.sum())}/{len(c_)} ({100*c_.consistent.mean():.0f}%) | inert {int(nl.consistent.sum())}/{len(nl)} | MARKER {int(rc.consistent.sum())}/{len(rc)}')
    em = c_.established.fillna(False).astype(bool); est = c_[em]; oth = c_[~em]
    if len(est) > 5 and len(oth) > 5:
        print(f'  established IBD targets in screen: {len(est)} | consistent {100*est.consistent.mean():.0f}% vs other candidates {100*oth.consistent.mean():.0f}% | mean model_z {est.model_z.mean():+.2f} vs {oth.model_z.mean():+.2f}')
    t_ = c_[c_.consistent].sort_values('model_z', ascending=False)
    print('  top consistent genes:', ', '.join(f'{a}({b:.1f})' for a, b in zip(t_.gene[:20], t_.model_z[:20])))
    out.append(g)

pd.concat(out).to_csv(f'{res}/disc_scores_{CT}_{tag}.csv', index=False)
print(f'wrote {res}/disc_scores_{CT}_{tag}.csv')
