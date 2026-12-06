"""Two alternative evaluations of the same Geneformer embeddings, at no extra cost:
(a) classifier readout: logistic regression healthy-vs-inflamed on embeddings (donor-grouped CV); knockout score = drop in disease logit
(b) linear baseline: what a model-free linear disease score predicts for the knockout (DE weight x expression level)"""
import sys, numpy as np, pandas as pd, warnings
warnings.filterwarnings('ignore')
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold, cross_val_predict
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
E = np.load(sys.argv[1]).astype(np.float64); res = sys.argv[2]
obs = pd.read_csv(f'{res}/isp_obs.csv', index_col=0); obs['pos'] = np.arange(len(obs))
sc = pd.read_csv(f'{res}/isp_scores_gf38M_qc.csv'); sc['kind'] = sc.kind.fillna('null')   # pandas reads the string 'null' as missing
q = pd.read_csv(f'{res}/isp_cell_qc.csv', index_col=0)
comp = pd.read_csv(f'{res}/components.csv').set_index(['cell_type', 'gene'])
bad = set()
for ct, d in q.groupby('isp_cell_type'):
    off = (d.epi / d.total > 0.02) | ((d.strom / d.total > 0.02) if ct != 'Fibroblast' else ((d.mye / d.total > 0.01) | (d.imm / d.total > 0.01)))
    bad |= set(d.source_cell[(d.pct_mt > 20) | (d.n_genes < 500) | (d.total > d.total.quantile(.99)) | off])
obs = obs[~obs.source_cell.isin(bad)]
rows = []
for ct in ['Fibroblast', 'Macrophage', 'Monocyte']:
    o = obs[obs.isp_cell_type == ct]; base = o[o.perturbation.isin(['reference', 'control'])]
    X = E[base.pos.values]; y = (base.perturbation == 'control').astype(int).values
    clf = make_pipeline(StandardScaler(), LogisticRegression(C=0.1, max_iter=2000))
    p = cross_val_predict(clf, X, y, groups=base.individual_id.values, cv=GroupKFold(5), method='decision_function')
    auc = roc_auc_score(y, p); clf.fit(X, y)
    ctrl = base[base.perturbation == 'control']; cpos = pd.Series(ctrl.pos.values, index=ctrl.source_cell.values)
    ko = o[~o.perturbation.isin(['reference', 'control'])]
    dl = clf.decision_function(E[cpos[ko.source_cell.values].values]) - clf.decision_function(E[ko.pos.values])   # >0 = less disease-like
    g = pd.Series(dl, index=ko.perturbation.values).groupby(level=0).mean()
    d = sc[sc.cell_type == ct].copy(); d['key'] = [('null_' + x) if k == 'null' else x for x, k in zip(d.gene, d.kind)]; d['clf'] = d.key.map(g.to_dict())
    nl = d[d.kind == 'null']; A = np.c_[np.ones(len(nl)), np.log10(nl.mean_frac)]; beta, *_ = np.linalg.lstsq(A, nl.clf.values, rcond=None)
    sd = (nl.clf.values - A @ beta).std(ddof=2); d['clf_z'] = (d.clf - (beta[0] + beta[1] * np.log10(d.mean_frac))) / sd
    de = comp.xs(ct, level='cell_type').stat_inflamed
    d['linear'] = d.gene.map(de) * np.log1p(d.mean_frac * 1e4)
    c = d[d.kind == 'candidate'].dropna(subset=['linear'])
    sp = lambda a, b: round(a.corr(b, method='spearman'), 2)
    print(f'{ct}: classifier AUC healthy-vs-inflamed (donor-grouped CV) {auc:.2f} | corr classifier-z vs axis-z {sp(c.clf_z, c.proj_expr_z)} | axis-z vs linear baseline {sp(c.proj_expr_z, c.linear)} | classifier-z vs linear {sp(c.clf_z, c.linear)} | cand clf_z>2: {(c.clf_z > 2).sum()} <-2: {(c.clf_z < -2).sum()}')
    t = c.sort_values('clf_z', ascending=False); print('   top by classifier:', ', '.join(t.gene[:20]))
    # genes the model scores high but the linear baseline does not (model-added information)
    c = c.assign(lin_pct=c.linear.rank(pct=True), mod_pct=c.proj_expr_z.rank(pct=True)); extra = c[(c.mod_pct > 0.9) & (c.lin_pct < 0.6)].sort_values('mod_pct', ascending=False)
    print('   high by model, not by linear baseline:', ', '.join(extra.gene[:15]))
    rows.append(d)
pd.concat(rows).drop(columns='key').to_csv(f'{res}/isp_scores_gf38M_qc_alt.csv', index=False)
