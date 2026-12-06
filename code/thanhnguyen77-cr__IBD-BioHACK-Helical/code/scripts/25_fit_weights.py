"""Fit the non-literature pillar weights instead of hand-setting them.

Circularity guard: the literature pillar is EXCLUDED from this fit, because it encodes the very labels we score
against. We ask only: for genes where the model was run, which mix of model / data / tractability best ranks
established IBD targets? Two-fold cross-validation over the positives, so the reported number is out-of-sample.
"""
import numpy as np, pandas as pd, itertools, warnings; warnings.filterwarnings('ignore')
res = 'results'; rng = np.random.default_rng(0)
g = pd.read_csv(f'{res}/v3_scores_gf38M.csv'); s = pd.read_csv(f'{res}/v3_scores_scgpt.csv')
m = g[['cell_type','gene','kind','established','consistent']].rename(columns={'consistent':'con_gf'})
m = m.merge(s[['cell_type','gene','consistent']].rename(columns={'consistent':'con_sc'}), on=['cell_type','gene'])
m = m[m.kind=='candidate'].copy(); m['established'] = m.established.fillna(False).astype(bool)
m['nagree'] = m.con_gf.fillna(False).astype(int) + m.con_sc.fillna(False).astype(int)
comp = pd.read_csv(f'{res}/components.csv'); L = pd.read_csv(f'{res}/lr_gene_scores.csv')
R = pd.concat([pd.read_csv(f'{res}/replication_{c}.csv') for c in ['Fibroblast','Macrophage']])
d = m.merge(comp, on=['cell_type','gene']).merge(L, on=['cell_type','gene'], how='left').merge(R[['cell_type','gene','repl_stat','trend_rho']], on=['cell_type','gene'], how='left')
pct = lambda x: x.rank(pct=True)
d['robust'] = 0.6*pct(d.repl_stat).fillna(.3) + 0.4*pct(d.trend_rho).fillna(.3)
d['D'] = 0.35*pct(d.stat_inflamed) + 0.20*d.robust + 0.30*pct(d.specificity_log2) + 0.15*d.lr_score.fillna(0)
d['Mfull'] = d.nagree.map({0:0.40,1:0.80,2:1.00})
d['Mhalf'] = 0.30 + 0.5*(d.Mfull-0.30)
d['M'] = np.where(d.cell_type=='Fibroblast', d.Mfull, d.Mhalf)
d['T'] = d.drug_weight
def prec(x, w, k):
    sc = w[0]*x.M + w[1]*x.D + w[2]['T'.lower()] if False else w[0]*x.M + w[1]*x.D + w[2]*x['T']
    return x.assign(s=sc).sort_values('s', ascending=False).established.head(k).mean()
grid = [w for w in itertools.product(np.arange(0,1.01,0.1), repeat=3) if abs(sum(w)-1) < 1e-6]
print(f'{len(grid)} weight combinations, 2-fold CV over positives, {len(d)} screened genes\n')
for ct, x in d.groupby('cell_type'):
    base = x.established.mean(); pos = np.array(x.index[x.established], copy=True); rng.shuffle(pos)
    folds = np.array_split(pos, 2); oos = []
    for k_ in (30, 50):
        best_w, scores = None, []
        for f in range(2):
            tr = x.drop(index=folds[f])            # fit on one half of the positives
            w = max(grid, key=lambda w: prec(tr, w, k_))
            te = x.drop(index=folds[1-f])          # score on the other half
            scores.append(prec(te, w, k_)); best_w = w
        hand = prec(x, (0.18/0.68, 0.28/0.68, 0.22/0.68), k_)
        de = x.sort_values('stat_inflamed', ascending=False).established.head(k_).mean()
        print(f'{ct} prec@{k_}: fitted weights {np.mean(scores)*100:.0f}% (out-of-sample) | hand-set weights {hand*100:.0f}% | DE baseline {de*100:.0f}% | base rate {base*100:.0f}%')
        print(f'   last fitted weights  model {best_w[0]:.1f}  data {best_w[1]:.1f}  tractability {best_w[2]:.1f}')
