"""Reliability of the knockout score: recompute it independently in Discovery-cohort and Replication-cohort donors
(separate healthy centroids, separate disease cells) and correlate gene scores between the two halves."""
import sys, numpy as np, pandas as pd
E = np.load(sys.argv[1]).astype(np.float64); res, work = sys.argv[2], sys.argv[3]
obs = pd.read_csv(f'{res}/isp_obs.csv', index_col=0); En = E / np.linalg.norm(E, axis=1, keepdims=True)
coh = pd.concat([pd.read_csv(f'{work}/pbmeta_{g}.csv', index_col=0).cohort for g in ['Fibroblast', 'Macrophage', 'Monocyte']]); coh = coh[~coh.index.duplicated()]
obs['cohort'] = obs.individual_id.map(coh).values; obs['pos'] = np.arange(len(obs))
comp = pd.read_csv(f'{res}/components.csv').set_index(['cell_type', 'gene']).stat_inflamed
for ct in ['Fibroblast', 'Macrophage', 'Monocyte']:
    o = obs[obs.isp_cell_type == ct]; sc = {}
    for h in ['Discovery', 'Replication']:
        oh = o[o.cohort == h]
        H = En[oh[oh.perturbation == 'reference'].pos].mean(0); ctrl = oh[oh.perturbation == 'control']; D = En[ctrl.pos].mean(0)
        ax = H - D; ax /= np.linalg.norm(ax); cpos = pd.Series(ctrl.pos.values, index=ctrl.source_cell.values)
        ko = oh[~oh.perturbation.isin(['reference', 'control'])]
        proj = pd.Series(((En[ko.pos.values] - En[cpos[ko.source_cell.values].values]) @ ax), index=ko.perturbation.values)
        g = proj.groupby(level=0).agg(['mean', 'size']); sc[h] = g[g['size'] >= 10]['mean']
    d = pd.concat(sc, axis=1).dropna(); cand = d[~d.index.str.startswith('null_')]; nl = d[d.index.str.startswith('null_')]
    de = comp[ct].reindex(cand.index)
    print(f'{ct}: genes with >=10 KO cells in both halves {len(cand)}; Spearman Discovery-vs-Replication {cand.Discovery.corr(cand.Replication, method="spearman"):.2f} (nulls {nl.Discovery.corr(nl.Replication, method="spearman"):.2f}, n={len(nl)}); top-50 overlap {len(set(cand.Discovery.nlargest(50).index) & set(cand.Replication.nlargest(50).index))}/50; corr with DE stat {cand.mean(1).corr(de, method="spearman"):.2f}')
