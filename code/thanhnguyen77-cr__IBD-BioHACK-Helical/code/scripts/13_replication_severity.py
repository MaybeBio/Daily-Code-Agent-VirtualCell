"""Replication and severity gradient per focus cell type (donor-level):
(a) CD_inflamed vs Healthy tested separately in the Discovery and the Replication cohort (no shared donors)
(b) gradient Healthy < CD_uninflamed < CD_inflamed: Spearman correlation of donor expression with the ordered condition"""
import sys, numpy as np, pandas as pd, warnings
warnings.filterwarnings('ignore')
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from scipy.stats import spearmanr
work, out = sys.argv[1], sys.argv[2]
def load(g):
    if g != 'Myeloid':
        m = pd.read_csv(f'{work}/pbmeta_{g}.csv', index_col=0); m.index = m.index.astype(str); return pd.read_parquet(f'{work}/pb_{g}.parquet').loc[m.index], m
    a, ma = load('Macrophage'); b, mb = load('Monocyte')
    pb = a.add(b, fill_value=0).astype(int); m = ma.copy(); m['n_cells'] = m.n_cells.add(mb.n_cells.reindex(m.index).fillna(0))
    m = pd.concat([m, mb.loc[~mb.index.isin(m.index)]]); return pb.loc[m.index], m
for g, name in [('Fibroblast', 'Fibroblast'), ('Macrophage', 'Macrophage'), ('Myeloid', 'Monocyte')]:
    pb, meta = load(g); keep = meta.n_cells >= 10; pb, meta = pb[keep], meta[keep].copy(); meta['condition'] = meta['condition'].str.replace('_', '-')
    pb = pb[pb.columns[((pb > 0).mean(0) >= 0.2) & (pb.sum(0) >= 20)]]
    res = {}
    for coh in ['Discovery', 'Replication']:
        mm = meta[(meta.cohort == coh) & meta.condition.isin(['Healthy', 'CD-inflamed'])]
        dds = DeseqDataSet(counts=pb.loc[mm.index], metadata=mm, design='~sex + condition', quiet=True, n_cpus=4); dds.deseq2()
        st = DeseqStats(dds, contrast=['condition', 'CD-inflamed', 'Healthy'], quiet=True, n_cpus=4); st.summary()
        res[coh] = st.results_df[['log2FoldChange', 'stat', 'padj']].add_suffix('_' + coh[:4].lower())
    df = pd.concat(res.values(), axis=1)
    lc = np.log1p(pb.div(pb.sum(1), axis=0) * 1e6); o = meta.condition.map({'Healthy': 0, 'CD-uninflamed': 1, 'CD-inflamed': 2}).values
    rho = lc.apply(lambda c: spearmanr(c.values, o)[0]); df['trend_rho'] = rho.reindex(df.index)
    cd = meta.condition != 'Healthy'; df['rho_within_CD'] = lc[cd.values].apply(lambda c: spearmanr(c.values, o[cd.values])[0]).reindex(df.index)
    df['replicated_up'] = (df.padj_disc < 0.05) & (df.padj_repl < 0.05) & (df.stat_disc > 0) & (df.stat_repl > 0)
    df['repl_stat'] = np.minimum(df.stat_disc, df.stat_repl); df.index.name = 'gene'; df.insert(0, 'cell_type', name)
    df.to_csv(f'{out}/replication_{name}.csv')
    print(f'{name} ({g}): genes {len(df)}; cohort concordance of DE stat (Spearman) {df.stat_disc.corr(df.stat_repl, method="spearman"):.2f}; up in Discovery {int(((df.padj_disc<.05)&(df.stat_disc>0)).sum())}, of which replicated {int(df.replicated_up.sum())}; genes with trend rho>0.3: {int((df.trend_rho>0.3).sum())}')
