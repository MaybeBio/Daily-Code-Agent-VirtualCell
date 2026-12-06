"""Baseline: donor-level pseudobulk DESeq2, CD vs Healthy, per focus cell type."""
import sys, numpy as np, pandas as pd, warnings
warnings.filterwarnings('ignore')
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
work, out = sys.argv[1], sys.argv[2]
for g in ['Fibroblast', 'Macrophage', 'Monocyte']:
    pb = pd.read_parquet(f'{work}/pb_{g}.parquet'); meta = pd.read_csv(f'{work}/pbmeta_{g}.csv', index_col=0)
    meta.index = meta.index.astype(str); pb = pb.loc[meta.index]
    keep = meta.n_cells >= 10
    pb, meta = pb[keep], meta[keep].copy()
    meta['condition'] = meta['condition'].str.replace('_', '-')
    genes = pb.columns[((pb > 0).mean(0) >= 0.2) & (pb.sum(0) >= 20)]
    pb = pb[genes]
    print(g, pb.shape, meta.condition.value_counts().to_dict(), flush=True)
    dds = DeseqDataSet(counts=pb, metadata=meta, design='~sex + cohort + condition', quiet=True, n_cpus=4)
    dds.deseq2()
    res = {}
    for c in ['CD-inflamed', 'CD-uninflamed']:
        st = DeseqStats(dds, contrast=['condition', c, 'Healthy'], quiet=True, n_cpus=4); st.summary()
        r = st.results_df[['baseMean', 'log2FoldChange', 'lfcSE', 'stat', 'pvalue', 'padj']]
        res[c] = r.add_suffix('_' + c.replace('CD-', ''))
    df = pd.concat(res.values(), axis=1); df.index.name = 'gene'
    df.to_csv(f'{out}/de_{g}.csv')
    top = df.sort_values('stat_inflamed', ascending=False)
    print(' sig up (padj<0.05, lfc>0.5):', ((df.padj_inflamed < .05) & (df.log2FoldChange_inflamed > .5)).sum(), ' down:', ((df.padj_inflamed < .05) & (df.log2FoldChange_inflamed < -.5)).sum())
    print(' top up:', ', '.join(top.index[:30]))
    print(' top down:', ', '.join(top.index[-15:]))
