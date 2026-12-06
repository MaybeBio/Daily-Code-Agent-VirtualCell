"""Monocyte fix: healthy monocytes are too scarce for a within-monocyte comparison (10 healthy donors with >=10 cells).
Instead test the whole mononuclear-phagocyte compartment (macrophages + monocytes summed per donor), which keeps all healthy
donors and captures genes brought in by infiltrating inflammatory monocytes."""
import sys, numpy as np, pandas as pd, warnings
warnings.filterwarnings('ignore')
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
work, out = sys.argv[1], sys.argv[2]
pbs = [pd.read_parquet(f'{work}/pb_{g}.parquet') for g in ['Macrophage', 'Monocyte']]
metas = [pd.read_csv(f'{work}/pbmeta_{g}.csv', index_col=0) for g in ['Macrophage', 'Monocyte']]
for m in metas: m.index = m.index.astype(str)
pb = pbs[0].add(pbs[1], fill_value=0).astype(int)
meta = metas[0].copy(); meta['n_cells'] = meta.n_cells.add(metas[1].n_cells.reindex(meta.index).fillna(0))
extra = metas[1].loc[~metas[1].index.isin(meta.index)]; meta = pd.concat([meta, extra]); pb = pb.loc[meta.index]
keep = meta.n_cells >= 10; pb, meta = pb[keep], meta[keep].copy(); meta['condition'] = meta['condition'].str.replace('_', '-')
pb = pb[pb.columns[((pb > 0).mean(0) >= 0.2) & (pb.sum(0) >= 20)]]
print('Myeloid', pb.shape, meta.condition.value_counts().to_dict())
dds = DeseqDataSet(counts=pb, metadata=meta, design='~sex + cohort + condition', quiet=True, n_cpus=4); dds.deseq2()
res = []
for c in ['CD-inflamed', 'CD-uninflamed']:
    st = DeseqStats(dds, contrast=['condition', c, 'Healthy'], quiet=True, n_cpus=4); st.summary()
    res.append(st.results_df[['baseMean', 'log2FoldChange', 'lfcSE', 'stat', 'pvalue', 'padj']].add_suffix('_' + c.replace('CD-', '')))
df = pd.concat(res, axis=1); df.index.name = 'gene'; df.to_csv(f'{out}/de_Myeloid.csv')
print('sig up:', ((df.padj_inflamed < .05) & (df.log2FoldChange_inflamed > .5)).sum(), 'top:', ', '.join(df.sort_values('stat_inflamed', ascending=False).index[:30]))
