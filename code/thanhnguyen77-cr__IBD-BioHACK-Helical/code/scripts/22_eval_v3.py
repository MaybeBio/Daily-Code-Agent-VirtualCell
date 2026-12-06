"""Does the model signal retrieve established IBD targets? Screened genes only, where the answer is knowable."""
import numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from scipy.stats import fisher_exact
res='results'
g = pd.read_csv(f'{res}/v3_scores_gf38M.csv').add_suffix('_gf').rename(columns={'gene_gf':'gene','cell_type_gf':'cell_type','kind_gf':'kind','established_gf':'established'})
s = pd.read_csv(f'{res}/v3_scores_scgpt.csv')[['gene','cell_type','ko_z','oe_z','consistent','model_z']].add_suffix('_sc').rename(columns={'gene_sc':'gene','cell_type_sc':'cell_type'})
d = g.merge(s, on=['gene','cell_type']); d = d[d.kind=='candidate'].copy()
d['established'] = d.established.fillna(False).astype(bool)
comp = pd.read_csv(f'{res}/components.csv').set_index(['cell_type','gene']).stat_inflamed
d['de'] = [comp.get((ct,gn), np.nan) for ct,gn in zip(d.cell_type,d.gene)]
d['both_consistent'] = d.consistent_gf.fillna(False).astype(bool) & d.consistent_sc.fillna(False).astype(bool)
d['either_consistent'] = d.consistent_gf.fillna(False).astype(bool) | d.consistent_sc.fillna(False).astype(bool)
d['model_mean'] = d[['model_z_gf','model_z_sc']].mean(1)
for ct, x in d.groupby('cell_type'):
    base = x.established.mean()
    print(f'\n=== {ct}: {len(x)} screened genes, {int(x.established.sum())} established ({100*base:.0f}% base rate)')
    for lab, col in [('differential expression','de'),('Geneformer combined score','model_z_gf'),('scGPT combined score','model_z_sc'),('mean of both models','model_mean')]:
        o = x.sort_values(col, ascending=False)
        r = [f'top{k}: {100*o.established.head(k).mean():.0f}% ({o.established.head(k).mean()/base:.2f}x)' for k in (20,50,100)]
        print(f'  {lab:28s} ' + '  '.join(r))
    for lab, col in [('consistent, Geneformer','consistent_gf'),('consistent, scGPT','consistent_sc'),('consistent in BOTH models','both_consistent'),('consistent in either','either_consistent')]:
        m = x[col].fillna(False).astype(bool)
        if m.sum() >= 3:
            tab = [[int((m&x.established).sum()), int((m&~x.established).sum())],[int((~m&x.established).sum()), int((~m&~x.established).sum())]]
            p = fisher_exact(tab, alternative='greater')[1]
            print(f'  {lab:28s} n={int(m.sum()):3d}  established {100*x.established[m].mean():.0f}% ({x.established[m].mean()/base:.2f}x)  p={p:.3f}')
