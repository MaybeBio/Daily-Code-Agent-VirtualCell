"""Non-circular validation of the model pillar.

The earlier test used established-target labels from our own LLM-assembled catalogue, so a biased catalogue would
have produced a flattering result. Here the ground truth is the set of genes tied to a REAL IBD trial, resolved
from ClinicalTrials.gov / WHO ICTRP records through Amass - built independently of the catalogue and of our data.
"""
import pandas as pd, numpy as np, warnings; warnings.filterwarnings('ignore')
from scipy.stats import fisher_exact, mannwhitneyu
res='results'
truth=set(pd.read_csv(f'{res}/amass_clinical_targets.csv').gene)        # external ground truth
g=pd.read_csv(f'{res}/v3_scores_gf38M.csv'); s=pd.read_csv(f'{res}/v3_scores_scgpt.csv')
m=g[['cell_type','gene','kind','consistent']].rename(columns={'consistent':'c_gf'}).merge(
  s[['cell_type','gene','consistent']].rename(columns={'consistent':'c_sc'}),on=['cell_type','gene'])
m=m[m.kind=='candidate'].copy()
m['truth']=m.gene.isin(truth)
comp=pd.read_csv(f'{res}/components.csv').set_index(['cell_type','gene']).stat_inflamed
m['de']=[comp.get((c,gn),np.nan) for c,gn in zip(m.cell_type,m.gene)]
print(f'external ground truth: {len(truth)} trial-tied genes\n')
for ct,x in m.groupby('cell_type'):
    n=int(x.truth.sum()); base=x.truth.mean()
    if n<5: print(f'{ct}: only {n} trial-tied genes in the screen - too few to test'); continue
    print(f'{ct}: {len(x)} screened, {n} trial-tied ({100*base:.0f}% base rate)')
    for lab,mask in [('consistent in Geneformer',x.c_gf.fillna(False).astype(bool)),
                     ('consistent in scGPT',x.c_sc.fillna(False).astype(bool)),
                     ('consistent in EITHER',x.c_gf.fillna(False).astype(bool)|x.c_sc.fillna(False).astype(bool))]:
        if mask.sum()<3: continue
        tab=[[int((mask&x.truth).sum()),int((mask&~x.truth).sum())],[int((~mask&x.truth).sum()),int((~mask&~x.truth).sum())]]
        p=fisher_exact(tab,alternative='greater')[1]
        print(f'   {lab:26s} n={int(mask.sum()):3d} | trial-tied {100*x.truth[mask].mean():5.1f}% ({x.truth[mask].mean()/base:.2f}x) | p={p:.3f}')
    o=x.sort_values('de',ascending=False)
    print(f'   {"top 30 by expression change":26s} n= 30 | trial-tied {100*o.truth.head(30).mean():5.1f}% ({o.truth.head(30).mean()/base:.2f}x)')
