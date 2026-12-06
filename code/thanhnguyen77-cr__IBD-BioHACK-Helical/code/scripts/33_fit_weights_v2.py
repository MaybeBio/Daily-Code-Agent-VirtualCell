"""Fit the pillar weights without circularity.

The earlier attempt was unfair: it scored a ranking against evidence labels while evidence was itself a pillar,
so the fit could trivially set C=1. Here, for each held-out gene the literature contribution is ZEROED - the model
must find it using data, model and tractability alone. That asks the question that matters: do our own measurements
help recover real IBD targets that the literature pillar cannot see?
"""
import numpy as np, pandas as pd, itertools, warnings; warnings.filterwarnings('ignore')
res='results'; rng=np.random.default_rng(0)
a=pd.read_csv(f'{res}/all_ranked_v26.csv')
need=['M','C','D','T','evidence']
a=a[[c for c in need if c in a.columns]+['gene']].dropna(subset=['M','C','D','T'])
lit=pd.read_csv(f'{res}/literature_evidence_merged.csv').drop_duplicates('gene').set_index('gene')
ver=lit[lit.source.notna()&(lit.source.astype(str).str.strip()!='')]
POS=set(ver[ver.evidence_type.isin(['genetic','clinical'])].index)
a['pos']=a.gene.isin(POS)
print(f'{len(a)} ranked genes, {int(a.pos.sum())} evidence-backed positives')
grid=[w for w in itertools.product(np.arange(0,1.01,0.1),repeat=3) if abs(sum(w)-1)<1e-6]
def prec(df,w,k):
    s=w[0]*df.M+w[1]*df.D+w[2]*df['T']
    return df.assign(s=s).sort_values('s',ascending=False).pos.head(k).mean()
for k in (50,100):
    oos=[];picks=[]
    for rep in range(5):
        pos=np.array(sorted(POS&set(a.gene)));rng.shuffle(pos)
        half=set(pos[:len(pos)//2])                       # held out: literature contribution removed entirely
        fit=a[~a.gene.isin(half)]; test=a[a.gene.isin(half)|~a.pos]
        w=max(grid,key=lambda w:prec(fit,w,k)); picks.append(w)
        oos.append(prec(test,w,k))
    base=a.sort_values('D',ascending=False).pos.head(k).mean()
    hand=prec(a,(0.10/0.40,0.19/0.40,0.11/0.40),k)
    print(f'\nprec@{k}: fitted (held-out) {100*np.mean(oos):.1f}% +/- {100*np.std(oos):.1f} | data-only {100*base:.1f}% | current hand-set {100*hand:.1f}%')
    print(f'  fitted weights across 5 splits (model, data, tractability): {picks}')
