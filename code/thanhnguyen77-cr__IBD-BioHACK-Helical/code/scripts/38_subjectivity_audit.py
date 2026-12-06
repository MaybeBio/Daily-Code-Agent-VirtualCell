"""Which inputs are objective and reproducible, and which are my judgement? Perturb each and measure how much
the top 100 moves. Components whose perturbation changes the list a lot AND which are hand-authored are the
fragile ones."""
import pandas as pd, numpy as np, subprocess, os, re, warnings; warnings.filterwarnings('ignore')
res='results'; rng=np.random.default_rng(0)
base=set(pd.read_csv(f'{res}/top100_targets_FINAL.csv').gene)
lit0=pd.read_csv(f'{res}/literature_evidence_merged.csv')
ann0=pd.read_csv(f'{res}/gene_annotation.csv')
def run(tag):
    subprocess.run(['python3','scripts/28_rank_v5.py',res,tag,'--ko',f'{res}/ko_scores_gf38M.csv','--nsens','0'],
                   capture_output=True,text=True)
    f=f'{res}/top100_{tag}.csv'
    return set(pd.read_csv(f).gene) if os.path.exists(f) else set()
def trial(name, mutate_lit=None, mutate_ann=None):
    lit=lit0.copy(); ann=ann0.copy()
    if mutate_lit is not None: lit=mutate_lit(lit)
    if mutate_ann is not None: ann=mutate_ann(ann)
    lit.to_csv(f'{res}/literature_evidence_merged.csv',index=False); ann.to_csv(f'{res}/gene_annotation.csv',index=False)
    kept=len(run('audit_tmp')&base)
    lit0.to_csv(f'{res}/literature_evidence_merged.csv',index=False); ann0.to_csv(f'{res}/gene_annotation.csv',index=False)
    print(f'  {name:52s} {kept:3d}/100 kept')
def flip(col, frac, choices):
    def f(d):
        d=d.copy(); idx=d.sample(frac=frac,random_state=1).index
        d.loc[idx,col]=rng.choice(choices,size=len(idx)); return d
    return f
print('HAND-AUTHORED / SUBJECTIVE inputs - how much does perturbing them move the list?')
trial('confidence labels: 20% randomised', flip('confidence',0.20,['high','medium','low']))
trial('role labels (driver/response): 20% randomised', flip('role',0.20,['driver','unclear','response']))
trial('evidence_type: 10% randomised', flip('evidence_type',0.10,['genetic','clinical','experimental']))
trial('druggability heuristic: all classes levelled', mutate_ann=lambda d: d.assign(drug_weight=0.6))
trial('mechanism assignment: 25% shuffled', mutate_ann=lambda d: d.assign(mechanism=np.where(rng.random(len(d))<0.25, rng.permutation(d.mechanism.values), d.mechanism)))
