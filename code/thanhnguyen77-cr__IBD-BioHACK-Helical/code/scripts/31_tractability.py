"""Replace the gene-family druggability heuristic with Amass GeneCore tractability: whether a drug against this
protein has actually reached the clinic, by modality."""
import json, subprocess, time, pandas as pd, sys
comp=pd.read_csv('results/components.csv'); lit=pd.read_csv('results/literature_evidence_merged.csv')
genes=pd.read_csv('results/all_ranked_v25.csv').gene.head(400).tolist()   # only the genes that can reach the list
print(len(genes),'genes to look up',flush=True)
def fetch(g):
    p=subprocess.run(['curl','-sS','-m','20','--get','--data-urlencode',f'query={g}','--data','limit=3',
                      'https://api.amass.tech/api/v1/cores/genecore/records'],capture_output=True,text=True)
    try:
        for r in (json.loads(p.stdout).get('data') or []):
            if r.get('symbol','').upper()==g.upper(): return r
    except Exception: pass
    return None
rows=[]
for i,g in enumerate(genes,1):
    r=fetch(g)
    if r:
        tr=r.get('tractability') or {}
        def st(mod):
            d=tr.get(mod) or {}; return (d.get('clinical') or []), (d.get('predictive') or [])
        sc_, sp = st('smallMolecule'); ac, ap = st('antibody'); pc, pp = st('protac')
        allc = sc_+ac+pc
        score = 1.0 if any('Approved' in x for x in allc) else 0.85 if allc else 0.55 if (sp or ap) else 0.2
        rows.append(dict(gene=g, tract_score=score, clinical=';'.join(sorted(set(allc)))[:60],
                         sm_clinical=';'.join(sc_)[:40], ab_clinical=';'.join(ac)[:40],
                         target_class=((r.get('targetClass') or {}).get('path') or [''])[-1],
                         essential=bool((r.get('depmapEssentiality') or {}).get('isEssential')) if r.get('depmapEssentiality') else None,
                         safety=bool(r.get('safetyLiabilities'))))
    if i%200==0: print(f'  {i}/{len(genes)}',flush=True)
    time.sleep(0.02)
d=pd.DataFrame(rows); d.to_csv('results/amass_tractability.csv',index=False)
print('\nresolved',len(d),'genes'); print(d.tract_score.value_counts().sort_index(ascending=False).to_dict())
print('approved-drug targets:', int((d.tract_score==1.0).sum()))
