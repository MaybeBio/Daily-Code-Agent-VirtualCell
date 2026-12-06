"""Audit every citation behind the top 100: do the cited PMIDs and NCT IDs exist, and is the trial an IBD trial?"""
import json, re, subprocess, time, pandas as pd
res='results'
lit=pd.read_csv(f'{res}/literature_evidence_merged.csv').drop_duplicates('gene').set_index('gene')
top=pd.read_csv(f'{res}/top100_targets_v13.csv').gene.tolist()
def api(core,term,lim=3,tries=3):
    for a in range(tries):
        p=subprocess.run(['curl','-sS','-m','30','--get','--data-urlencode','query='+term,'--data',f'limit={lim}',
            f'https://api.amass.tech/api/v1/cores/{core}/records'],capture_output=True,text=True)
        if p.returncode==0 and p.stdout.strip().startswith('{'):
            try: return json.loads(p.stdout).get('data') or []
            except Exception: pass
        time.sleep(0.5*(a+1))
    return None
rows=[]
for g in top:
    src=str(lit.source.get(g,'')); det=str(lit.detail.get(g,''))
    pmids=re.findall(r'PMID[:\s]*(\d{6,8})',src); ncts=re.findall(r'(NCT\d{8})',src)
    st='no identifier'; ev=''
    if pmids:
        r=api('biomedcore',pmids[0])
        if r is None: st='api error'
        else:
            hit=next((x for x in r if str(x.get('pmid'))==pmids[0]),None)
            st='PMID verified' if hit else 'PMID NOT FOUND'; ev=(hit or {}).get('title','')[:70]
    elif ncts:
        r=api('trialcore',ncts[0])
        if r is None: st='api error'
        else:
            hit=next((x for x in r if str(x.get('nctId'))==ncts[0]),None)
            if hit:
                cond=' '.join(hit.get('conditions') or []).lower()
                ibd=any(w in cond for w in ('crohn','colitis','inflammatory bowel','ibd'))
                st='NCT verified, IBD trial' if ibd else 'NCT verified, NOT an IBD condition'
                ev=(hit.get('briefTitle') or '')[:70]
            else: st='NCT NOT FOUND'
    rows.append(dict(gene=g,source=src[:50],status=st,record=ev))
    time.sleep(0.1)
d=pd.DataFrame(rows); d.to_csv(f'{res}/citation_audit.csv',index=False)
print(d.status.value_counts().to_string())
bad=d[d.status.str.contains('NOT')]
print('\nPROBLEMS:' if len(bad) else '\nno failed citations')
if len(bad): print(bad[['gene','source','status']].to_string(index=False))
