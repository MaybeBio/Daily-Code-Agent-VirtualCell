"""Verify the prose citations ("de Lange 2017 Nat Genet") by looking for a matching paper in BiomedCore."""
import json, re, subprocess, time, pandas as pd
res='results'
lit=pd.read_csv(f'{res}/literature_evidence_merged.csv').drop_duplicates('gene').set_index('gene')
aud=pd.read_csv(f'{res}/citation_audit.csv')
todo=aud[aud.status=='no identifier'].gene.tolist()
def api(term,lim=4,tries=3):
    for a in range(tries):
        p=subprocess.run(['curl','-sS','-m','30','--get','--data-urlencode','query='+term,'--data',f'limit={lim}',
            'https://api.amass.tech/api/v1/cores/biomedcore/records'],capture_output=True,text=True)
        if p.returncode==0 and p.stdout.strip().startswith('{'):
            try: return json.loads(p.stdout).get('data') or []
            except Exception: pass
        time.sleep(0.5*(a+1))
    return None
out=[]
for g in todo:
    src=str(lit.source.get(g,'')).strip()
    yr=re.search(r'(19|20)\d{2}', src)
    auth=re.split(r'[,;]', src)[0].strip()
    recs=api(f'{auth} {src}') or []
    hit=None
    for r in recs:
        ok_y = (not yr) or str(r.get('publicationDate',''))[:4]==yr.group(0)
        names=' '.join(r.get('authors') or []).lower()
        ok_a = auth.split()[0].lower() in names if auth.split() else False
        if ok_y and ok_a: hit=r; break
    out.append(dict(gene=g, source=src[:46], found='yes' if hit else 'no match',
                    matched=(hit or {}).get('title','')[:58], year=str((hit or {}).get('publicationDate',''))[:4]))
    time.sleep(0.1)
d=pd.DataFrame(out); d.to_csv(f'{res}/citation_audit_prose.csv',index=False)
print(d.found.value_counts().to_string())
print('\nconfirmed examples:'); print(d[d.found=='yes'].head(8)[['gene','source','matched']].to_string(index=False))
print('\nNOT matched:'); print(d[d.found=='no match'][['gene','source']].head(20).to_string(index=False))
