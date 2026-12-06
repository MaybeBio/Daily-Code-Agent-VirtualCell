"""Verify prose citations properly: query by first author + topic words, constrain to the cited YEAR via the
API's date filters, and require the author surname to appear in the record's author list."""
import json, re, subprocess, time, pandas as pd
res='results'
lit=pd.read_csv(f'{res}/literature_evidence_merged.csv').drop_duplicates('gene').set_index('gene')
todo=pd.read_csv(f'{res}/citation_audit.csv'); todo=todo[todo.status=='no identifier'].gene.tolist()
STOP={'the','and','for','with','that','this','are','was','were','from','its','also','not','but','which','a','in','of','to','is','as','by'}
def api(term,yr,tries=3):
    args=['curl','-sS','-m','30','--get','--data-urlencode','query='+term,'--data','limit=5',
          'https://api.amass.tech/api/v1/cores/biomedcore/records']
    if yr: args+=['--data',f'minPublicationDate={int(yr)-1}','--data',f'maxPublicationDate={int(yr)+1}']
    for a in range(tries):
        p=subprocess.run(args,capture_output=True,text=True)
        if p.returncode==0 and p.stdout.strip().startswith('{'):
            try: return json.loads(p.stdout).get('data') or []
            except Exception: pass
        time.sleep(0.5*(a+1))
    return None
out=[]
for g in todo:
    src=str(lit.source.get(g,'')); det=str(lit.detail.get(g,''))
    m=re.match(r'\s*([A-Z][A-Za-z\'-]+)', src); auth=m.group(1) if m else ''
    y=re.search(r'(19|20)\d{2}', src); yr=y.group(0) if y else None
    words=[w for w in re.findall(r'[A-Za-z]{4,}', det)[:8] if w.lower() not in STOP][:5]
    recs=api(f'{auth} {" ".join(words)}', yr)
    hit=None
    if recs:
        for r in recs:
            names=' '.join(r.get('authors') or []).lower()
            if auth and auth.lower() in names: hit=r; break
    out.append(dict(gene=g, cited=src[:44], author=auth, year=yr or '',
                    verified='yes' if hit else 'unconfirmed',
                    matched=(hit or {}).get('title','')[:62], got_year=str((hit or {}).get('publicationDate',''))[:4]))
    time.sleep(0.1)
d=pd.DataFrame(out); d.to_csv(f'{res}/citation_audit_prose.csv',index=False)
print(d.verified.value_counts().to_string())
print('\nverified sample:'); print(d[d.verified=='yes'].head(10)[['gene','author','year','matched']].to_string(index=False))
print('\nunconfirmed (citation may still be real - this is a search limit, not proof of error):')
print(', '.join(d[d.verified=='unconfirmed'].gene))
