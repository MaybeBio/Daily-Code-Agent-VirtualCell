"""Third pass: the earlier resolver swallowed transient API failures (`except: return []`), so real drugs like
abrilumab and brazikumab were recorded as unresolvable. This one retries with backoff and reports status."""
import csv, json, re, subprocess, time, unicodedata, os
norm=lambda s: re.sub(r'[^a-z0-9]','',unicodedata.normalize('NFKD',str(s)).lower())
JUNK=re.compile(r'blood sample|companion diagnostic|stem cell|placebo|questionnaire|biopsy|endoscopy|colonoscopy|^\d+$|once daily|weeks?$|dose$|testing$',re.I)
def api(term,lim=5,tries=4):
    for a in range(tries):
        p=subprocess.run(['curl','-sS','-m','30','--get','--data-urlencode','query='+term,'--data',f'limit={lim}',
            'https://api.amass.tech/api/v1/cores/drugcore/records'],capture_output=True,text=True)
        if p.returncode==0 and p.stdout.strip().startswith('{'):
            try: return json.loads(p.stdout).get('data') or []
            except Exception: pass
        time.sleep(0.6*(a+1))
    return None     # None = request failed, distinct from [] = no hits
def best_match(k,recs):
    for rec in recs or []:
        for x in [rec.get('name','')]+(rec.get('synonyms') or [])+(rec.get('tradeNames') or []):
            if norm(x)==k: return rec,'exact'
    for rec in recs or []:
        for x in [rec.get('name','')]+(rec.get('synonyms') or [])+(rec.get('tradeNames') or []):
            nx=norm(x)
            if len(k)>=7 and len(nx)>=7 and (k.startswith(nx) or nx.startswith(k)): return rec,'prefix'
    return None,None
names=[n.strip() for n in open('results/_unresolved_drugs.txt') if n.strip() and not JUNK.search(n)]
names=[re.sub(r'\s+(induction|maintenance)\s+dose$','',n,flags=re.I) for n in names]
names=sorted({n for n in names if 3<len(n)<45})
print(len(names),'names to retry',flush=True)
have={r['gene'] for r in csv.DictReader(open('results/amass_clinical_targets.csv'))}
rows=[];failed=[];nohit=[]
for i,n in enumerate(names,1):
    recs=api(n)
    if recs is None: failed.append(n); continue
    hit,how=best_match(norm(n),recs)
    if not hit: nohit.append(n); continue
    tg=[(t['symbol'],m.get('actionType',''),m.get('mechanismOfAction','')) for m in (hit.get('mechanismsOfAction') or []) for t in (m.get('targets') or []) if t.get('symbol')]
    if not tg: nohit.append(n); continue
    for sym,act,mech in tg:
        rows.append(dict(gene=sym,drug=hit.get('name',n),trial_drug_name=n,match=how,action_type=act,
            mechanism=mech[:70],max_clinical_stage=hit.get('maxClinicalStage',''),drug_amass_id=hit.get('amassId','')))
    if i%30==0: print(f'  {i}/{len(names)}  new genes so far: {len({r["gene"] for r in rows}-have)}',flush=True)
    time.sleep(0.15)
json.dump(rows,open('results/_round3_targets.json','w'))
g={r['gene'] for r in rows}
print(f'\nresolved {len(rows)} rows, {len(g)} genes | NEW genes: {len(g-have)}')
print('new:', ', '.join(sorted(g-have)))
print('request failures:',len(failed),'| genuinely no hit:',len(nohit))
