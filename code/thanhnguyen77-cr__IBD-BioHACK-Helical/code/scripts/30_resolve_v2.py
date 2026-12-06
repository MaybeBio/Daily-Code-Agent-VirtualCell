"""Second pass at resolving IBD trial drugs to targets: clean the trial's free-text drug names first
(dose, route, formulation, arm labels, placebo wrappers all strip out), then try several query variants."""
import csv, json, re, subprocess, time, unicodedata, sys
S='/tmp/claude-0/-home-user/006861af-e634-593f-97cd-c26892fe52c9/scratchpad/amass'
norm=lambda s: re.sub(r'[^a-z0-9]','',unicodedata.normalize('NFKD',str(s)).lower())
PH={'PHASE1':1,'PHASE1/PHASE2':1.5,'PHASE2':2,'PHASE2/PHASE3':2.5,'PHASE3':3,'PHASE4':4}
JUNK=re.compile(r'\b(placebo|matching|matched|vehicle|comparator|sham|no intervention|not yet available|standard of care|saline|excipients)\b',re.I)
def clean(n):
    n=re.sub(r'^\s*(group|arm|cohort|part)\s*\d*\s*[:\-]\s*','',n,flags=re.I)
    n=re.sub(r'\bplacebo (for|to|matching)\b','',n,flags=re.I)
    n=re.sub(r'\(.*?\)','',n)
    n=re.sub(r'\b\d+(\.\d+)?\s*(mg|g|mcg|ug|ml|kg|mg/kg|iu)\b.*$','',n,flags=re.I)
    n=re.sub(r'\b(sc|iv|po|subcutaneous|intravenous|oral|injection|infusion|capsules?|tablets?|film coated|solution|q\d+w|bid|qd|od)\b','',n,flags=re.I)
    return re.sub(r'[\s,;\-]+$','',re.sub(r'\s+',' ',n)).strip(' -:,')
rows=list(csv.DictReader(open(f'{S}/ibd_trial_evidence_harvest.tsv'),delimiter='\t'))
best={}
for r in rows:
    raw=r['drug_name_as_in_trial'].strip()
    if not raw or JUNK.search(raw): continue
    n=clean(raw)
    if not n or len(n)<3 or len(n)>50: continue
    k=norm(n)
    if not k: continue
    r=dict(r); r['_clean']=n
    if k not in best or PH.get(r['max_phase_in_ibd'],0)>PH.get(best[k]['max_phase_in_ibd'],0): best[k]=r
print(f'{len(best)} cleaned distinct drug names', flush=True)
def q(term,lim=5):
    p=subprocess.run(['curl','-sS','-m','25','--get','--data-urlencode',f'query={term}','--data',f'limit={lim}',
                      'https://api.amass.tech/api/v1/cores/drugcore/records'],capture_output=True,text=True)
    try: return json.loads(p.stdout).get('data') or []
    except Exception: return []
def match(k,recs):
    for rec in recs:
        for x in [rec.get('name','')]+(rec.get('synonyms') or [])+(rec.get('tradeNames') or []):
            nx=norm(x)
            if not nx: continue
            if nx==k: return rec,'exact'
    for rec in recs:
        for x in [rec.get('name','')]+(rec.get('synonyms') or [])+(rec.get('tradeNames') or []):
            nx=norm(x)
            if len(k)>=6 and len(nx)>=6 and (k.startswith(nx) or nx.startswith(k)): return rec,'prefix'
    return None,None
out=[];unres=[]
for i,(k,r) in enumerate(best.items(),1):
    name=r['_clean']; hit,how=match(k,q(name))
    if not hit:
        t=name.split()[0]
        if len(t)>=5 and norm(t)!=k: hit,how=match(norm(t),q(t))
    if not hit: unres.append(name); continue
    tg=[(t['symbol'],m.get('actionType',''),m.get('mechanismOfAction','')) for m in (hit.get('mechanismsOfAction') or []) for t in (m.get('targets') or []) if t.get('symbol')]
    if not tg: unres.append(name); continue
    for sym,act,mech in tg:
        out.append(dict(gene=sym,drug=hit.get('name',name),trial_drug_name=r['drug_name_as_in_trial'].strip(),match=how,
            action_type=act,mechanism=mech[:70],max_phase_in_ibd=r['max_phase_in_ibd'],trial_status=r['trial_status'],
            nct_id=r['nct_or_registry_id'],drug_amass_id=hit.get('amassId',''),max_clinical_stage=hit.get('maxClinicalStage','')))
    if i%50==0: print(f'  {i}/{len(best)} -> {len({o["gene"] for o in out})} genes',flush=True)
    time.sleep(0.04)
with open('results/amass_clinical_targets.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)
g=sorted({o['gene'] for o in out})
print(f'\nRESOLVED {len(out)} rows, {len(g)} distinct genes (was 39). Unresolved: {len(unres)}')
print(', '.join(g))
open('results/_unresolved_drugs.txt','w').write('\n'.join(sorted(set(unres))))
