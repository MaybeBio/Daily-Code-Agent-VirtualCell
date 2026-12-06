"""Resolve the harvested IBD trial drugs to their molecular target genes via the Amass API.
Each row is evidence that a drug against that gene reached a given phase in IBD, tied to a real trial ID."""
import csv, json, re, subprocess, sys, time, unicodedata
S='/tmp/claude-0/-home-user/006861af-e634-593f-97cd-c26892fe52c9/scratchpad/amass'
rows=list(csv.DictReader(open(f'{S}/ibd_trial_evidence_harvest.tsv'), delimiter='\t'))
norm=lambda s: re.sub(r'[^a-z0-9]','',unicodedata.normalize('NFKD',str(s)).lower())
PH={'PHASE1':1,'PHASE1/PHASE2':1.5,'PHASE2':2,'PHASE2/PHASE3':2.5,'PHASE3':3,'PHASE4':4}
best={}
for r in rows:
    n=r['drug_name_as_in_trial'].strip()
    if not n or len(n)>60 or norm(n) in ('placebo','nointervention','notyetavailable'): continue
    k=norm(n)
    if k not in best or PH.get(r['max_phase_in_ibd'],0)>PH.get(best[k]['max_phase_in_ibd'],0): best[k]=r
print(f'{len(best)} distinct drugs to resolve', flush=True)
def get(q):
    u=f'https://api.amass.tech/api/v1/cores/drugcore/records?query={q}&limit=3'
    p=subprocess.run(['curl','-sS','-m','25','--get','--data-urlencode',f'query={q}','--data','limit=3',
                      'https://api.amass.tech/api/v1/cores/drugcore/records'],capture_output=True,text=True)
    try: return json.loads(p.stdout).get('data') or []
    except Exception: return []
out=[]; unresolved=[]
for i,(k,r) in enumerate(best.items(),1):
    name=r['drug_name_as_in_trial'].strip()
    recs=get(name)
    hit=None
    for rec in recs:
        names=[rec.get('name','')]+ (rec.get('synonyms') or []) + (rec.get('tradeNames') or [])
        if any(norm(x)==k or (len(k)>5 and k in norm(x)) or (len(norm(x))>5 and norm(x) in k) for x in names if x): hit=rec; break
    if not hit: unresolved.append(name); continue
    tg=[]
    for m in (hit.get('mechanismsOfAction') or []):
        for t in (m.get('targets') or []):
            if t.get('symbol'): tg.append((t['symbol'], m.get('actionType',''), m.get('mechanismOfAction','')))
    if not tg: unresolved.append(name); continue
    for sym,act,mech in tg:
        out.append(dict(gene=sym, drug=hit.get('name',name), trial_drug_name=name, action_type=act,
                        mechanism=mech[:70], max_phase_in_ibd=r['max_phase_in_ibd'], trial_status=r['trial_status'],
                        nct_id=r['nct_or_registry_id'], why_stopped=(r.get('why_stopped') or '')[:60],
                        drug_amass_id=hit.get('amassId',''), max_clinical_stage=hit.get('maxClinicalStage','')))
    if i%40==0: print(f'  {i}/{len(best)} done, {len(out)} target rows', flush=True)
    time.sleep(0.05)
with open('results/amass_clinical_targets.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)
genes=sorted({r['gene'] for r in out})
print(f'\nRESOLVED: {len(out)} gene-drug rows, {len(genes)} distinct target genes')
print('unresolved drugs:', len(unresolved))
print('genes:', ', '.join(genes))
