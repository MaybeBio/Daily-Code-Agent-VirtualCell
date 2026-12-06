"""Four drugs approved FOR IBD that the trial harvest missed, with their targets.

The clinical-target table was built by resolving the drugs tested in registered IBD TRIALS. Drugs that are
long-approved for IBD and no longer heavily trialled therefore fell through: budesonide, sulfasalazine,
balsalazide and olsalazine. Each was confirmed against its FDA label's indication text:
  Uceris    (budesonide)    "induction of remission in patients with active mild to moderate distal ulcerative colitis"
  Azulfidine(sulfasalazine) "in the treatment of mild to moderate ulcerative colitis"
  Giazo     (balsalazide)   "treatment of mildly to moderately active ulcerative colitis"
  Dipentum  (olsalazine)    "maintenance of remission of ulcerative colitis"
This matters beyond completeness: budesonide is why NR3C1 belongs in tier 0. Without it the corticosteroid
target was lost, because RegulatoryCore holds Rayos (delayed-release prednisone, labelled for RA and asthma)
but not the generic prednisone products whose labels do list ulcerative colitis.
"""
import json, subprocess, time, pandas as pd
DRUGS = ['budesonide', 'sulfasalazine', 'balsalazide', 'olsalazine']
rows = []
for d in DRUGS:
    rec = None
    for attempt in range(5):
        p = subprocess.run(['curl', '-sS', '-m', '30', '-w', '\n%{http_code}', '--get',
                            '--data-urlencode', 'query=' + d, '--data', 'limit=5',
                            'https://api.amass.tech/api/v1/cores/drugcore/records'], capture_output=True, text=True)
        body, _, code = p.stdout.rpartition('\n')
        if code.strip() == '200':
            try: data = json.loads(body).get('data') or []
            except Exception: data = []
            for r in data:
                if str(r.get('name', '')).upper() == d.upper(): rec = r; break
            if rec is not None or data: break
        time.sleep(2.0 * (attempt + 1))
    if rec is None:
        print(f'  {d}: NOT RESOLVED'); continue
    for m in (rec.get('mechanismsOfAction') or []):
        for t in (m.get('targets') or []):
            rows.append(dict(gene=t.get('symbol'), drug=d.upper(), trial_drug_name=d.title(),
                             match='fda_label', action_type=m.get('actionType'),
                             mechanism=m.get('mechanismOfAction'), max_phase_in_ibd='PHASE4',
                             trial_status='APPROVED', nct_id='', drug_amass_id=rec.get('amassId'),
                             max_clinical_stage=rec.get('maxClinicalStage')))
    ms = {(m.get('mechanismOfAction'), len(m.get('targets') or [])) for m in (rec.get('mechanismsOfAction') or [])}
    print(f'  {d:15s} {rec.get("maxClinicalStage"):10s} -> ' +
          '; '.join(f'{a} ({b} target{"s" if b != 1 else ""})' for a, b in ms))
    time.sleep(1.2)

new = pd.DataFrame(rows).dropna(subset=['gene'])
print(f'\n{len(new)} drug-target rows, {new.gene.nunique()} genes: {", ".join(sorted(new.gene.unique()))}')
tv = pd.read_csv('results/amass_clinical_targets.csv')
before = set(tv.gene)
tv = pd.concat([tv, new], ignore_index=True).drop_duplicates(['gene', 'drug', 'mechanism'])
tv.to_csv('results/amass_clinical_targets.csv', index=False)
print(f'clinical target table: {len(before)} -> {tv.gene.nunique()} genes (new: {", ".join(sorted(set(tv.gene)-before)) or "none"})')

ap = pd.read_csv('results/amass_ibd_approved_drugs.csv')
add = pd.DataFrame([dict(drug=d.title(), status='ok', ibd_approved=True, n_records=1,
                         match_field='therapeuticIndication (verified by hand against the FDA label)',
                         match_text='indicated for ulcerative colitis') for d in DRUGS])
ap = pd.concat([ap, add], ignore_index=True).drop_duplicates('drug', keep='last')
ap.to_csv('results/amass_ibd_approved_drugs.csv', index=False)
print(f'IBD-approved drugs: {int(ap.ibd_approved.fillna(False).sum())} of {len(ap)}')
