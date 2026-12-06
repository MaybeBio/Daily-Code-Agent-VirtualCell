"""Which of these drugs is actually approved FOR IBD -- from FDA/EMA authorisations, not from drug class.

Why this matters: the tier-0 slot ("target of an approved IBD drug") was keyed on max_clinical_stage ==
'APPROVAL', which means the drug is approved SOMEWHERE for SOMETHING. Ritlecitinib is approved for alopecia
areata, so it promoted its off-targets ITK, TEC and BTK into tier 0 above TNF. Etrasimod brought S1PR4 and
S1PR5. Tacrolimus brought FKBP1A, whose therapeutic target is calcineurin, not FKBP12. This is the same
polypharmacology error that pentoxifylline caused at the gene level, one level up.

Shape-agnostic on purpose: the record's field names are not documented here, so every string in the record is
scanned for an IBD indication and the matching field is reported, rather than guessing a schema.
"""
import json, re, subprocess, time, sys, pandas as pd
_sv = lambda v: '' if v is None else str(v)

IBD = re.compile(r"crohn|ulcerative colitis|inflammatory bowel", re.I)
NEG = re.compile(r"not indicated|contraindicat", re.I)
BASE = 'https://api.amass.tech/api/v1/cores'

def api(core, **params):
    args = ['curl', '-sS', '-m', '35', '-w', '\n%{http_code}', '--get']
    for k, v in params.items():
        args += ['--data-urlencode', f'{k}={v}']
    args.append(f'{BASE}/{core}/records')
    for attempt in range(6):
        p = subprocess.run(args, capture_output=True, text=True)
        body, _, code = p.stdout.rpartition('\n')
        try: j = json.loads(body)
        except Exception: j = {}
        if code.strip() == '200' and 'data' in j:
            return j['data']
        wait = (j.get('error') or {}).get('retryAfter')      # the API tells us how long to wait -- use it
        time.sleep(float(wait) + 1 if wait else 2.0 * (attempt + 1))
    return None

def strings(o, path=''):
    if isinstance(o, dict):
        for k, v in o.items(): yield from strings(v, f'{path}.{k}' if path else k)
    elif isinstance(o, list):
        for i, v in enumerate(o): yield from strings(v, f'{path}[{i}]')
    elif isinstance(o, str):
        yield path, o

t = pd.read_csv('results/amass_clinical_targets.csv')
drugs = sorted(t[t.max_clinical_stage == 'APPROVAL'].drug.str.title().unique())
print(f'{len(drugs)} approved-stage drugs to check against FDA/EMA authorisations\n', flush=True)

rows, shape_shown = [], False
for i, d in enumerate(drugs, 1):
    recs = api('regulatorycore', query=d, limit=8)
    if recs is None:
        rows.append(dict(drug=d, status='failed')); print(f'  {d:26s} LOOKUP FAILED', flush=True); continue
    if not shape_shown and recs:
        print('record fields seen:', sorted({p.split("[")[0].split(".")[0] for p, _ in strings(recs[0])}), '\n', flush=True)
        shape_shown = True
    # Two tightenings, both from false positives the loose scan produced:
    #  * only therapeuticIndication counts -- the field that states what the drug is AUTHORISED to treat.
    #    Teduglutide matched inside a document section, on text about short bowel syndrome "secondary to
    #    Crohn's disease", which is a description of the patients, not an IBD indication.
    #  * the record must actually be ABOUT the queried drug. Briakinumab was never approved anywhere, yet the
    #    name search returned 7 records -- other products' documents that merely mention it. Same failure mode
    #    as the sponsor-code collision that once matched "MT-201" to an oncology antibody.
    key = d.lower().split()[0]
    hits = []
    for r in recs:
        about = key in (_sv(r.get('name')) + ' ' + _sv(r.get('activeSubstance'))).lower()
        if not about: continue
        for path, val in strings(r):
            if path.split('[')[0] != 'therapeuticIndication': continue
            if IBD.search(val) and not NEG.search(val):
                hits.append((f"{_sv(r.get('agency'))}:{path}", val.strip()[:170]))
    rows.append(dict(drug=d, status='ok', ibd_approved=bool(hits), n_records=len(recs),
                     match_field=hits[0][0] if hits else '', match_text=hits[0][1] if hits else ''))
    nab = sum(1 for r in recs if key in (_sv(r.get('name')) + ' ' + _sv(r.get('activeSubstance'))).lower())
    print(f'  {d:26s} records {len(recs):2d} (about it {nab:2d})  IBD: {"YES" if hits else "no "}  {hits[0][1][:92] if hits else ""}', flush=True)
    time.sleep(1.2)

o = pd.DataFrame(rows)
o.to_csv('results/amass_ibd_approved_drugs.csv', index=False)
ok = o[o.status == 'ok']
print(f'\napproved for IBD: {int(ok.ibd_approved.fillna(False).sum())} of {len(ok)} checked '
      f'({int((o.status != "ok").sum())} lookups failed)')
print('  YES:', ', '.join(sorted(ok.drug[ok.ibd_approved.fillna(False)])))
print('  no :', ', '.join(sorted(ok.drug[~ok.ibd_approved.fillna(False)])))
