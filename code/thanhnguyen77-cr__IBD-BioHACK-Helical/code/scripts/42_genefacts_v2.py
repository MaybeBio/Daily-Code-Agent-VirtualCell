"""Objective gene facts from Amass GeneCore, replacing model-authored labels and hand-written heuristics.

Fixes v1, which recorded a gene as unresolved whenever the API returned valid JSON with no data --
indistinguishable from a rate-limit reply. 286 of 420 genes were lost that way, NOD2 among them.
Now every outcome is recorded explicitly: resolved / no_hit / failed, so the resolution rate is honest.

Pulls, per gene:
  omim, orphanet, iuphar        -- is this a recognised disease gene / pharmacological target
  tractability (Open Targets)   -- clinical + predictive buckets for small molecule, antibody, PROTAC
  gnomAD constraint             -- LOEUF decile, pLI: is loss of function tolerated in humans
  DepMap essentiality           -- objective replacement for the CEGv2 core-essential list
  safetyLiabilities, targetClass
"""
import json, subprocess, sys, time, threading, queue, pandas as pd

OUT = 'results/amass_genefacts.csv'
ranked = pd.read_csv('results/all_ranked_v29.csv').gene.head(600).tolist()
lit = pd.read_csv('results/literature_evidence_merged.csv').gene.dropna().unique().tolist()
genes = list(dict.fromkeys(ranked + lit))
print(f'{len(genes)} unique genes ({len(ranked)} ranked + {len(lit)} catalogue)', flush=True)

URL = 'https://api.amass.tech/api/v1/cores/genecore/records'
lock = threading.Lock()
rows, stats = [], {'resolved': 0, 'no_hit': 0, 'failed': 0}

def fetch(g):
    for attempt in range(5):
        p = subprocess.run(['curl', '-sS', '-m', '30', '-w', '\n%{http_code}', '--get',
                            '--data-urlencode', 'query=' + g, '--data', 'limit=5', URL],
                           capture_output=True, text=True)
        body, _, code = p.stdout.rpartition('\n')
        if p.returncode == 0 and code.strip() == '200':
            try:
                data = json.loads(body).get('data')
            except Exception:
                data = None
            if data is not None:                       # a real answer, hit or not
                for r in data:
                    if str(r.get('symbol', '')).upper() == g.upper():
                        return 'resolved', r
                return 'no_hit', None
        time.sleep(1.5 * (2 ** attempt))               # 429 / 5xx / network: back off
    return 'failed', None

def flat(g, st, r):
    d = dict(gene=g, status=st)
    if r is None:
        return d
    tr = r.get('tractability') or {}
    gn = ((r.get('gnomadConstraint') or {}).get('lossOfFunction') or {})
    dm = r.get('depmapEssentiality') or {}
    d.update(
        omim=bool(r.get('omimId')), orphanet=bool(r.get('orphanet')), iuphar=bool(r.get('iuphar')),
        sm_clinical='|'.join((tr.get('smallMolecule') or {}).get('clinical') or []),
        sm_predictive='|'.join((tr.get('smallMolecule') or {}).get('predictive') or []),
        ab_clinical='|'.join((tr.get('antibody') or {}).get('clinical') or []),
        ab_predictive='|'.join((tr.get('antibody') or {}).get('predictive') or []),
        protac='|'.join((tr.get('protac') or {}).get('predictive') or []),
        loeuf=gn.get('loeuf'), loeuf_decile=gn.get('loeufDecile'), pli=gn.get('pli'),
        depmap_essential=dm.get('isEssential'), depmap_dependent=dm.get('dependentCellLines'),
        safety='|'.join(x.get('event', '') for x in (r.get('safetyLiabilities') or []) if isinstance(x, dict)),
        target_class=((r.get('targetClass') or {}).get('path') or [''])[-1],
        gene_type=r.get('geneType'))
    return d

q = queue.Queue()
for g in genes: q.put(g)

def worker():
    while True:
        try: g = q.get_nowait()
        except queue.Empty: return
        st, r = fetch(g)
        with lock:
            rows.append(flat(g, st, r)); stats[st] += 1
            n = len(rows)
            if n % 100 == 0: print(f'  {n}/{len(genes)}  {stats}', flush=True)
        time.sleep(0.25)

ts = [threading.Thread(target=worker) for _ in range(4)]
for t in ts: t.start()
for t in ts: t.join()

d = pd.DataFrame(rows).set_index('gene').loc[[g for g in genes if g in {r['gene'] for r in rows}]].reset_index()
d.to_csv(OUT, index=False)
ok = d[d.status == 'resolved']
print(f'\n{stats}')
print(f'of {len(ok)} resolved: OMIM {int(ok.omim.sum())} | Orphanet {int(ok.orphanet.sum())} | IUPHAR {int(ok.iuphar.sum())}')
print(f'  small-molecule clinical-stage {int((ok.sm_clinical != "").sum())} | antibody clinical-stage {int((ok.ab_clinical != "").sum())}')
print(f'  DepMap essential {int(ok.depmap_essential.fillna(False).astype(bool).sum())} | safety liability {int((ok.safety.fillna("") != "").sum())}')
print(f'wrote {OUT}')
