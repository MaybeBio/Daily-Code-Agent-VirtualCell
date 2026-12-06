"""Second, serial pass over only the genes the concurrent fetch could not resolve.

Rate-limit exhaustion is recorded as status='failed', which is deliberately distinct from 'no_hit' so a
transport problem can never be mistaken for a gene that is genuinely absent from the database.
"""
import json, subprocess, time, pandas as pd, importlib.util, sys
spec = importlib.util.spec_from_file_location('g42', 'scripts/42_genefacts_v2.py')
GF = pd.read_csv('results/amass_genefacts.csv')
bad = GF[GF.status == 'failed'].gene.tolist()
print(f'{len(bad)} genes to retry serially', flush=True)
URL = 'https://api.amass.tech/api/v1/cores/genecore/records'
def fetch(g):
    for attempt in range(6):
        p = subprocess.run(['curl', '-sS', '-m', '30', '-w', '\n%{http_code}', '--get',
                            '--data-urlencode', 'query=' + g, '--data', 'limit=5', URL],
                           capture_output=True, text=True)
        body, _, code = p.stdout.rpartition('\n')
        if p.returncode == 0 and code.strip() == '200':
            try: data = json.loads(body).get('data')
            except Exception: data = None
            if data is not None:
                for r in data:
                    if str(r.get('symbol', '')).upper() == g.upper(): return 'resolved', r
                return 'no_hit', None
        time.sleep(2.0 * (attempt + 1))
    return 'failed', None

# reuse the exact flattener from the first pass so the columns match
src = open('scripts/42_genefacts_v2.py').read()
ns = {'pd': pd}
exec(src[src.index('def flat('):src.index('q = queue.Queue()')], ns)
flat = ns['flat']
rows = []
for i, g in enumerate(bad, 1):
    st, r = fetch(g)
    rows.append(flat(g, st, r))
    if i % 10 == 0: print(f'  {i}/{len(bad)}', flush=True)
    time.sleep(1.0)
new = pd.DataFrame(rows).set_index('gene')
GF = GF.set_index('gene')
for g in new.index:
    for col in new.columns:
        if col in GF.columns: GF.loc[g, col] = new.loc[g, col]
GF.reset_index().to_csv('results/amass_genefacts.csv', index=False)
print('after retry:', dict(GF.status.value_counts()))
