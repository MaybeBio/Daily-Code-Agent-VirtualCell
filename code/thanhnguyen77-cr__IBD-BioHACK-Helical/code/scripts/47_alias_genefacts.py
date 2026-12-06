"""Attach gene facts for the 9 catalogue symbols that Amass knows under a renamed symbol.

The catalogue uses the symbol the IBD literature uses (IL1RL2, CYR61, SKIV2L, TTC37); Ensembl has since
renamed several (IL36R, CCN1, SKIC2, SKIC3). Matching on the symbol alone recorded these as 'no_hit', which
would have left them scored by the regex heuristic the diagnostics just showed to be the weaker instrument.
The submission keeps the literature symbol; only the lookup follows the rename.
"""
import json, subprocess, time, pandas as pd
ALIAS = {'IL1RL1': 'IL33R', 'IL1RL2': 'IL36R', 'CYR61': 'CCN1', 'C9orf3': 'AOPEP', 'ACPP': 'ACP3',
         'RARRES3': 'PLAAT4', 'SKIV2L': 'SKIC2', 'TTC37': 'SKIC3', 'FAM126A': 'HYCC1'}
src = open('scripts/42_genefacts_v2.py').read()
ns = {'pd': pd}
exec(src[src.index('def flat('):src.index('q = queue.Queue()')], ns)
flat = ns['flat']
URL = 'https://api.amass.tech/api/v1/cores/genecore/records'
rows = []
for old, new in ALIAS.items():
    rec = None
    for attempt in range(5):
        p = subprocess.run(['curl', '-sS', '-m', '30', '-w', '\n%{http_code}', '--get',
                            '--data-urlencode', 'query=' + new, '--data', 'limit=5', URL],
                           capture_output=True, text=True)
        body, _, code = p.stdout.rpartition('\n')
        if code.strip() == '200':
            try: data = json.loads(body).get('data') or []
            except Exception: data = []
            for r in data:
                if str(r.get('symbol', '')).upper() == new.upper(): rec = r; break
            if rec is not None or data: break
        time.sleep(2.0 * (attempt + 1))
    d = flat(old, 'resolved' if rec is not None else 'no_hit', rec)
    d['amass_symbol'] = new
    rows.append(d)
    print(f'  {old:9s} -> {new:8s} {"ok" if rec is not None else "FAILED"}', flush=True)
    time.sleep(1.2)

GF = pd.read_csv('results/amass_genefacts.csv').set_index('gene')
if 'amass_symbol' not in GF.columns: GF['amass_symbol'] = ''
new = pd.DataFrame(rows).set_index('gene')
for g in new.index:
    for col in new.columns:
        if col in GF.columns: GF.loc[g, col] = new.loc[g, col]
GF.reset_index().to_csv('results/amass_genefacts.csv', index=False)
print('\nstatuses now:', dict(GF.status.value_counts()))
