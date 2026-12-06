"""Objective replacement for the LLM-assigned 'confidence' label.

The confidence grades came from language models and are not reproducible, so they were removed from scoring.
This substitutes a database fact: does an established disease-gene resource (OMIM / Orphanet) recognise the gene,
and does IUPHAR list it as a pharmacological target? Both are external, checkable, and independent of our pipeline.
"""
import json, subprocess, time, pandas as pd

genes = pd.read_csv('results/all_ranked_v29.csv').gene.head(420).tolist()
print(len(genes), 'genes to look up', flush=True)
rows = []
for i, g in enumerate(genes, 1):
    for attempt in range(3):
        p = subprocess.run(['curl', '-sS', '-m', '25', '--get', '--data-urlencode', 'query=' + g,
                            '--data', 'limit=3',
                            'https://api.amass.tech/api/v1/cores/genecore/records'],
                           capture_output=True, text=True)
        if p.returncode == 0 and p.stdout.strip().startswith('{'):
            try:
                for r in (json.loads(p.stdout).get('data') or []):
                    if str(r.get('symbol', '')).upper() == g.upper():
                        rows.append(dict(gene=g,
                                         omim=bool(r.get('omimId')),
                                         orphanet=bool(r.get('orphanet')),
                                         iuphar=bool(r.get('iuphar')),
                                         target_class=((r.get('targetClass') or {}).get('path') or [''])[-1]))
                        break
                break
            except Exception:
                pass
        time.sleep(0.5 * (attempt + 1))
    if i % 100 == 0:
        print(' ', i, flush=True)
    time.sleep(0.02)

d = pd.DataFrame(rows)
d.to_csv('results/amass_genefacts.csv', index=False)
print('resolved', len(d), '| OMIM-listed', int(d.omim.sum()), '| Orphanet', int(d.orphanet.sum()),
      '| IUPHAR target', int(d.iuphar.sum()))
