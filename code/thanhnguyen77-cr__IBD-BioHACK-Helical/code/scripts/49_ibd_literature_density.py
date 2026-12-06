"""How established is each gene in IBD, counted from the literature instead of judged.

The evidence tiers put 117 genes in one bucket ("GWAS locus that is also a Mendelian disease gene"), and
ordering inside that bucket by our biopsy expression data is what pushed OSM, IL6, IL6ST and PDE4B - each with
a real IBD drug programme - out of the top 100 in favour of monogenic immunodeficiency genes like WAS, DOCK8
and STX3. This measures the missing quantity directly: of the 100 publications BiomedCore ranks most relevant
to "<gene> + IBD", how many actually discuss that gene in an IBD context. NOD2 scores 50, IL23R 29, OSM 20,
STX3 0.

The gene match is CASE-SENSITIVE. Case-insensitively, WAS scored 53 - every occurrence of the English word
"was". Short symbols stay noisy (ADA also abbreviates "anti-drug antibodies" throughout the IBD literature),
so this is used as an ordinal within evidence tiers, never as evidence on its own.
"""
import json, re, subprocess, threading, queue, time, pandas as pd

import os
cands = pd.read_csv('results/all_ranked_v31.csv').gene.tolist()
top = pd.read_csv('results/top100_v31.csv').gene.tolist()
v8 = pd.read_csv('results/top100_targets_v8.csv').gene.tolist()
genes = list(dict.fromkeys(cands + top + v8))
OUT = 'results/ibd_literature_density.csv'
done = set()
if os.path.exists(OUT):                       # resume: BiomedCore returns 100 full records per call and the
    done = set(pd.read_csv(OUT).gene)         # rate limit bites, so never refetch what is already stored
genes = [g for g in genes if g not in done]
print(f'{len(done)} already stored', flush=True)
print(f'{len(genes)} genes', flush=True)
IBD = re.compile(r'crohn|ulcerative colitis|inflammatory bowel|colitis', re.I)
URL = 'https://api.amass.tech/api/v1/cores/biomedcore/records'
lock = threading.Lock(); rows = []; fails = []

def fetch(g):
    pat = re.compile(r'(?<![A-Za-z0-9])' + re.escape(g) + r'(?![A-Za-z0-9])')   # case-SENSITIVE
    for attempt in range(5):
        p = subprocess.run(['curl', '-sS', '-m', '45', '-w', '\n%{http_code}', '--get',
                            '--data-urlencode', f'query={g} inflammatory bowel disease Crohn ulcerative colitis',
                            '--data', 'limit=50', URL], capture_output=True, text=True)
        body, _, code = p.stdout.rpartition('\n')
        try: j = json.loads(body)
        except Exception: j = {}
        if code.strip() == '200' and 'data' in j:
            d = j['data']
            n = 0; cites = 0
            for r in d:
                t = str(r.get('title') or '') + ' ' + str(r.get('abstract') or '')
                if pat.search(t) and IBD.search(t + ' ' + str(r.get('meshTerms') or '')):
                    n += 1; cites += int(r.get('citationCount') or 0)
            return dict(gene=g, ibd_papers=n, n_returned=len(d), citations=cites)
        wait = (j.get('error') or {}).get('retryAfter')
        time.sleep(float(wait) + 1 if wait else 2.0 * (attempt + 1))
    return None

q = queue.Queue()
for g in genes: q.put(g)
def worker():
    while True:
        try: g = q.get_nowait()
        except queue.Empty: return
        r = fetch(g)
        with lock:
            (rows if r else fails).append(r if r else g)
            if r:
                hdr = not os.path.exists(OUT)
                pd.DataFrame([r]).to_csv(OUT, mode='a', header=hdr, index=False)
            if (len(rows) + len(fails)) % 25 == 0:
                print(f'  {len(rows)+len(fails)}/{len(genes)}  failed {len(fails)}', flush=True)
        time.sleep(0.8)
ts = [threading.Thread(target=worker) for _ in range(2)]
for t in ts: t.start()
for t in ts: t.join()

d = pd.read_csv(OUT).drop_duplicates('gene')
d.to_csv(OUT, index=False)
print(f'\nresolved {len(d)} | failed {len(fails)}: {", ".join(fails[:15])}')
print(d.ibd_papers.describe().round(1).to_string())
print('\nmost studied:', ', '.join(f'{r.gene}({r.ibd_papers})' for r in d.nlargest(18, 'ibd_papers').itertuples()))
print('least studied:', ', '.join(r.gene for r in d.nsmallest(18, 'ibd_papers').itertuples()))
