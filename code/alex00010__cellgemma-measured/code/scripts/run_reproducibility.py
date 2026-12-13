"""How alike are two runs of the SAME compound, versus two of different compounds.

It is the gate the screen was missing: if a single run does not reproduce, no
per-compound readout can work, no matter how much GPU is thrown at it.

CPU only, only already generated text. Runs in seconds.
  python scripts/run_reproducibility.py [PATTERN ...]

Without arguments it uses the two 4-bit batches (the prompts WITHOUT the turn wrapper, see
`findings/the-prompt-without-the-wrapper.md`). For the well-formed batch:
  python scripts/run_reproducibility.py "results/identity/r_*.json"

Degeneracy criterion corrected on 06/12 at 05:30: degenerate = REPEATS genes
(< 50 % distinct). Before, it was filtered by `alternancia >= 0.95`, and that threw out exactly the
well-formed runs, whose normal output alternates +gene -gene.
"""
import json, glob, re, itertools, statistics, sys
from collections import Counter

CARPETAS = sys.argv[1:] or ['results/k562_v2_partial/batch_a_46/*.json',
                            'results/k562_4bit/cellgemma_k562/*.json']

def genes(txt):
    return re.findall(r'([+-])([A-Z0-9][A-Z0-9\-\._]{1,20})', txt or '')

def jaccard(a, b):
    return len(a & b) / len(a | b) if (a | b) else 0.0

corridas, por_compuesto = [], {}
for f in sorted(sum((glob.glob(c) for c in CARPETAS), [])):
    d = json.load(open(f, encoding='utf-8'))
    g = genes(d.get('salida'))
    if not g:
        continue
    if len({n for _s, n in g}) / len(g) < 0.5:
        continue                        # degenerada: repite genes
    # the runs of the identity study carry `compuesto` + `condicion`: two different
    # conditions are different cells, so they are not replicates of the same experiment
    cmp = d.get('compuesto')
    if d.get('condicion'):
        cmp = f"{cmp}/{d['condicion']}"
    corridas.append((cmp, g))
    por_compuesto.setdefault(cmp, []).append({n for s, n in g if s == '+'})

# --- 1. which genes the model emits, and how often
freq = Counter()
for _, g in corridas:
    for s, n in set(g):
        freq[n] += 1
N = len(corridas)
print(f'{N} clean runs | {len(freq)} distinct genes | median list '
      f'{statistics.median(len(g) for _, g in corridas):.0f} genes')
print(f'genes in >=50% of runs: {sum(1 for c in freq.values() if c >= .5*N)}'
      f' · >=20%: {sum(1 for c in freq.values() if c >= .2*N)}'
      f' · >=10%: {sum(1 for c in freq.values() if c >= .1*N)}')
print('the most frequent:', ', '.join(f'{n} {100*c/N:.0f}%' for n, c in freq.most_common(5)))
print(f'ATXN2 appears in {freq.get("ATXN2", 0)}/{N} runs')

# --- 2. reproducibility: same compound versus different
dentro = {}
print('\ncompound          n   internal Jaccard   genes up (median)')
for c, ls in sorted(por_compuesto.items()):
    if len(ls) < 2:
        continue
    dentro[c] = [jaccard(a, b) for a, b in itertools.combinations(ls, 2)]
    print(f'{c:16s} {len(ls):3d}   {statistics.median(dentro[c]):.3f}             '
          f'{statistics.median(len(l) for l in ls):.0f}')

entre = [jaccard(x, y)
         for a, b in itertools.combinations(list(dentro), 2)
         for x in por_compuesto[a] for y in por_compuesto[b]]
mismo = [v for js in dentro.values() for v in js]
print(f'\nSAME compound : median Jaccard {statistics.median(mismo):.3f} (n={len(mismo)})')
print(f'DIFFERENT       : median Jaccard {statistics.median(entre):.3f} (n={len(entre)})')
print(f'separation      : {statistics.median(mismo) - statistics.median(entre):+.3f}')
# --- 3. null by permutation: shuffle the compound label WITHIN each condition
# (the condition changes the cell and the decoder, so they are not mixed)
import random
grupos = {}
for c, ls in por_compuesto.items():
    cond = c.split('/')[1] if '/' in c else ''
    grupos.setdefault(cond, []).append((c, ls))
obs = statistics.median(mismo) - statistics.median(entre)
rng = random.Random(0)
nulos = []
for _ in range(2000):
    d2 = {}
    for cond, pares in grupos.items():
        todas = [l for _c, ls in pares for l in ls]
        rng.shuffle(todas)
        i = 0
        for c, ls in pares:
            d2[c] = todas[i:i + len(ls)]; i += len(ls)
    m = [jaccard(a, b) for ls in d2.values() for a, b in itertools.combinations(ls, 2)]
    e = [jaccard(x, y) for a, b in itertools.combinations(list(d2), 2)
         for x in d2[a] for y in d2[b]]
    if m and e:
        nulos.append(statistics.median(m) - statistics.median(e))
if nulos:
    peor = sum(1 for v in nulos if v >= obs)
    nulos.sort()
    print(f'NULL (shuffling the compound within each condition, {len(nulos)} permutations):')
    print(f'  observed separation {obs:+.3f} - median null {nulos[len(nulos)//2]:+.3f}'
          f' - null CI95 {nulos[int(.025*len(nulos))]:+.3f} to {nulos[int(.975*len(nulos))]:+.3f}')
    print(f'  p = {(peor + 1) / (len(nulos) + 1):.4g}')
print()

print('\nNote: all of this is with do_sample=True, temperature=0.7, which is what we have used\n'
      'always. With greedy decoding the run would be deterministic by construction.')
