"""Is the low sign agreement of the unwrapped 4-bit batch due to the format or to 4 bits?

No GPU. Reads three stored batches and compares the emitted sign with the measured K562
direction (results/mean_delta_global_norman_ours.json):

  B1  bf16,  wrapper     40 k562 runs of the identity study (compounds)
  B2  4-bit, NO wrapper  112 k562 runs (compounds)
  B3  4-bit, wrapper     64 fetal-globin runs (knockdowns)

Also repeats the comparison with 40 runs per batch (500 draws), because the number of runs
changes which genes pass the "named in at least N runs" threshold.
Unlike sign_by_batch.py it does not require the gene to be in the shipped prior (which needs
the model files), so B2 reads 69.0 % here and 69.2 % there.

    python -I scripts/format_vs_precision.py
"""
import collections, glob, json, random, re, statistics

TOKEN = re.compile(r"([+-])([A-Za-z0-9._:-]+)")
raw = json.load(open('results/mean_delta_global_norman_ours.json', encoding='utf-8'))
for key in ('mean_delta_global', 'delta', 'vector'):
    if isinstance(raw.get(key), dict):
        raw = raw[key]
REAL = {g.upper(): float(v) for g, v in raw.items() if isinstance(v, (int, float))}


def load(pattern, keep=lambda d: True):
    out = []
    for f in sorted(glob.glob(pattern, recursive=True)):
        d = json.load(open(f, encoding='utf-8'))
        if isinstance(d, dict) and d.get('salida') and keep(d):
            g = TOKEN.findall(d['salida'])
            if g and len({n for _, n in g}) / len(g) >= 0.5:      # degenerate = repeats genes
                out.append(d['salida'])
    return out


def agree(runs, threshold):
    named, net = collections.Counter(), collections.Counter()
    for text in runs:
        for sign, gene in {(s, g.upper()) for s, g in TOKEN.findall(text)}:
            named[gene] += 1
            net[gene] += 1 if sign == '+' else -1
    genes = [g for g in named if named[g] >= threshold and REAL.get(g) and net[g]]
    return len(genes), 100 * sum((net[g] > 0) == (REAL[g] > 0) for g in genes) / max(1, len(genes))


batches = {
    'B1 bf16, wrapper': load('results/identity/r_*.json', lambda d: d.get('condicion') == 'cell_swapped'),
    'B2 4-bit, NO wrapper': load('results/k562_v2_112/run_*.json'),
    'B3 4-bit, wrapper': load('results/globin_gold_64/**/*.json'),
}
for name, runs in batches.items():
    plus = sum(all(s == '+' for s, _ in TOKEN.findall(t)) for t in runs)
    print(f'{name:22s} runs {len(runs):3d} | only "+" {plus}')
    for th in (3, 5, 10):
        n, a = agree(runs, th)
        draws = random.Random(1)
        eq = sorted(agree(draws.sample(runs, 40) if len(runs) > 40 else runs, th)[1] for _ in range(500))
        print(f'    named in >= {th:2d}: {a:5.1f} % over {n} genes | 40 runs: {statistics.mean(eq):5.1f} % '
              f'[{eq[12]:.1f}, {eq[-13]:.1f}]')
