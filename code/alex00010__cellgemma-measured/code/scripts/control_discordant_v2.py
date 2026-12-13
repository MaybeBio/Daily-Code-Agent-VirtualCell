"""Discordant genes control with the 'finished' flag RECONSTRUCTED. 05/12/2026, 17:20.

THE BUG IT FIXES
--------------------
The K562 notebooks (v1 and v2) and the bf16 one generate in BATCHES (2 and 8 sequences) and decide
whether a run "finished on its own" by looking at its LAST token:

    cut = g[-1] not in (eos, EOT)

In a batch, the sequences that end earlier are padded with <pad> up to the length of the longest
one. Their last token is <pad>, not the stop one, so they are marked as CUT and
get the length of their PARTNER written down. You can see it in the data: each token count appears
twice, once with finished=True (the longest of the batch) and once with False (the shortest).

The TEXT is fine (decode strips the padding). So the truth is rebuilt from the
text: the output is re-tokenized with the model's tokenizer and we look at whether it reached the cap.

Consequences, measured here:
  v1 (cap 4096): hit the cap 3 of 32, not 18.
  v2 (cap 8192): hit the cap 9 of 46, not 30; 8 of those 9 are the degenerate loop.
  No run closed on its own above ~1,700 tokens, out of 78.
So (1) the premise of v2 -- "half hit the 4,096 ceiling" -- was the bug, not
the model; (2) the "closed on their own against truncated" analysis of 11:30 and its retraction of
12:00 were really comparing "the longest of each batch" against "the shortest": they did not measure
truncation and neither is valid. The truncation question comes to nothing: only
ONE usable run per version hits the cap.

Usage:  python scripts/control_discordant_v2.py FOLDER [FOLDER ...]
If several folders are given they are pooled (the runs carry no seed: they are independent replicates).
"""
import json, math, os, re, sys
import numpy as np
from tokenizers import Tokenizer

TOKEN_RE = re.compile(r"([+-])([A-Za-z0-9._:-]+)")
TOK = Tokenizer.from_file('model/tokenizer.json')

controles = json.load(open('model/controls_sample.json', encoding='utf-8'))
c = controles['k562'] if 'k562' in controles else controles
mdg = {k.upper(): float(v) for k, v in
       json.load(open('model/decoders/k562/mean_delta_global.json', encoding='utf-8')).items()}
GENES = [g.upper() for g in c['genes']]
CTRL = np.array(c['cells'][0]['expression'], dtype=np.float32)
vivos = [g for i, g in enumerate(GENES) if CTRL[i] > 0]
e = {g: float(CTRL[i]) for i, g in enumerate(GENES)}
m = {g: abs(mdg.get(g, 0.0)) for g in vivos}
pe = {g: k / len(vivos) for k, g in enumerate(sorted(vivos, key=lambda x: e[x]))}
pm = {g: k / len(vivos) for k, g in enumerate(sorted(vivos, key=lambda x: m[x]))}
CUT = .75
A = [g for g in vivos if pe[g] >= CUT and pm[g] <= 1 - CUT]
B = [g for g in vivos if pe[g] <= 1 - CUT and pm[g] >= CUT]


def carga(carpetas):
    R = []
    for d in carpetas:
        for f in sorted(os.listdir(d)):
            if f.startswith('run_'):
                r = json.load(open(os.path.join(d, f), encoding='utf-8'))
                r['_origen'] = os.path.basename(os.path.normpath(d))
                n = len(TOK.encode(r['salida'], add_special_tokens=False).ids)
                r['tok_reales'] = n
                # cap genuinely reached: the text itself fills (almost) the whole budget
                r['topo'] = n >= 0.9 * r['max_new_tokens']
                R.append(r)
    return R


def prueba(etiq, sub):
    difs = []
    for r in sub:
        vis = {g.upper() for _s, g in TOKEN_RE.findall(r['salida'])}
        difs.append(sum(1 for g in A if g in vis) / len(A) - sum(1 for g in B if g in vis) / len(B))
    mas = sum(d > 0 for d in difs); menos = sum(d < 0 for d in difs); n = mas + menos
    ps = min(1.0, 2 * sum(math.comb(n, k) for k in range(min(mas, menos) + 1)) / 2 ** n) if n else 1.0
    nz = [d for d in difs if d]
    orden = sorted(range(len(nz)), key=lambda i: abs(nz[i])); rg = [0.0] * len(nz); i = 0
    while i < len(orden):
        j = i
        while j + 1 < len(orden) and abs(nz[orden[j + 1]]) == abs(nz[orden[i]]): j += 1
        for k in range(i, j + 1): rg[orden[k]] = (i + j + 2) / 2
        i = j + 1
    nn = len(nz); w = sum(rg[i] for i in range(nn) if nz[i] > 0)
    sd = (nn * (nn + 1) * (2 * nn + 1) / 24) ** .5
    pw = math.erfc(abs((w - nn * (nn + 1) / 4) / sd) / 2 ** .5) if sd else 1.0
    rng = np.random.default_rng(0)
    bs = [np.mean(rng.choice(difs, len(difs), replace=True)) for _ in range(4000)]
    lo, hi = np.percentile(bs, [2.5, 97.5])
    print(f"  {etiq:<34} n={len(sub):3d} · A>B in {mas}/{n} (sign p={ps:.3g}) · Wilcoxon p={pw:.3g}"
          f" · mean {100*np.mean(difs):+.2f} pt (CI95 {100*lo:+.2f} to {100*hi:+.2f}) · median {100*np.median(difs):+.2f}")



def distintos(texto):
    """Fraction of DISTINCT genes among those named. Degeneracy criterion (06/12):
    the degenerate loop REPEATS genes; alternating +/- is the model's normal output (list
    sorted by magnitude, with the two signs interleaved), not a failure. Before, it filtered
    by alternation >= 0.95, and that threw away exactly the well-formed runs."""
    g = [x.upper() for _s, x in TOKEN_RE.findall(texto or '')]
    return len(set(g)) / len(g) if g else 0.0


def usable(r):
    return bool(r.get('salida')) and distintos(r['salida']) >= 0.5


if __name__ == '__main__':
    R = carga(sys.argv[1:])
    deg = [r for r in R if not usable(r)]
    us = [r for r in R if usable(r)]
    print(f"{len(R)} runs · degenerate {len(deg)} · usable {len(us)} · genes A {len(A)} / B {len(B)}")
    print(f"  OLD flag (last token): closed on their own {sum(r['termino'] for r in R)}")
    print(f"  REAL mark (re-tokenized text): hit the cap {sum(r['topo'] for r in R)}"
          f" (of them degenerate {sum(r['topo'] and not usable(r) for r in R)})")
    cerr = sorted(r['tok_reales'] for r in R if not r['topo'])
    print(f"  tokens of the ones that really closed: median {cerr[len(cerr)//2]} · max {cerr[-1]}")
    print(f"  usable runs that hit the cap: {sum(r['topo'] for r in us)}")
    print()
    print("THE RUN AS THE UNIT (cutoff 0.75):")
    prueba("all the usable ones", us)
    prueba("usable ones that really closed", [r for r in us if not r['topo']])
