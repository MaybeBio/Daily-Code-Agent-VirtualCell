"""EXPLORATORY, 06/12 05:14. The hypothesis that links the sign change with what is already known.

Between the two batches, A(k562) is named the same (5.53 and 5.34 %) and B(k562) triples (2.33 -> 7.06).
The bf16 runs name 498 genes and the 4-bit ones 178. Hypothesis: the HEAD of the list
is ruled by the cell (A) and the TAIL is ruled by the prior (B); as the list gets longer, the tail dominates and the
sign of A-B flips.

Direct test, inside the SAME bf16 runs: A-B with the first 178 recognizable genes
(the length of the 4-bit ones) and A-B with the rest.
"""
import sys, os, json, glob, statistics as st
from math import comb
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analysis_cell_swapped as ac

P, comun, info, altos = ac.perfiles()
CORTE = 178

def signo(v):
    v = [x for x in v if x != 0]; n = len(v); k = sum(1 for x in v if x > 0)
    if not n: return 0, 0, 1.0
    p = min(1.0, 2 * sum(comb(n, i) for i in range(max(k, n - k), n + 1)) / 2 ** n)
    return k, n, p

def ab(vistos, cel):
    A, B = P[cel]
    return 100.0 * len(vistos & A) / len(A) - 100.0 * len(vistos & B) / len(B)

for cond, cel in (('cell_swapped', 'k562'), ('normal', 'tahoe')):
    cab, col, ent = [], [], []
    for f in sorted(glob.glob('results/identity/r_*.json')):
        d = json.load(open(f, encoding='utf-8'))
        if d.get('condicion') != cond: continue
        orden = []
        visto = set()
        for _s, g in ac.TOKEN_RE.findall(d.get('salida') or ''):
            g = g.upper()
            if g in comun and g not in visto:
                visto.add(g); orden.append(g)
        if len(orden) < ac.MIN_GENES: continue
        ent.append(ab(set(orden), cel))
        cab.append(ab(set(orden[:CORTE]), cel))
        col.append(ab(set(orden[CORTE:]), cel))
    print(f'=== {cond}  (cell {cel}, {len(cab)} runs, cut at {CORTE} genes) ===')
    for et, v in (('whole list', ent), (f'HEAD (1-{CORTE})', cab), (f'TAIL ({CORTE+1}-end)', col)):
        k, n, p = signo(v)
        print(f'  {et:22s} A-B mean {st.mean(v):+6.2f} pt  median {st.median(v):+6.2f}  A>B in {k}/{n}  sign p={p:.3g}')
    print()
print('Reference: in the 112 4-bit runs (median 178 genes) the whole list gives +3.20 pt.')
