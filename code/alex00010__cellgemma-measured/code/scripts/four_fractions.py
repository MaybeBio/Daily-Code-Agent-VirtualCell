"""EXPLORATORY, decided on 06/12 at 05:02 after seeing the main result.

Decomposes the anomaly of `cell-swapped`: the negative Delta is a subtraction of four
fractions. Here the four are given separately, to see whether there is a constant preference
for one of the sets independent of the cell it was given.
"""
import sys, os, json, statistics as st
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analysis_cell_swapped as ac

P, comun, info, altos = ac.perfiles()
print('tamanos:', {k: (len(v[0]), len(v[1])) for k, v in P.items()})
filas = []
import glob
for f in sorted(glob.glob('results/identity/r_*.json')):
    d = json.load(open(f, encoding='utf-8'))
    vistos = {g.upper() for _s, g in ac.TOKEN_RE.findall(d.get('salida') or '')}
    rec = vistos & comun
    if len(rec) < ac.MIN_GENES: continue
    fila = {'cond': d['condicion'], 'n': len(rec)}
    for cel in ('tahoe', 'k562'):
        for ci, cj in ((0,'A'), (1,'B')):
            s = P[cel][ci]
            fila[f'{cj}({cel})'] = 100.0 * len(rec & s) / len(s)
    filas.append(fila)
print(f'{len(filas)} runs')
cols = ['A(tahoe)', 'B(tahoe)', 'A(k562)', 'B(k562)']
print(f"{'condicion':18s} {'n':>4s} " + ' '.join(f'{c:>10s}' for c in cols))
for c in ('normal', 'cell_swapped'):
    s = [x for x in filas if x['cond'] == c]
    print(f"{c:18s} {len(s):4d} " + ' '.join(f"{st.mean(x[k] for x in s):10.2f}" for k in cols))
s = filas
print(f"{'ALL':18s} {len(s):4d} " + ' '.join(f"{st.mean(x[k] for x in s):10.2f}" for k in cols))
print()
print('all are % of the set that the run names. If one set is named more than another')
print('in BOTH conditions, it is a property of the set and not of the cell it was given.')
