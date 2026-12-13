"""EXPLORATORY, 06/12 05:12. The same four fractions, in the TWO batches of k562 runs.

Goal: see whether the sign change of the discordant genes is on side A, on B or on both.
"""
import sys, os, json, glob, statistics as st
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analysis_cell_swapped as ac
import control_discordant_v2 as cd

P, comun, info, altos = ac.perfiles()
A, B = P['k562']
print(f'k562 lists: A={len(A)}  B={len(B)}  (restricted to the {len(comun)} genes in common)')

def frac(vistos):
    return 100.0 * len(vistos & A) / len(A), 100.0 * len(vistos & B) / len(B)

lotes = {}
# batch 1: the 112 4-bit ones, with the same filter as control_discordant_v2
R = cd.carga(['results/k562_v2_112'])
f1 = []
for r in R:
    if not r.get('salida'): continue
    if not cd.usable(r): continue  # degenerada = repite genes (06/12)
    v = {g.upper() for _s, g in cd.TOKEN_RE.findall(r['salida'])}
    rec = v & comun
    if len(rec) < ac.MIN_GENES: continue
    f1.append((frac(rec), len(rec)))
lotes['4-bit (k562_v2_112)      '] = f1
# batch 2: the cell_swapped ones from the bf16 batch
f2 = []
for f in sorted(glob.glob('results/identity/r_*.json')):
    d = json.load(open(f, encoding='utf-8'))
    if d.get('condicion') != 'cell_swapped': continue
    v = {g.upper() for _s, g in ac.TOKEN_RE.findall(d.get('salida') or '')}
    rec = v & comun
    if len(rec) < ac.MIN_GENES: continue
    f2.append((frac(rec), len(rec)))
lotes['bf16 (cell_swapped)     '] = f2

print()
print(f"{'lot':32s} {'n':>4s} {'A(k562)':>9s} {'B(k562)':>9s} {'A-B':>8s} {'genes':>7s}")
for k, v in lotes.items():
    a = st.mean(x[0][0] for x in v); b = st.mean(x[0][1] for x in v)
    g = st.median(x[1] for x in v)
    print(f'{k:32s} {len(v):4d} {a:9.2f} {b:9.2f} {a-b:+8.2f} {g:7.0f}')
print()
print('A = highly expressed in k562 and small mean change; B = lowly expressed and large mean change.')
print('The fractions are % of the set that a run names.')
