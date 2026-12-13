import os
"""Does the chemistry rho hold up if a whole pair is removed? (and if only its internal pair is removed)

POST-DATA check (06/12/2026). With 6 pairs, a single one could carry the result.
The Spearman is recomputed leaving out: (a) the TWO compounds of a pair (21 of the 66 pairs
disappear), and (b) only the row of that pair, keeping the compounds.

Uses ranks with ties averaged, like `chemistry_pairs.py`; the numbers that were for a while
in the report came from the old `spearman`, which broke ties by position.

  .venv/Scripts/python.exe -I scripts/control_drop_one_pair.py
"""
import json, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from average_ranks import spearman
try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

D = json.load(open('results/chemistry_pairs.json', encoding='utf-8'))
L = json.load(open('results/chemistry_pair_list.json', encoding='utf-8'))
par = {}
for p in L['parejas']:
    par[str(p['a'])] = p['pareja']; par[str(p['b'])] = p['pareja']
P = D['pares']
rho = lambda sel: spearman(np.array([x['tanimoto'] for x in sel]),
                           np.array([x['jaccard'] for x in sel]))
print(f"with the 6 pairs: {rho(P):+.3f} ({len(P)} pairs)\n")
print("%-8s %-34s %s" % ("left out", "without their TWO compounds", "without only their internal pair"))
vals = []
for p in L['parejas']:
    q = p['pareja']
    a = [x for x in P if par[x['a']] != q and par[x['b']] != q]
    b = [x for x in P if not (par[x['a']] == q and par[x['b']] == q)]
    vals.append(rho(a))
    print("%-8s %+.3f (n=%d)%18s %+.3f (n=%d)" % (q, rho(a), len(a), "", rho(b), len(b)))
print(f"\nremoving a whole pair, rho goes from {min(vals):+.3f} to {max(vals):+.3f}"
      f" · positivo en {sum(v > 0 for v in vals)} de {len(vals)}")
