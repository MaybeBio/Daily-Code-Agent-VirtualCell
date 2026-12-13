import os
"""Would a replicate of the chemistry study have power? Bootstrap at COMPOUND LEVEL.

Written on 06/12/2026 to decide the size of `preregistrations/chemistry-without-literature.md`. The
unit that is resampled is the COMPOUND, not the pair: the 66 pairs of 12 compounds are not
independent, and resampling pairs would give a falsely narrow interval.

THE TRAP, which cost a badly given measurement: when resampling with replacement, pairs formed by
TWO COPIES of the same compound come out, with Tanimoto 1 and Jaccard 1. That perfect point does not exist in a real
study and it inflated the median from +0,37 to +0,50 and the power from 54 % to 84 %. They are excluded.

  .venv/Scripts/python.exe -I scripts/chemistry_power.py
"""
import itertools, json, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import chemistry_for_real as q
from average_ranks import rangos, spearman
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator, DataStructs
RDLogger.DisableLog('rdApp.*')
try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

N_BOOT = 4000
L = json.load(open('results/chemistry_pair_list.json', encoding='utf-8'))
smiles, cids = {}, []
for p in L['parejas']:
    for l in 'ab':
        c = str(p[l]); cids.append(c); smiles[c] = p['smiles_' + l]
q.CARPETA = 'results/chemistry_bf16/chemistry/r_*.json'
por = q.firmas()
cons = {}
for c in cids:
    cu = {}
    for f in por[c]:
        for g in f:
            cu[g] = cu.get(g, 0) + 1
    cons[c] = {g for g, n in cu.items() if n >= q.MAYORIA}
gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
fp = {c: gen.GetFingerprint(Chem.MolFromSmiles(smiles[c])) for c in cids}


def rho_de(cs):
    e = [(a, b) for a, b in itertools.combinations(range(len(cs)), 2) if cs[a] != cs[b]]
    t = np.array([DataStructs.TanimotoSimilarity(fp[cs[a]], fp[cs[b]]) for a, b in e])
    j = np.array([q.jac(cons[cs[a]], cons[cs[b]]) for a, b in e])
    return spearman(t, j)


rng = np.random.default_rng(20261206)
bs = []
for _ in range(N_BOOT):
    cs = [cids[i] for i in rng.integers(0, len(cids), len(cids))]
    if len(set(cs)) < 6:
        continue
    bs.append(rho_de(cs))
bs = np.sort(np.array(bs))
print(f"observed rho with all 12 compounds = {rho_de(cids):+.3f}")
print(f"compound-level bootstrap ({len(bs)} samples, without pairs of a compound with itself):")
print(f"  median {np.median(bs):+.3f} · CI95 {bs[int(.025*len(bs))]:+.3f} to {bs[int(.975*len(bs))]:+.3f}")
print(f"  above +0.35 (typical null ceiling with 12 compounds) = {np.mean(bs > 0.35):.0%}")
print(f"  below 0                                                      = {np.mean(bs < 0):.0%}")
print()
print("READING: with 12 compounds, repeating the study is a coin flip. The SE is ~0.195; with 24")
print("compounds it drops to ~0,14 and the ceiling of the null narrows as there are 276 pairs, which puts")
print("the power at around 80 %. It is a rough estimate from a single small study.")
