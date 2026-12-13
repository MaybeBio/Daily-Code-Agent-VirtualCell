import os
"""Is the model more right with the compounds most similar to those it saw in training?

POST-DATA check (06/12/2026), born from `control_were_in_tahoe.py`: none of
the 12 chemistry compounds is in Tahoe-100M, so the rho of +0.381 is already over UNSEEN
compounds. The question remains whether the signal is concentrated near the training set.

For each compound, its CLOSENESS TO TRAINING = maximum Tanimoto against the 377 Tahoe
drugs with readable SMILES. For each pair, the minimum of the two (the pair is as close as its
farthest member). We look at whether that explains the Jaccard, and whether the main rho survives
discounting it.

  .venv/Scripts/python.exe -I scripts/control_close_to_training.py
"""
import itertools, json, sys
import numpy as np
import pyarrow.parquet as pq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import chemistry_for_real as q
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator, DataStructs
RDLogger.DisableLog('rdApp.*')
try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

T = pq.read_table('third_party_data/tahoe/drug_metadata.parquet').to_pydict()
gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
tfp = [gen.GetFingerprint(Chem.MolFromSmiles(s)) for s in T['canonical_smiles']
       if s and Chem.MolFromSmiles(s)]

L = json.load(open('results/chemistry_pair_list.json', encoding='utf-8'))
D = json.load(open('results/chemistry_pairs.json', encoding='utf-8'))
smiles, pareja = {}, {}
for p in L['parejas']:
    for l in 'ab':
        smiles[str(p[l])] = p['smiles_' + l]; pareja[str(p[l])] = p['pareja']
cerca = {c: max(DataStructs.TanimotoSimilarity(gen.GetFingerprint(Chem.MolFromSmiles(s)), f)
                for f in tfp) for c, s in smiles.items()}

P = D['pares']
tan = np.array([x['tanimoto'] for x in P])
jj = np.array([x['jaccard'] for x in P])
cer = np.array([min(cerca[x['a']], cerca[x['b']]) for x in P])
R = lambda v: np.argsort(np.argsort(v, kind='stable'), kind='stable').astype(float)
def parcial(x, y, zs):
    Z = np.column_stack([np.ones(len(x))] + [R(z) for z in zs])
    r = lambda a: a - Z @ np.linalg.lstsq(Z, a, rcond=None)[0]
    return q.spearman(r(R(x)), r(R(y)))

print("closeness to training (max Tanimoto against the 377 Tahoe drugs):")
for c in sorted(cerca, key=lambda c: -cerca[c]):
    print(f"  {pareja[c]}  CID {c:>9s}  {cerca[c]:.3f}")
print(f"\nnone reaches 0.5: the closest is {max(cerca.values()):.3f}")
print(f"\nSpearman(closeness to training, Jaccard) = {q.spearman(cer, jj):+.3f}")
print(f"Spearman(Tanimoto, Jaccard) crudo            = {q.spearman(tan, jj):+.3f}")
print(f"  partial, removing closeness                =    {parcial(tan, jj, [cer]):+.3f}")

print("\nper pair: closeness to training against what they share")
filas = []
for p in L['parejas']:
    a, b = str(p['a']), str(p['b'])
    jd = next(x['jaccard'] for x in P if {x['a'], x['b']} == {a, b})
    filas.append((p['pareja'], min(cerca[a], cerca[b]), p['tanimoto'], jd))
    print(f"  {p['pareja']}  closeness {filas[-1][1]:.3f}  Tanimoto {p['tanimoto']:.3f}  Jaccard within {jd:.3f}")
r6 = q.spearman(np.array([f[1] for f in filas]), np.array([f[3] for f in filas]))
print(f"  Spearman(closeness, Jaccard within) over 6 pairs = {r6:+.3f}")
