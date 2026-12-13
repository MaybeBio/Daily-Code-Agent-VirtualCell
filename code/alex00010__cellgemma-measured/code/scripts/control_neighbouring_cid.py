import os
"""NOT preregistered confounder: PubChem CIDs are assigned in blocks, so two similar molecules
deposited together have neighbouring CIDs. If the model remembers the CID, CID closeness
could explain the rho without reading any chemistry. It is measured."""
import json, numpy as np, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import chemistry_for_real as q
d = json.load(open('results/chemistry_pairs.json', encoding='utf-8'))
L = json.load(open('results/chemistry_pair_list.json', encoding='utf-8'))
par = {}
for p in L['parejas']:
    par[str(p['a'])] = p['pareja']; par[str(p['b'])] = p['pareja']
P = d['pares']
tan = np.array([x['tanimoto'] for x in P]); jj = np.array([x['jaccard'] for x in P])
# CID proximity: -log10 of the distance (higher = more neighbours)
cid = np.array([-np.log10(abs(int(x['a']) - int(x['b'])) + 1) for x in P])
R = lambda v: np.argsort(np.argsort(v, kind='stable'), kind='stable').astype(float)
def parcial(x, y, zs):
    Z = np.column_stack([np.ones(len(x))] + [R(z) for z in zs])
    r = lambda a: a - Z @ np.linalg.lstsq(Z, a, rcond=None)[0]
    return q.spearman(r(R(x)), r(R(y)))
print(f"Spearman(cercania de CID, Jaccard)   = {q.spearman(cid, jj):+.3f}")
print(f"Spearman(cercania de CID, Tanimoto)  = {q.spearman(cid, tan):+.3f}")
print(f"Spearman(Tanimoto, Jaccard) crudo    = {q.spearman(tan, jj):+.3f}")
print(f"  parcial quitando cercania de CID   = {parcial(tan, jj, [cid]):+.3f}")
print(f"  partial the other way (CID | Tanimoto) = {parcial(cid, jj, [tan]):+.3f}")
print()
print("CID distance within each pair:")
for p in L['parejas']:
    print(f"  {p['pareja']}  {p['a']:>9d} / {p['b']:>9d}  dif {abs(p['a']-p['b']):>9d}  Tanimoto {p['tanimoto']:.3f}")
