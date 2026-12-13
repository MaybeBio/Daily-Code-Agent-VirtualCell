"""The correct null for each PARTIAL Spearman of the chemistry study.

POST-DATA check (06/12/2026). The preregistration fixed a null for the RAW statistic
(shuffle compound -> signature, 10,000 times). The partials were compared with that same null,
which is NOT their own: a partial has another distribution under the null hypothesis. Here the
shuffling is redone and EACH partial is recomputed inside each shuffle, which is its own null.

Covariates: signature size, same activity class, CID closeness (numeric neighbourhood) and
closeness to training (max Tanimoto against the 377 drugs of Tahoe-100M).

  .venv/Scripts/python.exe -I scripts/control_partial_nulls.py
"""
import glob, itertools, json, os, sys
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

N_PERM = 10000
L = json.load(open('results/chemistry_pair_list.json', encoding='utf-8'))
smiles, activo = {}, {}
cids = []
for p in L['parejas']:
    for l in 'ab':
        c = str(p[l]); cids.append(c); smiles[c] = p['smiles_' + l]; activo[c] = p['activo_' + l]

q.CARPETA = 'results/chemistry_bf16/chemistry/r_*.json'
por = q.firmas()
cons = {}
for c in cids:
    cu = {}
    for s in por[c]:
        for g in s:
            cu[g] = cu.get(g, 0) + 1
    cons[c] = {g for g, n in cu.items() if n >= q.MAYORIA}

gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
fp = {c: gen.GetFingerprint(Chem.MolFromSmiles(smiles[c])) for c in cids}
T = pq.read_table('third_party_data/tahoe/drug_metadata.parquet').to_pydict()
tfp = [gen.GetFingerprint(Chem.MolFromSmiles(s)) for s in T['canonical_smiles']
       if s and Chem.MolFromSmiles(s)]
cerca = {c: max(DataStructs.TanimotoSimilarity(fp[c], f) for f in tfp) for c in cids}

etq = list(itertools.combinations(cids, 2))
tan = np.array([DataStructs.TanimotoSimilarity(fp[a], fp[b]) for a, b in etq])
cla = np.array([1.0 if activo[a] == activo[b] else 0.0 for a, b in etq])
vec = np.array([-np.log10(abs(int(a) - int(b)) + 1) for a, b in etq])
cer = np.array([min(cerca[a], cerca[b]) for a, b in etq])

# same ranks with ties averaged as the rest of the study
from average_ranks import rangos as R, spearman, parcial


def mide(mapa):
    """-> (raw, partials...) with the compound -> signature assignment that `mapa` says."""
    jj = np.array([q.jac(cons[mapa[a]], cons[mapa[b]]) for a, b in etq])
    tam = np.array([min(len(cons[mapa[a]]), len(cons[mapa[b]])) for a, b in etq])
    return (spearman(tan, jj), parcial(tan, jj, [tam]), parcial(tan, jj, [cla]),
            parcial(tan, jj, [tam, cla]), parcial(tan, jj, [vec]), parcial(tan, jj, [cer]),
            parcial(tan, jj, [tam, cla, vec, cer]))

NOMBRES = ['crudo', 'no size', 'without class', 'without size+class', 'without neighbouring CID',
           'without closeness to training', 'without the FOUR']
obs = mide({c: c for c in cids})
rng = np.random.default_rng(q.SEMILLA)
nul = np.array([mide({cids[i]: cids[o] for i, o in enumerate(rng.permutation(len(cids)))})
                for _ in range(N_PERM)])

print(f"{N_PERM} shuffles · each statistic against ITS own null\n")
print("%-32s %8s %18s %9s" % ("estadistico", "valor", "95% CI of the null", "p"))
for k, nom in enumerate(NOMBRES):
    col = np.sort(nul[:, k])
    lo, hi = col[int(.025 * N_PERM)], col[int(.975 * N_PERM)]
    p = (np.sum(np.abs(col) >= abs(obs[k])) + 1) / (N_PERM + 1)
    marca = "outside" if not (lo <= obs[k] <= hi) else "INSIDE"
    print("%-32s %+8.3f %8.3f a %+6.3f %9.4g  %s" % (nom, obs[k], lo, hi, p, marca))

json.dump({'n_perm': N_PERM, 'estadisticos': dict(zip(NOMBRES, [float(x) for x in obs])),
           'ic95': {n: [float(np.sort(nul[:, k])[int(.025*N_PERM)]), float(np.sort(nul[:, k])[int(.975*N_PERM)])]
                    for k, n in enumerate(NOMBRES)},
           'p': {n: float((np.sum(np.abs(np.sort(nul[:, k])) >= abs(obs[k])) + 1) / (N_PERM + 1))
                 for k, n in enumerate(NOMBRES)}},
          open('results/chemistry_partial_nulls.json', 'w', encoding='utf-8'), indent=1)
print("\n-> results/chemistry_partial_nulls.json")
