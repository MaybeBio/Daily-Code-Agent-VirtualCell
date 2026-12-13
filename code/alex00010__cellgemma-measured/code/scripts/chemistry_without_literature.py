"""Replicate with power: does it read chemistry structure in compounds it cannot remember?

PREREGISTERED analysis in `preregistrations/chemistry-without-literature.md` (06/12/2026, ~19:30, written
BEFORE generating). 24 compounds in 12 pairs, 6 replicates, 144 bf16 runs. All active
in ATXN2-luc, none in Tahoe-100M, none with a proper name in PubChem, none used before.

Differences with `chemistry_pairs.py`, all from the preregistration:
  - covariates: signature size AND CLOSENESS TO TRAINING (max Tanimoto against the 379 of
    Tahoe). Activity class is NOT: it is constant by design.
  - EACH statistic against ITS OWN null, partials included.
  - secondary 1: the same rho restricted to the pairs with Tanimoto < 0,30.

  .venv/Scripts/python.exe -I scripts/chemistry_without_literature.py [folder]
"""
import glob, hashlib, itertools, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import chemistry_for_real as q
from average_ranks import rangos, spearman, parcial
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator, DataStructs
try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

CARPETA = sys.argv[1] if len(sys.argv) > 1 else 'results/chemistry_nolit'
LISTA = json.load(open('results/pairs_without_literature.json', encoding='utf-8'))
SALIDA = 'results/chemistry_without_literature.json'
RHO_ANTERIOR, P_ANTERIOR = 0.382, 0.0189          # the 06/12 study, to put next to it
RHO_SIN_NOMBRE = 0.379

cids = []
for p in LISTA['parejas']:
    cids += [p['a'], p['b']]
sello = hashlib.sha256(",".join(str(c) for c in cids).encode()).hexdigest()
assert sello == LISTA['sha256_cids'], "the compound list is not the preregistered one"
print(f"seal {sello[:8]}…{sello[-8:]} matches the preregistration")
smiles, pareja = {}, {}
for p in LISTA['parejas']:
    for lado in 'ab':
        c = str(p[lado]); smiles[c] = p['smiles_' + lado]; pareja[c] = p['pareja']
cmps = [str(c) for c in cids]

q.CARPETA = os.path.join(CARPETA, 'r_*.json')
por = q.firmas()
total = len(glob.glob(q.CARPETA))
faltan = set(cmps) - set(por)
assert not faltan, f"faltan compuestos: {faltan}"
n_rep = min(len(v) for v in por.values())
print(f"{total} runs · {sum(len(v) for v in por.values())} usable · minimum replicates {n_rep}")
if n_rep < 4:
    sys.exit("fewer than 4 replicates in some compound: the preregistration says it is NOT analyzed")
MAYORIA = q.MAYORIA if n_rep >= 6 else 3

# --- resolution CONTROL (if it does not pass, nothing is interpreted)
dentro = [q.jac(a, b) for v in por.values() for a, b in itertools.combinations(v, 2)]
fuera = [q.jac(a, b) for c1, c2 in itertools.combinations(cmps, 2) for a in por[c1] for b in por[c2]]
d_in, d_out = float(np.median(dentro)), float(np.median(fuera))
print(f"CONTROL signature axis · Jaccard same compound {d_in:.3f} against different {d_out:.3f} "
      f"· difference {d_in - d_out:+.3f} (asks > 0.10)")
if d_in - d_out < 0.10:
    sys.exit("  -> no resolution: the preregistration says nothing is interpreted")

cons = {}
for c in cmps:
    cuenta = {}
    for s in por[c]:
        for g in s:
            cuenta[g] = cuenta.get(g, 0) + 1
    cons[c] = {g for g, n in cuenta.items() if n >= MAYORIA}
print(f"firmas de consenso (+ en >= {MAYORIA} de {n_rep}): "
      f"{min(len(v) for v in cons.values())}–{max(len(v) for v in cons.values())} genes")

gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
fp = {c: gen.GetFingerprint(Chem.MolFromSmiles(smiles[c])) for c in cmps}

# closeness to training: max Tanimoto against the 379 drugs of Tahoe-100M
import pyarrow.parquet as pq
tb = pq.read_table('third_party_data/tahoe/drug_metadata.parquet').to_pydict()
fps_tahoe = []
for s in tb['canonical_smiles']:
    m = Chem.MolFromSmiles(s) if s else None
    if m is not None:
        fps_tahoe.append(gen.GetFingerprint(m))
cerca = {c: max(DataStructs.BulkTanimotoSimilarity(fp[c], fps_tahoe)) for c in cmps}
print(f"closeness to training (max Tanimoto against {len(fps_tahoe)} from Tahoe): "
      f"{min(cerca.values()):.3f}–{max(cerca.values()):.3f}")

tan, jj, tam, cer, etq = [], [], [], [], []
for a, b in itertools.combinations(cmps, 2):
    tan.append(DataStructs.TanimotoSimilarity(fp[a], fp[b]))
    jj.append(q.jac(cons[a], cons[b]))
    tam.append(min(len(cons[a]), len(cons[b])))
    cer.append(max(cerca[a], cerca[b]))
    etq.append((a, b))
tan, jj, tam, cer = map(np.array, (tan, jj, tam, cer))
misma = np.array([pareja[a] == pareja[b] for a, b in etq])
print(f"\n{len(tan)} pares · Tanimoto {tan.min():.3f}–{tan.max():.3f} "
      f"(within pair median {np.median(tan[misma]):.3f}, between {np.median(tan[~misma]):.3f}) "
      f"· Jaccard {jj.min():.3f}–{jj.max():.3f}")

# --- nulls: shuffle compound -> signature, recomputing EACH statistic at each shuffle
rng = np.random.default_rng(q.SEMILLA)
est = {'crudo': spearman(tan, jj),
       'no size': parcial(tan, jj, [tam]),
       'no closeness': parcial(tan, jj, [cer]),
       'neither': parcial(tan, jj, [tam, cer])}
nul = {k: [] for k in est}
for _ in range(q.N_PERM):
    orden = rng.permutation(len(cmps))
    mapa = {cmps[i]: cmps[orden[i]] for i in range(len(cmps))}
    js = np.array([q.jac(cons[mapa[a]], cons[mapa[b]]) for a, b in etq])
    ts = np.array([min(len(cons[mapa[a]]), len(cons[mapa[b]])) for a, b in etq])
    nul['crudo'].append(spearman(tan, js))
    nul['no size'].append(parcial(tan, js, [ts]))
    nul['no closeness'].append(parcial(tan, js, [cer]))
    nul['neither'].append(parcial(tan, js, [ts, cer]))

print(f"\nMAIN STATISTIC and its partials, each against ITS null ({q.N_PERM} shuffles):")
res = {}
for k, v in est.items():
    n = np.sort(np.array(nul[k]))
    lo, hi = float(n[int(.025 * q.N_PERM)]), float(n[int(.975 * q.N_PERM)])
    p = (np.sum(np.abs(n) >= abs(v)) + 1) / (q.N_PERM + 1)
    dentro_nulo = lo <= v <= hi
    res[k] = dict(rho=float(v), lo=lo, hi=hi, p=float(p), fuera=not dentro_nulo)
    print(f"  {k:<13s} rho = {v:+.3f} · null CI95 {lo:+.3f} to {hi:+.3f} · p = {p:.4g} · "
          f"{'OUTSIDE' if not dentro_nulo else 'inside'}")

rho, r0 = est['crudo'], res['crudo']
if r0['fuera'] and rho > 0:
    lectura = ("REPLICATES: rho positive and outside its null. The +0,382 of 06/12 holds in 24 "
               "independent compounds, without literature and without Tahoe-100M.")
elif not r0['fuera']:
    lectura = ("DOES NOT REPLICATE: rho within the null. The +0,382 of 06/12 did not hold in an "
               "independent set and THE CHEMISTRY HEADLINE IS WITHDRAWN. With ~80 % power, this is still "
               "compatible with a smaller real effect.")
else:
    lectura = "ANOMALY: rho negative and outside the null. It is published and not interpreted without a mechanism."
print(f"\nREADING (preregistration): {lectura}")
print(f"  alongside, as the preregistration asked: study of 06/12 rho = {RHO_ANTERIOR:+.3f} "
      f"(p = {P_ANTERIOR}), and its 55 unnamed pairs {RHO_SIN_NOMBRE:+.3f}")

# --- secundarios
print("\nSECONDARIES (if they clash with the main one, the main one rules):")
sel = tan < 0.30
r_dis = spearman(tan[sel], jj[sel])
print(f"  1) only the {int(sel.sum())} pairs with Tanimoto < 0.30 (no analogues): rho = {r_dis:+.3f}")
jd = [(pr['pareja'], pr['tanimoto'], q.jac(cons[str(pr['a'])], cons[str(pr['b'])])) for pr in LISTA['parejas']]
tipico = float(np.median(jj[~misma]))
print(f"  3) Jaccard within pair against the typical one between pairs ({tipico:.3f}):")
for nombre, t, j in jd:
    print(f"       {nombre}  Tanimoto {t:.3f}  Jaccard {j:.3f}  excess {j - tipico:+.3f}")
r12 = spearman(np.array([x[1] for x in jd]), np.array([x[2] for x in jd]))
print(f"     Spearman(Tanimoto, Jaccard) over the 12 pairs = {r12:+.3f}")
print(f"  2) combining the two studies, simple mean of rho = "
      f"{(rho + RHO_ANTERIOR) / 2:+.3f} (two independent measurements of the same effect)")

json.dump({'sello': sello, 'corridas': total, 'replicas_min': n_rep, 'mayoria': MAYORIA,
           'control_firma': {'dentro': d_in, 'fuera': d_out},
           'estadisticos': res, 'lectura': lectura,
           'secundarios': {'tanimoto_menor_030': float(r_dis), 'sobre_12_parejas': float(r12),
                           'jaccard_tipico_entre': tipico}},
          open(SALIDA, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
print(f"\nguardado en {SALIDA}")
