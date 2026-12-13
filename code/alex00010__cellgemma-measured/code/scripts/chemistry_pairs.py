"""Does it read chemistry structure? Second attempt, with chemically close pairs.

PREREGISTERED analysis in `preregistrations/chemistry-pairs.md` (06/12/2026, 06:00). It is run once,
CPU only, on the 72 bf16 runs (12 CID x 6 replicates, tahoe, bf16, turn wrapper).
It reuses the functions of `chemistry_for_real.py` (same Jaccard, same Spearman, same filter of
degenerates, same consensus cutoff >= 4 of 6) and adds what this preregistration asks for on top:
the list stamp, the partial Spearman on size AND same activity class, and the
secondary on the 6 pairs.

  .venv/Scripts/python.exe -I scripts/chemistry_pairs.py results/chemistry_bf16/chemistry
"""
import glob, hashlib, itertools, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import chemistry_for_real as q
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator, DataStructs
try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

CARPETA = sys.argv[1] if len(sys.argv) > 1 else 'results/chemistry_bf16/chemistry'
LISTA = json.load(open('results/chemistry_pair_list.json', encoding='utf-8'))
SALIDA = 'results/chemistry_pairs.json'

# --- stamp: if it does not match, the draw is not this one
cids = []
for p in LISTA['parejas']:
    cids += [p['a'], p['b']]
sello = hashlib.sha256(",".join(str(c) for c in cids).encode()).hexdigest()
assert sello == LISTA['sha256_cids'], "the compound list is not the preregistered one"
print(f"seal {sello[:8]}…{sello[-8:]} matches the preregistration")
smiles, activo, pareja = {}, {}, {}
for p in LISTA['parejas']:
    for lado in 'ab':
        c = str(p[lado]); smiles[c] = p['smiles_' + lado]; activo[c] = p['activo_' + lado]; pareja[c] = p['pareja']

q.CARPETA = os.path.join(CARPETA, 'r_*.json')
por = q.firmas()
total = len(glob.glob(q.CARPETA))
cmps = [str(c) for c in cids]
assert set(por) == set(cmps), f"faltan compuestos: {set(cmps) - set(por)}"
n_rep = min(len(v) for v in por.values())
print(f"{total} runs · {sum(len(v) for v in por.values())} usable · replicates per compound: "
      + ", ".join(str(len(por[c])) for c in cmps))
MAYORIA = q.MAYORIA if n_rep >= 6 else 3  # preregistration: with 4-5 replicates, >= 3
if n_rep < 4:
    sys.exit("fewer than 4 replicates in some compound: the preregistration says it is not analyzed")

# --- POSITIVE CONTROL, signature axis
dentro = [q.jac(a, b) for v in por.values() for a, b in itertools.combinations(v, 2)]
fuera = [q.jac(a, b) for c1, c2 in itertools.combinations(cmps, 2) for a in por[c1] for b in por[c2]]
d_in, d_out = float(np.median(dentro)), float(np.median(fuera))
print(f"CONTROL signature axis · Jaccard same compound {d_in:.3f} against different {d_out:.3f} "
      f"· difference {d_in - d_out:+.3f} (asks > 0.10; reference 0.639 / 0.166)")
if d_in - d_out < 0.10:
    sys.exit("  -> the measure has no resolution: nothing is interpreted")

# --- consenso
cons = {}
for c in cmps:
    cuenta = {}
    for s in por[c]:
        for g in s:
            cuenta[g] = cuenta.get(g, 0) + 1
    cons[c] = {g for g, n in cuenta.items() if n >= MAYORIA}
print(f"\nconsensus signatures (+ genes in >= {MAYORIA} of the replicates):")
for c in cmps:
    print(f"  {pareja[c]}  CID {c:>9s}  {'activo  ' if activo[c] else 'inactivo'}  {len(cons[c]):4d} genes")

# --- eje quimico
gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
fp = {c: gen.GetFingerprint(Chem.MolFromSmiles(smiles[c])) for c in cmps}
tan, jj, tam, cla, etq = [], [], [], [], []
for a, b in itertools.combinations(cmps, 2):
    tan.append(DataStructs.TanimotoSimilarity(fp[a], fp[b]))
    jj.append(q.jac(cons[a], cons[b]))
    tam.append(min(len(cons[a]), len(cons[b])))
    cla.append(1.0 if activo[a] == activo[b] else 0.0)
    etq.append((a, b))
tan, jj, tam, cla = map(np.array, (tan, jj, tam, cla))
misma = np.array([pareja[a] == pareja[b] for a, b in etq])
print(f"\nCONTROL chemical axis · Tanimoto within pair median {np.median(tan[misma]):.3f} "
      f"against between pairs {np.median(tan[~misma]):.3f} (max {tan[~misma].max():.3f})")


# ranks/spearman/partial with ties averaged: in average_ranks.py, shared
# with control_partial_nulls.py, chemistry_power.py and control_drop_one_pair.py.
from average_ranks import rangos, spearman, parcial as _parcial


def parcial_multi(x, y, zs):
    return _parcial(x, y, zs)


rho = spearman(tan, jj)
rho_tam = parcial_multi(tan, jj, [tam])
rho_cla = parcial_multi(tan, jj, [cla])
rho_dos = parcial_multi(tan, jj, [tam, cla])

rng = np.random.default_rng(q.SEMILLA)
nul = []
for _ in range(q.N_PERM):
    orden = rng.permutation(len(cmps))
    mapa = {cmps[i]: cmps[orden[i]] for i in range(len(cmps))}
    nul.append(spearman(tan, np.array([q.jac(cons[mapa[a]], cons[mapa[b]]) for a, b in etq])))
nul = np.sort(np.array(nul))
lo, hi = float(nul[int(.025 * q.N_PERM)]), float(nul[int(.975 * q.N_PERM)])
p = (np.sum(np.abs(nul) >= abs(rho)) + 1) / (q.N_PERM + 1)
p_dos = (np.sum(np.abs(nul) >= abs(rho_dos)) + 1) / (q.N_PERM + 1)

print(f"\n{len(tan)} pares · Tanimoto {tan.min():.3f}–{tan.max():.3f} · Jaccard {jj.min():.3f}–{jj.max():.3f}")
print(f"ESTADISTICO PRINCIPAL  Spearman(Tanimoto, Jaccard) = {rho:+.3f}")
print(f"  null ({q.N_PERM} shuffles): median {np.median(nul):+.3f} · CI95 {lo:+.3f} to {hi:+.3f} · p = {p:.4g}")
print(f"  partial removing signature size           = {rho_tam:+.3f}")
print(f"  partial, removing same activity class =    {rho_cla:+.3f}")
print(f"  partial removing BOTH (the one that rules if they differ in sign) = {rho_dos:+.3f}  (p against the same null {p_dos:.4g})")
print(f"  (Spearman(size, Jaccard) = {spearman(tam, jj):+.3f} · Spearman(class, Jaccard) = {spearman(cla, jj):+.3f})")

manda = rho if np.sign(rho) == np.sign(rho_dos) else rho_dos
if lo <= manda <= hi:
    lectura = "WITHIN the null -> the model does not read structure: the 0,903 of identity is memory of the CID"
elif manda > hi:
    lectura = "POSITIVE and outside the null -> the model reads chemistry structure; a screen of new compounds has a basis"
else:
    lectura = "NEGATIVE and outside the null -> anomaly, it is published and not interpreted without a mechanism"
print(f"\nREADING (preregistration): {lectura}")

# --- secondary: the 6 pairs alone
print("\nSECONDARY (informative, n = 6): Jaccard within pair versus the typical one between pairs")
filas = []
for pr in LISTA['parejas']:
    a, b = str(pr['a']), str(pr['b'])
    jd = q.jac(cons[a], cons[b])
    tipico = float(np.median([j for (x, y), j in zip(etq, jj) if pareja[x] != pareja[y] and ({x, y} & {a, b})]))
    filas.append((pr['pareja'], pr['tanimoto'], jd, tipico))
    print(f"  {pr['pareja']}  Tanimoto {pr['tanimoto']:.3f}  Jaccard within {jd:.3f}  typical between {tipico:.3f}  excess {jd - tipico:+.3f}")
rho6 = spearman(np.array([f[1] for f in filas]), np.array([f[2] - f[3] for f in filas]))
print(f"  Spearman(Tanimoto, excess) over 6 pairs = {rho6:+.3f}")

json.dump({'sello': sello, 'corridas': total, 'mayoria': MAYORIA,
           'control_firma': {'dentro': d_in, 'fuera': d_out},
           'control_quimico': {'dentro': float(np.median(tan[misma])), 'entre': float(np.median(tan[~misma]))},
           'rho': rho, 'ic95_nulo': [lo, hi], 'p': float(p),
           'rho_parcial_tamano': rho_tam, 'rho_parcial_clase': rho_cla, 'rho_parcial_dos': rho_dos,
           'p_parcial_dos': float(p_dos), 'lectura': lectura,
           'secundario': {'rho6': rho6, 'parejas': [dict(zip(('pareja', 'tanimoto', 'jaccard_dentro', 'jaccard_tipico'), f)) for f in filas]},
           'pares': [{'a': a, 'b': b, 'tanimoto': float(t), 'jaccard': float(j)} for (a, b), t, j in zip(etq, tan, jj)]},
          open(SALIDA, 'w', encoding='utf-8'), indent=1)
print(f"\n-> {SALIDA}")
