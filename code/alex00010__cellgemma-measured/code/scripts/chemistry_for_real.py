"""The signature CellGemma emits: does it follow the real chemistry or just the identity of the compound?

PREREGISTERED analysis in `preregistrations/chemistry-for-real.md` (06/12/2026, 05:50). It is run
once. CPU only, on the 60 `normal` runs of the identity study (tahoe, bf16, with the
turn wrapper).

  python scripts/chemistry_for_real.py
"""
import json, glob, re, itertools, sys
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator, DataStructs

RDLogger.DisableLog('rdApp.*')
CARPETA = 'results/identity/r_*.json'
LISTA = 'results/identity/compounds_used.json'
MAYORIA = 4          # '+' genes in >= 4 of the 6 replicates (fixed in the preregistration)
N_PERM = 10000
SEMILLA = 20261206
TOKEN = re.compile(r'([+-])([A-Z0-9][A-Z0-9\-\._]{1,20})')


def firmas():
    """'+' genes per run, grouped by compound, `normal` condition only."""
    por = {}
    for f in sorted(glob.glob(CARPETA)):
        d = json.load(open(f, encoding='utf-8'))
        if d.get('condicion') != 'normal' or not d.get('salida'):
            continue
        g = TOKEN.findall(d['salida'])
        if len({n for _s, n in g}) / len(g) < 0.5:   # degenerate: it repeats genes
            continue
        por.setdefault(str(d['compuesto']), []).append({n.upper() for s, n in g if s == '+'})
    return por


def jac(a, b):
    return len(a & b) / len(a | b) if (a | b) else 0.0


def spearman(x, y):
    rx = np.argsort(np.argsort(x)).astype(float)
    ry = np.argsort(np.argsort(y)).astype(float)
    rx -= rx.mean(); ry -= ry.mean()
    d = np.sqrt((rx**2).sum() * (ry**2).sum())
    return float((rx * ry).sum() / d) if d else 0.0


def parcial(x, y, z):
    """Partial Spearman of x with y removing z, by rank residuals."""
    R = lambda v: np.argsort(np.argsort(v)).astype(float)
    rx, ry, rz = R(x), R(y), R(z)
    def res(a):
        A = np.column_stack([np.ones(len(rz)), rz])
        b = np.linalg.lstsq(A, a, rcond=None)[0]
        return a - A @ b
    return spearman(res(rx), res(ry))


def main():
    por = firmas()
    cmps = sorted(por)
    print(f'{sum(len(v) for v in por.values())} usable `normal` runs · {len(cmps)} compounds')

    # --- POSITIVE CONTROL: does the measure have resolution?
    dentro = [jac(a, b) for v in por.values() for a, b in itertools.combinations(v, 2)]
    fuera = [jac(a, b) for c1, c2 in itertools.combinations(cmps, 2)
             for a in por[c1] for b in por[c2]]
    d_in, d_out = float(np.median(dentro)), float(np.median(fuera))
    print(f'POSITIVE CONTROL · Jaccard same compound {d_in:.3f} (n={len(dentro)}) '
          f'against different {d_out:.3f} (n={len(fuera)}) · difference {d_in-d_out:+.3f}')
    if d_in - d_out < 0.10:
        sys.exit('  -> below 0,10: the measure has no resolution, nothing is interpreted')
    print('  -> above 0,10: the measure has resolution\n')

    # --- firmas de consenso
    cons = {}
    for c, v in por.items():
        cuenta = {}
        for s in v:
            for g in s:
                cuenta[g] = cuenta.get(g, 0) + 1
        cons[c] = {g for g, n in cuenta.items() if n >= MAYORIA}
    print(f'consensus signatures (+ genes in >= {MAYORIA} of the replicates):')
    for c in cmps:
        print(f'  CID {c:>9s}  {len(cons[c]):4d} genes  ({len(por[c])} replicates)')
    print()

    smiles = {str(c['cid']): c['smiles'] for c in json.load(open(LISTA, encoding='utf-8'))['compuestos']}
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    fp = {c: gen.GetFingerprint(Chem.MolFromSmiles(smiles[c])) for c in cmps}

    tan, jj, tam, etq = [], [], [], []
    for a, b in itertools.combinations(cmps, 2):
        tan.append(DataStructs.TanimotoSimilarity(fp[a], fp[b]))
        jj.append(jac(cons[a], cons[b]))
        tam.append(min(len(cons[a]), len(cons[b])))
        etq.append((a, b))
    tan, jj, tam = np.array(tan), np.array(jj), np.array(tam)
    rho = spearman(tan, jj)
    rho_p = parcial(tan, jj, tam)

    # --- NULL: shuffle compound -> signature
    rng = np.random.default_rng(SEMILLA)
    nul = []
    for _ in range(N_PERM):
        orden = rng.permutation(len(cmps))
        mapa = {cmps[i]: cmps[orden[i]] for i in range(len(cmps))}
        j2 = np.array([jac(cons[mapa[a]], cons[mapa[b]]) for a, b in etq])
        nul.append(spearman(tan, j2))
    nul = np.sort(np.array(nul))
    lo, hi = float(nul[int(.025 * N_PERM)]), float(nul[int(.975 * N_PERM)])
    p = (np.sum(np.abs(nul) >= abs(rho)) + 1) / (N_PERM + 1)

    print(f'{len(tan)} pares · Tanimoto Morgan r=2, 2048 bits · Jaccard de firmas de consenso')
    print(f'  Tanimoto:  median {np.median(tan):.3f}  min {tan.min():.3f}  max {tan.max():.3f}')
    print(f'  Jaccard:   median {np.median(jj):.3f}  min {jj.min():.3f}  max {jj.max():.3f}')
    print()
    print(f'ESTADISTICO PRINCIPAL  Spearman(Tanimoto, Jaccard) = {rho:+.3f}')
    print(f'  null ({N_PERM} shuffles): median {np.median(nul):+.3f} · CI95 {lo:+.3f} to {hi:+.3f}'
          f' · p dos colas = {p:.4g}')
    print(f'  PARTIAL Spearman removing the signature size = {rho_p:+.3f}')
    print(f'  (Spearman(size, Jaccard) = {spearman(tam, jj):+.3f})')
    print()
    if lo <= rho <= hi:
        print('READING (preregistration): rho WITHIN the null -> with these data it cannot be said that')
        print('it reads chemistry. The 0,903 of identity remains compatible with remembering the CID. And NOTE: with')
        print('10 compounds, absence of evidence is not evidence of absence.')
    elif rho > hi:
        print('READING (preregistration): rho POSITIVE and outside the null -> the model reads structure')
        print('chemistry, not just identity. First evidence that screening new compounds is feasible.')
    else:
        print('READING (preregistration): rho NEGATIVE and outside the null -> ANOMALY, not predicted by')
        print('either of the two hypotheses. It is published and not interpreted without a mechanism.')

    print('\nthe 5 chemically most similar pairs:')
    for i in np.argsort(-tan)[:5]:
        print(f'  CID {etq[i][0]:>9s} / {etq[i][1]:>9s}  Tanimoto {tan[i]:.3f}  Jaccard {jj[i]:.3f}')
    print('the 5 pairs of most similar signatures:')
    for i in np.argsort(-jj)[:5]:
        print(f'  CID {etq[i][0]:>9s} / {etq[i][1]:>9s}  Tanimoto {tan[i]:.3f}  Jaccard {jj[i]:.3f}')

    json.dump({'rho': rho, 'rho_parcial': rho_p, 'p': float(p), 'ic95_nulo': [lo, hi],
               'n_pares': len(tan), 'mayoria': MAYORIA, 'n_perm': N_PERM,
               'control_positivo': {'dentro': d_in, 'fuera': d_out},
               'pares': [{'a': a, 'b': b, 'tanimoto': float(t), 'jaccard': float(j)}
                         for (a, b), t, j in zip(etq, tan, jj)]},
              open('results/chemistry_for_real.json', 'w', encoding='utf-8'), indent=1)
    print('\n-> results/chemistry_for_real.json')


if __name__ == '__main__':
    main()
