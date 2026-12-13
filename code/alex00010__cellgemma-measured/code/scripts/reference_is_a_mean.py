#!/usr/bin/env python
"""What does "agrees with the measured K562 direction" measure, if the reference is a mean?

The sign results of this repository compare the emitted direction with
`results/mean_delta_global_norman_ours.json`: a per-gene **mean over 236 CRISPRa perturbations**
of Norman et al. 2019. It is not the response to the perturbation that was prompted, so a high
agreement could simply mean "the model writes the average direction of this cell line".

One perturbation can be matched exactly with data that is already stored: **KLF1**, which is one
of the 64 fetal-globin knockdown runs (B3) and also a single CRISPRa perturbation in Norman. The
script compares the sign emitted by those 16 KLF1 runs with

  1. the global mean (the reference the paper uses),
  2. the **KLF1-specific** measured direction (CRISPRa of KLF1 minus control),
  3. the same direction negated (what a knockdown should look like if the model inverted it),
  4. the specific direction of up to 30 **other** single perturbations of Norman, which gives the
     distribution the matched one has to stand out from.

If the matched perturbation does not stand out, "agreement" in results 1 and 3 is agreement with
a cell line's average shift and nothing more: that is the honest reading, and this script is what
settles it rather than leaving it as a caveat.

Data: scPerturb h5ad (CC BY 4.0), not redistributed; the path is an argument.

    python -I scripts/reference_is_a_mean.py [norman.h5ad]
"""
import glob
import json
import os
import re
import sys

import h5py
import numpy as np

TOKEN = re.compile(r"([+-])([A-Za-z0-9._:-]+)")
NORMAN = (sys.argv[1] if len(sys.argv) > 1
          else "third_party_data/scperturb_tian/NormanWeissman2019_filtered.h5ad")
DIANA = 'KLF1'
UMBRAL = 3          # a gene must be named in at least 3 of the 16 runs
MAX_OTRAS = 30


def columna(g):
    if isinstance(g, h5py.Group) and "categories" in g and "codes" in g:
        cats = np.array([c.decode() if isinstance(c, bytes) else str(c) for c in g["categories"][:]])
        return cats[g["codes"][:]]
    v = g[:]
    return np.array([x.decode() for x in v]) if v.dtype.kind == "S" else v


def deltas_por_perturbacion(ruta, cuales):
    """Mean log1p profile of each named perturbation minus control, over detected genes."""
    with h5py.File(ruta, "r") as f:
        pert = columna(f["obs"]["perturbation"]).astype(str)
        ncounts = np.asarray(f["obs"]["ncounts"][:], dtype=np.float64)
        ncounts[ncounts == 0] = 1.0
        idx_var = f["var"].attrs.get("_index", "_index")
        genes = np.char.upper(columna(f["var"][idx_var]).astype(str))
        ncells_gen = np.asarray(f["var"]["ncells"][:], dtype=np.float64)
        X = f["X"]
        ncel, ng = int(X.attrs["shape"][0]), int(X.attrs["shape"][1])
        quiero = list(dict.fromkeys(['control'] + list(cuales)))
        codigo = {p: i for i, p in enumerate(quiero)}
        clave = np.array([codigo.get(p, -1) for p in pert], dtype=np.int64)
        sel = clave >= 0
        n = np.bincount(clave[sel], minlength=len(quiero)).astype(np.float64)
        acc = np.zeros(len(quiero) * ng, dtype=np.float64)
        indptr = X["indptr"][:]
        paso = 2000
        for j0 in range(0, ng, paso):
            j1 = min(j0 + paso, ng)
            a, b = int(indptr[j0]), int(indptr[j1])
            if b == a:
                continue
            val = X["data"][a:b].astype(np.float64)
            fil = X["indices"][a:b].astype(np.int64)
            cuenta = np.diff(indptr[j0:j1 + 1]).astype(np.int64)
            gen = np.repeat(np.arange(j0, j1, dtype=np.int64), cuenta)
            m = clave[fil] >= 0
            val, fil, gen = val[m], fil[m], gen[m]
            val = np.log1p(1e4 * val / ncounts[fil])
            acc += np.bincount(clave[fil] * ng + gen, weights=val, minlength=len(quiero) * ng)
        M = acc.reshape(len(quiero), ng) / np.maximum(n, 1)[:, None]
        ok = ncells_gen > 0.001 * ncel
    genes = genes[ok]
    M = M[:, ok]
    ctrl = M[0]
    return genes, {p: M[codigo[p]] - ctrl for p in quiero[1:]}, {p: int(n[codigo[p]]) for p in quiero}


def emitido(diana):
    """Net emitted sign per gene over the B3 runs of one knockdown."""
    named, net = {}, {}
    nruns = 0
    for f in sorted(glob.glob('results/globin_gold_64/*.json')):
        d = json.load(open(f, encoding='utf-8'))
        if d.get('diana') != diana or not d.get('salida'):
            continue
        pares = TOKEN.findall(d['salida'])
        if not pares or len({g for _s, g in pares}) / len(pares) < 0.5:
            continue
        nruns += 1
        for s, g in {(s, g.upper()) for s, g in pares}:
            named[g] = named.get(g, 0) + 1
            net[g] = net.get(g, 0) + (1 if s == '+' else -1)
    return nruns, {g: net[g] for g in named if named[g] >= UMBRAL and net[g]}


def acuerdo(emit, genes, vec):
    idx = {g: i for i, g in enumerate(genes)}
    comunes = [g for g in emit if g in idx and vec[idx[g]] != 0]
    if not comunes:
        return 0, float('nan')
    ok = sum((emit[g] > 0) == (vec[idx[g]] > 0) for g in comunes)
    return len(comunes), 100 * ok / len(comunes)


def main():
    if not os.path.exists(NORMAN):
        print(f'not there: {NORMAN}')
        return 1
    nruns, emit = emitido(DIANA)
    print(f'{nruns} usable {DIANA}-knockdown runs of B3 | {len(emit)} genes named in >= {UMBRAL}\n')

    singles_file = None
    with h5py.File(NORMAN, 'r') as f:
        cats = [c.decode() if isinstance(c, bytes) else str(c)
                for c in f['obs']['perturbation']['categories'][:]]
    singles = [c for c in cats if '_' not in c and c != 'control']
    otras = [c for c in singles if c != DIANA][:MAX_OTRAS]
    genes, deltas, ncel = deltas_por_perturbacion(NORMAN, [DIANA] + otras)
    print(f'Norman: {len(singles)} single perturbations; {DIANA} has {ncel[DIANA]} cells, '
          f'control {ncel["control"]}')

    global_mean = None
    gm = json.load(open('results/mean_delta_global_norman_ours.json', encoding='utf-8'))
    for k in ('mean_delta_global', 'delta', 'vector'):
        if isinstance(gm.get(k), dict):
            gm = gm[k]
    gmv = {g.upper(): float(v) for g, v in gm.items() if isinstance(v, (int, float))}
    global_mean = np.array([gmv.get(g, 0.0) for g in genes])

    n0, a0 = acuerdo(emit, genes, global_mean)
    nk, ak = acuerdo(emit, genes, deltas[DIANA])
    print(f'\nreference = global mean over 236 CRISPRa perturbations : {a0:5.1f} % over {n0} genes')
    print(f'reference = measured {DIANA} CRISPRa direction            : {ak:5.1f} % over {nk} genes')
    print(f'reference = the same direction NEGATED (knockdown)      : {100 - ak:5.1f} %')

    resto = []
    for p in otras:
        n_, a_ = acuerdo(emit, genes, deltas[p])
        if n_ >= 50:
            resto.append((a_, p, n_))
    resto.sort()
    vals = np.array([a for a, _p, _n in resto])
    print(f'\nSame emission against {len(resto)} OTHER single perturbations of Norman:')
    print(f'   median {np.median(vals):5.1f} %   min {vals.min():5.1f} % ({resto[0][1]})'
          f'   max {vals.max():5.1f} % ({resto[-1][1]})')
    puesto = int((vals > ak).sum()) + 1
    print(f'   the matched perturbation ({DIANA}) ranks {puesto} of {len(resto) + 1} by agreement')
    print('\nReading: if the matched perturbation does not stand out, the emitted sign is not')
    print('being validated against the response to what was prompted, only against a direction')
    print('that most of this cell line shares.')

    os.makedirs('results', exist_ok=True)
    json.dump({"diana": DIANA, "corridas": nruns, "genes_emitidos": len(emit),
               "umbral": UMBRAL,
               "acuerdo_media_global": {"genes": n0, "pct": a0},
               "acuerdo_especifico": {"genes": nk, "pct": ak},
               "acuerdo_especifico_negado": 100 - ak,
               "otras": {p: {"genes": n_, "pct": a_} for a_, p, n_ in resto},
               "mediana_otras": float(np.median(vals)),
               "puesto_de_la_diana": puesto, "de": len(resto) + 1,
               "celulas": ncel},
              open('results/reference_is_a_mean.json', 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('\n-> results/reference_is_a_mean.json')
    return 0


if __name__ == '__main__':
    sys.exit(main())
