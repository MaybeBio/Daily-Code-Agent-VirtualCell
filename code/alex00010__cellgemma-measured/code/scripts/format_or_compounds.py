#!/usr/bin/env python
"""Was the "69 % without the wrapper against 86 % with it" the format, or the compounds?

`format_vs_precision.py` separated the prompt format from 4-bit precision, but the batches still
differed in **which compounds were prompted** and in **how long the emitted list was**, and both
change the sign-agreement number. The repository already holds the runs needed to close those two
holes, with no GPU:

  sweep  13 runs, bf16, turn wrapper, k562 decoder, **the same four compounds as B2**
         (17-AAG, DMSO, panobinostat, digoxin), generated on CPU on 4 December
         (`results/20261204-232136_sweep_k562.json`, `results/20261204-201221_sweep_k562.json`)
  v1     32 runs, 4-bit, NO wrapper, same four compounds (`results/k562_4bit/cellgemma_k562`)
  B2    112 runs, 4-bit, NO wrapper, same four compounds (`results/k562_v2_112`)
  B1     40 runs, bf16, wrapper, ten PubChem CID compounds (`results/identity`, cell_swapped)
  B3     64 runs, 4-bit, wrapper, four knockdowns (`results/globin_gold_64`)

Two things are matched that were not before:

  * **the compounds**: sweep against v1/B2 is the same four compounds and the same decoder, with
    and without the wrapper;
  * **the length of the list**: agreement is recomputed over the first K distinct genes of each
    run (K = 100, 200, 500), because a run that emits 2,000 genes reaches ranks where almost
    nothing is reproducible, and the batches differ in length by a factor of ten.

It also prints, for each batch, how well the emitted sign agrees with the **shipped prior**
(`model/decoders/k562/mean_delta_global.json`, needed only for that block) and how well that
prior agrees with the measured direction over the same genes, which is the quantity that decides
how high "agreement with reality" can be for the genes a batch happens to name.

    python -I scripts/format_or_compounds.py
"""
import collections
import glob
import json
import os
import random
import re
import statistics

TOKEN = re.compile(r"([+-])([A-Za-z0-9._:-]+)")
REAL_PATH = 'results/mean_delta_global_norman_ours.json'
PRIOR_PATH = 'model/decoders/k562/mean_delta_global.json'


def vector(path):
    raw = json.load(open(path, encoding='utf-8'))
    for key in ('mean_delta_global', 'delta', 'vector'):
        if isinstance(raw.get(key), dict):
            raw = raw[key]
    return {g.upper(): float(v) for g, v in raw.items() if isinstance(v, (int, float))}


def usable(texto):
    pares = TOKEN.findall(texto or '')
    return bool(pares) and len({g for _s, g in pares}) / len(pares) >= 0.5


def cabeza(texto, K):
    """First K distinct genes of the run, in the order they were emitted."""
    out, vistos = [], set()
    for s, g in TOKEN.findall(texto):
        g = g.upper()
        if g in vistos:
            continue
        vistos.add(g)
        out.append((s, g))
        if K and len(out) >= K:
            break
    return out


def de_carpeta(patron, filtro=None):
    out = []
    for f in sorted(glob.glob(patron, recursive=True)):
        d = json.load(open(f, encoding='utf-8'))
        if filtro and not filtro(d):
            continue
        if d.get('salida') and usable(d['salida']):
            out.append(d['salida'])
    return out


def de_sesiones_cpu():
    out = []
    for f in ('results/20261204-232136_sweep_k562.json', 'results/20261204-201221_sweep_k562.json'):
        for r in json.load(open(f, encoding='utf-8'))['corridas']:
            if r.get('salida') and usable(r['salida']):
                out.append(r['salida'])
    return out


def por_compuesto(patron):
    """{compound/condition: [up-gene sets]}, one entry per usable run."""
    data = {}
    for f in sorted(glob.glob(patron, recursive=True)):
        d = json.load(open(f, encoding='utf-8'))
        if not d.get('salida') or not usable(d['salida']):
            continue
        clave = str(d.get('compuesto'))
        if d.get('condicion'):
            clave += '/' + d['condicion']
        data.setdefault(clave, []).append(d['salida'])
    return data


def por_compuesto_sesiones():
    data = {}
    for f in ('results/20261204-232136_sweep_k562.json', 'results/20261204-201221_sweep_k562.json'):
        for r in json.load(open(f, encoding='utf-8'))['corridas']:
            if r.get('salida') and usable(r['salida']):
                data.setdefault(str(r['compuesto']), []).append(r['salida'])
    return data


def jaccards(data, K):
    import itertools
    subidos = {c: [{g for s, g in cabeza(t, K) if s == '+'} for t in ts] for c, ts in data.items()}

    def j(a, b):
        return len(a & b) / len(a | b) if (a | b) else 0.0
    dentro, fuera = [], []
    for c, ss in subidos.items():
        dentro += [j(a, b) for a, b in itertools.combinations(ss, 2)]
    claves = list(subidos)
    for c1, c2 in itertools.combinations(claves, 2):
        fuera += [j(a, b) for a in subidos[c1] for b in subidos[c2]]
    return dentro, fuera


def votos(runs, K):
    named, net = collections.Counter(), collections.Counter()
    for texto in runs:
        for s, g in cabeza(texto, K):
            named[g] += 1
            net[g] += 1 if s == '+' else -1
    return named, net


def acuerdo(runs, K, umbral, ref, segunda=None):
    named, net = votos(runs, K)
    genes = [g for g in named if named[g] >= umbral and net[g] and ref.get(g)
             and (segunda is None or segunda.get(g))]
    if not genes:
        return 0, float('nan')
    return len(genes), 100 * sum((net[g] > 0) == (ref[g] > 0) for g in genes) / len(genes)


def main():
    real = vector(REAL_PATH)
    prior = vector(PRIOR_PATH) if os.path.exists(PRIOR_PATH) else None

    lotes = [
        ('B1 bf16 wrap, CID cpds', de_carpeta('results/identity/r_*.json',
                                              lambda d: d.get('condicion') == 'cell_swapped')),
        ('sweep bf16 wrap, SAME cpds', de_sesiones_cpu()),
        ('v1 4-bit no wrap, SAME cpds', de_carpeta('results/k562_4bit/cellgemma_k562/run_*.json')),
        ('B2 4-bit no wrap, SAME cpds', de_carpeta('results/k562_v2_112/run_*.json')),
        ('B3 4-bit wrap, knockdowns', de_carpeta('results/globin_gold_64/**/*.json')),
    ]

    print('=== Shape of the output (unfiltered by length) ===')
    print(f'{"batch":30s} {"runs":>5s} {"only +":>7s} {"median genes":>13s}')
    for nombre, runs in lotes:
        solo = sum(1 for t in runs if all(s == '+' for s, _ in TOKEN.findall(t)))
        med = statistics.median([len(TOKEN.findall(t)) for t in runs]) if runs else 0
        print(f'{nombre:30s} {len(runs):5d} {solo:7d} {med:13.0f}')

    print('\n=== Sign agreement with the measured K562 direction, over the first K genes ===')
    for K in (100, 200, 500, None):
        etiqueta = f'K = {K}' if K else 'whole list'
        print(f'\n  {etiqueta}')
        for nombre, runs in lotes:
            celdas = []
            for u in (3, 5, 10):
                n, a = acuerdo(runs, K, u, real)
                celdas.append(f'th{u} {a:5.1f}% ({n:4d})' if n else f'th{u}    -  ({n:4d})')
            print(f'    {nombre:30s} ' + ' | '.join(celdas))

    print('\n=== Same four compounds, with and without the wrapper (K = 200, threshold 3) ===')
    sweep = dict(lotes)['sweep bf16 wrap, SAME cpds']
    v1 = dict(lotes)['v1 4-bit no wrap, SAME cpds']
    b2 = dict(lotes)['B2 4-bit no wrap, SAME cpds']
    b1 = dict(lotes)['B1 bf16 wrap, CID cpds']
    rnd = random.Random(1)
    for nombre, runs in (('wrapper (bf16)', sweep), ('no wrapper (4-bit, v1)', v1),
                         ('no wrapper (4-bit, B2)', b2), ('wrapper, OTHER compounds (B1)', b1)):
        n, a = acuerdo(runs, 200, 3, real)
        eq = sorted(acuerdo(rnd.sample(runs, 13) if len(runs) > 13 else runs, 200, 3, real)[1]
                    for _ in range(300))
        print(f'   {nombre:32s} {a:5.1f}% over {n:4d} genes'
              f'   | 13 runs: {statistics.mean(eq):5.1f} % [{eq[7]:.1f}, {eq[-8]:.1f}]')

    print('\n=== The other half of result 1: reproducibility between two runs of one compound ===')
    print('   (Jaccard of the up-gene sets, same compound and same condition, as in '
          'run_reproducibility.py,')
    print('    but restricted to the first K distinct genes so that the lists are the same length)')
    grupos = {
        'B1 bf16 wrap, CID cpds': por_compuesto('results/identity/r_*.json'),
        'sweep bf16 wrap, SAME cpds': por_compuesto_sesiones(),
        'v1 4-bit no wrap, SAME cpds': por_compuesto('results/k562_4bit/cellgemma_k562/run_*.json'),
        'B2 4-bit no wrap, SAME cpds': por_compuesto('results/k562_v2_112/run_*.json'),
    }
    repro = {}
    for K in (100, 200, None):
        print(f'\n   K = {K or "whole list"}')
        for nombre, data in grupos.items():
            dentro, fuera = jaccards(data, K)
            if not dentro:
                continue
            med_d = statistics.median(dentro)
            med_f = statistics.median(fuera) if fuera else float('nan')
            repro[f'{nombre} | K={K}'] = {"dentro": med_d, "fuera": med_f, "pares": len(dentro)}
            print(f'     {nombre:30s} same {med_d:.3f} ({len(dentro):4d} pairs)   '
                  f'different {med_f:.3f}')

    if prior is None:
        print(f'\n({PRIOR_PATH} is not here: the prior block needs the local model folder)')
        return
    print('\n=== Where the agreement comes from: the shipped prior (K = 200, threshold 3) ===')
    print(f'   {"batch":30s} {"genes":>6s} {"emit-real":>10s} {"emit-prior":>11s} {"prior-real":>11s}')
    filas = {}
    for nombre, runs in lotes:
        named, net = votos(runs, 200)
        genes = [g for g in named if named[g] >= 3 and net[g] and real.get(g) and prior.get(g)]
        if not genes:
            continue
        er = 100 * sum((net[g] > 0) == (real[g] > 0) for g in genes) / len(genes)
        ep = 100 * sum((net[g] > 0) == (prior[g] > 0) for g in genes) / len(genes)
        pr = 100 * sum((prior[g] > 0) == (real[g] > 0) for g in genes) / len(genes)
        filas[nombre] = {"genes": len(genes), "emit_real": er, "emit_prior": ep, "prior_real": pr}
        print(f'   {nombre:30s} {len(genes):6d} {er:10.1f} {ep:11.1f} {pr:11.1f}')
    print('\n   Read it as: the ceiling for "emit-real" in each batch is "prior-real" over the')
    print('   genes that batch names. The batches differ in that ceiling, not only in the format.')

    os.makedirs('results', exist_ok=True)
    json.dump({"reproducibilidad": repro,
               "lotes": {n: {"corridas": len(r),
                             "solo_mas": sum(1 for t in r if all(s == '+' for s, _ in TOKEN.findall(t)))}
                         for n, r in lotes},
               "acuerdo_K200_umbral3": {n: {"genes": acuerdo(r, 200, 3, real)[0],
                                            "emitido_vs_real": acuerdo(r, 200, 3, real)[1]}
                                        for n, r in lotes},
               "prior_K200_umbral3": filas},
              open('results/format_or_compounds.json', 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('\n-> results/format_or_compounds.json')


if __name__ == '__main__':
    main()
