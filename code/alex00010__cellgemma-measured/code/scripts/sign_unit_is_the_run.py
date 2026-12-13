#!/usr/bin/env python
"""Result 3 with the RUN as the unit, and with truncated answers separated.

Two things a hostile reader is right to ask about the "86.4 % against 88.0 %" comparison between
the emitted sign and the shipped prior:

  1. It is a **gene-level** statistic. The repository's own rule is that the independent unit is
     the run, not the gene (`results/README.md`), and the sign test on the 53 discordant genes
     breaks that rule. Here each run contributes one number: the agreement of its own emitted
     signs with the measured direction, and the agreement of the prior **over the genes that run
     named**. Then a paired test over runs, and a bootstrap over runs.
  2. Most of those runs **hit the token ceiling**. The reading rule adopted from the audit of
     Chai and Karniadakis discards truncated answers; results 1, 3 and 5 do not. This splits the
     batches by whether the run closed on its own, reconstructing that flag from the tokens as
     `results/README.md` requires (the stored `termino` is broken in batch generation).

    python -I scripts/sign_unit_is_the_run.py
"""
import glob
import json
import math
import os
import re
import statistics

import numpy as np

TOKEN = re.compile(r"([+-])([A-Za-z0-9._:-]+)")
REAL_PATH = 'results/mean_delta_global_norman_ours.json'
PRIOR_PATH = 'model/decoders/k562/mean_delta_global.json'
K_CABEZA = 200


def vector(path):
    raw = json.load(open(path, encoding='utf-8'))
    for key in ('mean_delta_global', 'delta', 'vector'):
        if isinstance(raw.get(key), dict):
            raw = raw[key]
    return {g.upper(): float(v) for g, v in raw.items() if isinstance(v, (int, float))}


def cerro_sola(d):
    """Reconstructed from the tokens, not from the broken `termino` field."""
    tok = d.get('tokens') if d.get('tokens') is not None else d.get('tokens_generados')
    tope = d.get('max_new_tokens')
    if tok is None or tope is None:
        return None
    return tok < tope


def runs(patron, filtro=None):
    out = []
    for f in sorted(glob.glob(patron, recursive=True)):
        d = json.load(open(f, encoding='utf-8'))
        if filtro and not filtro(d):
            continue
        t = d.get('salida')
        if not t:
            continue
        pares = TOKEN.findall(t)
        if not pares or len({g for _s, g in pares}) / len(pares) < 0.5:
            continue
        out.append(d)
    return out


def por_corrida(d, real, prior, K):
    """(agreement of the emitted sign, agreement of the prior) over the genes of this run."""
    vistos, pares = set(), []
    for s, g in TOKEN.findall(d['salida']):
        g = g.upper()
        if g in vistos:
            continue
        vistos.add(g)
        pares.append((s, g))
        if K and len(pares) >= K:
            break
    comunes = [(s, g) for s, g in pares if real.get(g) and prior.get(g)]
    if len(comunes) < 20:
        return None
    e = statistics.mean([(s == '+') == (real[g] > 0) for s, g in comunes])
    p = statistics.mean([(prior[g] > 0) == (real[g] > 0) for s, g in comunes])
    return 100 * e, 100 * p, len(comunes)


def binomial(k, n, p=0.5):
    return float(min(1.0, 2 * sum(math.comb(n, i) * p**i * (1 - p)**(n - i) for i in range(k, n + 1))))


def informe(nombre, ds, real, prior, K):
    filas = [por_corrida(d, real, prior, K) for d in ds]
    filas = [f for f in filas if f]
    if len(filas) < 3:
        print(f'{nombre}: {len(filas)} usable runs'); return None
    e = np.array([f[0] for f in filas])
    p = np.array([f[1] for f in filas])
    dif = e - p
    mas = int((dif > 0).sum()); men = int((dif < 0).sum())
    rng = np.random.default_rng(0)
    bs = np.array([dif[rng.integers(0, len(dif), len(dif))].mean() for _ in range(10000)])
    lo, hi = np.percentile(bs, [2.5, 97.5])
    print(f'{nombre}  ({len(filas)} runs, first {K or "all"} genes, '
          f'median {statistics.median([f[2] for f in filas]):.0f} genes per run)')
    print(f'   emitted {e.mean():5.1f} %   prior {p.mean():5.1f} %   difference '
          f'{dif.mean():+5.2f} pt  [95 % {lo:+.2f}, {hi:+.2f}]')
    print(f'   the emitted sign wins in {mas} of {mas + men} runs  (sign p='
          f'{binomial(max(mas, men), mas + men):.3g})')
    return {"corridas": len(filas), "emitido": float(e.mean()), "prior": float(p.mean()),
            "diferencia": float(dif.mean()), "ic95": [float(lo), float(hi)],
            "gana_emitido": mas, "pares": mas + men,
            "p_signo": binomial(max(mas, men), mas + men)}


def main():
    real = vector(REAL_PATH)
    if not os.path.exists(PRIOR_PATH):
        print(f'{PRIOR_PATH} is not here: this script needs the local model folder')
        return 1
    prior = vector(PRIOR_PATH)
    lotes = [
        ('B1 bf16, wrapper, k562', runs('results/identity/r_*.json',
                                        lambda d: d.get('condicion') == 'cell_swapped')),
        ('B2 4-bit, no wrapper', runs('results/k562_v2_112/run_*.json')),
        ('B3 4-bit, wrapper, knockdowns', runs('results/globin_gold_64/**/*.json')),
    ]
    salida = {}
    for K in (K_CABEZA, None):
        print(f'=== Run as the unit (first {K or "all"} genes of each run) ===')
        for nombre, ds in lotes:
            r = informe(nombre, ds, real, prior, K)
            if r:
                salida[f'{nombre} | K={K}'] = r
        print()

    print('=== Split by whether the run closed on its own (ceiling reconstructed from tokens) ===')
    for nombre, ds in lotes:
        cerr = [d for d in ds if cerro_sola(d)]
        cort = [d for d in ds if cerro_sola(d) is False]
        print(f'{nombre}: closed on its own {len(cerr)} of {len(ds)}')
        for etq, sub in (('   closed', cerr), ('   truncated', cort)):
            if len(sub) >= 3:
                r = informe(etq, sub, real, prior, K_CABEZA)
                if r:
                    salida[f'{nombre} | {etq.strip()}'] = r
        print()

    os.makedirs('results', exist_ok=True)
    json.dump(salida, open('results/sign_unit_is_the_run.json', 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('-> results/sign_unit_is_the_run.json')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
