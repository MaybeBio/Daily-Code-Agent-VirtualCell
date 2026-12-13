#!/usr/bin/env python
"""Does the sign the model emits match the real change measured in K562?

Analysis PREREGISTERED in `preregistrations/emitted-sign-vs-real.md` (06/12, 04:22).
It is run only once.

Everything measured so far compares the model with itself. This compares it with REAL DATA from
K562 (NormanWeissman2019, 111,445 cells, rebuilt with our pipeline and validated against the
model's `norman` with rho +0.935).

Usage:  python -I scripts/emitted_sign_vs_real.py [runs_folder] [model_folder]
"""
import json, os, sys
from math import lgamma, exp, log
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import control_discordant_v2 as cd

CARPETA = sys.argv[1] if len(sys.argv) > 1 else "results/k562_v2_112"
MODELO = sys.argv[2] if len(sys.argv) > 2 else "model"
MIN_CORRIDAS = 10


def cola(k, n, p):
    """Binomial tail in logarithms: with large n, comb(n,i)*p**i overflows the float."""
    lb = lambda i: lgamma(n + 1) - lgamma(i + 1) - lgamma(n - i + 1)
    return float(min(1.0, sum(exp(lb(i) + i * log(p) + (n - i) * log(1 - p))
                              for i in range(k, n + 1))))


def carga_vec(ruta):
    return {k.upper(): float(v) for k, v in json.load(open(ruta, encoding="utf-8")).items()}


def main():
    R = cd.carga([CARPETA])
    # degenerate = REPEATS genes (< 50 % distinct). Fixed on 06/12: the filter of
    # alternation that was here threw out the well-formed runs (see findings/
    # the-prompt-without-the-wrapper.md y findings/sign-no-alternation-filter.txt).
    us = [r for r in R if cd.usable(r)]
    print(f"{len(R)} runs | {len(us)} usable")
    arriba, abajo, vistas = {}, {}, {}
    for r in us:
        s_ = set()
        for s, g in cd.TOKEN_RE.findall(r["salida"]):
            g = g.upper()
            if (g, s) in s_:
                continue
            s_.add((g, s))
            (arriba if s == "+" else abajo)[g] = (arriba if s == "+" else abajo).get(g, 0) + 1
            vistas[g] = vistas.get(g, 0) + 1
    genes = [g for g, n in vistas.items() if n >= MIN_CORRIDAS]
    emit = {g: (arriba.get(g, 0) - abajo.get(g, 0)) / vistas[g] for g in genes}
    print(f"{len(vistas)} genes named | {len(genes)} in >= {MIN_CORRIDAS} runs")
    pos = np.mean([v > 0 for v in emit.values()])
    print(f"of those, the model raises them {100*pos:.1f}% of the time on average\n")

    # our real K562, built from Norman
    real = "results/mean_delta_global_norman_ours.json"
    if not os.path.exists(real):
        print("the real Norman vector is MISSING; it is generated with validate_pipeline_norman.py")
        return
    dianas = [("K562 REAL (Norman, nuestro)", carga_vec(real)),
              ("its own k562 prior (control +)",
               carga_vec(os.path.join(MODELO, "decoders", "k562", "mean_delta_global.json"))),
              ("cerebro (control -)", carga_vec("results/mean_delta_global_brain.json"))]
    print(f"{'contra':34s} {'genes':>6s} {'coincide':>9s} {'esperado':>9s} {'p':>10s}")
    print("-" * 72)
    salida = {}
    for etq, v in dianas:
        g = [x for x in genes if x in v and emit[x] != 0 and v[x] != 0]
        if len(g) < 30:
            print(f"{etq:34s} only {len(g)} genes in common: not measured")
            continue
        a = np.array([emit[x] for x in g]); b = np.array([v[x] for x in g])
        pa, pb = np.mean(a > 0), np.mean(b > 0)
        esp = pa * pb + (1 - pa) * (1 - pb)
        ig = int((np.sign(a) == np.sign(b)).sum())
        p = cola(ig, len(g), esp) if ig / len(g) > esp else cola(len(g) - ig, len(g), 1 - esp)
        print(f"{etq:34s} {len(g):6d} {100*ig/len(g):8.1f}% {100*esp:8.1f}% {p:10.2g}")
        salida[etq] = {"genes": len(g), "coincide": ig / len(g), "esperado": esp, "p": p}
    print()
    print("Reading of the preregistered criterion: if it beats the null against the REAL K562, the")
    print("emitted sign carries the cell's biology; if it only beats it against its own prior, it is its prior.")
    json.dump({"corridas": len(us), "genes": len(genes), "min_corridas": MIN_CORRIDAS,
               "results": salida},
              open("results/emitted_sign_vs_real.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print("\n-> results/emitted_sign_vs_real.json")


if __name__ == "__main__":
    main()
