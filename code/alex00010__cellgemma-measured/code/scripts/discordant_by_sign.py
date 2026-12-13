#!/usr/bin/env python
"""The discordant genes test, separating the genes that the model marks "+" from the "-",
and comparing the badly invoked batch (4-bit, without the turn wrapper) with the well invoked one
(bf16, with the wrapper).

EXPLORATORY (06/12/2026, 05:13): decided after seeing the preregistered result of
`analysis_cell_swapped.py`. It served to REFUTE my own explanation of a minute ago
("the sign change is that one batch only names ups"). See
`findings/the-prompt-without-the-wrapper.md`.

It also checks that the degeneracy filter is not the culprit: with the old filter
(alternation), with the good one (repeats genes) or without a filter, the 4-bit batch gives the same.

Usage:  .venv/Scripts/python.exe -I scripts/discordant_by_sign.py
"""
import sys, os, json, glob, statistics as st
from math import comb

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import control_discordant_v2 as cd
import analysis_cell_swapped as ac

P, comun, info, altos = ac.perfiles()


def signo(v):
    v = [x for x in v if x != 0]; n = len(v); k = sum(1 for x in v if x > 0)
    if not n:
        return 0, 0, 1.0
    return k, n, min(1.0, 2 * sum(comb(n, i) for i in range(min(k, n - k) + 1)) / 2 ** n)


def ab(genes, cel):
    A, B = P[cel]
    return 100.0 * len(genes & A) / len(A) - 100.0 * len(genes & B) / len(B)


def distintos(txt):
    g = [x.upper() for _s, x in cd.TOKEN_RE.findall(txt)]
    return len(set(g)) / len(g) if g else 0.0


def bf16_por_signo():
    for cond, cel in (("cell_swapped", "k562"), ("normal", "tahoe")):
        todo, sube, baja = [], [], []
        for f in sorted(glob.glob("results/identity/r_*.json")):
            d = json.load(open(f, encoding="utf-8"))
            if d.get("condicion") != cond or not d.get("salida"):
                continue
            t = cd.TOKEN_RE.findall(d["salida"])
            g_t = {x.upper() for _s, x in t} & comun
            if len(g_t) < ac.MIN_GENES:
                continue
            todo.append(ab(g_t, cel))
            sube.append(ab({x.upper() for s, x in t if s == "+"} & comun, cel))
            baja.append(ab({x.upper() for s, x in t if s == "-"} & comun, cel))
        print(f"=== bf16 {cond} (cell {cel}, {len(todo)} runs, WITH wrapper) ===")
        for et, v in (("all genes", todo), ('only the "+"', sube), ('only the "-"', baja)):
            k, n, p = signo(v)
            print(f"  {et:20s} A-B mean {st.mean(v):+6.2f} pt  median {st.median(v):+6.2f}"
                  f"  A>B {k}/{n}  p={p:.3g}")
        print()


def cuatro_bits_por_filtro():
    R = [r for r in cd.carga(["results/k562_v2_112"]) if r.get("salida")]
    casos = {
        "OLD filter (alternation<0.95)": [r for r in R if r.get("alternancia", 0) < 0.95],
        "GOOD filter (>=50 % distinct)": [r for r in R if distintos(r["salida"]) >= 0.5],
        "no filter": R,
    }
    print("=== 4-bit k562 (WITHOUT the wrapper; it only has '+' genes) ===")
    for k, v in casos.items():
        d = []
        for r in v:
            g = {x.upper() for _s, x in cd.TOKEN_RE.findall(r["salida"])} & comun
            if len(g) >= ac.MIN_GENES:
                d.append(ab(g, "k562"))
        kk, nn, p = signo(d)
        print(f"  {k:34s} runs {len(v):3d}  A-B mean {st.mean(d):+6.2f} pt"
              f"  A>B {kk}/{nn}  p={p:.3g}")
    print()


if __name__ == "__main__":
    bf16_por_signo()
    cuatro_bits_por_filtro()
    print("Reading: restricted to the ups, the well invoked batch gives -4.35 and the badly invoked one")
    print("+3.56. The contradiction is not 'one names downs and the other does not'.")
