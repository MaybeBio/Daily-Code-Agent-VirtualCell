#!/usr/bin/env python
"""The discordant positive: is it just that the model names what it reads in the prompt?

Check PREREGISTERED on 06/12/2026 at 02:55, written before doing it, in
`findings/discordant-genes-result.md`.

THE PROBLEM. The test of `control_discordant_v2.py` came out positive: the model names the A genes
(highly expressed in your cell, small mean change) 2.72 points more than the B ones (lowly expressed, large
mean change). But the prompt carries precisely the 1,000 MOST EXPRESSED genes, so
part of the effect may be trivial: it names what it has written in front of it.

THE CHECK. The test is repeated removing from A the genes that ARE in the prompt window.
B does not need touching: by construction (lower expression quartile) no B gene is in the
window, and that is checked here too. If the effect holds among the genes the model
did NOT have in front of it, it is not just the window.

CRITERION written before: *if among the genes OUTSIDE the window the A-B difference is still
positive with sign p < 0.05, the effect is not just the window. If it goes to zero outside the
window, the effect is the window and it has to be said that way.*

THE WINDOW. The prompt carries TWO lists of 1,000: `Source` (the 1,000 most expressed of the control)
and `Mean Global prediction` (the 1,000 highest of max(0, ctrl + mean_delta)). What the model
has in front of it is the UNION, and that is the window that is used. The result with only
`Source` is also given, in case someone reads it another way.

WHAT THIS CHECK CANNOT DECIDE, and it has to be said: a gene highly expressed in K562 is usually
a gene highly expressed in general (ribosomes, housekeeping). If the effect survives outside the
window, it may be that the model reads your cell OR that it knows from its training that those genes
tend to be high. What separates the two is changing the baseline cell leaving the compound,
which is the `cell_swapped` condition of the identity study (bf16), still running.

Usage:  python -I scripts/discordant_window.py [runs_folder] [model]
"""
import json, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I removes the script dir
import control_discordant_v2 as cd

VENTANA = 1000


def ventana_del_prompt(modelo="model", ds="k562", k=VENTANA):
    """(Source only, union of Source and Mean) just as the notebook builds them."""
    c = json.load(open(os.path.join(modelo, "controls_sample.json"), encoding="utf-8"))[ds]
    mdg = {kk.upper(): float(v) for kk, v in
           json.load(open(os.path.join(modelo, "decoders", ds, "mean_delta_global.json"),
                          encoding="utf-8")).items()}
    genes = [g.upper() for g in c["genes"]]
    ctrl = np.array(c["cells"][0]["expression"], dtype=np.float64)
    basal = np.maximum(0.0, ctrl + np.array([mdg.get(g, 0.0) for g in genes]))
    top = lambda v: {genes[i] for i in np.argsort(v)[::-1] if v[i] > 0}.__class__(
        genes[i] for i in [j for j in np.argsort(v)[::-1] if v[j] > 0][:k])
    src = top(ctrl)
    mean = top(basal)
    return src, src | mean


def main():
    carpeta = sys.argv[1] if len(sys.argv) > 1 else "results/k562_v2_112"
    modelo = sys.argv[2] if len(sys.argv) > 2 else "model"
    src, union = ventana_del_prompt(modelo)
    A, B = cd.A, cd.B
    print(f"genes A {len(A)} · genes B {len(B)} · ventana Source {len(src)} · "
          f"union Source+Mean {len(union)}")
    for etq, vent in (("union Source+Mean", union), ("Source only", src)):
        a_d = [g for g in A if g in vent]
        a_f = [g for g in A if g not in vent]
        b_d = [g for g in B if g in vent]
        print(f"  {etq:20s}  A inside {len(a_d):4d} / outside {len(a_f):4d}   "
              f"B inside {len(b_d):4d} / outside {len(B)-len(b_d):4d}")
    print()
    print("B has not a single gene in the window: it is the LOWER quartile of expression, and the window")
    print("is the 1,000 highest. That is why the 'inside' comparison does not exist and the criterion's one")
    print("is the outside one: A-outside against whole B.")
    print()

    R = cd.carga([carpeta])
    us = [r for r in R if cd.usable(r)]  # degenerada = repite genes (06/12)
    print(f"{len(R)} runs | usable {len(us)}")
    print()
    print("THE RUN AS THE UNIT (cutoff 0.75), with the Source+Mean union as the window:")
    guarda = (cd.A, cd.B)
    try:
        cd.A, cd.B = guarda[0], guarda[1]
        cd.prueba("whole A against B (the earlier test)", us)
        cd.A = [g for g in guarda[0] if g not in union]
        cd.prueba("A ONLY OUTSIDE the window", us)
        cd.A = [g for g in guarda[0] if g in union]
        cd.prueba("A ONLY INSIDE the window", us)
        cd.A = [g for g in guarda[0] if g not in src]
        cd.prueba("A outside Source (without the Mean list)", us)
    finally:
        cd.A, cd.B = guarda

    # how much being in the window adds, without going through B: named fraction of A-inside minus
    # named fraction of A-outside, with the run as the unit
    a_d = [g for g in A if g in union]
    a_f = [g for g in A if g not in union]
    difs = []
    for r in us:
        vis = {g.upper() for _s, g in cd.TOKEN_RE.findall(r["salida"])}
        difs.append(sum(1 for g in a_d if g in vis) / len(a_d)
                    - sum(1 for g in a_f if g in vis) / len(a_f))
    mas = sum(d > 0 for d in difs)
    print()
    print(f"HOW MUCH BEING IN THE WINDOW WEIGHS (A inside minus A outside, same unit):")
    print(f"  mean {100*np.mean(difs):+.2f} pt | median {100*np.median(difs):+.2f} | "
          f"in favor of 'inside' in {mas}/{len(difs)} runs")
    json.dump({"ventana": VENTANA, "A": len(A), "B": len(B),
               "A_dentro": len(a_d), "A_fuera": len(a_f),
               "B_dentro": sum(1 for g in B if g in union),
               "peso_ventana_pt": float(100 * np.mean(difs)),
               "peso_ventana_a_favor": f"{mas}/{len(difs)}"},
              open("results/discordant_window.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print("\n-> results/discordant_window.json")


if __name__ == "__main__":
    main()
