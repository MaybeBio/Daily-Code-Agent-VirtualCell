#!/usr/bin/env python
"""Does Norman's CRISPRa raise its own target gene?

Preregistration in `preregistrations/control-activation-target.md` (06/12/2026, 04:40). The criterion is
set against the random control that this same script computes, not against an invented threshold.

Usage:  python -I scripts/control_activation_target.py [h5ad_path]
"""
import json, os, sys
import numpy as np
from math import comb

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import brain_decoder as dc

RUTA = sys.argv[1] if len(sys.argv) > 1 else \
    "third_party_data/scperturb_tian/NormanWeissman2019_filtered.h5ad"


def binom2(k, n, p=0.5):
    return float(min(1.0, 2 * sum(comb(n, i) * p**i * (1-p)**(n-i) for i in range(k, n + 1))))


def main():
    grupos, genes, M, n, _ = dc.medias_por_grupo(RUTA, "perturbation", True)
    ic = int(np.where(grupos == "control")[0][0])
    pos = {g: i for i, g in enumerate(genes)}
    ctrl = M[ic]
    rng = np.random.default_rng(0)
    # expressed genes: those that are not zero in the control
    expr = np.where(ctrl > 0)[0]
    print(f"{len(grupos)} grupos | {len(genes)} genes | control = fila {ic} ({n[ic]} celulas)")
    print(f"genes expressed in the control: {len(expr)}")

    pd_, pa_, sub = [], [], 0
    sin_diana = []
    for i, g in enumerate(grupos):
        if i == ic:
            continue
        dianas = [d for d in str(g).split("_") if d in pos]
        if not dianas:
            sin_diana.append(g)
            continue
        d = M[i] - ctrl
        orden = np.argsort(d[expr])
        rango = np.empty(len(expr)); rango[orden] = np.arange(len(expr))
        rango = rango / (len(expr) - 1)
        rpos = {int(expr[k]): float(rango[k]) for k in range(len(expr))}
        for dn in dianas:
            j = pos[dn]
            if j not in rpos:
                continue
            pd_.append(rpos[j])
            if d[j] > 0:
                sub += 1
            al = int(rng.choice(expr))
            pa_.append(rpos[al])
    pd_ = np.array(pd_); pa_ = np.array(pa_)
    print(f"perturbations with no recognisable target: {len(sin_diana)}"
          + (" -> " + ", ".join(map(str, sin_diana[:6])) if sin_diana else ""))
    print()
    print(f"dianas medidas: {len(pd_)}")
    print(f"  TARGET percentile         median {np.median(pd_):.3f}  mean {pd_.mean():.3f}")
    print(f"  RANDOM gene percentile    median {np.median(pa_):.3f}  mean {pa_.mean():.3f}")
    gana = int((pd_ > pa_).sum()); emp = int((pd_ == pa_).sum())
    nn = len(pd_) - emp
    print(f"  the target ranks higher than the random gene in {gana}/{nn}  "
          f"(signo p={binom2(max(gana, nn-gana), nn):.3g})")
    print(f"  targets that GO UP (delta>0): {sub}/{len(pd_)} = {100*sub/len(pd_):.1f} %")
    print()
    cumple = (binom2(max(gana, nn-gana), nn) < 0.05) and (np.median(pd_) > np.median(pa_))
    print("PREREGISTERED CRITERION: " + ("MET" if cumple else "NOT MET"))
    print(f"  (percentile of the target above chance, median {np.median(pd_):.3f} "
          f"vs {np.median(pa_):.3f}, signo p={binom2(max(gana, nn-gana), nn):.3g})")
    # the 10 targets that go up the most and the 10 that go up the least, to look at
    idx = np.argsort(pd_)
    print()
    print("just in case, the 5 worst-placed targets (lowest percentile):")
    todo = []
    k = 0
    for i, g in enumerate(grupos):
        if i == ic: continue
        for dn in [d for d in str(g).split("_") if d in pos]:
            if k < len(pd_):
                todo.append((pd_[k], g, dn)); k += 1
    todo.sort()
    for p_, g, dn in todo[:5]:
        print(f"   {g:22s} diana {dn:10s} percentil {p_:.3f}")
    print("and the 5 best:")
    for p_, g, dn in todo[-5:]:
        print(f"   {g:22s} diana {dn:10s} percentil {p_:.3f}")
    json.dump({"n": len(pd_), "mediana_diana": float(np.median(pd_)),
               "mediana_azar": float(np.median(pa_)), "gana_diana": gana, "n_pares": nn,
               "suben": sub, "criterio": bool(cumple)},
              open("results/control_activation_target_norman.json", "w"), indent=1)
    print("\n-> results/control_activation_target_norman.json")


if __name__ == "__main__":
    main()
