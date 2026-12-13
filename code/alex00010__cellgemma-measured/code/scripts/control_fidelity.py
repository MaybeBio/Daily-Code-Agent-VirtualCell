"""WHAT DOES A COSINE OF 0.96 BETWEEN TWO CELLGEMMA PREDICTIONS REALLY MEASURE?

THE PROBLEM
-----------
`TheMemeticist/cellgemma-open-repurposing` ranks 12,136 drugs with CellGemma and validates the
screen with a "chemical fidelity" control: the drug name is replaced by
`Compound_X` and it is checked that the cosine of the whole-transcriptome prediction against
that of the named drug is **0.96-0.999**. They interpret it as "the predictions reflect the real
chemical structure and not memorization of the name".

That control does not distinguish the two possible explanations:

  (a) the model reads the structure, so removing the name changes nothing;
  (b) the model output **barely moves with the compound**, so nothing changes
      when the name is removed, but it would not change either when putting in another drug.

To separate them the missing contrast is needed: the cosine between **different compounds**.
If two pharmacologically opposite drugs give the same cosine as the
named/anonymized pair, the 0.96 does not prove chemical fidelity: it is the model's floor.

Here, over the already saved A549 (`tahoe`) generations, we measure the cosine and the Spearman
of the reconstructed prediction (stage 1 + stage 2 decoder, as in the screen) in
three contrasts:

  - **replicate against replicate of the SAME compound** (the ceiling: only sampling noise),
  - **17-AAG against 17-AAG** and **DMSO against DMSO** separately,
  - **DMSO (vehicle) against 17-AAG** (potent HSP90 inhibitor): the contrast that matters.

Three vectors are given, because the conclusion changes depending on which one is looked at:
  `pred`   = baseline + residual        (what is compared in a "whole transcriptome" cosine)
  `delta`  = pred - ctrl            (the change against the control, which is what was screened)
  `residuo`= pred - baseline     (only what the model adds over the dataset prior)

It does not spend the language model: only the decoder (a small MLP) over already generated text.

Usage:
    .venv\\Scripts\\python scripts/control_fidelity.py results/<files>.json
"""
import argparse
import json
from itertools import combinations
from pathlib import Path

import numpy as np

import try_model


def rankdata(a):
    a = np.asarray(a, float)
    o = a.argsort()
    r = np.empty(len(a))
    r[o] = np.arange(1, len(a) + 1)
    _, inv, cts = np.unique(a, return_inverse=True, return_counts=True)
    s = np.zeros(len(cts))
    np.add.at(s, inv, r)
    return (s / cts)[inv]


def spear(x, y):
    rx, ry = rankdata(x), rankdata(y)
    rx -= rx.mean()
    ry -= ry.mean()
    d = np.sqrt((rx @ rx) * (ry @ ry))
    return float(rx @ ry / d) if d > 0 else float("nan")


def cos(x, y):
    n = np.linalg.norm(x) * np.linalg.norm(y)
    return float(x @ y / n) if n > 0 else float("nan")


def resumen(nombre, pares, vectores, clave):
    vals_c = [cos(vectores[i][clave], vectores[j][clave]) for i, j in pares]
    vals_s = [spear(vectores[i][clave], vectores[j][clave]) for i, j in pares]
    if not vals_c:
        return
    print(f"   {nombre:38s} n={len(pares):3d}  cosine {np.mean(vals_c):.4f} "
          f"[{min(vals_c):.4f}-{max(vals_c):.4f}]   Spearman {np.mean(vals_s):+.3f}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ficheros", nargs="+")
    ap.add_argument("--dataset", default="tahoe")
    ap.add_argument("--cell", type=int, default=0)
    a = ap.parse_args()

    corridas = []
    for f in a.ficheros:
        j = json.load(open(f, encoding="utf-8"))
        cs = j if isinstance(j, list) else j.get("corridas", [])
        corridas += [c for c in cs if "salida" in c]
    if len(corridas) < 2:
        raise SystemExit("at least 2 generations are needed")

    controles = try_model.leer_json("controls_sample.json")
    dec, md = try_model.cargar_decoder(a.dataset)
    genes, ctrl, basal = try_model.celula_control(controles, a.dataset, a.cell, md)

    V = []
    for c in corridas:
        pred, delta, up, down = try_model.reconstruir(c["salida"], genes, ctrl, basal, dec)
        V.append({"comp": c.get("compuesto", "?"), "pred": pred, "delta": delta,
                  "residuo": pred - basal, "n": len(up) + len(down)})

    comps = sorted({v["comp"] for v in V})
    print(f"\n{'='*98}")
    print(f"CONTROL DE FIDELIDAD QUÍMICA — {a.dataset}/{controles[a.dataset]['cell_line']}, "
          f"cell {a.cell}, {len(V)} generations")
    for cp in comps:
        ns = [v['n'] for v in V if v['comp'] == cp]
        print(f"   {cp}: {len(ns)} runs, {min(ns)}-{max(ns)} genes in the list")

    mismo = [(i, j) for i, j in combinations(range(len(V)), 2) if V[i]["comp"] == V[j]["comp"]]
    distinto = [(i, j) for i, j in combinations(range(len(V)), 2) if V[i]["comp"] != V[j]["comp"]]

    for clave, etq in (("pred", "pred = baseline + residual  (the 'whole transcriptome')"),
                       ("delta", "delta = pred - ctrl      (the change that was screened)"),
                       ("residuo", "residuo = pred - baseline   (only what the model adds)")):
        print(f"\n{etq}")
        for cp in comps:
            p = [(i, j) for i, j in mismo if V[i]["comp"] == cp]
            resumen(f"replicates of the same compound ({cp})", p, V, clave)
        resumen("BETWEEN DIFFERENT COMPOUNDS", distinto, V, clave)

    print(f"\nREADING: if the cosine between different compounds is already in the range the repo")
    print(f"presents as proof of chemical fidelity (0.96-0.999), that control does not establish")
    print(f"that the prediction depends on the structure: any pair of drugs would give the same.")
    print()


if __name__ == "__main__":
    main()
