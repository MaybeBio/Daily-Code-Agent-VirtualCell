#!/usr/bin/env python
"""Is the neural percentile of the brain vector just that those genes are highly expressed?

Check done AFTER seeing the 79,5 and labeled as post hoc. The measure in
`decoder_coverage.percentil()` uses |mean_delta_global|, and in log1p a highly expressed gene
necessarily has larger absolute deviations. The neural markers are the MOST
expressed genes of a neuron, so the 79,5 might say nothing about perturbations.

This affects the positive controls of the original report EQUALLY (the erythroid genes are the
most expressed genes of K562), so if the confounder is large, it is large for the whole table.

Three measures:
  1. Percentile of the markers in the control EXPRESSION (if it is ~equal to that of |delta|, the
     measure is reading expression).
  2. Spearman between |delta| and expression over all genes.
  3. Percentile of |delta| within genes of SIMILAR expression (expression deciles), which is
     the version of the measure with the confounder controlled. Null = 50.

Usage:  python -I scripts/brain_deflation.py [ruta_h5ad]
"""
import json, os, sys
import numpy as np
import h5py

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import decoder_coverage as cob
import brain_decoder as dc


def spearman(a, b):
    ra = np.argsort(np.argsort(a)).astype(np.float64)
    rb = np.argsort(np.argsort(b)).astype(np.float64)
    ra -= ra.mean(); rb -= rb.mean()
    return float((ra @ rb) / np.sqrt((ra @ ra) * (rb @ rb)))


def pct_en(v, valores):
    s = np.sort(v)
    return {g: float(np.searchsorted(s, x) / len(s) * 100) for g, x in valores.items()}


def main():
    ruta = sys.argv[1] if len(sys.argv) > 1 else \
        "third_party_data/scperturb_tian/TianKampmann2021_CRISPRi.h5ad"
    grupos, genes, M, n, _ = dc.medias_por_grupo(ruta, "perturbation", True)
    ic = int(np.where(grupos == "control")[0][0])
    expr = M[ic]
    delta = np.abs(np.delete(M - M[ic], ic, axis=0).mean(axis=0))
    with h5py.File(ruta, "r") as f:
        ncells = np.asarray(f["var"]["ncells"][:], dtype=np.float64)
    ok = ncells > 0.001 * int(n.sum())
    genes, expr, delta = genes[ok], expr[ok], delta[ok]
    pos = {g: i for i, g in enumerate(genes)}
    marc = [g for g in cob.MARCADORES if g in pos]
    eri = [g for g in cob.CONTROLES["k562"][0] if g in pos]
    print(f"{len(genes)} genes · {len(marc)}/{len(cob.MARCADORES)} marcadores neurales\n")

    p_d = pct_en(delta, {g: delta[pos[g]] for g in marc})
    p_e = pct_en(expr, {g: expr[pos[g]] for g in marc})
    print("1) EXPRESSION versus |DELTA|, marker by marker (percentiles)")
    print(f"   {'gen':10s} {'|delta|':>8s} {'expresion':>10s}")
    for g in marc:
        print(f"   {g:10s} {p_d[g]:8.1f} {p_e[g]:10.1f}")
    print(f"   median     {np.median(list(p_d.values())):8.1f} "
          f"{np.median(list(p_e.values())):10.1f}")

    print(f"\n2) SPEARMAN |delta| vs expression over the {len(genes)} genes: "
          f"{spearman(delta, expr):+.3f}")

    # 3) percentile of |delta| within the expression decile of each gene
    bordes = np.quantile(expr, np.linspace(0, 1, 11))
    dec = np.clip(np.searchsorted(bordes, expr, side="right") - 1, 0, 9)
    def pct_condicional(lista):
        out = {}
        for g in lista:
            i = pos[g]
            misma = delta[dec == dec[i]]
            out[g] = float(np.searchsorted(np.sort(misma), delta[i]) / len(misma) * 100)
        return out
    pc_m, pc_e = pct_condicional(marc), pct_condicional(eri)
    print("\n3) PERCENTILE OF |delta| WITHIN THE EXPRESSION DECILE (confounder controlled, null 50)")
    print("   " + " ".join(f"{g}={v:.0f}" for g, v in pc_m.items()))
    print(f"   neural markers: median {np.median(list(pc_m.values())):.1f}")
    print(f"   k562 erythroid ones (negative control here): "
          f"median {np.median(list(pc_e.values())):.1f}  ({len(eri)} genes)")
    json.dump({"percentil_delta": p_d, "percentil_expresion": p_e,
               "spearman_delta_expresion": spearman(delta, expr),
               "percentil_condicional_neural": pc_m,
               "percentil_condicional_eritroide": pc_e,
               "mediana_condicional_neural": float(np.median(list(pc_m.values()))),
               "mediana_condicional_eritroide": float(np.median(list(pc_e.values())))},
              open("results/brain_deflation.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print("\n-> results/brain_deflation.json")


if __name__ == "__main__":
    main()
