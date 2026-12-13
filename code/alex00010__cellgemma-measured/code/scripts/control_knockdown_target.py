#!/usr/bin/env python
"""Is the data fine or is it dead? Does CRISPRi lower its own target gene?

`mean_change_ceiling.py` gave a median r_tot of +0.002: the transcriptomic response of ONE
perturbation is not reproduced between two halves of its own cells. That admits two opposite
readings and they have to be separated before counting anything:

  (a) the data is no good / the experiment did not work;
  (b) the experiment DID work, but the real change affects few genes and at this depth
      it stays below the noise when looking at the whole transcriptome.

The arbiter is the TARGET GENE: a CRISPRi has to lower the gene it silences. If it goes down, the data
is alive and the reading is (b). If it does not, it is (a) and everything else is moot.

In this dataset the perturbation label IS the target gene symbol (ADAM10, NTRK2...),
so the check is direct.

CONTROL OF THE CONTROL: the same statistic with a random gene instead of the target.

Usage:  python -I scripts/control_knockdown_target.py [h5ad_path]
"""
import json, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import brain_decoder as dc

RUTA = sys.argv[1] if len(sys.argv) > 1 else \
    "third_party_data/scperturb_tian/TianKampmann2021_CRISPRi.h5ad"


def binomial_cola(k, n, p=0.5):
    from math import comb
    return float(min(1.0, 2 * sum(comb(n, i) * p**i * (1-p)**(n-i) for i in range(k, n + 1))))


def main():
    grupos, genes, M, n, _ = dc.medias_por_grupo(RUTA, "perturbation", True)
    ic = int(np.where(grupos == "control")[0][0])
    pos = {g: i for i, g in enumerate(genes)}
    D = M - M[ic]
    rng = np.random.default_rng(0)

    filas, sin = [], []
    for i, g in enumerate(grupos):
        if i == ic:
            continue
        if g.upper() not in pos:
            sin.append(g)
            continue
        j = pos[g.upper()]
        d = D[i]
        # percentile of the target's delta among the genes EXPRESSED in the control
        vivos = M[ic] > 0
        orden = np.sort(d[vivos])
        pct = float(np.searchsorted(orden, d[j]) / len(orden) * 100)
        az = int(rng.integers(0, len(genes)))
        filas.append({"gen": g, "delta": float(d[j]), "pct": pct, "basal": float(M[ic][j]),
                      "n": int(n[i]), "delta_azar": float(d[az]),
                      "pct_azar": float(np.searchsorted(orden, d[az]) / len(orden) * 100)})

    print(f"{len(filas)} perturbations with their target gene annotated "
          f"({len(sin)} without: {', '.join(sin[:6])}{'...' if len(sin) > 6 else ''})\n")
    dd = np.array([f["delta"] for f in filas])
    pp = np.array([f["pct"] for f in filas])
    ba = np.array([f["basal"] for f in filas])
    da = np.array([f["delta_azar"] for f in filas])
    pa = np.array([f["pct_azar"] for f in filas])
    expr = ba > 0

    k = int((dd < 0).sum())
    print("=== DOES THE TARGET GENE GO DOWN? ===")
    print(f"  target delta < 0 in {k}/{len(dd)}  (sign p={binomial_cola(k, len(dd)):.3g})")
    print(f"  median target delta  {np.median(dd):+.4f}   median percentile {np.median(pp):.1f}")
    print(f"  CONTROL: random gene       {np.median(da):+.4f}   median percentile {np.median(pa):.1f}"
          f"   (<0 en {int((da<0).sum())}/{len(da)})")
    print(f"\n  only the targets EXPRESSED in the control (basal > 0): {int(expr.sum())}")
    if expr.sum():
        k2 = int((dd[expr] < 0).sum())
        print(f"    goes down in {k2}/{int(expr.sum())} (sign p={binomial_cola(k2, int(expr.sum())):.3g})"
              f" · delta mediano {np.median(dd[expr]):+.4f} · percentil mediano {np.median(pp[expr]):.1f}")
    print(f"\n  targets NOT expressed in the control: {int((~expr).sum())} "
          f"(you cannot lower what is not there)")

    print("\n=== The 12 that go down the most, and the 6 that go up the most (among the expressed) ===")
    fe = [f for f in filas if f["basal"] > 0]
    fe.sort(key=lambda f: f["delta"])
    for f in fe[:12]:
        print(f"  {f['gen']:12s} delta {f['delta']:+.3f}  basal {f['basal']:.3f}  "
              f"pct {f['pct']:5.1f}  n={f['n']}")
    print("  ...")
    for f in fe[-6:]:
        print(f"  {f['gen']:12s} delta {f['delta']:+.3f}  basal {f['basal']:.3f}  "
              f"pct {f['pct']:5.1f}  n={f['n']}")

    json.dump({"n": len(filas), "baja_en": f"{k}/{len(dd)}",
               "signo_p": binomial_cola(k, len(dd)),
               "delta_mediano": float(np.median(dd)),
               "percentil_mediano": float(np.median(pp)),
               "control_azar_delta_mediano": float(np.median(da)),
               "control_azar_percentil_mediano": float(np.median(pa)),
               "expresadas": int(expr.sum()), "filas": filas},
              open("results/control_knockdown_target.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print("\n-> results/control_knockdown_target.json")


if __name__ == "__main__":
    main()
