#!/usr/bin/env python
"""The confounder that the ceiling preregistration left open: sequencing depth.

`preregistrations/reproducibility-ceiling.md` says it in its limitations: "a low r_esp may be
a lack of sequencing depth, not an absence of biology". The report compared neurons
(r_esp +0.002) with K562 (+0.819) without putting the depth figure next to it. This puts it there.

If the neurons had been sequenced much more shallowly, the difference would be the
protocol's and not the biology's, and the ceiling headline falls.

Usage:  python -I scripts/control_ceiling_depth.py [h5ad_1] [h5ad_2] ...
"""
import json, os, sys
import numpy as np
import h5py

POR_DEFECTO = ["third_party_data/scperturb_tian/TianKampmann2021_CRISPRi.h5ad",
               "third_party_data/scperturb_tian/NormanWeissman2019_filtered.h5ad"]


def main():
    rutas = sys.argv[1:] or POR_DEFECTO
    filas = []
    for r in rutas:
        if not os.path.exists(r):
            print(f"not there: {r}")
            continue
        with h5py.File(r, "r") as f:
            nc = np.asarray(f["obs"]["ncounts"][:], dtype=np.float64)
            ng = (np.asarray(f["obs"]["ngenes"][:], dtype=np.float64)
                  if "ngenes" in f["obs"] else None)
        filas.append((os.path.basename(r), len(nc), np.median(nc),
                      np.percentile(nc, 10), np.percentile(nc, 90),
                      np.median(ng) if ng is not None else float("nan")))
    if len(filas) < 2:
        print("two datasets are needed to compare")
        return 1
    print(f"{'conjunto':34s} {'celulas':>8s} {'cuentas/cel':>12s} {'p10':>8s} {'p90':>8s} "
          f"{'genes det.':>11s}")
    print("-" * 88)
    for n, c, m, p10, p90, g in filas:
        print(f"{n[:34]:34s} {c:8d} {m:12.0f} {p10:8.0f} {p90:8.0f} {g:11.0f}")
    razon = max(f[2] for f in filas) / min(f[2] for f in filas)
    os.makedirs("results", exist_ok=True)
    with open("results/control_ceiling_depth.json", "w", encoding="utf-8") as fh:
        json.dump({"razon": razon, "pasa": bool(razon < 1.5),
                   "conjuntos": [{"fichero": n, "celulas": int(c),
                                  "cuentas_mediana": m, "p10": p10, "p90": p90,
                                  "genes_detectados_mediana": g}
                                 for n, c, m, p10, p90, g in filas]},
                  fh, indent=1, ensure_ascii=False)
    print(f"\ndepth ratio between the deepest and the shallowest: {razon:.2f}x")
    if razon < 1.5:
        print("VERDICT: PASSES. Depth does not explain the reproducibility difference;\n"
              "the confounder that the preregistration left open is closed.")
    else:
        print("VERDICT: FAILS. The depth has to be matched (subsample counts) before\n"
              "comparing the r_esp of the two datasets.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
