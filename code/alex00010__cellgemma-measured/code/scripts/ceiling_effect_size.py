#!/usr/bin/env python
"""Is the Tian-vs-Norman ceiling difference just effect size?

`mean_change_ceiling.py` found median split-half `r_tot` = +0.002 in Tian iPSC neurons against
+0.819 in Norman K562, with cell number and depth matched. The obvious hostile reading is that
r_tot is not a property of the data but of the signal-to-noise ratio: CRISPRi in post-mitotic
neurons may simply produce **smaller** responses, and a small true effect gives a low split-half
correlation even in perfect data. If that is what is happening, then "the dataset has no
reproducible specific signal" should be stated as "the responses are small compared with the
noise", which is a weaker claim.

This script measures the effect size directly and matches on it:

  |d_p|  = L2 norm of the pseudobulk response of perturbation p (all its cells, minus control),
           over the same gene filter as the ceiling script (detected in > 0.1 % of cells)
  and then compares median r_tot between the two datasets **inside the same |d_p| band**, plus
  Norman restricted to its weakest perturbations (those that fall in Tian's range).

It also reports the noise scale: the split-half difference norm |d_p^A - d_p^B|, which is what
r_tot divides by. Same seed (0) and same halves as the preregistered script.

Data: scPerturb h5ad (CC BY 4.0), not redistributed. Nothing is executed from the data folder.

    python -I scripts/ceiling_effect_size.py [tian.h5ad] [norman.h5ad]
"""
import json
import os
import sys

import h5py
import numpy as np

SEMILLA = 0
MIN_CEL = 20
POR_DEFECTO = ["third_party_data/scperturb_tian/TianKampmann2021_CRISPRi.h5ad",
               "third_party_data/scperturb_tian/NormanWeissman2019_filtered.h5ad"]


def columna(g):
    if isinstance(g, h5py.Group) and "categories" in g and "codes" in g:
        cats = np.array([c.decode() if isinstance(c, bytes) else str(c) for c in g["categories"][:]])
        return cats[g["codes"][:]]
    v = g[:]
    return np.array([x.decode() for x in v]) if v.dtype.kind == "S" else v


def corr(a, b):
    a = a - a.mean(); b = b - b.mean()
    d = np.sqrt((a @ a) * (b @ b))
    return float(a @ b / d) if d > 0 else float("nan")


def medias_por_mitad(ruta):
    """Mean log1p expression per (perturbation, half), exactly as mean_change_ceiling.py."""
    rng = np.random.default_rng(SEMILLA)
    with h5py.File(ruta, "r") as f:
        pert = columna(f["obs"]["perturbation"]).astype(str)
        ncounts = np.asarray(f["obs"]["ncounts"][:], dtype=np.float64)
        ncounts[ncounts == 0] = 1.0
        ncells_gen = np.asarray(f["var"]["ncells"][:], dtype=np.float64)
        X = f["X"]
        ncel, ng = int(X.attrs["shape"][0]), int(X.attrs["shape"][1])
        mitad = np.zeros(ncel, dtype=np.int64)
        for g in np.unique(pert):
            idx = np.where(pert == g)[0]
            orden = rng.permutation(len(idx))
            mitad[idx[orden[: len(idx) // 2]]] = 1
        grupos, cod = np.unique(pert, return_inverse=True)
        gl = len(grupos)
        clave = cod * 2 + mitad
        indptr = X["indptr"][:]
        acc = np.zeros(gl * 2 * ng, dtype=np.float64)
        n = np.bincount(clave, minlength=gl * 2).astype(np.float64)
        paso = 2000
        for j0 in range(0, ng, paso):
            j1 = min(j0 + paso, ng)
            a, b = int(indptr[j0]), int(indptr[j1])
            if b == a:
                continue
            val = X["data"][a:b].astype(np.float64)
            fil = X["indices"][a:b].astype(np.int64)
            cuenta = np.diff(indptr[j0:j1 + 1]).astype(np.int64)
            gen = np.repeat(np.arange(j0, j1, dtype=np.int64), cuenta)
            val = np.log1p(1e4 * val / ncounts[fil])
            acc += np.bincount(clave[fil] * ng + gen, weights=val, minlength=gl * 2 * ng)
        M = acc.reshape(gl * 2, ng) / np.maximum(n, 1)[:, None]
        ok = ncells_gen > 0.001 * ncel
    return M[:, ok], grupos, n, int(ok.sum()), ncel


def por_perturbacion(ruta):
    M, grupos, n, ngenes, ncel = medias_por_mitad(ruta)
    ic = int(np.where(grupos == "control")[0][0])
    ctrlA, ctrlB = M[ic * 2], M[ic * 2 + 1]
    idxp = [i for i in range(len(grupos))
            if i != ic and n[i * 2] >= MIN_CEL // 2 and n[i * 2 + 1] >= MIN_CEL // 2]
    DA = np.stack([M[i * 2] - ctrlA for i in idxp])
    DB = np.stack([M[i * 2 + 1] - ctrlB for i in idxp])
    nom = [grupos[i] for i in idxp]
    nc = np.array([n[i * 2] + n[i * 2 + 1] for i in idxp])
    r_tot = np.array([corr(DA[k], DB[k]) for k in range(len(idxp))])
    # effect size on the full data (both halves pooled) and the split-half noise scale
    D = (DA + DB) / 2.0
    efecto = np.linalg.norm(D, axis=1) / np.sqrt(D.shape[1])      # RMS of the response per gene
    ruido = np.linalg.norm(DA - DB, axis=1) / (2 * np.sqrt(D.shape[1]))
    return {"nombre": os.path.basename(ruta), "genes": ngenes, "celulas": ncel,
            "nom": nom, "n": nc, "r_tot": r_tot, "efecto": efecto, "ruido": ruido}


def resumen(d):
    print(f'{d["nombre"]}: {len(d["nom"])} perturbations, {d["genes"]} genes, {d["celulas"]} cells')
    print(f'   r_tot median {np.median(d["r_tot"]):+.3f}')
    print(f'   effect (RMS per gene): median {np.median(d["efecto"]):.4f}  '
          f'p10 {np.percentile(d["efecto"], 10):.4f}  p90 {np.percentile(d["efecto"], 90):.4f}')
    print(f'   split-half noise:      median {np.median(d["ruido"]):.4f}  '
          f'p10 {np.percentile(d["ruido"], 10):.4f}  p90 {np.percentile(d["ruido"], 90):.4f}')
    print(f'   effect/noise ratio:    median {np.median(d["efecto"] / d["ruido"]):.3f}')


def banda(d, lo, hi):
    s = (d["efecto"] >= lo) & (d["efecto"] < hi)
    if s.sum() == 0:
        return None
    return int(s.sum()), float(np.median(d["r_tot"][s])), float(np.median(d["efecto"][s])), \
        float(np.median(d["ruido"][s]))


def main():
    rutas = sys.argv[1:] or POR_DEFECTO
    datos = []
    for r in rutas:
        if not os.path.exists(r):
            print(f"not there: {r}")
            return 1
        datos.append(por_perturbacion(r))
    for d in datos:
        resumen(d); print()
    tian, norman = datos[0], datos[1]

    print("=== Norman restricted to Tian-sized responses ===")
    tope = float(np.percentile(tian["efecto"], 90))
    s = norman["efecto"] <= tope
    print(f'   Tian p90 of the effect = {tope:.4f}')
    print(f'   Norman perturbations at or below it: {int(s.sum())} of {len(s)}'
          + (f' -> r_tot median {np.median(norman["r_tot"][s]):+.3f}' if s.sum() else ''))
    s2 = norman["efecto"] <= float(np.median(tian["efecto"]))
    print(f'   at or below the Tian MEDIAN ({np.median(tian["efecto"]):.4f}): {int(s2.sum())}'
          + (f' -> r_tot median {np.median(norman["r_tot"][s2]):+.3f}' if s2.sum() else ''))
    print("   weakest decile of Norman: "
          f'r_tot median {np.median(norman["r_tot"][norman["efecto"] <= np.percentile(norman["efecto"], 10)]):+.3f}')
    print("   strongest decile of Tian:  "
          f'r_tot median {np.median(tian["r_tot"][tian["efecto"] >= np.percentile(tian["efecto"], 90)]):+.3f}')
    print()

    print("=== Side by side, in bands of effect size (RMS per gene) ===")
    bordes = [0, 0.01, 0.02, 0.04, 0.08, 0.16, 1e9]
    print(f'   {"band":>14s} | {"Tian n":>6s} {"r_tot":>7s} {"noise":>7s} | '
          f'{"Norman n":>8s} {"r_tot":>7s} {"noise":>7s}')
    tabla = []
    for lo, hi in zip(bordes, bordes[1:]):
        bt, bn = banda(tian, lo, hi), banda(norman, lo, hi)
        fila = {"banda": [lo, hi],
                "tian": None if not bt else {"n": bt[0], "r_tot": bt[1], "ruido": bt[3]},
                "norman": None if not bn else {"n": bn[0], "r_tot": bn[1], "ruido": bn[3]}}
        tabla.append(fila)
        f1 = f'{bt[0]:6d} {bt[1]:+7.3f} {bt[3]:7.4f}' if bt else f'{"-":>6s} {"-":>7s} {"-":>7s}'
        f2 = f'{bn[0]:8d} {bn[1]:+7.3f} {bn[3]:7.4f}' if bn else f'{"-":>8s} {"-":>7s} {"-":>7s}'
        print(f'   {lo:.3f}-{hi if hi < 1e8 else float("inf"):.3f}'.ljust(17) + f'| {f1} | {f2}')

    salida = {"semilla": SEMILLA,
              "conjuntos": [{"fichero": d["nombre"], "perturbaciones": len(d["nom"]),
                             "r_tot_mediana": float(np.median(d["r_tot"])),
                             "efecto_mediana": float(np.median(d["efecto"])),
                             "efecto_p10": float(np.percentile(d["efecto"], 10)),
                             "efecto_p90": float(np.percentile(d["efecto"], 90)),
                             "ruido_mediana": float(np.median(d["ruido"])),
                             "efecto_entre_ruido_mediana": float(np.median(d["efecto"] / d["ruido"]))}
                            for d in datos],
              "norman_con_efecto_de_tian": {
                  "tope_p90_tian": tope, "n": int(s.sum()),
                  "r_tot_mediana": float(np.median(norman["r_tot"][s])) if s.sum() else None,
                  "n_bajo_mediana_tian": int(s2.sum()),
                  "r_tot_mediana_bajo_mediana_tian":
                      float(np.median(norman["r_tot"][s2])) if s2.sum() else None},
              "bandas": tabla}
    os.makedirs("results", exist_ok=True)
    json.dump(salida, open("results/ceiling_effect_size.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print("\n-> results/ceiling_effect_size.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
