#!/usr/bin/env python
"""How much of a perturbation is the mean change, in real human neurons?

PREREGISTERED analysis in `preregistrations/reproducibility-ceiling.md` (06/12/2026, 04:02), written
before computing any of this. It is run only once.

The field measures that CellGemma does not beat predicting the mean change of the set. This measures the other
half, which does not depend on any model: HOW MUCH REPRODUCIBLE SPECIFIC SIGNAL there is to win:

  d_p = m + s_p + noise      m = mean change of the OTHER 183 (leave-one-out)

The cells of each group (control included) are split into two halves at random, seed 0, and everything
is estimated twice independently:
  r_tot = corr(d_p^A, d_p^B)                  <- positive control: is there anything measurable?
  r_esp = corr(d_p^A - m^A, d_p^B - m^B)      <- the reproducible specific part

Data: scPerturb, CC BY 4.0. Nothing is executed from the data folder: the path is passed.

Usage:  python -I scripts/mean_change_ceiling.py [h5ad_path]
"""
import json, os, sys
import numpy as np
import h5py

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

RUTA = sys.argv[1] if len(sys.argv) > 1 else \
    "third_party_data/scperturb_tian/TianKampmann2021_CRISPRi.h5ad"
SEMILLA = 0
MIN_CEL = 20          # perturbations with fewer cells do not split into two useful halves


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


def spearman(a, b):
    return corr(np.argsort(np.argsort(a)).astype(float), np.argsort(np.argsort(b)).astype(float))


def binomial_cola(k, n, p=0.5):
    from math import comb
    return float(min(1.0, 2 * sum(comb(n, i) * p**i * (1-p)**(n-i) for i in range(k, n + 1))))


def main():
    rng = np.random.default_rng(SEMILLA)
    with h5py.File(RUTA, "r") as f:
        pert = columna(f["obs"]["perturbation"]).astype(str)
        ncounts = np.asarray(f["obs"]["ncounts"][:], dtype=np.float64)
        ncounts[ncounts == 0] = 1.0
        idx_var = f["var"].attrs.get("_index", "_index")
        genes = np.char.upper(columna(f["var"][idx_var]).astype(str))
        ncells_gen = np.asarray(f["var"]["ncells"][:], dtype=np.float64)
        X = f["X"]
        ncel, ng = int(X.attrs["shape"][0]), int(X.attrs["shape"][1])
        # half 0 / half 1 inside each group
        mitad = np.zeros(ncel, dtype=np.int64)
        for g in np.unique(pert):
            idx = np.where(pert == g)[0]
            orden = rng.permutation(len(idx))
            mitad[idx[orden[: len(idx) // 2]]] = 1
        grupos, cod = np.unique(pert, return_inverse=True)
        gl = len(grupos)
        clave = cod * 2 + mitad                       # 2 groups per perturbation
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
    M = M[:, ok]
    genes = genes[ok]
    print(f"{gl} grupos · {int(ok.sum())} genes · {ncel} celulas · semilla {SEMILLA}")

    ic = int(np.where(grupos == "control")[0][0])
    ctrlA, ctrlB = M[ic * 2], M[ic * 2 + 1]
    print(f"control: {int(n[ic*2])} + {int(n[ic*2+1])} celulas")

    # delta per perturbation and half
    idxp = [i for i in range(gl) if i != ic and n[i*2] >= MIN_CEL // 2 and n[i*2+1] >= MIN_CEL // 2]
    DA = np.stack([M[i * 2] - ctrlA for i in idxp])
    DB = np.stack([M[i * 2 + 1] - ctrlB for i in idxp])
    nom = [grupos[i] for i in idxp]
    nc = np.array([n[i*2] + n[i*2+1] for i in idxp])
    P = len(idxp)
    print(f"{P} perturbations with >= {MIN_CEL} cells (of {gl-1})\n")

    sA, sB = DA.sum(axis=0), DB.sum(axis=0)
    r_tot, r_esp, r_med = [], [], []
    for k in range(P):
        mA = (sA - DA[k]) / (P - 1)       # leave-one-out
        mB = (sB - DB[k]) / (P - 1)
        r_tot.append(corr(DA[k], DB[k]))
        r_esp.append(corr(DA[k] - mA, DB[k] - mB))
        r_med.append(corr(DA[k], mB))     # how much the perturbation resembles the mean change
    r_tot, r_esp, r_med = np.array(r_tot), np.array(r_esp), np.array(r_med)

    # null by crossed matching
    nulo = []
    for _ in range(50):
        i, j = rng.integers(0, P, 2)
        if i == j:
            continue
        mA = (sA - DA[i]) / (P - 1)
        mB = (sB - DB[j]) / (P - 1)
        nulo.append(corr(DA[i] - mA, DB[j] - mB))
    nulo = np.array(nulo)

    print("=== POSITIVE CONTROL first: is there anything measurable? ===")
    print(f"r_tot (reproducibility of the whole answer): median {np.median(r_tot):+.3f} | "
          f"min {r_tot.min():+.3f} · max {r_tot.max():+.3f} · >0 en {(r_tot>0).sum()}/{P}")
    puede = np.median(r_tot) >= 0.15
    print(f"  -> {'YES, the measure has resolution' if puede else 'NO: median r_tot < 0.15, r_esp is NOT interpretable'}")

    print("\n=== THE SPECIFIC PART, removing the mean change on both sides ===")
    k = int((r_esp > 0).sum())
    print(f"r_esp: median {np.median(r_esp):+.3f} | mean {r_esp.mean():+.3f} | "
          f">0 in {k}/{P} (sign p={binomial_cola(k, P):.3g})")
    print(f"cross null (p with q != p, {len(nulo)} pairs): median {np.median(nulo):+.3f} | "
          f"sd {nulo.std():.3f}")
    print(f"r_esp by Spearman: median "
          f"{np.median([spearman(DA[i], DB[i]) for i in range(0, P, 4)]):+.3f} (1 in every 4)")

    print("\n=== And how much each perturbation resembles THE MEAN CHANGE ===")
    print(f"r(d_p^A, m^B): median {np.median(r_med):+.3f} | "
          f">0 en {(r_med>0).sum()}/{P}")

    print("\n=== Dependence on size (control 2) ===")
    for etq, v in (("r_tot", r_tot), ("r_esp", r_esp)):
        print(f"  {etq} vs n celulas: Spearman {spearman(v, nc.astype(float)):+.3f}")
    q = np.quantile(nc, [0.25, 0.5, 0.75])
    for lo, hi, e in ((0, q[0], "fewer cells"), (q[1], q[2], "median cells"), (q[2], 1e9, "more cells")):
        s = (nc >= lo) & (nc < hi)
        if s.sum():
            print(f"    {e:14s} n={int(s.sum()):3d}  r_tot {np.median(r_tot[s]):+.3f}  "
                  f"r_esp {np.median(r_esp[s]):+.3f}")

    print("\n=== How many perturbations really respond (control 3) ===")
    umbral = float(np.quantile(nulo, 0.95))
    print(f"  threshold = 95th percentile of the cross null = {umbral:+.3f}")
    print(f"  with r_esp above: {int((r_esp > umbral).sum())}/{P}")
    print(f"  (cellgemma-brain measured 151 of 513 targets with a measurable response)")

    print("\n=== The 10 with the most specific signal, and the 5 with the least ===")
    o = np.argsort(r_esp)[::-1]
    for i in list(o[:10]):
        print(f"  {nom[i]:12s} r_esp {r_esp[i]:+.3f}  r_tot {r_tot[i]:+.3f}  n={int(nc[i])}")
    print("  ...")
    for i in list(o[-5:]):
        print(f"  {nom[i]:12s} r_esp {r_esp[i]:+.3f}  r_tot {r_tot[i]:+.3f}  n={int(nc[i])}")

    # ---- ADDED AFTER seeing r_tot ~ 0, and labeled as posterior: the attempt to
    # break the negative. If the problem is that 19,326 genes dilute with noise, among the WELL
    # MEASURED genes (the most expressed in the control) the reproducibility has to rise.
    print(chr(10) + "=== POSTERIOR: what if we only look at the well measured genes? ===")
    base = ctrlA + ctrlB
    orden = np.argsort(base)[::-1]
    print(f"  {'genes':>7s} {'r_tot median':>14s} {'r_esp median':>14s} {'r_esp>0':>9s}")
    curva = {}
    for K in (200, 500, 1000, 2000, 5000, 10000, DA.shape[1]):
        sel = orden[:K]
        rt = np.array([corr(DA[i][sel], DB[i][sel]) for i in range(P)])
        re_ = []
        for i in range(P):
            mA = (sA[sel] - DA[i][sel]) / (P - 1)
            mB = (sB[sel] - DB[i][sel]) / (P - 1)
            re_.append(corr(DA[i][sel] - mA, DB[i][sel] - mB))
        re_ = np.array(re_)
        curva[K] = {"r_tot": float(np.median(rt)), "r_esp": float(np.median(re_)),
                    "r_esp_pos": int((re_ > 0).sum())}
        print(f"  {K:7d} {np.median(rt):+14.3f} {np.median(re_):+14.3f} "
              f"{int((re_>0).sum()):6d}/{P}")

    json.dump({"n_perturbaciones": P, "genes": int(ok.sum()), "semilla": SEMILLA,
               "r_tot_mediana": float(np.median(r_tot)), "r_esp_mediana": float(np.median(r_esp)),
               "r_esp_positivas": f"{k}/{P}", "r_esp_signo_p": binomial_cola(k, P),
               "nulo_cruzado_mediana": float(np.median(nulo)),
               "nulo_cruzado_p95": umbral,
               "r_med_mediana": float(np.median(r_med)),
               "curva_por_genes_bien_medidos": curva,
               "por_perturbacion": {nom[i]: {"r_tot": float(r_tot[i]), "r_esp": float(r_esp[i]),
                                             "n": int(nc[i])} for i in range(P)}},
              open("results/mean_change_ceiling_" +
                   os.path.basename(RUTA).split("_")[0].split(".")[0].lower() + ".json",
                   "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print("\n-> results/mean_change_ceiling.json")


if __name__ == "__main__":
    main()
