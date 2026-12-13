#!/usr/bin/env python
"""Can the brain `mean_delta_global` that CellGemma lacks be built?

PREREGISTERED analysis in `preregistrations/brain-decoder.md` (06/12/2026, 03:26), written
before opening the file. The criterion, which was already in `findings/neurology-table.md` before
this data entered the project: a decoder trained on brain would have to put the
16 neural markers above the 90th percentile; the 13 that the model ships do not exceed 62.

Data: scPerturb (Peidli et al.), CC BY 4.0, Zenodo 13350497. CROP-seq in human iPSC
neurons (Tian & Kampmann). Nothing in the data folder is executed: the path is passed in.

Modes:
  --inspect PATH   structure of the h5ad, obs columns, whether X are raw counts. It does NOT compute.
  PATH                  computes the vector and runs the percentile measure.
  --only-with-answer  also, the preregistered secondary (perturbations with |delta| > median)

Usage:  python -I scripts/brain_decoder.py [--inspect] third_party_data/scperturb_tian/X.h5ad
"""
import json, os, sys
import numpy as np
import h5py

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import decoder_coverage as cob

TROZO = 20000  # rows per chunk when walking the CSR


def columna(g):
    """A column of obs/var: plain dataset or categorical (codes + categories)."""
    if isinstance(g, h5py.Group) and "categories" in g and "codes" in g:
        cats = np.array([c.decode() if isinstance(c, bytes) else str(c) for c in g["categories"][:]])
        return cats[g["codes"][:]]
    v = g[:]
    if v.dtype.kind == "S":
        return np.array([x.decode() for x in v])
    return v


def inspeccionar(ruta):
    with h5py.File(ruta, "r") as f:
        print(f"claves raiz: {list(f.keys())}")
        X = f["X"]
        if isinstance(X, h5py.Group):
            print(f"X: {dict(X.attrs)}  nnz={X['data'].shape[0]}  dtype={X['data'].dtype}")
            m = X["data"][:100000]
        else:
            print(f"X denso {X.shape} {X.dtype}")
            m = X[:50, :].ravel()
        enteros = bool(np.all(m == np.round(m)))
        print(f"  first values: {m[:8]}  ->  {'RAW COUNTS' if enteros else 'ALREADY NORMALISED'}")
        print(f"  max visto {m.max():.4g}")
        print(f"\nobs ({list(f['obs'].attrs.get('column-order', []))[:30]}):")
        for k in f["obs"].keys():
            if k.startswith("_"):
                continue
            v = columna(f["obs"][k])
            u = np.unique(v)
            print(f"  {k:28s} n={len(v)} unique={len(u)}  eg: {list(u[:4])}")
        print(f"\nvar: {list(f['var'].keys())}")
        for k in list(f["var"].keys())[:6]:
            v = columna(f["var"][k])
            print(f"  {k:28s} n={len(v)}  ej: {list(v[:4])}")
        idx = f["var"].attrs.get("_index", "_index")
        print(f"  _index = {idx}")
        if "layers" in f:
            print(f"\nlayers: {list(f['layers'].keys())}")


def medias_por_grupo(ruta, col_pert, normalizar, min_frac=0.001):
    """Per-gene mean of log1p(1e4*x/ncounts) for each value of `col_pert`. X comes in CSC, so
    it is walked by gene columns; the total per cell comes from obs['ncounts']."""
    with h5py.File(ruta, "r") as f:
        pert = columna(f["obs"][col_pert]).astype(str)
        ncounts = np.asarray(f["obs"]["ncounts"][:], dtype=np.float64)
        ncounts[ncounts == 0] = 1.0
        idx_var = f["var"].attrs.get("_index", "_index")
        genes = np.char.upper(columna(f["var"][idx_var]).astype(str))
        ncells_gen = np.asarray(f["var"]["ncells"][:], dtype=np.float64)
        grupos, cod = np.unique(pert, return_inverse=True)
        X = f["X"]
        assert isinstance(X, h5py.Group) and X.attrs.get("encoding-type") == "csc_matrix",             f"esperaba CSC, encontre {dict(X.attrs)}"
        ncel, ng = int(X.attrs["shape"][0]), int(X.attrs["shape"][1])
        assert ncel == len(pert) and ng == len(genes)
        gl = len(grupos)
        indptr = X["indptr"][:]
        acc = np.zeros(gl * ng, dtype=np.float64)
        n = np.bincount(cod, minlength=gl).astype(np.float64)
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
            if normalizar:
                val = np.log1p(1e4 * val / ncounts[fil])
            acc += np.bincount(cod[fil] * ng + gen, weights=val, minlength=gl * ng)
        M = acc.reshape(gl, ng) / n[:, None]
        pasa = ncells_gen > min_frac * ncel
    return grupos, genes, M, n, pasa


def etiqueta_control(grupos):
    for cand in ("control", "Control", "non-targeting", "NTC", "ctrl", "unperturbed"):
        if cand in grupos:
            return cand
    raise SystemExit(f"cannot find the control among {list(grupos[:20])}")


def percentil_mediano(vec, genes_panel):
    p = cob.percentil(vec, genes_panel)
    return (float(np.median(list(p.values()))) if p else float("nan")), p


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    ruta = args[0] if args else "third_party_data/scperturb_tian/TianKampmann2021_CRISPRi.h5ad"
    if "--inspect" in sys.argv:
        return inspeccionar(ruta)

    col = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--columna=")), "perturbation")
    normalizar = "--sin-normalizar" not in sys.argv
    print(f"{ruta}\ncolumna de perturbacion: {col} · normalizar log1p(CP10K): {normalizar}\n")
    grupos, genes, M, n, pasa = medias_por_grupo(ruta, col, normalizar)
    ctrl = etiqueta_control(grupos)
    ic = int(np.where(grupos == ctrl)[0][0])
    print(f"{len(grupos)} groups ({len(grupos)-1} perturbations + control '{ctrl}') · "
          f"{len(genes)} genes · {int(n.sum())} celulas")
    print(f"control cells {int(n[ic])} · median cells per perturbation "
          f"{int(np.median(np.delete(n, ic)))}")

    D = np.delete(M - M[ic], ic, axis=0)        # delta per perturbation
    normas = np.linalg.norm(D, axis=1)
    con_respuesta = normas > np.median(normas)
    print(f"L2 norm of delta: median {np.median(normas):.3f} · "
          f"min {normas.min():.3f} · max {normas.max():.3f}")

    salida = {"fichero": os.path.basename(ruta), "columna": col, "normalizado": normalizar,
              "n_perturbaciones": int(D.shape[0]), "genes_en_fichero": int(len(genes)),
              "control": ctrl, "celulas_control": int(n[ic]),
              "criterio": "median percentile of the 16 neural markers > 90 = the "
                          "exists; <= 62 = the no is demonstrated; 62-90 = undecided",
              "referencia_13_decodificadores": "11 (dong) to 62 (l1000); 74-92 with their own tissue"}

    # main filter (>0,1 % of cells) and the two sensitivity ones of the appendix
    with h5py.File(ruta, "r") as f:
        ncells_gen = np.asarray(f["var"]["ncells"][:], dtype=np.float64)
    ncel = int(n.sum())
    filtros = [("MAIN       genes in > 0.1 % of cells", ncells_gen > 0.001 * ncel),
               ("sensitivity  all detected", ncells_gen > 0),
               ("sensitivity   genes in > 1 % of cells", ncells_gen > 0.01 * ncel)]

    for fetq, fmask in filtros:
        print(f"\n################  {fetq}  ({int(fmask.sum())} genes)")
        for etq, vec, nota in (("all perturbations", D.mean(axis=0), "PRINCIPAL"),
                               ("only those with |delta| > median", D[con_respuesta].mean(axis=0),
                                "preregistered secondary, no decision power")):
            d = {g: float(v) for g, v, ok in zip(genes, vec, fmask) if ok and v == v}
            vv = np.array(list(d.values()))
            med = float(np.median(np.abs(vv)))
            p_neu, det_neu = percentil_mediano(d, cob.MARCADORES)
            p_eri, det_eri = percentil_mediano(d, cob.CONTROLES["k562"][0])
            p_vis, _ = percentil_mediano(d, cob.VISIBLES_EN_NEURONA)
            print(f"  -- {etq}  [{nota}]")
            print(f"     genes {len(d)} · mean {vv.mean():+.4f} · sd {vv.std():.4f} · "
                  f"median |delta| {med:.2e}")
            print(f"     MARCADORES NEURALES  percentil mediano {p_neu:5.1f}   "
                  f"({len(det_neu)}/{len(cob.MARCADORES)} cubiertos)")
            print(f"     especificidad: eritroides de k562 {p_eri:5.1f} "
                  f"({len(det_eri)}/{len(cob.CONTROLES['k562'][0])}) · "
                  f"genes de enfermedad visibles en neurona {p_vis:5.1f}")
            print("     " + " ".join(f"{g}={v:.0f}" for g, v in sorted(det_neu.items())))
            clave = ("principal" if nota == "PRINCIPAL" else "secundario") + "__" +                     fetq.split()[0].lower() + "_" + str(int(fmask.sum()))
            salida[clave] = {"filtro": fetq, "n_genes": len(d), "percentil_neural": p_neu,
                             "percentil_eritroide": p_eri, "percentil_visibles": p_vis,
                             "mediana_abs_delta": med, "marcadores": det_neu,
                             "eritroides": det_eri}
            if nota == "PRINCIPAL" and fetq.startswith("PRINCIPAL"):
                json.dump(d, open("results/mean_delta_global_brain.json", "w",
                                  encoding="utf-8"), ensure_ascii=False)

    print("\nREFERENCE (findings/neurology-table.md, measured before this data existed):")
    print("the 13 decoders of the model give neural percentile 11 (dong) to 62 (l1000), and each")
    print("one gets 74-92 with the markers of ITS tissue. CRITERION: > 90 = the neural information")
    print("exists and the decoder is missing; <= 62 = the 'no' is demonstrated; 62-90 = undecided.")
    json.dump(salida, open("results/brain_decoder.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print("\n-> results/brain_decoder.json + results/mean_delta_global_brain.json")


if __name__ == "__main__":
    main()
