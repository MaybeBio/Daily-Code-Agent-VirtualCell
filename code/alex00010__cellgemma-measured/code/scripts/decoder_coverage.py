#!/usr/bin/env python
"""If a neural cell DOES put the gene in the window, is there any decoder that translates it?

Second half of the check of `findings/neurology-table.md`. The first half (the
1,000-gene window) is a property of the CELL: with a neuron baseline, genes that fall outside in A549 or K562
get in. This measures the other thing: the number the model answers with comes out of a
decoder trained on a specific cell line, so the question is whether that decoder
knows anything about neural genes or whether for it they are noise.

Two measurements, for the 13 decoders that the model ships:
  1. COVERAGE: is the gene in its `mean_delta_global`? If it is not, it cannot emit a number.
  2. INFORMATION: percentile of |mean_delta_global| of the neural markers. The prior is what
     the decoder answers when it does not read your cell; if the neural genes fall at any
     percentile (~50), that decoder learned nothing about them, because its cells
     do not express them. High percentile = the gene does move in its tissue.

Usage:  python -I scripts/decoder_coverage.py [model_folder]
"""
import json, os, sys, glob
import numpy as np

MODELO = sys.argv[1] if len(sys.argv) > 1 else "model"

# Neural identity markers: if a decoder knew about brain, these would have to
# move. They are the ones that define the cell type, not disease genes.
MARCADORES = ["SNAP25", "SYP", "RBFOX3", "MAPT", "NEFL", "MBP", "PLP1", "GFAP", "AQP4",
              "OLIG2", "SYN1", "DLG4", "GRIN1", "GAD1", "SLC17A7", "TUBB3"]
CONTROLES = {
    "k562":   (["GATA1", "KLF1", "HBG1", "HBG2", "HBZ", "TFRC", "GYPA"], "eritroide (LMC)"),
    "hepg2":  (["ALB", "APOA1", "APOB", "SERPINA1", "TTR", "FGA", "APOH"], "hepatocito"),
    "jurkat": (["CD3D", "CD3E", "LCK", "TRBC2", "CD28", "IL2RA", "ZAP70"], "linfocito T"),
    "tahoe":  (["KRT8", "KRT18", "CEACAM6", "NKX2-1", "SFTPB", "MUC1", "AGR2"], "epitelio pulmonar (A549)"),
}
# Positive control: if the percentile does not rise for the markers of ITS OWN tissue, a percentile
# ~50 on the neural ones proves nothing, only that the measurement is no good.

# The ones that an excitatory neuron DOES put in the window (measured with the HPA baseline).
VISIBLES_EN_NEURONA = ["APP", "MAPT", "ATXN1", "ATXN2", "CACNA1A", "SNCA", "PRKN", "SCN1A", "DMD"]


def carga(nombre):
    with open(os.path.join(MODELO, "decoders", nombre, "mean_delta_global.json"), encoding="utf-8") as fh:
        return json.load(fh)


def percentil(d, genes):
    """Percentile of |delta| of those genes within the decoder (0-100)."""
    v = np.abs(np.array(list(d.values()), dtype=np.float64))
    v.sort()
    out = {}
    for g in genes:
        if g in d:
            out[g] = float(np.searchsorted(v, abs(d[g])) / len(v) * 100)
    return out


def main():
    nombres = sorted(os.path.basename(os.path.dirname(p))
                     for p in glob.glob(os.path.join(MODELO, "decoders", "*", "mean_delta_global.json")))
    print(f"{len(nombres)} decodificadores: {', '.join(nombres)}\n")
    filas = []
    print(f"{'decodificador':14s} {'genes':>7s} {'marcadores':>11s} {'visibles':>9s} "
          f"{'p50 marc.':>10s} {'median |d|':>12s}")
    print("-" * 70)
    for n in nombres:
        d = carga(n)
        pm = percentil(d, MARCADORES)
        pv = percentil(d, VISIBLES_EN_NEURONA)
        med = float(np.median(np.abs(np.array(list(d.values()), dtype=np.float64))))
        p50 = float(np.median(list(pm.values()))) if pm else float("nan")
        filas.append({"decodificador": n, "n_genes": len(d),
                      "marcadores_cubiertos": len(pm), "marcadores_total": len(MARCADORES),
                      "visibles_cubiertos": len(pv), "visibles_total": len(VISIBLES_EN_NEURONA),
                      "percentil_mediano_marcadores": p50, "mediana_abs_delta": med,
                      "percentiles": pm})
        print(f"{n:14s} {len(d):7d} {len(pm):6d}/{len(MARCADORES):<4d} "
              f"{len(pv):4d}/{len(VISIBLES_EN_NEURONA):<4d} {p50:10.1f} {med:12.2e}")
    print()
    print("POSITIVE CONTROL: markers of each decoder's own tissue")
    print("-" * 70)
    ctrl = {}
    for n, (gs, etiq) in CONTROLES.items():
        if n not in nombres:
            continue
        d = carga(n)
        pc, pn = percentil(d, gs), percentil(d, MARCADORES)
        p_pro = float(np.median(list(pc.values()))) if pc else float("nan")
        p_neu = float(np.median(list(pn.values()))) if pn else float("nan")
        ctrl[n] = {"tejido": etiq, "percentil_propio": p_pro, "percentil_neural": p_neu,
                   "cubiertos": f"{len(pc)}/{len(gs)}", "detalle": pc}
        print(f"{n:9s} {etiq:26s} propio {p_pro:5.1f}  ·  neural {p_neu:5.1f}  "
              f"({len(pc)}/{len(gs)} cubiertos)")
    print()
    print("Reading: the percentile rises with the own tissue and stays in the middle with the")
    print("neural markers. That is why ~50 on the neural ones means the decoder has no")
    print("information on those genes, not that the measurement fails. One trained on brain")
    print("would have to put the neural markers above the 90th percentile.")
    with open("results/decoder_coverage.json", "w", encoding="utf-8") as fh:
        json.dump({"decodificadores": filas, "control_positivo": ctrl}, fh, ensure_ascii=False, indent=1)
    print("\n-> results/decoder_coverage.json")


if __name__ == "__main__":
    main()
