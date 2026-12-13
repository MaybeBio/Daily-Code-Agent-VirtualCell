"""Can CellGemma see your gene in your cell? Preliminary check, without a GPU and without the weights.

Before setting up a screen with `google/cellgemma-e4b` there is a question that almost nobody asks:
**the prompt only carries the 1,000 most expressed genes of the cell**. A gene below that
cut is not read from your cell; the model will give it the mean change of the training set,
the same for any perturbation. Of the ~7,700 genes with value > 0 in an A549 cell,
1,000 enter and 6,700 are left out.

This says it in seconds, reading only two JSON files of the model repo.

  python -I scripts/preflight.py --cell tahoe --panel neurologia
  python -I scripts/preflight.py --cell k562  --genes APP,ATXN2,MAPT,SOD1
  python -I scripts/preflight.py --cell my_pseudobulk.json --decoder parse --genes @genes.txt

Cells: `tahoe` and `k562` are the only two that the model distributes (lung A549 and a
leukemia). For any other, pass a JSON of your own with one of these forms:
  {"genes": [...], "expression": [...]}
  {"genes": [...], "profiles": {"pooled": {"counts": [...]}}}     (cellgemma-bench format)

Exits with code 1 if no gene of the panel enters the window: so it works as a gate.
It only needs numpy.
"""
import argparse, json, os, sys
import numpy as np

VENTANA = 1000     # the prompt cut, as in the official model card

# Probability that a run names the gene, by rank band. Measured by us on
# 05/12/2026 over 33 runs of tahoe and 92 of k562, with ALL the genes of the cell.
# It is an estimate: it is carried over to other cells as orientation, not as a measure.
CURVA = [((1, 50), 0.32), ((51, 100), 0.28), ((101, 200), 0.25), ((201, 300), 0.22),
         ((301, 500), 0.18), ((501, 700), 0.16), ((701, 1000), 0.13)]
FUERA = 0.035      # background outside the window: it names it from memory, without reading your cell

PANELES = {
    "neurologia": ["APP", "PSEN1", "PSEN2", "APOE", "MAPT", "GRN", "C9orf72", "TREM2", "TARDBP",
                   "SOD1", "FUS", "SMN1", "OPTN", "ATXN1", "ATXN2", "ATXN3", "ATXN7", "CACNA1A",
                   "HTT", "FXN", "SNCA", "LRRK2", "PRKN", "PINK1", "PARK7", "GBA", "SCN1A",
                   "KCNQ2", "DMD", "PMP22", "MPZ", "MFN2", "MBP", "PLP1", "ABCD1", "AQP4",
                   "NF1", "NF2", "TSC1", "TSC2", "NOTCH3", "PRNP", "TTR", "HEXA", "NPC1",
                   "ATP7B", "POLG", "GFAP", "OLIG2", "SNAP25", "NEFL"],
}


def prob(r):
    if r is None or r > VENTANA:
        return FUERA
    for (a, b), p in CURVA:
        if a <= r <= b:
            return p
    return FUERA


def perfil(ruta_celula, modelo):
    """-> (genes, expression) of a distributed cell or of your own file."""
    if ruta_celula in ("tahoe", "k562"):
        c = json.load(open(os.path.join(modelo, "controls_sample.json"), encoding="utf-8"))[ruta_celula]
        return [g.upper() for g in c["genes"]], np.array(c["cells"][0]["expression"], dtype=np.float64), ruta_celula
    d = json.load(open(ruta_celula, encoding="utf-8"))
    genes = [g.upper() for g in d["genes"]]
    if "expression" in d:
        v = d["expression"]
    elif "profiles" in d:
        k = "pooled" if "pooled" in d["profiles"] else sorted(d["profiles"])[0]
        p = d["profiles"][k]
        v = p["counts"] if isinstance(p, dict) and "counts" in p else p
    else:
        raise SystemExit(f"{ruta_celula}: cannot find 'expression' or 'profiles'.")
    v = np.array(v, dtype=np.float64)
    if len(v) != len(genes):
        raise SystemExit(f"{ruta_celula}: {len(genes)} genes and {len(v)} values, they do not match.")
    return genes, v, os.path.basename(ruta_celula)


def rangos(genes, v, k=VENTANA):
    """Rank 1..k of the k most expressed genes with value > 0; None if it does not enter."""
    orden = [i for i in np.argsort(v)[::-1] if v[i] > 0][:k]
    return {genes[i]: n + 1 for n, i in enumerate(orden)}, int(np.sum(v > 0))


def main():
    ap = argparse.ArgumentParser(add_help=True, description="Can CellGemma see your gene?")
    ap.add_argument("--cell", required=True, help="tahoe, k562, o un JSON tuyo")
    ap.add_argument("--genes", help="comma-separated list, or @file (one per line)")
    ap.add_argument("--panel", choices=sorted(PANELES), help="a ready-made panel")
    ap.add_argument("--decoder", help="which decoder the mean change comes from "
                                            "(by default, that of the cell)")
    ap.add_argument("--model", default="model", help="folder of the model repo")
    a = ap.parse_args()

    if a.panel:
        panel = PANELES[a.panel]
    elif a.genes and a.genes.startswith("@"):
        panel = [l.strip().upper() for l in open(a.genes[1:], encoding="utf-8") if l.strip()]
    elif a.genes:
        panel = [g.strip().upper() for g in a.genes.split(",") if g.strip()]
    else:
        raise SystemExit("--genes or --panel is needed.")

    genes, v, etiq = perfil(a.cell, a.model)
    r_src, n_pos = rangos(genes, v)

    # The cells that the model brings come NORMALIZED (maximum 2-6, sum ~1,300-4,300, not
    # integers). If what we are given are raw counts, the ranks are still valid -- any
    # monotonic normalization does not move them -- but adding mean_delta_global to counts of thousands
    # means nothing, and the prompt that you build with them will be on a different scale than the model.
    crudo = bool(np.allclose(v, np.round(v)) and v.max() > 50)
    ds = a.decoder or (a.cell if a.cell in ("tahoe", "k562") else None)
    if crudo:
        print(f"WARNING: this profile looks like RAW COUNTS (max {v.max():.0f}, sum {v.sum():.0f},")
        print("all integers). The cells of the model come normalized (maximum 2-6, sum ~1,300).")
        print("The ranks below are valid all the same, because normalizing does not change the order, but the")
        print("Mean column is not, and the prompt has to be built with the normalized values.")
        ds = None
    r_mean = {}
    if ds:
        f = os.path.join(a.model, "decoders", ds, "mean_delta_global.json")
        if os.path.exists(f):
            md = json.load(open(f, encoding="utf-8"))
            md = {k.upper(): float(x) for k, x in md.get("mean_delta_global", md).items()}
            base = np.maximum(0.0, v + np.array([md.get(g, 0.0) for g in genes]))
            r_mean, _ = rangos(genes, base)
        else:
            print(f"warning: there is no {f}; skipping the Mean list in the prompt\n")

    print(f"Cell: {etiq} · {len(genes)} genes annotated · {n_pos} with value > 0 · "
          f"the prompt keeps {min(VENTANA, n_pos)}")
    if ds:
        print(f"Mean decoder change: {ds}")
    print(f"\n{'gene':<10} {'Source':>8} {'Mean':>8} {'~% runs':>12}  verdict")
    print("-" * 78)
    cuenta = {"si": 0, "memoria": 0, "no": 0}
    filas = []
    for g in panel:
        if g not in genes:
            ver, est = "is not annotated in this cell", None
            cuenta["no"] += 1
            s = m = "—"
        else:
            i = genes.index(g)
            rs, rm = r_src.get(g), r_mean.get(g)
            s = str(rs) if rs else ("fuera" if v[i] > 0 else "—")
            m = (str(rm) if rm else "fuera") if ds else "?"
            est = prob(rs)
            if v[i] <= 0:
                ver = "**no**: not expressed, there is nothing to ask"
                cuenta["no"] += 1
            elif rs:
                ver = f"**yes**: the prompt carries its value from your cell"
                cuenta["si"] += 1
            else:
                ver = "**from memory**: it can name it, but without reading your cell"
                cuenta["memoria"] += 1
        print(f"{g:<10} {s:>8} {m:>8} {'' if est is None else f'{100*est:.0f} %':>12}  {ver}")
        filas.append({"gen": g, "source": s, "mean": m, "estimado": est, "veredicto": ver})

    n = len(panel)
    print("-" * 78)
    print(f"{cuenta['si']} of {n} can be asked · {cuenta['memoria']} would answer from memory "
          f"· {cuenta['no']} no")
    if cuenta["si"] == 0:
        print("\nNO gene of the panel enters the window of this cell. What the model says about")
        print("them comes from its training, not from your experiment. Change cell or panel.")
    print("\nCareful: entering the window only means that the model HAD the value in front of it.")
    print("Whether it uses it, and gets it right, are two other questions. The percentages are our curve")
    print("measured in tahoe and k562 (33 and 92 runs), carried over as orientation.")
    json.dump({"celula": etiq, "ventana": VENTANA, "genes": filas},
              open("results/preflight_output.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    return 0 if cuenta["si"] else 1


if __name__ == "__main__":
    sys.exit(main())
