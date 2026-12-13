"""Which neurology genes can CellGemma be asked about, and which not?

For each gene and each of the TWO control cells that the model distributes:
  - whether the gene is expressed in that cell (if not, there is nothing to ask);
  - its rank in the cell that goes into the prompt, and whether it falls inside the window of the 1,000
    most expressed genes (outside it, the value of YOUR cell is never read: documented by
    `ZhaojieC/cellgemma-bench`);
  - how many of our runs of that cell name it, in fact;
  - and the expected probability of being named according to the curve by rank bands,
    fitted with ALL the genes of the cell, not only those of the panel.

CPU only, a few seconds.  .venv/Scripts/python.exe -I scripts/neurology_table.py
"""
import glob, io, json, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import math
import numpy as np
import analysis_threshold as au

TOK = re.compile(r"([+-])([A-Z0-9][A-Z0-9._-]*)")
VENTANA = 1000          # the prompt carries the 1,000 most expressed genes of the cell
MIN_TASA = 0.15        # below this it is not worth asking about
TRAMOS = [(1, 50), (51, 100), (101, 200), (201, 300), (301, 500), (501, 700), (701, 1000)]

# Neurology genes grouped by what they are for in the clinic. The list is ours.
PANEL = {
    "Demencias": ["APP", "PSEN1", "PSEN2", "APOE", "MAPT", "GRN", "C9orf72", "TREM2", "TARDBP"],
    "ELA y motoneurona": ["SOD1", "FUS", "TARDBP", "C9orf72", "SMN1", "VAPB", "OPTN"],
    "Ataxias y poliQ": ["ATXN1", "ATXN2", "ATXN3", "ATXN7", "CACNA1A", "HTT", "FXN", "ATM"],
    "Parkinson": ["SNCA", "LRRK2", "PRKN", "PINK1", "PARK7", "GBA", "VPS35", "ATP13A2"],
    "Epilepsia y canales": ["SCN1A", "SCN2A", "KCNQ2", "KCNT1", "CACNA1A", "GABRA1", "DEPDC5"],
    "Neuromuscular": ["DMD", "PMP22", "MPZ", "MFN2", "GJB1", "CHRNA1", "DYSF", "CAPN3"],
    "Desmielinizantes y leucodistrofias": ["MBP", "PLP1", "ABCD1", "ARSA", "GALC", "AQP4", "MOG"],
    "Neurocutáneas y tumores": ["NF1", "NF2", "TSC1", "TSC2", "VHL", "PTEN", "IDH1", "MGMT", "EGFR"],
    "Vascular y priónica": ["NOTCH3", "COL4A1", "PRNP", "TTR", "HTRA1"],
    "Metabólicas y lisosomales": ["HEXA", "IDUA", "NPC1", "ATP7B", "POLG", "GBA", "TFEB"],
    "Marcadores de tipo celular": ["GFAP", "OLIG2", "RBFOX3", "AIF1", "SNAP25", "SYP", "NEFL", "TUBB3"],
}
GRUPO = {}
for k, v in PANEL.items():
    for g in v:
        GRUPO.setdefault(g, k)   # the first group in which it appears


def corridas(dataset):
    """-> list of sets of named genes, one per run of that dataset."""
    out = []
    def rec(o, ds=None):
        if isinstance(o, dict):
            d = o.get("dataset") or o.get("ds") or ds
            for k in ("salida", "texto", "text", "generado", "output", "respuesta"):
                v = o.get(k)
                if isinstance(v, str):
                    par = TOK.findall(v)
                    if len(par) > 20 and d == dataset:
                        out.append({g for _s, g in par})
            for v in o.values():
                rec(v, d)
        elif isinstance(o, list):
            for v in o:
                rec(v, ds)
    for f in glob.glob("results/**/*.json", recursive=True):
        if "compounds_used" in f:
            continue
        try:
            rec(json.load(open(f, encoding="utf-8")))
        except Exception:
            pass
    return out


def curva(R, genes, runs):
    """Mean probability of being named per run, by rank band of the prompt."""
    if not runs:
        return {}
    cuenta = {g: sum(g in s for s in runs) / len(runs) for g in genes}
    c = {}
    for a, b in TRAMOS:
        gs = [g for g in genes if (R[g]["r_prompt"] or 10**9) >= a and (R[g]["r_prompt"] or 10**9) <= b]
        c[(a, b)] = (float(np.mean([cuenta[g] for g in gs])) if gs else float("nan"), len(gs))
    fuera = [g for g in genes if (R[g]["r_prompt"] or 10**9) > VENTANA]
    c[("fuera", "")] = (float(np.mean([cuenta[g] for g in fuera])) if fuera else float("nan"), len(fuera))
    return c


def corridas_para(p, conf=0.90):
    """Runs needed for the gene to come out at least once with that confidence."""
    if not (p == p) or p <= 0:
        return "nunca"
    n = math.ceil(math.log(1 - conf) / math.log(1 - p))
    return f"{n} run{'s' if n > 1 else ''} to see it once"


def tramo_de(r):
    for a, b in TRAMOS:
        if a <= r <= b:
            return (a, b)
    return ("fuera", "")


def main():
    sal = io.open("findings/neurology-table.md", "w", encoding="utf-8")
    def P(*a):
        print(*a, file=sal)
    celulas = {"tahoe": "A549, adenocarcinoma de pulmón", "k562": "K562, leucemia mieloide"}
    datos, curvas, nruns = {}, {}, {}
    for ds in celulas:
        R, genes = au.rangos_prompt(ds, 0)
        runs = corridas(ds)
        nruns[ds] = len(runs)
        curvas[ds] = curva(R, genes, runs)
        datos[ds] = (R, set(genes), runs)

    P("# Which neurology genes can CellGemma be asked about?\n")
    P("The only two control cells that the model distributes:\n")
    for ds, d in celulas.items():
        P(f"- **{ds}** — {d}. {nruns[ds]} runs of ours.")
    P(f"\nThe prompt carries **only the {VENTANA} most expressed genes** of the cell. A gene")
    P("below that cut it is not read from your cell, and the model puts the mean change of the")
    P("set on it, the same for any perturbation.\n")

    P("## Background curve: how many runs name a gene, by rank band\n")
    P("| band | tahoe | k562 |")
    P("|---|---|---|")
    for t in TRAMOS + [("fuera", "")]:
        fila = []
        for ds in celulas:
            p, n = curvas[ds].get(t, (float("nan"), 0))
            fila.append("—" if n == 0 or p != p else f"{100*p:.1f} % ({n} genes)")
        et = f"{t[0]}–{t[1]}" if t[1] != "" else f"outside the top {VENTANA}"
        P(f"| {et} | {fila[0]} | {fila[1]} |")

    P("\n## The panel, gene by gene\n")
    P("`-` = the gene is not expressed in that cell: there is nothing to ask.")
    P("`outside` = expressed, but below the cut of the 1,000.\n")
    P("| group | gene | tahoe: rank | tahoe: named | k562: rank | k562: named | verdict |")
    P("|---|---|---|---|---|---|---|")
    resumen = {"can be asked": [], "dudoso": [], "no": []}
    filas_json = []
    for grupo, gs in PANEL.items():
        for g in gs:
            if GRUPO[g] != grupo:
                continue
            cel = {}
            for ds in celulas:
                R, conj, runs = datos[ds]
                if g not in conj or R[g]["r_prompt"] is None:
                    cel[ds] = (None, None, None)
                    continue
                r = R[g]["r_prompt"]
                vistas = sum(g in s for s in runs)
                cel[ds] = (r, vistas, len(runs))
            txt = {}
            for ds in celulas:
                r, v, n = cel[ds]
                if r is None:
                    txt[ds] = ("—", "—")
                else:
                    txt[ds] = (str(r) if r <= VENTANA else f"{r} (fuera)",
                               f"{v}/{n}" if n else "no runs")
            # Two different things, and they have to be separated:
            #  (a) whether the model NAMES it -> the frequency measured in our runs;
            #  (b) whether what it says can depend on YOUR cell -> whether it enters the window.
            # A gene outside the window can come out named anyway (MAPT 6/33), but
            # then it comes out of the training prior, because its value in your cell was not read.
            tasas = {ds: (cel[ds][1] / cel[ds][2]) for ds in celulas
                     if cel[ds][0] and cel[ds][2]}
            if not [ds for ds in celulas if cel[ds][0]]:
                ver = "**no**: not expressed in either of the two"
                resumen["no"].append(g)
            else:
                mejor = max(tasas, key=lambda ds: tasas[ds]) if tasas else None
                tasa = tasas.get(mejor, 0.0)
                dentro = mejor is not None and cel[mejor][0] <= VENTANA
                if tasa < MIN_TASA:
                    ver = f"**no**: it almost never names it ({cel[mejor][1]}/{cel[mejor][2]} in {mejor})"                           if mejor else "**no**"
                    resumen["no"].append(g)
                elif dentro:
                    ver = f"**yes, in {mejor}** ({100*tasa:.0f} % of runs, {corridas_para(tasa)})"
                    resumen["can be asked"].append(g)
                else:
                    ver = f"**from memory**: it names it in {mejor} ({100*tasa:.0f} %) but it is "                           f"outside the window, so it has not read your cell"
                    resumen["dudoso"].append(g)
            P(f"| {grupo} | {g} | {txt['tahoe'][0]} | {txt['tahoe'][1]} "
                  f"| {txt['k562'][0]} | {txt['k562'][1]} | {ver} |")
            filas_json.append({"gen": g, "grupo": grupo,
                               "tahoe": {"r_prompt": cel["tahoe"][0], "nombrado": cel["tahoe"][1]},
                               "k562": {"r_prompt": cel["k562"][0], "nombrado": cel["k562"][1]},
                               "veredicto": ver})

    tot = sum(len(v) for v in resumen.values())
    P(f"\n## Recuento\n")
    P(f"- **can be asked** (it names it and has read your cell): {len(resumen['can be asked'])} de {tot}"
      f" — {', '.join(resumen['can be asked']) or 'ninguno'}")
    P(f"- **answers from memory** (it names it without having read your cell): {len(resumen['dudoso'])} de {tot}"
      f" — {', '.join(resumen['dudoso']) or 'none'}")
    P(f"- **cannot** (not expressed, or almost never named): {len(resumen['no'])} de {tot}")
    P("""
## How to read this

- **"yes, in X"**: the gene is among the 1,000 most expressed of that cell, so its value
  **from your cell does enter the prompt**, and the model names it often. It is the only case
  in which the answer can be about your cell and not about its memory of the training.
- **"from memory"**: the model names it, but the gene is below the cut of the 1,000, so
  **its value in your cell was never read**. What it says comes from the training prior. These
  are the dangerous ones: they give an answer that looks normal and does not depend on your experiment.
- **"no"**: either it is not expressed in that cell, or it names it less than 15 % of the time.

## Limits, and they are big

1. **Neither of the two cells is neural.** The model only distributes control cells for
   `tahoe` (A549, lung adenocarcinoma) and `k562` (myeloid leukemia). This table says what can
   be asked **in a lung and in a leukemia**, not in a neuron. That is why the cell type markers
   (GFAP, SNAP25, SYP, RBFOX3) and almost all of epilepsy are missing at once: in those
   cells those genes are not transcribed. To ask in brain you need your own baseline, and
   `raphaelhauser/cellgemma-brain` already tried that fine-tuning the model on 24 brain cohorts does not
   fix the root of the problem.
2. **The measured frequency comes from our runs**, which are 33 in tahoe and 92 in k562, with
   different drugs and token caps. It is a coarse rate, not a calibrated measure; a gene with
   5/33 could be between 5 % and 32 % real.
3. **The prompt rank is from cell 0** of each set. Among the 100 control cells the
   rank of a gene moves, and a gene at the edge of the cut will enter some times and not others.
4. **Naming it is not getting it right.** This table only says whether the model can talk about the gene. Whether what it
   says is true is another question, and there the field has already measured that it does not beat the mean of the
   training set (four independent groups, 05/12/2026).
5. That a gene is in the window **does not guarantee** that the model uses its value: only that it had it
   in front of it. That is what the cell swapped study that runs tonight is measuring.

## Method

`neurology_table.py`, CPU only. The rank is that of the gene in the control cell that goes into the
prompt (`try_model.celula_control`, the same cut of 1,000 that `construir_prompt` uses). The frequency
is how many of our runs of that cell name the gene, counting once per run. The
background curve is fitted with **all** the genes of the cell, not with those of the panel.
""")
    sal.close()
    json.dump({"ventana": VENTANA, "corridas": nruns, "genes": filas_json},
              open("results/neurology_table.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
