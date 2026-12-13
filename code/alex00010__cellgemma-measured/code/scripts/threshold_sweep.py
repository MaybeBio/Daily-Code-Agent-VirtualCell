"""Sweep of the CellGemma detection threshold: which genes does it name and which not?

WHAT IT MEASURES AND WHY
------------------------
On 04/12/2026 it was discovered locally that the model names APP (baseline expression rank 268
in A549) in 11 of 11 replicates, and ATXN2 (rank 462) in 0 of 11. That is: there seems to
be a **detection threshold tied to the baseline expression rank**, and in addition the stage 1
lists vary from 317 to more than 1,024 genes depending on the compound, which confounds
any ranking of a single gene.

This script turns that suspicion into a **curve**: detection frequency against
baseline expression rank. It is cheap because **each generation reports on the ~20 genes of the
panel at once**: one run per gene is not needed.

Cost: 4 compounds x 5 replicates = 20 generations, ~6 min each on CPU at 2.6 tok/s
-> about 2-3 h. One execution at a time (the model takes 9-15 GB of 32 GB).

Usage:
    .venv\\Scripts\\python scripts/threshold_sweep.py                    # full, A549
    .venv\\Scripts\\python scripts/threshold_sweep.py --dataset k562     # repeat on K562
    .venv\\Scripts\\python scripts/threshold_sweep.py --replicas 2       # quick test
    .venv\\Scripts\\python scripts/threshold_sweep.py --analyze <file.json>   # only the table

CONTROLS IT ALREADY HAS
  - DMSO as vehicle (background: how many times each gene comes out without a real drug).
  - Panel of disease genes + "anchor" genes chosen automatically at target
    ranks, so that the curve has spread-out points and not only where the targets fall.
  - Records the length of the list and whether it ended by itself, which is the main confounder.
  - Saves the entire raw output, to be able to reanalyze without generating again.

WHAT STILL NEEDS TO BE ADDED (if this gives a curve and a preprint is wanted)
  - Permutation control: shuffle the gene labels and check that the curve
    disappears (if it does not disappear, the curve is an artifact of the prompt).
  - Comparison against the mean-shift baseline (the gene gets the dataset mean).
"""
import argparse
import json
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import torch

import try_model
from atxn2_screen import COMPUESTOS, predicciones

AQUI = Path(__file__).resolve().parent
SALIDA = AQUI / "results"

# Neurological gene-dosage targets (the clinical interest) + reference genes.
PANEL_ENFERMEDAD = [
    "APP", "ATXN2", "ATXN1", "ATXN3", "SOD1", "TARDBP", "HTT", "SNCA", "MAPT",
    "PRNP", "GRN", "FXN", "GBA1", "NPC1", "TFEB", "UBE3A", "MECP2", "NFE2L2",
]
# Target ranks for the "anchor" genes: they give spread-out points of the curve.
RANGOS_OBJETIVO = [25, 50, 100, 150, 200, 250, 300, 350, 400, 500, 650,
                   800, 1000, 1300, 1700, 2200, 3000, 4000, 6000, 9000]

# Compounds: vehicle + three drugs of different classes and known potency.
COMPUESTOS_BARRIDO = ["DMSO", "17-AAG", "panobinostat", "digoxina"]


def construir_panel(genes, medias, n_ancla_por_rango=1):
    """Panel = disease genes present + one anchor gene near each target rank."""
    orden = np.argsort(medias)[::-1]
    rank = {genes[i]: r + 1 for r, i in enumerate(orden)}
    panel, origen = [], {}
    for g in PANEL_ENFERMEDAD:
        if g in rank and medias[genes.index(g)] > 0:
            panel.append(g)
            origen[g] = "enfermedad"
    usados = set(panel)
    for objetivo in RANGOS_OBJETIVO:
        for off in range(0, 60):
            for idx in (objetivo - 1 + off, objetivo - 1 - off):
                if 0 <= idx < len(orden):
                    g = genes[orden[idx]]
                    if g not in usados and medias[orden[idx]] > 0:
                        panel.append(g); origen[g] = f"ancla~{objetivo}"; usados.add(g)
                        break
            if len(panel) and panel[-1] in usados and origen.get(panel[-1], "").startswith("ancla"):
                break
    return panel, rank, origen


def analizar(fichero):
    j = json.load(open(fichero, encoding="utf-8"))
    meta, corridas = j["meta"], j["corridas"]
    rank, origen = meta["rank"], meta["origen"]
    det = defaultdict(lambda: defaultdict(int))   # gene -> compound -> times detected
    tot = defaultdict(int)                        # compuesto -> réplicas
    for c in corridas:
        tot[c["compuesto"]] += 1
        nombrados = {t[1:] for t in c["salida"].split() if t and t[0] in "+-"}
        for g in meta["panel"]:
            if g in nombrados:
                det[g][c["compuesto"]] += 1

    comps = [c for c in COMPUESTOS_BARRIDO if tot.get(c)]
    print(f"\n{meta['dataset']} / {meta['cell_line']} - replicates per compound: "
          + ", ".join(f"{c}={tot[c]}" for c in comps))
    print("\nlist length (genes named) per run:")
    for c in comps:
        ls = [len([t for t in r['salida'].split() if t and t[0] in '+-'])
              for r in corridas if r["compuesto"] == c]
        cerr = sum(1 for r in corridas if r["compuesto"] == c and r["termino"])
        print(f"  {c:14s} {sorted(ls)}  mean {np.mean(ls):6.0f}  closed on their own {cerr}/{len(ls)}")

    print(f"\n{'gene':10s} {'rank':>6s} {'source':>12s} " + " ".join(f"{c[:9]:>9s}" for c in comps) + "   TOTAL")
    for g in sorted(meta["panel"], key=lambda x: rank[x]):
        fila = [det[g].get(c, 0) for c in comps]
        t = sum(fila); n = sum(tot[c] for c in comps)
        print(f"{g:10s} {rank[g]:6d} {origen.get(g,''):>12s} "
              + " ".join(f"{v:>4d}/{tot[c]:<4d}" for v, c in zip(fila, comps))
              + f"   {t}/{n} ({100*t/max(n,1):.0f}%)")
    print("\nHow to read it: if the TOTAL column drops to 0 past a given rank, that is the threshold.")
    print("If a gene comes out the same in DMSO as in the drugs, there is no signal for that gene.")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", choices=["tahoe", "k562"], default="tahoe")
    ap.add_argument("--replicas", type=int, default=5)
    ap.add_argument("--tokens", type=int, default=4096,
                    help="4096 is enough: the lists close by themselves between 317 and ~1,100 genes")
    ap.add_argument("--concentration", default="0.5")
    ap.add_argument("--cell", type=int, default=0)
    ap.add_argument("--batch", type=int, default=0,
                    help="replicates per pass (num_return_sequences); 0 = all at once")
    ap.add_argument("--permute", action="store_true",
                    help="permutation control: shuffle the gene labels of the prompt")
    ap.add_argument("--analyze", default=None, help="only reanalyze an already generated JSON")
    a = ap.parse_args()

    if a.analyze:
        analizar(a.analyze)
        return

    from transformers import AutoModelForCausalLM, AutoTokenizer
    dev = try_model.dispositivo(False)
    print(f"Dispositivo: {dev}", flush=True)
    t0 = time.time()
    tok = AutoTokenizer.from_pretrained(try_model.MODELO)
    model = AutoModelForCausalLM.from_pretrained(try_model.MODELO, dtype=torch.bfloat16).to(dev).eval()
    print(f"Modelo cargado en {time.time() - t0:.0f} s", flush=True)

    dec, md = try_model.cargar_decoder(a.dataset)
    controles = try_model.leer_json("controls_sample.json")
    genes, ctrl, basal = try_model.celula_control(controles, a.dataset, a.cell, md)
    medias = np.array([np.mean([c["expression"][i] for c in controles[a.dataset]["cells"]])
                       for i in range(len(genes))], dtype=np.float32)
    panel, rank, origen = construir_panel(genes, medias)
    print(f"Panel de {len(panel)} genes, rangos {min(rank[g] for g in panel)}–"
          f"{max(rank[g] for g in panel)}", flush=True)

    SALIDA.mkdir(exist_ok=True)
    sufijo = "_permutado" if a.permute else ""
    f = SALIDA / f"{time.strftime('%Y%m%d-%H%M%S')}_sweep_{a.dataset}{sufijo}.json"
    out = {"meta": {"dataset": a.dataset, "cell_line": controles[a.dataset]["cell_line"],
                    "celula": a.cell, "concentracion": a.concentration, "tokens": a.tokens,
                    "permutado": bool(a.permute),
                    "panel": panel, "rank": {g: int(rank[g]) for g in panel}, "origen": origen},
           "corridas": []}
    total = len(COMPUESTOS_BARRIDO) * a.replicas
    hecho = 0
    lote = a.batch if a.batch > 0 else a.replicas
    for nombre in COMPUESTOS_BARRIDO:
        r = 0
        while r < a.replicas:
            n = min(lote, a.replicas - r)
            semilla = (hash(nombre) % 10000) if a.permute else None
            try:
                tanda = predicciones(model, tok, dec, md, controles, nombre, COMPUESTOS[nombre],
                                     a.concentration, a.cell, a.tokens, dev,
                                     n=n, dataset=a.dataset, mezclar_etiquetas=semilla)
            except (RuntimeError, MemoryError) as e:
                if n == 1:
                    raise
                print(f"  batch of {n} failed ({type(e).__name__}: {e}); switching to one at a time",
                      flush=True)
                lote = 1
                continue
            for k, (res, texto) in enumerate(tanda):
                res["replica"] = r + k + 1
                res["salida"] = texto
                out["corridas"].append(res)
                hecho += 1
                n_nom = len([t for t in texto.split() if t and t[0] in "+-"])
                print(f"[{hecho}/{total}] {nombre} r{res['replica']}: {res['tokens']} tok, "
                      f"{res['segundos']} s (batch {n}), list={n_nom}, "
                      f"cerro_sola={res['termino']}", flush=True)
            f.write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")
            r += n
    print(f"\nSaved to {f}", flush=True)
    analizar(f)


if __name__ == "__main__":
    main()
