"""PERMUTATION CONTROL: does CellGemma read the cell or recite famous genes?

WHAT IS MEASURED AND WHY
---------------------
On 04/12/2026 it was measured, over 11 A549 generations and the 19,720 genes, that between two genes
that are **equally expressed** and that **change the same in the real data** (`|mean_delta_global|`),
the model names the one with more PubMed citations **2.3x more**. The bias survives controlling
for expression and responsiveness, but it lacks the control that makes it defensible.

Here the **labels** of the prompt genes are shuffled leaving **the expression values in
place**: position 1 of the prompt still carries the highest value of the cell, but with the
name of any gene. The prompt stops being a true description of the cell and
becomes a list of 1,000 random names with plausible values.

Two possible results, and both say something:

  - **The citation bias PERSISTS** -> the model is not reading this cell: it emits genes it knows
    by heart, and the literature is what orders that memory. The finding stands on its own and
    is the central experiment of the note.
  - **The bias DISAPPEARS** -> it came from the input (the famous genes are the ones that were
    really at the top in the cell) and the interpretation has to be rethought.

And on the side it answers a question that no repo has answered: **what weighs more, the prompt or
memory?** The detection of the genes **present in the shuffled prompt** (random names) is compared with that of the genes **really most expressed in A549**, which the shuffle has left out.
If the latter are named more than the former, the prompt barely drives anything.

Deterministic seeds (`crc32` of the compound + replicate number): Python's `hash()` changes in
every process because of `PYTHONHASHSEED` and would make the experiment irreproducible.

Usage:
    .venv\\Scripts\\python scripts/control_permutation.py                      # 3 replicates x 2 compounds
    .venv\\Scripts\\python scripts/control_permutation.py --replicas 2
    .venv\\Scripts\\python scripts/control_permutation.py --analyze results/<file>.json
"""
import argparse
import json
import time
import zlib
from pathlib import Path

import numpy as np
import torch

import try_model
from atxn2_screen import COMPUESTOS, predicciones

AQUI = Path(__file__).resolve().parent
SALIDA = AQUI / "results"
CITAS = AQUI / "data_viaB" / "citations_by_symbol.json"
NO_PERMUTADO = AQUI / "data_viaB" / "detection_frequency_11runs.json"


def semilla_de(nombre, replica):
    """Deterministic and different in each replicate, so as not to measure a single permutation."""
    return (zlib.crc32(nombre.encode()) + 7919 * replica) % (2**31)


def genes_del_prompt(genes, ctrl, semilla, k=1000):
    """Which names go into the prompt (and at what rank) with that permutation."""
    gp = genes
    if semilla is not None:
        rng = np.random.default_rng(semilla)
        gp = list(np.array(genes, dtype=object)[rng.permutation(len(genes))])
    idx = [i for i in np.argsort(ctrl)[::-1] if ctrl[i] > 0][:k]
    return {gp[i]: p + 1 for p, i in enumerate(idx)}


def nombrados(texto, setg):
    return {t[1:].upper() for t in texto.split() if len(t) > 1 and t[0] in "+-"} & setg


def rankdata(a):
    a = np.asarray(a, float)
    o = a.argsort()
    r = np.empty(len(a))
    r[o] = np.arange(1, len(a) + 1)
    _, inv, cts = np.unique(a, return_inverse=True, return_counts=True)
    s = np.zeros(len(cts))
    np.add.at(s, inv, r)
    return (s / cts)[inv]


def spear(x, y):
    rx, ry = rankdata(x), rankdata(y)
    rx -= rx.mean()
    ry -= ry.mean()
    return float(rx @ ry / np.sqrt((rx @ rx) * (ry @ ry)))


def analizar(fichero):
    j = json.load(open(fichero, encoding="utf-8"))
    meta, corridas = j["meta"], j["corridas"]
    ds, cel = meta["dataset"], meta["celula"]
    controles = try_model.leer_json("controls_sample.json")
    dec, md = try_model.cargar_decoder(ds)
    genes, ctrl, basal = try_model.celula_control(controles, ds, cel, md)
    setg = set(genes)
    citas = json.load(open(CITAS, encoding="utf-8"))
    mdu = {k.upper(): abs(float(v)) for k, v in md.items()}
    real = genes_del_prompt(genes, ctrl, None)          # el prompt verdadero
    N = len(corridas)

    print(f"\n{'='*94}\nCONTROL DE PERMUTACIÓN — {Path(fichero).name}")
    print(f"{ds}/{meta['cell_line']}, cell {cel}, {N} generations with shuffled labels")

    # detection per gene, and whether that gene was in ITS shuffled prompt
    veces = {}
    veces_dentro = {}
    ocasiones_dentro = {}
    for c in corridas:
        prompt_c = genes_del_prompt(genes, ctrl, c["permutado"])
        nom = nombrados(c["salida"], setg)
        for g in genes:
            if g in prompt_c:
                ocasiones_dentro[g] = ocasiones_dentro.get(g, 0) + 1
        for g in nom:
            veces[g] = veces.get(g, 0) + 1
            if g in prompt_c:
                veces_dentro[g] = veces_dentro.get(g, 0) + 1

    print("\n1) IS IT THE PROMPT OR THE MEMORY THAT RULES?")
    den_d = sum(ocasiones_dentro.values())
    num_d = sum(veces_dentro.values())
    fuera_oc = len(genes) * N - den_d
    fuera_n = sum(veces.values()) - num_d
    print(f"   genes PRESENT in the shuffled prompt (random names): "
          f"{100*num_d/max(den_d,1):5.2f}%  ({num_d}/{den_d})")
    print(f"   genes ABSENT from the shuffled prompt:               "
          f"{100*fuera_n/max(fuera_oc,1):5.2f}%  ({fuera_n}/{fuera_oc})")
    # and the really expressed ones, which the shuffle takes out of the prompt
    top_real = [g for g, p in real.items() if p <= 300]
    n_real = sum(veces.get(g, 0) for g in top_real)
    oc_real = 0
    for c in corridas:
        pc = genes_del_prompt(genes, ctrl, c["permutado"])
        oc_real += sum(1 for g in top_real if g not in pc)
    print(f"   genes of the cell's REAL TOP-300, when the shuffle leaves them out: "
          f"{100*sum(veces.get(g,0) for g in top_real if True)/max(len(top_real)*N,1):5.2f}%")
    print("   (unpermuted, those of the real top-300 were named about 20 % of the time)")

    print("\n2) DOES THE CITATION BIAS PERSIST WITH THE LABELS SHUFFLED?")
    y = np.array([veces.get(g, 0) / N for g in genes])
    lc = np.array([np.log10(citas.get(g, 0) + 1) for g in genes])
    dg = np.array([mdu.get(g, 0.0) for g in genes])
    print(f"   Spearman detection vs citations      = {spear(lc,y):+.3f}")
    print(f"   Spearman detección vs |mean_delta|   = {spear(dg,y):+.3f}")
    q = np.quantile(dg, [0, .25, .5, .75, 1.0])
    print(f"\n   {'cuartil |mdg|':>14s} {'n':>5s} {'few citations':>12s} {'many citations':>13s} {'cociente':>9s}")
    for i in range(4):
        sel = (dg >= q[i]) & (dg <= q[i + 1])
        cs, ys = lc[sel], y[sel]
        m = np.median(cs)
        bajo, alto = ys[cs <= m], ys[cs > m]
        if len(bajo) < 20 or len(alto) < 20:
            continue
        coc = alto.mean() / bajo.mean() if bajo.mean() > 0 else float("inf")
        print(f"   {'Q'+str(i+1):>14s} {sel.sum():5d} {100*bajo.mean():11.2f}% "
              f"{100*alto.mean():12.2f}% {coc:8.1f}x")
    print("   WITHOUT permuting (11 runs, the same quartiles): Q3 2.3x, Q4 2.3x")

    print("\n3) ARE THEY THE SAME GENES AS WITHOUT PERMUTING?")
    if NO_PERMUTADO.exists():
        base = json.load(open(NO_PERMUTADO, encoding="utf-8"))
        nb = {g for g, v in base.items() if v >= 10}
        np_ = {g for g, v in veces.items() if v >= max(1, N - 1)}
        inter = nb & np_
        print(f"   core unpermuted: {len(nb)}   core permuted: {len(np_)}   "
              f"comparten: {len(inter)}")
        print(f"   expected by chance: {len(nb)*len(np_)/len(genes):.1f}")
        if inter:
            print(f"   median citations of the shared ones: "
                  f"{np.median([citas.get(g,0) for g in inter]):.0f}")
            print(f"   ejemplos: {sorted(inter)[:30]}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--compounds", default="DMSO,17-AAG")
    ap.add_argument("--replicas", type=int, default=3)
    ap.add_argument("--dataset", default="tahoe")
    ap.add_argument("--cell", type=int, default=0)
    ap.add_argument("--tokens", type=int, default=4096)
    ap.add_argument("--analyze", default=None)
    a = ap.parse_args()
    if a.analyze:
        analizar(a.analyze)
        return

    from transformers import AutoModelForCausalLM, AutoTokenizer
    dev = try_model.dispositivo(False)
    print(f"Dispositivo: {dev}", flush=True)
    t0 = time.time()
    tok = AutoTokenizer.from_pretrained(try_model.MODELO)
    model = AutoModelForCausalLM.from_pretrained(
        try_model.MODELO, dtype=torch.bfloat16, attn_implementation="sdpa").to(dev).eval()
    print(f"Modelo cargado en {time.time()-t0:.0f} s", flush=True)

    dec, md = try_model.cargar_decoder(a.dataset)
    controles = try_model.leer_json("controls_sample.json")
    SALIDA.mkdir(exist_ok=True)
    f = SALIDA / f"{time.strftime('%Y%m%d-%H%M%S')}_permutation.json"
    out = {"meta": {"dataset": a.dataset, "cell_line": controles[a.dataset]["cell_line"],
                    "celula": a.cell, "tokens": a.tokens, "k": 1000,
                    "que_es": "labels of the prompt genes shuffled; values intact"},
           "corridas": []}
    comps = a.compounds.split(",")
    total = len(comps) * a.replicas
    hecho = 0
    for r in range(1, a.replicas + 1):
        for nombre in comps:
            s = semilla_de(nombre, r)
            res, texto = predicciones(model, tok, dec, md, controles, nombre, COMPUESTOS[nombre],
                                      "0.5", a.cell, a.tokens, dev, n=1, dataset=a.dataset,
                                      mezclar_etiquetas=s)[0]
            res["replica"] = r
            res["salida"] = texto
            out["corridas"].append(res)
            f.write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")
            hecho += 1
            n = len([t for t in texto.split() if len(t) > 1 and t[0] in "+-"])
            print(f"[{hecho}/{total}] {nombre} r{r} semilla={s}: {res['tokens']} tok en "
                  f"{res['segundos']}s, lista={n}, cerró={res['termino']}", flush=True)
    print(f"\nSaved to {f}", flush=True)
    analizar(f)


if __name__ == "__main__":
    main()
