"""Does what CellGemma predicts change if you put more genes in the prompt? (the k cutoff)

THE QUESTION
-----------
`try_model.construir_prompt` calls `top_genes(..., k=1000)`: of the ~7,700 genes with value > 0
in an A549 cell, the model is only given **the 1,000 most expressed**. It is the cutoff of the
official model card code and **nobody has audited it**. Measured on 04/12/2026 in 11 generations:

  - being in the prompt does NOT multiply by ~20 (corrected on 05/12 with the permutation control):
    with the labels shuffled, inside the prompt gives 0.92x (7.77 % inside / 8.41 % outside).
    The 20x was caused by WHICH genes are in the prompt (the 1,000 most expressed = high |mdg|,
    many citations, housekeeping), not by membership.
    (10-20 % inside, 0.5-2.7 % outside);
  - but **66.6 %** of the mentions are of genes that were NOT in the prompt, so the
    model does not limit itself to copying the list.

If raising k puts into the prompt genes that were outside before and those genes start being named,
then **the k cutoff decides what can be predicted**, and the gene-dosage genes (HTT at
rank 2,207, ATXN3 2,632, GRN and MAPT 3,206, PRNP 4,109) were excluded by one line of
code, not by the model. If nothing changes, the output is even more independent of the input
than it seemed.

THE CONTRAST THAT GIVES POWER WITH FEW RUNS
-----------------------------------------------
There is no need to focus on one gene. The **aggregate detection of the ~4,000 genes of
ranks 1,001-5,000** is compared: with k=1,000 they are outside (0.5 % measured) and with k=5,000 they are inside. That is
thousands of genes per run, so two or three generations already decide.

TECHNICAL NOTICE
-------------
With k=5,000 the prompt goes from ~6,000 to ~25,000 tokens. The model's 7 full-attention layers
(the other 35 are sliding of 512) would materialize a 25,000 x 25,000 matrix with the
`eager` implementation: that is why it is loaded with `attn_implementation="sdpa"`. The script staggers
k from smallest to largest and saves after each generation, so if one k blows up, what came before
is kept.

Usage:
    .venv\\Scripts\\python scripts/experiment_k.py
    .venv\\Scripts\\python scripts/experiment_k.py --ks 1000,5000 --replicas 2
    .venv\\Scripts\\python scripts/experiment_k.py --analyze results/<file>.json
"""
import argparse
import json
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import torch

import try_model
from atxn2_screen import COMPUESTOS

AQUI = Path(__file__).resolve().parent
SALIDA = AQUI / "results"
# Gene-dosage genes that enter the prompt only when k goes up (rank in cell 0 of A549).
VIGILADOS = {"APP": 148, "NPC1": 219, "GLS": 403, "ATXN2": 507, "NFE2L2": 1341, "FUS": 1835,
             "HTT": 2207, "ATXN3": 2632, "GRN": 3206, "MAPT": 3206, "PRNP": 4109, "SOD1": 4109,
             "TARDBP": 5444, "FXN": 5444, "SNCA": 5444}


def una(model, tok, controles, dataset, celula, nombre, k, tokens, dev, md):
    genes, ctrl, basal = try_model.celula_control(controles, dataset, celula, md)
    smi = try_model.smiles_canonico(COMPUESTOS[nombre])
    pert = f"Drug name: {nombre}\nDrug SMILES: {smi}\nConcentration: 0.5 uM"
    prompt = try_model.construir_prompt(pert, genes, ctrl, basal, k=k)
    inputs = tok(f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n",
                 return_tensors="pt", add_special_tokens=False).to(dev)
    n_prompt = inputs["input_ids"].shape[1]
    paradas = {tok.eos_token_id, tok.convert_tokens_to_ids("<turn|>")}
    t0 = time.time()
    with torch.no_grad():
        out = model.generate(**inputs, max_new_tokens=tokens, do_sample=True, temperature=0.7,
                             pad_token_id=tok.pad_token_id, eos_token_id=sorted(paradas))
    seg = time.time() - t0
    ids = out[0, n_prompt:].tolist()
    corte = next((j + 1 for j, i in enumerate(ids) if i in paradas), len(ids))
    texto = tok.decode(ids[:corte], skip_special_tokens=True).strip()
    return {"k": k, "compuesto": nombre, "tokens_prompt": int(n_prompt), "tokens": corte,
            "segundos": round(seg), "tok_s": round(corte / seg, 2),
            "termino": corte < len(ids) or ids[corte - 1] in paradas,
            "salida": texto}


def analizar(fichero):
    j = json.load(open(fichero, encoding="utf-8"))
    meta, corridas = j["meta"], j["corridas"]
    controles = try_model.leer_json("controls_sample.json")
    dec, md = try_model.cargar_decoder(meta["dataset"])
    genes, ctrl, basal = try_model.celula_control(controles, meta["dataset"], meta["celula"], md)
    setg = set(genes)
    orden = [i for i in np.argsort(ctrl)[::-1] if ctrl[i] > 0][:20000]
    rango = {genes[i]: p + 1 for p, i in enumerate(orden)}

    porks = defaultdict(list)
    for c in corridas:
        porks[c["k"]].append(c)
    ks = sorted(porks)
    print(f"\n{'='*96}\n{Path(fichero).name} — {meta['dataset']}/{meta['cell_line']}, "
          f"célula {meta['celula']}")
    print(f"\n{'k':>6s} {'runs':>8s} {'tok prompt':>10s} {'list':>8s} {'closed':>6s} "
          f"{'min/corrida':>11s}")
    for k in ks:
        cs = porks[k]
        ls = [len([t for t in c["salida"].split() if len(t) > 1 and t[0] in "+-"]) for c in cs]
        print(f"{k:6d} {len(cs):8d} {np.mean([c['tokens_prompt'] for c in cs]):10.0f} "
              f"{np.mean(ls):8.0f} {sum(1 for c in cs if c['termino']):3d}/{len(cs):<2d} "
              f"{np.mean([c['segundos'] for c in cs])/60:11.1f}")

    # THE MAIN MEASURE: detection by rank band, for each k.
    tramos = [(1, 300), (301, 1000), (1001, 2000), (2001, 3500), (3501, 5000), (5001, 8000)]
    print(f"\nDETECTION by expression-rank band (the band is INSIDE the prompt if "
          f"its limit ≤ k)\n{'band':>12s} {'genes':>6s} " + " ".join(f"{'k='+str(k):>12s}" for k in ks))
    for a, b in tramos:
        gs = [g for g, r in rango.items() if a <= r <= b]
        if not gs:
            continue
        fila = []
        for k in ks:
            cs = porks[k]
            hits = sum(len({t[1:].upper() for t in c["salida"].split()
                            if len(t) > 1 and t[0] in "+-"} & set(gs)) for c in cs)
            d = hits / (len(gs) * len(cs))
            fila.append(f"{100*d:7.1f}%{'*' if b <= k else ' '}")
        print(f"{f'{a}-{b}':>12s} {len(gs):6d} " + " ".join(f"{v:>12s}" for v in fila))
    print("  (* = that band was inside the prompt with that k)")

    print(f"\nGENE-DOSAGE GENES watched (times named / runs):")
    print(f"{'gene':8s} {'rank':>6s} " + " ".join(f"{'k='+str(k):>10s}" for k in ks))
    for g, _ in sorted(VIGILADOS.items(), key=lambda x: rango.get(x[0], 10**6)):
        if g not in setg:
            continue
        fila = []
        for k in ks:
            cs = porks[k]
            n = sum(1 for c in cs if g in {t[1:].upper() for t in c["salida"].split()
                                           if len(t) > 1 and t[0] in "+-"})
            fila.append(f"{n}/{len(cs)}" + ("*" if rango.get(g, 10**9) <= k else ""))
        print(f"{g:8s} {rango.get(g,0):6d} " + " ".join(f"{v:>10s}" for v in fila))

    # does the list of the genes that were already inside with k=1000 change?
    if len(ks) > 1:
        base = ks[0]
        prim = [g for g, r in rango.items() if r <= 1000]
        print(f"\ndo the predictions for the 1,000 genes that were ALREADY inside change?")
        for k in ks:
            cs = porks[k]
            sets = [{t[1:].upper() for t in c["salida"].split() if len(t) > 1 and t[0] in "+-"}
                    & set(prim) for c in cs]
            med = np.mean([len(s) for s in sets])
            jac = []
            for i in range(len(sets)):
                for jj in range(i + 1, len(sets)):
                    u = len(sets[i] | sets[jj])
                    if u:
                        jac.append(len(sets[i] & sets[jj]) / u)
            print(f"  k={k:5d}: names {med:5.0f} of those 1,000   "
                  f"Jaccard between replicates = {np.mean(jac) if jac else float('nan'):.3f}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ks", default="2000,3500,5000",
                    help="values of k, from smallest to largest (k=1000 is already measured with 11 runs)")
    ap.add_argument("--compounds", default="DMSO,17-AAG")
    ap.add_argument("--replicas", type=int, default=2)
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
    print(f"Modelo cargado en {time.time()-t0:.0f} s (atención: sdpa)", flush=True)

    dec, md = try_model.cargar_decoder(a.dataset)
    controles = try_model.leer_json("controls_sample.json")
    SALIDA.mkdir(exist_ok=True)
    f = SALIDA / f"{time.strftime('%Y%m%d-%H%M%S')}_experiment_k.json"
    out = {"meta": {"dataset": a.dataset, "cell_line": controles[a.dataset]["cell_line"],
                    "celula": a.cell, "tokens": a.tokens,
                    "ks": [int(x) for x in a.ks.split(",")]}, "corridas": []}
    ks = [int(x) for x in a.ks.split(",")]
    comps = a.compounds.split(",")
    total = len(ks) * len(comps) * a.replicas
    hecho = 0
    for k in ks:                      # from smallest to largest: if the large k blows up, the rest is there
        for r in range(a.replicas):
            for nombre in comps:
                try:
                    res = una(model, tok, controles, a.dataset, a.cell, nombre, k,
                              a.tokens, dev, md)
                except (RuntimeError, MemoryError) as e:
                    print(f"  k={k} falló: {type(e).__name__}: {e}", flush=True)
                    f.write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")
                    print(f"\nSaved to {f}", flush=True)
                    analizar(f)
                    return
                res["replica"] = r + 1
                out["corridas"].append(res)
                f.write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")
                hecho += 1
                n = len([t for t in res["salida"].split() if len(t) > 1 and t[0] in "+-"])
                print(f"[{hecho}/{total}] k={k} {nombre} r{r+1}: prompt={res['tokens_prompt']} tok, "
                      f"output={res['tokens']} tok in {res['segundos']}s "
                      f"({res['tok_s']} tok/s), lista={n}, cerró={res['termino']}", flush=True)
    print(f"\nSaved to {f}", flush=True)
    analizar(f)


if __name__ == "__main__":
    main()
