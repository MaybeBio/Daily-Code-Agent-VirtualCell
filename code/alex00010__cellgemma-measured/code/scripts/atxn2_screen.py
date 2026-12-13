"""Test of the gene-dose virtual screen: does CellGemma predict that a drug lowers ATXN2?

Positive controls: HSP90 inhibitors (17-AAG, geldanamycin, 17-DMAG) and digoxin
(cardiac glycoside). They are the two classes that came out in the real screen of 428.759
compounds by Scoles et al. (J Biol Chem 2022) as selective lowerers of ATXN2.
Negative control: an unrelated compound (and the DMSO vehicle, for calibration).

What it measures: whether `-ATXN2` appears in the stage 1 list and at what position. Stage 2
(continuous LFC) is NOT useful for ranking drugs: it is dominated by the dataset mean
(failure FM3, see HISTORY.md), so the useful signal is the rank in stage 1.

Usage:
    .venv\\Scripts\\python scripts/atxn2_screen.py --tokens 3072
    .venv\\Scripts\\python scripts/atxn2_screen.py --compound 17-AAG --replicas 5
"""
import argparse
import json
import time
from pathlib import Path

import numpy as np
import torch

import try_model  # reuses the prompt, decoder and parsing already validated

AQUI = Path(__file__).resolve().parent
SALIDA = AQUI / "results"

# SMILES tomados de PubChem (propiedad SMILES, 04/12/2026), no escritos a mano.
COMPUESTOS = {
    # Positive controls: classes that lower ATXN2 in the real screen
    "17-AAG": "C[C@H]1C[C@@H]([C@@H]([C@H](/C=C(/[C@@H]([C@H](/C=C\\C=C(\\C(=O)NC2=CC(=O)C(=C(C1)C2=O)NCC=C)/C)OC)OC(=O)N)\\C)C)O)OC",
    "geldanamicina": "C[C@H]1C[C@@H]([C@@H]([C@H](/C=C(/[C@@H]([C@H](/C=C\\C=C(\\C(=O)NC2=CC(=O)C(=C(C1)C2=O)OC)/C)OC)OC(=O)N)\\C)C)O)OC",
    "17-DMAG": "C[C@H]1C[C@@H]([C@@H]([C@H](/C=C(/[C@@H]([C@H](/C=C\\C=C(\\C(=O)NC2=CC(=O)C(=C(C1)C2=O)NCCN(C)C)/C)OC)OC(=O)N)\\C)C)O)OC",
    "digoxina": "C[C@@H]1[C@H]([C@H](C[C@@H](O1)O[C@@H]2[C@H](O[C@H](C[C@@H]2O)O[C@@H]3[C@H](O[C@H](C[C@@H]3O)O[C@H]4CC[C@]5([C@@H](C4)CC[C@@H]6[C@@H]5C[C@H]([C@]7([C@@]6(CC[C@@H]7C8=CC(=O)OC8)O)C)O)C)C)C)O)O",
    # Control negativo de fármaco y vehículo
    "panobinostat": "Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1",
    "DMSO": "CS(=O)C",
}

GENES_DIANA = ["ATXN2", "ATXN1", "SOD1", "TARDBP", "HTT", "SNCA", "APP", "GRN"]


def predicciones(model, tok, dec, md, controles, nombre, smiles, conc, celula, tokens, dev,
                 n=1, dataset="tahoe", mezclar_etiquetas=None):
    """n replicates of the SAME prompt in a single pass (num_return_sequences).

    The prompt is identical between replicates, so there is no padding on the input and on CPU the
    cost per decoding step barely rises with the batch: it is a nearly free ~xN (section 7
    of the handoff). Returns a list of (res, text), one per replicate.

    `mezclar_etiquetas`: seed for the PERMUTATION CONTROL. It shuffles the names of the
    genes in the prompt while keeping the expression values in place, so that the rank
    stops corresponding to the gene. If the detection curve survives this, it is an artifact
    of the prompt and not of the model.
    """
    smi = try_model.smiles_canonico(smiles)
    pert = f"Drug name: {nombre}\nDrug SMILES: {smi}\nConcentration: {conc} uM"
    genes, ctrl, basal = try_model.celula_control(controles, dataset, celula, md)
    genes_prompt = genes
    if mezclar_etiquetas is not None:
        rng = np.random.default_rng(mezclar_etiquetas)
        genes_prompt = list(np.array(genes, dtype=object)[rng.permutation(len(genes))])
    prompt = try_model.construir_prompt(pert, genes_prompt, ctrl, basal)
    inputs = tok(f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n",
                 return_tensors="pt", add_special_tokens=False).to(dev)
    n_prompt = inputs["input_ids"].shape[1]
    paradas = {tok.eos_token_id, tok.convert_tokens_to_ids("<turn|>")}
    t0 = time.time()
    with torch.no_grad():
        out = model.generate(**inputs, max_new_tokens=tokens, do_sample=True, temperature=0.7,
                             num_return_sequences=n,
                             pad_token_id=tok.pad_token_id,
                             eos_token_id=sorted(paradas))
    seg = time.time() - t0

    gene_to_idx = {g: i for i, g in enumerate(genes)}
    salidas = []
    for fila in range(out.shape[0]):
        ids = out[fila, n_prompt:].tolist()
        # The batch is padded at the back after the stop: cut at the first stop.
        corte = next((k + 1 for k, i in enumerate(ids) if i in paradas), len(ids))
        termino = corte <= len(ids) and any(i in paradas for i in ids)
        n_new = corte
        texto = tok.decode(ids[:corte], skip_special_tokens=True).strip()
        up, down = try_model.parse_genes(texto, gene_to_idx)
        res = {
            "compuesto": nombre, "concentracion": conc, "celula": celula, "dataset": dataset,
            "tokens": n_new, "segundos": round(seg), "tok_s": round(n_new / seg, 2),
            "lote": n, "permutado": mezclar_etiquetas,
            "termino": bool(termino),  # True = the model closed the list on its own
            "n_suben": len(up), "n_bajan": len(down),
        }
        for g in GENES_DIANA:
            res[g] = ("baja", down.index(g) + 1, len(down)) if g in down else \
                     ("sube", up.index(g) + 1, len(up)) if g in up else ("ausente", None, None)
        salidas.append((res, texto))
    return salidas


def una_prediccion(model, tok, dec, md, controles, nombre, smiles, conc, celula, tokens, dev,
                   dataset="tahoe"):
    return predicciones(model, tok, dec, md, controles, nombre, smiles, conc, celula,
                        tokens, dev, n=1, dataset=dataset)[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--compound", default=None, help="one of COMPOUNDS; by default, all")
    ap.add_argument("--tokens", type=int, default=3072)
    ap.add_argument("--replicas", type=int, default=1)
    ap.add_argument("--concentration", default="0.5")
    ap.add_argument("--cell", type=int, default=0)
    a = ap.parse_args()

    from transformers import AutoModelForCausalLM, AutoTokenizer
    dev = try_model.dispositivo(False)
    print(f"Dispositivo: {dev}", flush=True)
    t0 = time.time()
    tok = AutoTokenizer.from_pretrained(try_model.MODELO)
    model = AutoModelForCausalLM.from_pretrained(try_model.MODELO, dtype=torch.bfloat16).to(dev).eval()
    print(f"Modelo cargado en {time.time() - t0:.0f} s", flush=True)

    dec, md = try_model.cargar_decoder("tahoe")
    controles = try_model.leer_json("controls_sample.json")
    nombres = [a.compound] if a.compound else list(COMPUESTOS)

    SALIDA.mkdir(exist_ok=True)
    f = SALIDA / f"{time.strftime('%Y%m%d-%H%M%S')}_atxn2_screen.json"
    todo = []
    for nombre in nombres:
        for r in range(a.replicas):
            res, texto = una_prediccion(model, tok, dec, md, controles, nombre,
                                        COMPUESTOS[nombre], a.concentration, a.cell,
                                        a.tokens, dev)
            res["replica"] = r + 1
            res["salida"] = texto
            todo.append(res)
            print(f"{nombre} r{r+1}: {res['tokens']} tok en {res['segundos']} s "
                  f"({res['tok_s']} tok/s), terminó={res['termino']}, "
                  f"up={res['n_suben']} down={res['n_bajan']} | "
                  + " ".join(f"{g}={res[g][0]}:{res[g][1]}" for g in GENES_DIANA), flush=True)
            f.write_text(json.dumps(todo, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"Saved to {f}", flush=True)


if __name__ == "__main__":
    main()
