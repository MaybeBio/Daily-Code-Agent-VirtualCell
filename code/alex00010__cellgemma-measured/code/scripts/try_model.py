"""Local test of CellGemma (code from the official model card + community fixes).

Usage (from the cellgemma folder):
    .venv\\Scripts\\python scripts/try_model.py                 # MYC knockdown in K562, 256 tokens (~5 min on CPU)
    .venv\\Scripts\\python scripts/try_model.py --example farmaco --tokens 1024
    .venv\\Scripts\\python scripts/try_model.py --tokens 8192   # as in the official evaluation (slow)

Fixes with respect to the model card (see HISTORY.md):
  - Loads from the local `model/` folder (downloads nothing).
  - parse_genes keeps the first mention of each gene (discussion #8, like the official demo).
  - Sign clamp: +GENE never goes down and -GENE never goes up (discussion #9).
  - Canonical RDKit SMILES before using them (discussion #9).
"""
import argparse
import json
import time
from pathlib import Path

import numpy as np
import safetensors.torch
import torch
from torch import nn
from transformers import AutoModelForCausalLM, AutoTokenizer

MODELO = Path(__file__).resolve().parent / "model"
RESULTADOS = Path(__file__).resolve().parent / "results"

PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)


def leer_json(rel):
    with open(MODELO / rel, encoding="utf-8") as f:
        return json.load(f)


def dispositivo(usar_xpu):
    # On this PC the Intel Arc GPU (16 GB shared) runs out of memory
    # (UR_RESULT_ERROR_OUT_OF_RESOURCES, 03/12/2026): CPU by default.
    if torch.cuda.is_available():
        return "cuda"
    if usar_xpu and hasattr(torch, "xpu") and torch.xpu.is_available():
        return "xpu"
    return "cpu"


class ExpressionDecoder(nn.Module):
    """MLP of the model card: predicts the expression change with respect to the baseline."""

    def __init__(self, input_dim, hidden_dims, max_exp_arg=88.0):
        super().__init__()
        self.input_dim = input_dim
        self.max_exp_arg = max_exp_arg
        self.bn0 = nn.BatchNorm1d(input_dim + 1)
        layers, d = [self.bn0], input_dim + 1
        for h in hidden_dims:
            layers += [nn.Linear(d, h), nn.ReLU()]
            d = h
        self.mlp = nn.Sequential(*layers, nn.Linear(d, 1))

    def forward(self, features, control_expression):
        eps, ctrl = 1e-6, control_expression.view(-1, 1)
        x = self.mlp(torch.cat([features, ctrl], dim=1))
        ctrl_safe = ctrl - torch.where(x >= 0, eps, -eps)
        exp_term = (x / ctrl_safe).clamp(max=self.max_exp_arg)
        neg_delta = ctrl_safe * (torch.exp(exp_term) - 1.0)
        return torch.where(x > 0, x, neg_delta) + eps


def cargar_decoder(nombre):
    cfg = leer_json(f"decoders/{nombre}/config.json")
    dec = ExpressionDecoder(cfg["input_dim"], cfg["hidden_dims"])
    dec.load_state_dict(safetensors.torch.load_file(MODELO / f"decoders/{nombre}/model.safetensors"))
    return dec.eval(), leer_json(f"decoders/{nombre}/mean_delta_global.json")


def celula_control(controles, dataset, idx, mean_deltas):
    c = controles[dataset]  # controls_sample.json only has 'tahoe' and 'k562' (discussion #12)
    genes = [g.upper() for g in c["genes"]]
    ctrl = np.array(c["cells"][idx]["expression"], dtype=np.float32)
    md = {k.upper(): float(v) for k, v in mean_deltas.items()}
    basal = np.maximum(0.0, ctrl + np.array([md[g] for g in genes], dtype=np.float32))
    return genes, ctrl, basal


def top_genes(v, genes, k=1000):
    return " ".join([genes[i] for i in np.argsort(v)[::-1] if v[i] > 0][:k])


def construir_prompt(perturbacion, genes, ctrl, basal, k=1000):
    """k = how many genes are put in the prompt. 1000 is what the official model card uses.

    It is the most important cut of the prompt and nobody has audited it: with k=1000, of the ~7,700
    genes with value > 0 in an A549 cell only 1,000 get in, and the remaining 6,700 are not
    asked about. See `experiment_k.py`.
    """
    return (
        f"{PREAMBLE}\n\n{perturbacion}\n\n"
        f"Source: {top_genes(ctrl, genes, k)}\n\n"
        f"Mean Global prediction: {top_genes(basal, genes, k)}\n"
        "Target: "
    )


def smiles_canonico(s):
    from rdkit import Chem
    return Chem.MolToSmiles(Chem.MolFromSmiles(s), isomericSmiles=True, canonical=True)


def parse_genes(texto, gene_to_idx):
    """First valid mention of each gene; repeated ones are discarded."""
    up, down, vistos = [], [], set()
    for t in texto.split():
        if len(t) < 2 or t[0] not in "+-":
            continue
        g = t[1:].upper()
        if g in gene_to_idx and g not in vistos:
            vistos.add(g)
            (up if t[0] == "+" else down).append(g)
    return up, down


def reconstruir(texto, genes, ctrl, basal, decoder):
    gene_to_idx = {g: i for i, g in enumerate(genes)}
    up, down = parse_genes(texto, gene_to_idx)
    residuo = np.zeros_like(basal)
    if up or down:
        task_oh = [0.0] * 7 + [1.0]
        feats, ctrl_vals, idxs, signos = [], [], [], []
        for is_up, lista in ((1.0, up), (0.0, down)):
            for rank, g in enumerate(lista):
                feats.append([is_up, float(rank), float(len(up)), float(len(down))] + task_oh)
                ctrl_vals.append(basal[gene_to_idx[g]])
                idxs.append(gene_to_idx[g])
                signos.append(is_up)
        with torch.no_grad():
            d = decoder(torch.tensor(feats), torch.tensor(ctrl_vals)).cpu().numpy().flatten()
        s = np.array(signos)
        d = np.where(s == 1.0, np.maximum(d, 0.0), np.minimum(d, 0.0))  # sign clamp
        residuo[idxs] = d
    pred = basal + residuo
    return pred, pred - ctrl, up, down


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--example", choices=["knockdown", "farmaco"], default="knockdown")
    ap.add_argument("--tokens", type=int, default=256, help="max. output tokens (official: 8192)")
    ap.add_argument("--cell", type=int, default=0)
    ap.add_argument("--xpu", action="store_true", help="try the Intel GPU (on this PC it fails from memory)")
    a = ap.parse_args()

    dev = dispositivo(a.xpu)
    print(f"Dispositivo: {dev}")
    t0 = time.time()
    tok = AutoTokenizer.from_pretrained(MODELO)
    model = AutoModelForCausalLM.from_pretrained(MODELO, dtype=torch.bfloat16).to(dev).eval()
    print(f"Modelo cargado en {time.time() - t0:.0f} s")

    controles = leer_json("controls_sample.json")
    if a.example == "knockdown":
        dataset = "k562"
        pert = "Gene knockdown: " + leer_json("kg_sentences.json")["MYC"].strip()
    else:
        dataset = "tahoe"
        smi = smiles_canonico("Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1")
        pert = f"Drug name: Panobinostat\nDrug SMILES: {smi}\nConcentration: 0.5 uM"

    decoder, md = cargar_decoder(dataset)
    genes, ctrl, basal = celula_control(controles, dataset, a.cell, md)
    prompt = construir_prompt(pert, genes, ctrl, basal)
    inputs = tok(f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n",
                 return_tensors="pt", add_special_tokens=False).to(dev)
    print(f"Prompt: {inputs['input_ids'].shape[1]} tokens. Generating up to {a.tokens}...")

    t1 = time.time()
    with torch.no_grad():
        out = model.generate(**inputs, max_new_tokens=a.tokens, do_sample=True, temperature=0.7,
                             pad_token_id=tok.pad_token_id,
                             eos_token_id=[tok.eos_token_id, tok.convert_tokens_to_ids("<turn|>")])
    n_new = out.shape[1] - inputs["input_ids"].shape[1]
    texto = tok.decode(out[0, inputs["input_ids"].shape[1]:], skip_special_tokens=True).strip()
    seg = time.time() - t1
    print(f"Generados {n_new} tokens en {seg:.0f} s ({n_new / seg:.2f} tok/s)")

    pred, lfc, up, down = reconstruir(texto, genes, ctrl, basal, decoder)
    orden = np.argsort(lfc)
    print("Output (start):", texto[:300])
    print(f"Genes going up: {len(up)} · down: {len(down)}")
    print("Most up (LFC):", [(genes[i], round(float(lfc[i]), 3)) for i in orden[::-1][:10]])
    print("Most down (LFC):", [(genes[i], round(float(lfc[i]), 3)) for i in orden[:10]])

    RESULTADOS.mkdir(exist_ok=True)
    f = RESULTADOS / f"{time.strftime('%Y%m%d-%H%M%S')}_{a.example}_{dataset}.json"
    f.write_text(json.dumps({
        "dataset": dataset, "perturbacion": pert, "celula": a.cell, "dispositivo": dev,
        "tokens": n_new, "segundos": round(seg), "salida": texto,
        "lfc": {genes[i]: float(lfc[i]) for i in np.nonzero(lfc)[0]},
    }, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"Saved to {f}")


if __name__ == "__main__":
    main()
