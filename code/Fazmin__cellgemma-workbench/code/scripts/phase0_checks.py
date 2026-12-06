"""Phase 0 gate: verify a CellGemma GGUF served by llama-server behaves like the HF model.

Checks
  1. Tokenizer parity: HF tokenizer ids == llama-server /tokenize ids for realistic
     full prompts (drug, knockdown, cytokine-style, combination). Also verifies that
     sending the prompt WITHOUT a literal <bos> and letting the server add it
     (add_special=true, which is what /completion does) gives identical ids.
  2. Smoke generation: the model-card Panobinostat/tahoe example produces
     well-formed +GENE / -GENE output.

Usage (server must already be running):
    python phase0_checks.py <hf model dir> http://127.0.0.1:8080 [--smoke]
"""

from __future__ import annotations

import json
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np
from transformers import AutoTokenizer

PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)


def top_genes(v: np.ndarray, genes: list[str], k: int = 1000) -> str:
    ranked = [genes[i] for i in np.argsort(v)[::-1] if v[i] > 0]
    return " ".join(ranked[:k])


def build_prompt(pert: str, genes, ctrl, baseline) -> str:
    return (
        f"{PREAMBLE}\n\n{pert}\n\n"
        f"Source: {top_genes(ctrl, genes)}\n\n"
        f"Mean Global prediction: {top_genes(baseline, genes)}\n"
        "Target: "
    )


def wrap(prompt: str, bos: bool) -> str:
    return ("<bos>" if bos else "") + f"<|turn>user\n{prompt}<turn|>\n<|turn>model\n"


def post(url: str, payload: dict, timeout: float = 600) -> dict:
    req = urllib.request.Request(
        url, data=json.dumps(payload).encode(), headers={"Content-Type": "application/json"}
    )
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read())


def main() -> None:
    model_dir = Path(sys.argv[1])
    server = sys.argv[2].rstrip("/")
    smoke = "--smoke" in sys.argv

    tok = AutoTokenizer.from_pretrained(model_dir)
    controls = json.loads((model_dir / "controls_sample.json").read_text(encoding="utf-8"))
    kg = json.loads((model_dir / "kg_sentences.json").read_text(encoding="utf-8"))

    def cell(dataset: str, idx: int = 0):
        md = json.loads((model_dir / "decoders" / dataset / "mean_delta_global.json").read_text())
        md = {k.upper(): float(v) for k, v in md.items()}
        genes = [g.upper() for g in controls[dataset]["genes"]]
        ctrl = np.array(controls[dataset]["cells"][idx]["expression"], dtype=np.float32)
        base = np.maximum(0.0, ctrl + np.array([md[g] for g in genes], dtype=np.float32))
        return genes, ctrl, base

    cases = {
        "drug/panobinostat (tahoe)": (
            "tahoe",
            "Drug name: Panobinostat\nDrug SMILES: Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1\nConcentration: 0.5 uM",
        ),
        "drug/dasatinib (tahoe)": (
            "tahoe",
            "Drug name: Dasatinib\nDrug SMILES: Cc1nc(Nc2ncc(s2)C(=O)Nc2c(C)cccc2Cl)cc(n1)N1CCN(CCO)CC1\nConcentration: 5 uM",
        ),
        "knockdown/MYC (k562)": ("k562", f"Gene knockdown: {kg['MYC'].strip()}"),
        "cytokine-style/IFNG (k562 ctrl)": ("k562", kg["IFNG"].strip()),
        "combo/MYC+MAX (k562)": (
            "k562",
            f"Gene knockdown: {kg['MYC'].strip()}\nGene knockdown: {kg['MAX'].strip()}",
        ),
    }

    all_ok = True
    for name, (ds, pert) in cases.items():
        genes, ctrl, base = cell(ds)
        prompt = build_prompt(pert, genes, ctrl, base)
        hf_ids = tok(wrap(prompt, bos=True), add_special_tokens=False)["input_ids"]

        t0 = time.perf_counter()
        a = post(f"{server}/tokenize", {"content": wrap(prompt, bos=True), "add_special": False, "parse_special": True})["tokens"]
        dt = (time.perf_counter() - t0) * 1000
        b = post(f"{server}/tokenize", {"content": wrap(prompt, bos=False), "add_special": True, "parse_special": True})["tokens"]

        ok_a, ok_b = a == hf_ids, b == hf_ids
        all_ok &= ok_a and ok_b
        print(f"[{'OK ' if ok_a and ok_b else 'BAD'}] {name}: {len(hf_ids)} tokens  literal-bos={ok_a}  server-bos={ok_b}  tokenize {dt:.0f} ms")
        if not ok_a:
            i = next((i for i, (x, y) in enumerate(zip(a, hf_ids)) if x != y), min(len(a), len(hf_ids)))
            print("   first diff at", i)
            print("   hf :", tok.convert_ids_to_tokens(hf_ids[max(0, i - 3): i + 6]))
            print("   gguf:", tok.convert_ids_to_tokens(a[max(0, i - 3): i + 6]))

    print("TOKENIZER PARITY:", "PASS" if all_ok else "FAIL")

    if smoke:
        genes, ctrl, base = cell("tahoe")
        prompt = build_prompt(cases["drug/panobinostat (tahoe)"][1], genes, ctrl, base)
        t0 = time.perf_counter()
        r = post(
            f"{server}/completion",
            {
                "prompt": wrap(prompt, bos=False),
                "n_predict": 8192,
                "temperature": 0.7,
                "top_k": 64,
                "top_p": 0.95,
                "min_p": 0.0,
                "repeat_penalty": 1.0,
                "samplers": ["temperature", "top_k", "top_p"],
                "seed": 1234,
                "stop": ["<turn|>"],
                "cache_prompt": False,
            },
            timeout=1800,
        )
        dt = time.perf_counter() - t0
        text = r["content"].strip()
        toks = text.split()
        up = [t for t in toks if t.startswith("+")]
        down = [t for t in toks if t.startswith("-")]
        other = [t for t in toks if not t.startswith(("+", "-"))]
        gene_set = set(genes)
        known = sum(1 for t in up + down if t[1:].upper() in gene_set)
        print(f"SMOKE: {dt:.1f}s  predicted={r.get('tokens_predicted')}  stop={r.get('stop_type')}  "
              f"up={len(up)} down={len(down)} other={len(other)} known={known}")
        print("   timings:", {k: round(v, 1) for k, v in r.get("timings", {}).items() if isinstance(v, (int, float))})
        print("   head:", text[:300])
        ok = len(up) > 0 and len(down) > 0 and known >= 0.9 * (len(up) + len(down))
        print("SMOKE GENERATION:", "PASS" if ok else "FAIL")
        all_ok &= ok

    sys.exit(0 if all_ok else 1)


if __name__ == "__main__":
    main()
