"""Fidelity check: greedy-decode the model-card Panobinostat/tahoe prompt with the
HF transformers reference (CPU, float32) and compare with llama.cpp greedy outputs.

Step 1 (server running):   python fidelity_check.py <hf dir> record <label> http://127.0.0.1:8089
Step 2 (no GPU needed):    python fidelity_check.py <hf dir> reference
Step 3:                    python fidelity_check.py <hf dir> compare
Results are kept in scripts/fidelity.json.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

from phase0_checks import build_prompt, post, wrap

N_TOKENS = 64
OUT = Path(__file__).with_name("fidelity.json")


def load(model_dir: Path) -> str:
    controls = json.loads((model_dir / "controls_sample.json").read_text(encoding="utf-8"))
    md = {k.upper(): float(v) for k, v in json.loads((model_dir / "decoders/tahoe/mean_delta_global.json").read_text()).items()}
    genes = [g.upper() for g in controls["tahoe"]["genes"]]
    ctrl = np.array(controls["tahoe"]["cells"][0]["expression"], dtype=np.float32)
    base = np.maximum(0.0, ctrl + np.array([md[g] for g in genes], dtype=np.float32))
    pert = "Drug name: Panobinostat\nDrug SMILES: Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1\nConcentration: 0.5 uM"
    return build_prompt(pert, genes, ctrl, base)


def main() -> None:
    model_dir = Path(sys.argv[1])
    mode = sys.argv[2]
    results = json.loads(OUT.read_text()) if OUT.exists() else {}
    prompt = load(model_dir)

    if mode == "record":
        label, server = sys.argv[3], sys.argv[4].rstrip("/")
        r = post(f"{server}/completion", {"prompt": wrap(prompt, bos=False), "n_predict": N_TOKENS,
                                          "temperature": 0.0, "n_probs": 1, "cache_prompt": False})
        results[label] = [p["id"] for p in r["completion_probabilities"]]
        print(label, r["content"][:200])
    elif mode == "reference":
        import torch
        from transformers import AutoModelForCausalLM, AutoTokenizer

        tok = AutoTokenizer.from_pretrained(model_dir)
        t0 = time.time()
        model = AutoModelForCausalLM.from_pretrained(model_dir, dtype=torch.float32).eval()
        print(f"loaded in {time.time() - t0:.0f}s", flush=True)
        ids = tok(wrap(prompt, bos=True), return_tensors="pt", add_special_tokens=False)
        t0 = time.time()
        with torch.no_grad():
            out = model.generate(**ids, max_new_tokens=N_TOKENS, do_sample=False)
        gen = out[0, ids["input_ids"].shape[1]:].tolist()
        print(f"generated in {time.time() - t0:.0f}s:", tok.decode(gen)[:200], flush=True)
        results["hf_fp32"] = gen
    elif mode == "compare":
        ref = results["hf_fp32"]
        for label, seq in results.items():
            if label == "hf_fp32":
                continue
            agree = next((i for i, (a, b) in enumerate(zip(seq, ref)) if a != b), min(len(seq), len(ref)))
            print(f"{label}: identical greedy prefix {agree}/{len(ref)} tokens")
    OUT.write_text(json.dumps(results))


if __name__ == "__main__":
    main()
