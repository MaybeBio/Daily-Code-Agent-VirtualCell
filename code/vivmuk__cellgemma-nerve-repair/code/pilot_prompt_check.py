"""
Fast 2-minute scientific diagnostic on Modal comparing:
  (A) Mean Global prompt (official HF README) inspecting PURE residual_vec (zero K562 prior leakage)
  (B) Unconditioned Control prompt (Table M.2 #1: delta_bar = 0) for novel cell types (Schwann cells)
Also inspects exact raw generated +GENE / -GENE tokens across all 4 modalities (CRISPRa, CRISPRi, Cytokine, Drug).
"""

from __future__ import annotations

import json
from pathlib import Path

import modal

APP_NAME = "cellgemma-prompt-diagnostic"
MODEL_ID = "google/cellgemma-e4b"
CACHE_DIR = "/cache/huggingface"

PREAMBLE_GLOBAL = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)

PREAMBLE_UNCOND = (
    "Given the stated experimental parameters, estimate the transcriptional "
    "adaptation of the single-cell sample, as represented by the cell sentence "
    "in 'Source:', in response to the perturbation."
)

image = (
    modal.Image.debian_slim(python_version="3.11")
    .pip_install(
        "torch>=2.6.0",
        "transformers>=5.18.0",
        "accelerate>=1.0.0",
        "safetensors>=0.4.5",
        "huggingface_hub>=0.28.0",
        "numpy>=1.26.0",
    )
    .env({"HF_HOME": CACHE_DIR, "HF_HUB_CACHE": f"{CACHE_DIR}/hub"})
)

hf_cache = modal.Volume.from_name("cellgemma-hf-cache", create_if_missing=True)
app = modal.App(APP_NAME, image=image)


@app.function(gpu="L40S", timeout=900, volumes={CACHE_DIR: hf_cache})
def diagnose(baselines: dict, target_depths: dict) -> list[dict]:
    import numpy as np
    import torch
    from huggingface_hub import hf_hub_download
    from transformers import AutoModelForCausalLM, AutoTokenizer

    tokenizer = AutoTokenizer.from_pretrained(MODEL_ID)
    model = AutoModelForCausalLM.from_pretrained(MODEL_ID, device_map="auto", dtype=torch.bfloat16).eval()
    kg = json.loads(Path(hf_hub_download(MODEL_ID, "kg_sentences.json")).read_text(encoding="utf-8"))

    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    eos_ids = [tokenizer.eos_token_id] + ([eot_id] if eot_id != tokenizer.unk_token_id else [])

    def get_sentences(dataset: str, baseline_name: str):
        md = json.loads(Path(hf_hub_download(MODEL_ID, f"decoders/{dataset}/mean_delta_global.json")).read_text(encoding="utf-8"))
        md = {k.upper(): float(v) for k, v in md.items()}
        genes = list(md.keys())
        ncpm = baselines[baseline_name]
        raw = np.array([float(ncpm.get(g, 0.0)) for g in genes], dtype=np.float64)
        ctrl = np.log1p(raw / raw.sum() * target_depths[dataset]).astype(np.float32)
        base = np.maximum(0.0, ctrl + np.array([md[g] for g in genes], dtype=np.float32))
        src = " ".join([genes[i] for i in np.argsort(ctrl)[::-1] if ctrl[i] > 0][:1000])
        mgl = " ".join([genes[i] for i in np.argsort(base)[::-1] if base[i] > 0][:1000])
        return src, mgl, set(genes)

    tests = [
        ("norman", "schwann_cells", "CRISPRa_NTF3", f"Gene activation: {kg['NTF3'].strip()}"),
        ("norman", "schwann_cells", "CRISPRa_JUN", f"Gene activation: {kg['JUN'].strip()}"),
        ("norman", "schwann_cells", "CRISPRa_EGR2", f"Gene activation: {kg['EGR2'].strip()}"),
        ("norman", "schwann_cells", "CRISPRa_ALB_ctrl", f"Gene activation: {kg['ALB'].strip()}"),
        ("rpe1", "schwann_cells", "CRISPRi_ITGAV", f"Gene knockdown: {kg['ITGAV'].strip()}"),
        ("rpe1", "schwann_cells", "CRISPRi_ERBB2", f"Gene knockdown: {kg['ERBB2'].strip()}"),
        ("parse", "macrophages", "Mac_TNF", kg["TNF"].strip()),
        ("parse", "macrophages", "Mac_IL4", kg["IL4"].strip()),
        ("parse", "macrophages", "Mac_IFNG", kg["IFNG"].strip()),
        ("tahoe", "schwann_cells", "Drug_Forskolin", "Drug name: Forskolin\nDrug SMILES: CC(=O)OC1C(C2C(CCC(C2(C3(C1(OC(CC3=O)(C)C=C)C)O)C)O)(C)C)O\nConcentration: 10.0 uM"),
        ("tahoe", "schwann_cells", "Drug_Cilengitide", "Drug name: Cilengitide\nDrug SMILES: CC(C)C1C(=O)NC(C(=O)NCC(=O)NC(C(=O)NC(C(=O)N1C)CC2=CC=CC=C2)CC(=O)O)CCCNC(=N)N\nConcentration: 5.0 uM"),
    ]

    out = []
    for ds, bl, name, ptext in tests:
        src, mgl, gset = get_sentences(ds, bl)
        for mode in ("uncond", "mean_global"):
            if mode == "uncond":
                prompt = f"{PREAMBLE_UNCOND}\n\n{ptext}\n\nSource: {src}\nTarget: "
            else:
                prompt = f"{PREAMBLE_GLOBAL}\n\n{ptext}\n\nSource: {src}\n\nMean Global prediction: {mgl}\nTarget: "
            formatted = f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n"
            inputs = tokenizer(formatted, return_tensors="pt", add_special_tokens=False).to(model.device)
            torch.manual_seed(42)
            with torch.no_grad():
                gen = model.generate(
                    **inputs,
                    max_new_tokens=512,
                    do_sample=True,
                    temperature=0.7,
                    pad_token_id=tokenizer.pad_token_id,
                    eos_token_id=eos_ids,
                )
            txt = tokenizer.decode(gen[0, inputs["input_ids"].shape[1]:], skip_special_tokens=True).strip()
            toks = txt.split()
            up = [t[1:].upper() for t in toks if t.startswith("+") and t[1:].upper() in gset]
            dn = [t[1:].upper() for t in toks if t.startswith("-") and t[1:].upper() in gset]
            rec = {
                "name": name,
                "mode": mode,
                "n_up": len(up),
                "n_down": len(dn),
                "top12_up": up[:12],
                "top12_dn": dn[:12],
                "raw_prefix": txt[:140],
            }
            print(f"{name:18s} | {mode:11s} | up={len(up):3d} dn={len(dn):3d} | UP={up[:6]} | DN={dn[:6]}")
            out.append(rec)
    return out


@app.local_entrypoint()
def main():
    base_dir = Path(__file__).resolve().parent / "study_data"
    study = json.loads((base_dir / "study_design.json").read_text(encoding="utf-8"))
    baselines = {
        "schwann_cells": json.loads((base_dir / "baselines" / "schwann_cells_ncpm.json").read_text(encoding="utf-8")),
        "macrophages": json.loads((base_dir / "baselines" / "macrophages_ncpm.json").read_text(encoding="utf-8")),
    }
    res = diagnose.remote(baselines, study["decoder_target_depths"])
    (base_dir / "pilot_prompt_diagnostic.json").write_text(json.dumps(res, indent=2), encoding="utf-8")
    print("Saved pilot_prompt_diagnostic.json")
