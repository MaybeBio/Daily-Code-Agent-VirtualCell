"""Optional frontier bridge: run zero-shot masked marginal VEP and LoRA on real ESM-2 (8M) on Apple Silicon MPS.

This script is intentionally outside requirements.txt so the core course remains 100% offline with
only NumPy + PyTorch. When you are ready to step up to public foundation checkpoints, install
`transformers` once and run:

    uv pip install --python .venv/bin/python transformers
    python tools/esm2_probe.py --device mps

It evaluates `facebook/esm2_t6_8M_UR50D` (~30 MB) on the exact same homology-clustered E. coli
proteins bundled in data/ecoli_proteins.npz, letting you compare your from-scratch RoPE Transformer
(Unit 06 / Unit 14) directly against a real Meta/EvolutionaryScale protein language model.
"""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
import torch
import torch.nn.functional as F

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from bioml.attention import LoRALinear, auroc
from bioml.common import batches, sigmoid, tensor
from bioml.data import load_proteins

AA = "ACDEFGHIKLMNPQRSTVWY"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--model", default="facebook/esm2_t6_8M_UR50D")
    p.add_argument("--device", choices=["auto", "mps", "cpu"], default="auto")
    p.add_argument("--rank", type=int, default=4)
    p.add_argument("--epochs", type=int, default=8)
    args = p.parse_args()

    try:
        from transformers import AutoModelForMaskedLM, AutoTokenizer
    except ImportError:
        sys.exit("Install transformers first: uv pip install --python .venv/bin/python transformers")

    device = ("mps" if torch.backends.mps.is_available() else "cpu") if args.device == "auto" else args.device
    tok_arr, labels, _, is_dev, _ = load_proteins()
    seqs = ["".join(AA[i] for i in row) for row in tok_arr]

    tokenizer = AutoTokenizer.from_pretrained(args.model)
    lm = AutoModelForMaskedLM.from_pretrained(args.model).to(device)
    lm.eval()

    # 1. Zero-shot masked marginal VEP on start codon vs internal substitutions for 32 held-out proteins
    dev_seqs = [s for s, d in zip(seqs, is_dev) if d][:32]
    mask_id = tokenizer.mask_token_id
    llrs = []
    with torch.no_grad():
        for s in dev_seqs:
            enc = tokenizer(s, return_tensors="pt").to(device)
            ref_id = int(enc["input_ids"][0, 1])  # residue 0 (after <cls>)
            enc["input_ids"][0, 1] = mask_id
            logp = F.log_softmax(lm(**enc).logits[0, 1], dim=-1)
            aa_ids = [tokenizer.convert_tokens_to_ids(a) for a in AA]
            ref_lp = float(logp[ref_id])
            alt_lp = float(np.mean([float(logp[i]) for i in aa_ids if i != ref_id]))
            llrs.append(alt_lp - ref_lp)

    # 2. Extract frozen representations vs LoRA adaptation on the exact homology split (96 labeled proteins)
    rng = np.random.default_rng(17)
    tr_idx = np.flatnonzero(~is_dev)
    dv_idx = np.flatnonzero(is_dev)
    pos = rng.choice(tr_idx[labels[tr_idx] == 1], 48, replace=False)
    neg = rng.choice(tr_idx[labels[tr_idx] == 0], 48, replace=False)
    keep = np.r_[pos, neg]

    tr_enc = tokenizer([seqs[i] for i in keep], return_tensors="pt", padding=True).to(device)
    dv_enc = tokenizer([seqs[i] for i in dv_idx], return_tensors="pt", padding=True).to(device)
    tr_y = tensor(labels[keep].astype("float32"), device)
    dv_y = labels[dv_idx]

    # Attach LoRA to the last two self-attention query/value projections
    lm.requires_grad_(False)
    for layer in lm.esm.encoder.layer[-2:]:
        layer.attention.self.query = LoRALinear(layer.attention.self.query, rank=args.rank).to(device)
        layer.attention.self.value = LoRALinear(layer.attention.self.value, rank=args.rank).to(device)
    head = torch.nn.Linear(lm.config.hidden_size, 1).to(device)
    params = [p for p in list(lm.parameters()) + list(head.parameters()) if p.requires_grad]
    opt = torch.optim.AdamW(params, lr=2e-3)

    for _ in range(args.epochs):
        lm.train()
        head.train()
        for idx in batches(len(keep), 16, rng):
            sel = tensor(idx, device)
            out = lm.esm(input_ids=tr_enc["input_ids"][sel], attention_mask=tr_enc["attention_mask"][sel]).last_hidden_state
            z = head(out[:, 1:-1, :].mean(dim=1)).flatten()
            loss = F.binary_cross_entropy_with_logits(z, tr_y[sel])
            opt.zero_grad(set_to_none=True)
            loss.backward()
            opt.step()

    lm.eval()
    head.eval()
    preds = []
    with torch.no_grad():
        for start in range(0, len(dv_idx), 32):
            out = lm.esm(
                input_ids=dv_enc["input_ids"][start:start + 32],
                attention_mask=dv_enc["attention_mask"][start:start + 32],
            ).last_hidden_state
            preds.append(head(out[:, 1:-1, :].mean(dim=1)).flatten().cpu().numpy())
    prob = sigmoid(np.concatenate(preds))
    print(json.dumps({
        "model": args.model,
        "device": device,
        "trainable_lora_and_head_params": int(sum(p.numel() for p in params)),
        "zero_shot_start_delta_llr": float(np.mean(llrs)),
        "homology_dev_brier": float(np.mean((prob - dv_y) ** 2)),
        "homology_dev_auroc": auroc(prob, dv_y),
    }, indent=2))


if __name__ == "__main__":
    main()
