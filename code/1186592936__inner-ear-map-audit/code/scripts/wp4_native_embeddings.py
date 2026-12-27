"""Extract frozen embeddings with native 4096/1200 token inputs."""

from __future__ import annotations

import argparse
import gc
import json
import pathlib
import sys
import time

import numpy as np
import torch


ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "work" / "external" / "scGPT-main"))
sys.path.insert(0, str(ROOT / "work" / "scripts"))

from wp4_native_finetune import build_model, collate_gf, collate_sc, gf_pool  # noqa: E402
from wp4_finetune_models import (  # noqa: E402
    geneformer_sequences,
    load_x_obs_var,
    scgpt_sequences,
    seed_everything,
)


OUT = ROOT / "work" / "wp4" / "native_context"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--model", choices=["geneformer", "scgpt"], required=True)
    parser.add_argument("--threads", type=int, default=24)
    parser.add_argument("--precision", choices=["fp32", "bf16"], default="fp32")
    args = parser.parse_args()
    started = time.time()
    torch.set_num_threads(min(args.threads, torch.get_num_threads()))
    seed_everything(0)
    x, obs, var = load_x_obs_var()
    if args.model == "geneformer":
        seqs, pad_id = geneformer_sequences(x, var, 4094)
        vals = None
    else:
        seqs, vals, pad_id = scgpt_sequences(x, var, 1200)
    n_classes = int(obs["cell_type"].nunique())
    model, body, head, _ = build_model(args.model, n_classes, args.precision)
    model.eval()
    head.eval()
    # Forward only needs model/body; retaining an unused head costs little and
    # gives exactly the same module construction as the fine-tuning script.
    del head
    embeddings = []
    with torch.inference_mode(), torch.autocast(
        device_type="cpu",
        dtype=torch.bfloat16,
        enabled=args.precision == "bf16",
    ):
        for index in range(len(seqs)):
            idx = np.array([index])
            if args.model == "geneformer":
                ids, att, lengths, _ = collate_gf(idx, seqs, [0] * len(seqs), pad_id, 0)
                hidden = body(input_ids=ids, attention_mask=att).last_hidden_state
                value = gf_pool(hidden, lengths)[0].float().cpu().numpy()
            else:
                ids, values, _ = collate_sc(idx, seqs, vals, [0] * len(seqs), pad_id, 0)
                hidden = model._encode(
                    ids, values, src_key_padding_mask=ids.eq(pad_id)
                )
                value = hidden[0, 0].float().cpu().numpy()
            embeddings.append(value)
            if (index + 1) % 50 == 0 or index + 1 == len(seqs):
                print(
                    json.dumps(
                        {
                            "model": args.model,
                            "done": index + 1,
                            "total": len(seqs),
                            "elapsed_s": round(time.time() - started, 1),
                        }
                    ),
                    flush=True,
                )
    emb = np.stack(embeddings).astype(np.float32)
    np.save(OUT / f"{args.model}_native_frozen_embeddings.npy", emb)
    lengths = np.array([len(s) for s in seqs])
    meta = {
        "model": args.model,
        "shape": list(emb.shape),
        "finite": bool(np.isfinite(emb).all()),
        "max_context": 4096 if args.model == "geneformer" else 1200,
        "mean_input_tokens": float(lengths.mean()),
        "median_input_tokens": float(np.median(lengths)),
        "max_input_tokens": int(lengths.max()),
        "elapsed_s": time.time() - started,
        "precision": args.precision,
        "input_rule": (
            "Full detected genes ordered by Geneformer median-normalized rank, ceiling 4096"
            if args.model == "geneformer"
            else "Original scGPT binning and random retention up to native 1200 tokens"
        ),
    }
    (OUT / f"{args.model}_native_frozen_embeddings_metadata.json").write_text(
        json.dumps(meta, indent=2), encoding="utf-8"
    )
    print(json.dumps(meta), flush=True)
    del model
    gc.collect()


if __name__ == "__main__":
    main()
