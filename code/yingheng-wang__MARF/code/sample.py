"""Generate whole-slide spatial gene expression and uncertainty maps from patch embeddings."""

from __future__ import annotations

import argparse
from pathlib import Path
import numpy as np
import torch

from marf.engine import load_checkpoint, resolve_device, seed_everything


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Run whole-slide MARF inference on a precomputed patch-embedding .h5 file."
    )
    parser.add_argument("--ckpt", type=Path, required=True, help="Path to trained MARF checkpoint (.pt)")
    parser.add_argument("--embed-h5", type=Path, required=True, help="Path to slide embedding .h5 file")
    parser.add_argument("--out", type=Path, required=True, help="Output .npz path for predictions")
    parser.add_argument("--steps", type=int, default=5, help="ODE integration steps")
    parser.add_argument("--solver", type=str, default="euler", choices=["euler", "heun"])
    parser.add_argument("--num-samples", type=int, default=5, help="Posterior trajectory draws")
    parser.add_argument("--device", type=str, default="cuda:0")
    parser.add_argument("--seed", type=int, default=1)
    args = parser.parse_args()

    try:
        import h5py
    except ImportError as exc:
        raise ImportError("Reading .h5 embeddings requires 'h5py'.") from exc

    seed_everything(args.seed)
    device = resolve_device(args.device)
    model, _, _ = load_checkpoint(args.ckpt, device=device)
    model.eval()

    with h5py.File(args.embed_h5, "r") as hf:
        embeddings = np.asarray(hf["embeddings"][:], dtype=np.float32)
        coords = np.asarray(hf["coords"][:], dtype=np.float32)
        barcode_key = "barcodes" if "barcodes" in hf else "barcode"
        barcodes = hf[barcode_key][:].astype(str).reshape(-1) if barcode_key in hf else np.arange(len(coords)).astype(str)

    coords_centered = coords - coords.mean(axis=0, keepdims=True)
    visual_t = torch.from_numpy(embeddings).unsqueeze(0).to(device)
    coords_t = torch.from_numpy(coords_centered).unsqueeze(0).to(device)
    mask_t = torch.ones((1, len(coords)), dtype=torch.bool, device=device)

    output = model.generate(
        visual=visual_t,
        coords=coords_t,
        spot_mask=mask_t,
        num_steps=args.steps,
        solver=args.solver,
        num_samples=args.num_samples,
    )

    payload = {
        "barcodes": barcodes,
        "coords": coords,
        "pred_mean": output.mean[0].cpu().numpy(),
        "pred_std": output.std[0].cpu().numpy(),
    }
    if output.anchor is not None:
        payload["anchor_mean"] = output.anchor[0].cpu().numpy()

    args.out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.out, **payload)
    print(f"Saved whole-slide predictions ({len(coords)} spots) to {args.out}")


if __name__ == "__main__":
    main()
