"""Run an installation smoke test for CC-VAE on generated integer counts."""
import argparse
import json
from pathlib import Path

import numpy as np

from cc_vae import (fit, predict, get_corrected_expression, save_model,
                    load_model, simulate_counts)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--epochs", type=int, default=12)
    parser.add_argument("--cells", type=int, default=256)
    parser.add_argument("--genes", type=int, default=100)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--device", default="cpu", choices=["cpu", "cuda"])
    parser.add_argument("--output", default="examples/output")
    args = parser.parse_args()
    adata = simulate_counts(args.cells, args.genes, args.seed)
    model, history, best = fit(adata, epochs=args.epochs, seed=args.seed,
                               save_expression=True, device=args.device, log_every=1)
    joint = predict(model, adata, joint=True)
    assert joint.shape == (adata.n_obs, 17)
    assert np.isfinite(joint).all()

    # Residual-free expression must not change when only the sample labels change.
    changed = adata.copy()
    changed.obs["Batch"] = changed.obs["Batch"].replace({"Sample_A": "Sample_B", "Sample_B": "Sample_A"})
    corrected_changed = get_corrected_expression(model, changed, corrected=True)
    invariance = float(np.max(np.abs(corrected_changed - adata.layers["ccvae_corrected"])))
    assert np.allclose(corrected_changed, adata.layers["ccvae_corrected"], rtol=1e-5, atol=1e-6)

    checkpoint = Path(args.output) / "cc_vae_checkpoint.pt"
    checkpoint.parent.mkdir(parents=True, exist_ok=True)
    save_model(model, checkpoint)
    restored = load_model(checkpoint, map_location="cpu")
    restored_joint = predict(restored, adata, joint=True)
    checkpoint_error = float(np.max(np.abs(joint - restored_joint)))
    assert np.allclose(joint, restored_joint, rtol=1e-5, atol=1e-6)

    report = {"status": "pass", "cells": adata.n_obs, "genes": adata.n_vars,
              "epochs_requested": args.epochs, "epochs_run": len(history),
              "latent_shape": list(joint.shape), "corrected_shape": list(adata.layers["ccvae_corrected"].shape),
              "sample_label_invariance_max_abs_difference": invariance,
              "checkpoint_roundtrip_max_abs_difference": checkpoint_error,
              "first_training_total": history[0]["total"], "last_training_total": history[-1]["total"],
              "best_validation_elbo": best["loss"], "device": args.device,
              "checkpoint": str(checkpoint)}
    (checkpoint.parent / "validation.json").write_text(json.dumps(report, indent=2))
    np.savez_compressed(checkpoint.parent / "latents.npz", joint=joint,
                        shared=adata.obsm["X_ccvae_shared"], cancer=adata.obsm["X_ccvae_cancer"],
                        sample=adata.obsm["X_ccvae_sample"])
    np.save(checkpoint.parent / "corrected_expression.npy", adata.layers["ccvae_corrected"])
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
