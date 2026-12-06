"""Unit tests for the custom hierarchical disentangled CC-VAE implementation."""
import json
import copy
from pathlib import Path

import anndata as ad
import numpy as np
import torch

from hd_ccvae import HDConfig, HDCCVAE, raw_expression_neighbors, train_model

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled")
BASE.mkdir(parents=True, exist_ok=True)
SRC = "/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled/real/validation/validation_zinb_valid.h5ad"


def config_for(a, adv=0.1, struct=0.1, orth=0.01):
    return HDConfig(n_input=a.n_vars, n_batches=a.obs["Batch"].nunique(),
                    n_cancers=a.obs["Cancer_Type"].nunique(), adv_weight=adv,
                    cancer_adv_weight=adv, cross_adv_weight=adv, retention_weight=adv, struct_weight=struct, orth_weight=orth,
                    adv_warmup_epochs=0, struct_warmup_epochs=0)


def main():
    a = ad.read_h5ad(SRC)[:512].copy()
    X = a.layers["counts"].toarray().astype(np.float32)
    batches = a.obs["Batch"].astype(str)
    cancers = a.obs["Cancer_Type"].astype(str)
    batch = batches.map({v: i for i, v in enumerate(sorted(batches.unique()))}).to_numpy(np.int64)
    cancer = cancers.map({v: i for i, v in enumerate(sorted(cancers.unique()))}).to_numpy(np.int64)
    cfg = config_for(a)
    model = HDCCVAE(cfg)
    edges, weights = raw_expression_neighbors(a, n_neighbors=5)
    xb = torch.from_numpy(X)
    bb = torch.from_numpy(batch)
    cb = torch.from_numpy(cancer)
    loss, terms = model(xb, bb, cb, edges, weights)
    assert torch.isfinite(loss), terms
    loss.backward()
    gradients = [p.grad for p in model.parameters() if p.grad is not None]
    assert gradients and all(torch.isfinite(g).all() for g in gradients)
    latents = model.get_latent(xb, bb, cb)
    assert latents["shared"].shape == (512, 14)
    assert latents["cancer"].shape == (512, 3)
    assert latents["sample"].shape == (512, 3)
    assert np.isfinite(latents["shared_logvar"]).all()

    zero_cfg = config_for(a, adv=0.0, struct=0.0, orth=0.0)
    zero_model = HDCCVAE(zero_cfg)
    _, zero_terms = zero_model(xb, bb, cb, edges, weights)
    assert zero_terms["adv"].item() == 0.0
    assert zero_terms["struct"].item() == 0.0
    assert zero_terms["orth"].item() == 0.0
    pure_struct, _ = zero_model(xb, bb, cb, edges, weights, elbo_weight=0.0,
                                residual_l2_weight=0.0)
    assert pure_struct.item() == 0.0, "Structure-only step must not add a hidden ELBO update"

    corrected = model.get_expression(xb, bb, corrected=True, cancer_idx=cb)
    full = model.get_expression(xb, bb, corrected=False, cancer_idx=cb)
    assert corrected.shape == full.shape == X.shape
    assert np.all(corrected > 0) and np.all(full > 0)
    assert np.allclose(corrected.sum(1), X.sum(1), rtol=1e-4, atol=1e-3), "Corrected rates must be normalized"
    other = bb.clone()
    other.fill_(1)
    corrected_other = model.get_expression(xb, other, corrected=True, cancer_idx=cb)
    assert np.allclose(corrected, corrected_other, rtol=1e-5, atol=1e-5), "Corrected expression must not depend on sample ID"

    shuffled = torch.from_numpy(np.random.default_rng(0).permutation(batch))
    shuffled_loss, _ = model(xb, shuffled, cb, edges, weights)
    assert torch.isfinite(shuffled_loss)
    empty_loss, empty_terms = model(xb, bb, cb, edges[:0], weights[:0], struct_weight=0.1)
    assert empty_terms["struct"].item() == 0.0

    # A short real training run verifies optimization and post-warmup checkpoint selection.
    cfg.residual_warmup_epochs = 2
    cfg.adv_warmup_epochs = 1
    cfg.struct_warmup_epochs = 1
    cfg.structure_train_only = True
    trained, history, best = train_model(HDCCVAE(cfg), X, batch, cancer, edges, cfg, weights,
                                        epochs=5, batch_size=64, patience=5,
                                        train_indices=np.arange(400), val_indices=np.arange(400, 512),
                                        log_every=1)
    assert len(history) >= 1 and best["epoch"] >= 3, "Checkpoint predates the active full objective"
    assert history[0]["kl_weight"] == 0.0 and 0 < history[-1]["kl_weight"] < 1.0
    assert all(np.isfinite(r["total"]) and np.isfinite(r["val_total"]) and np.isfinite(r["val_elbo"]) for r in history)
    assert best["selection_metric"] == "validation_elbo"
    latent = trained.get_latent(xb, bb, cb)
    assert latent["shared"].shape == (512, 14)
    over_cfg = copy.deepcopy(cfg)
    for key in ["adv_weight", "cross_adv_weight", "cancer_adv_weight", "retention_weight",
                "struct_weight", "orth_weight"]:
        setattr(over_cfg, key, 0.0)
    over_cfg.residual_warmup_epochs = 0
    _, over_history, _ = train_model(HDCCVAE(over_cfg), X[:128], batch[:128], cancer[:128],
                                     edges[:0], over_cfg, None, epochs=20, batch_size=128,
                                     patience=20, train_indices=np.arange(128),
                                     val_indices=np.asarray([], dtype=np.int64), log_every=0)
    assert over_history[-1]["elbo"] < 0.8 * over_history[0]["elbo"], "Failed small-set overfitting check"
    report = {
        "forward_backward": "pass", "ablation_zero_weights": "pass",
        "structure_only_objective": "pass", "structure_train_only": "pass", "kl_warmup": "pass",
        "corrected_batch_independence": "pass", "shuffled_labels": "pass",
        "empty_edges": "pass", "short_training": "pass", "small_set_overfitting": "pass",
        "overfit_elbo_ratio": over_history[-1]["elbo"] / over_history[0]["elbo"], "best_epoch": best["epoch"],
        "last_validation_loss": history[-1]["val_total"],
        "last_validation_elbo": history[-1]["val_elbo"],
        "latent_shapes": {k: list(v.shape) for k, v in latents.items()},
    }
    out = BASE / "tests"
    out.mkdir(exist_ok=True)
    (out / "unit_tests.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
