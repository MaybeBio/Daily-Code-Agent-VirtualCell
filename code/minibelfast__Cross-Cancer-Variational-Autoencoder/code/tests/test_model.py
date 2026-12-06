"""API and numerical regression tests for CC-VAE."""
import numpy as np
import pytest
import torch

from cc_vae import (CCVAE, CCVAEConfig, fit, predict, get_corrected_expression,
                    save_model, load_model, simulate_counts)


def test_forward_backward_finite():
    adata = simulate_counts(32, 100, 0)
    config = CCVAEConfig(n_input=100, n_batches=2, n_cancers=2,
                         adv_weight=1, cross_adv_weight=1,
                         cancer_adv_weight=1, retention_weight=5,
                         struct_weight=0.1, orth_weight=0.01)
    model = CCVAE(config)
    x = torch.from_numpy(adata.layers["counts"].astype(np.float32))
    batch = torch.from_numpy((adata.obs["Batch"] == "Sample_B").to_numpy(dtype=np.int64))
    cancer = torch.from_numpy((adata.obs["Cancer_Type"] == "Cancer_Y").to_numpy(dtype=np.int64))
    loss, terms = model(x, batch, cancer)
    assert torch.isfinite(loss)
    loss.backward()
    assert all(p.grad is None or torch.isfinite(p.grad).all() for p in model.parameters())
    assert terms["total"].isfinite()


def test_corrected_expression_is_sample_label_invariant():
    adata = simulate_counts(64, 100, 0)
    model, _, _ = fit(adata, epochs=2, save_expression=True, device="cpu", log_every=0)
    changed = adata.copy()
    changed.obs["Batch"] = changed.obs["Batch"].replace({"Sample_A": "Sample_B", "Sample_B": "Sample_A"})
    expected = get_corrected_expression(model, adata, corrected=True)
    observed = get_corrected_expression(model, changed, corrected=True)
    assert np.allclose(expected, observed, rtol=1e-5, atol=1e-6)


def test_standard_prior_and_short_training():
    adata = simulate_counts(64, 100, 0)
    config = CCVAEConfig(n_input=100, n_batches=2, n_cancers=2,
                         hierarchical_prior=False, adv_weight=0, cross_adv_weight=0,
                         cancer_adv_weight=0, retention_weight=0,
                         struct_weight=0, orth_weight=0)
    model, history, best = fit(adata, config=config, epochs=3, device="cpu", log_every=0)
    assert len(history) >= 1 and np.isfinite(best["loss"])
    assert predict(model, adata, joint=True).shape == (64, 17)


def test_checkpoint_roundtrip(tmp_path):
    adata = simulate_counts(64, 100, 0)
    model, _, _ = fit(adata, epochs=2, device="cpu", log_every=0)
    expected = predict(model, adata, joint=True)
    checkpoint = tmp_path / "model.pt"
    save_model(model, checkpoint)
    restored = load_model(checkpoint)
    observed = predict(restored, adata, joint=True)
    assert np.allclose(expected, observed, rtol=1e-5, atol=1e-6)
    with pytest.raises(ValueError, match="same order"):
        predict(restored, adata[:, ::-1].copy())


def test_non_integer_counts_are_rejected():
    adata = simulate_counts(32, 100, 0)
    adata.layers["counts"] = adata.layers["counts"].astype(float) + 0.25
    with pytest.raises(ValueError, match="integer counts"):
        fit(adata, epochs=1, device="cpu", log_every=0)


def test_short_fit_produces_finite_history_and_outputs():
    adata = simulate_counts(96, 100, 0)
    model, history, best = fit(adata, epochs=12, save_expression=True, device="cpu", log_every=0)
    assert len(history) == 12
    assert np.isfinite(best["loss"])
    assert history[-1]["elbo"] < history[0]["elbo"] * 1.2
    assert adata.obsm["X_ccvae"].shape == (96, 17)
    assert np.isfinite(adata.layers["ccvae_corrected"]).all()
