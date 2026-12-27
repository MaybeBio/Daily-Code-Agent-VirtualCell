"""Unit and integration tests for scBridge-FM core model, losses, interpretability, and API."""

from __future__ import annotations

import os

import numpy as np
import scbridge_fm
import torch

from scbridge_fm.data import compute_coexpression_prior
from scbridge_fm.hardware import amp_context, detect_hardware
from scbridge_fm.interpret import evaluate_open_set_novelty_and_deg, run_in_silico_knockout
from scbridge_fm.losses import (
    build_class_weights,
    coral_alignment_loss,
    info_nce_contrastive_loss,
    masked_gene_reconstruction_loss,
    rbf_mmd_alignment_loss,
)
from scbridge_fm.markers import compute_marker_hit_rate, offline_match_celltype_from_genes
from scbridge_fm.model import ScBridgeConfig, ScBridgeFM, apply_lora_to_backbone, count_parameters


def test_hardware_detection_and_safe_amp() -> None:
    from scbridge_fm.ollama_bio import gptcelltype_explain_perturbation

    hw = detect_hardware(prefer_device="cpu")
    assert hw.device == "cpu"
    assert hw.recommended_tier == "light"
    assert os.environ.get("KMP_DUPLICATE_LIB_OK") == "TRUE"
    assert os.environ.get("PYTORCH_ENABLE_MPS_FALLBACK") == "1"
    assert os.environ.get("HDF5_USE_FILE_LOCKING") == "FALSE"
    assert scbridge_fm.__version__ == "0.1.0"
    # Safe AMP on CPU must be a no-op context manager
    with amp_context(torch.device("cpu"), enabled=True):
        x = torch.randn(2, 4)
        assert x.shape == (2, 4)

    fb = gptcelltype_explain_perturbation(
        "beta",
        ["IAPP", "HADH"],
        0.32,
        -0.14,
        ["ATP1A1"],
        tissue="Human Pancreas",
        model="offline",
    )
    assert fb["mode"] == "offline_kb_fallback"
    assert "Human Pancreas" in fb["summary_zh"]


def test_scbridge_pretrain_and_classify_forward() -> None:
    n_genes = 64
    expr_np = np.abs(np.random.randn(40, n_genes)).astype(np.float32)
    coexpr = compute_coexpression_prior(expr_np, top_k_neighbors=8)
    assert coexpr.shape == (n_genes, n_genes)

    cfg = ScBridgeConfig(
        n_genes=n_genes,
        d_model=32,
        n_layers=2,
        n_heads=4,
        use_rank_encoding=True,
        use_graph_bias=True,
        n_classes=5,
        n_batches=3,
    )
    model = ScBridgeFM(cfg, coexpr_bias=torch.from_numpy(coexpr))
    x = torch.from_numpy(expr_np[:8])
    mask = torch.rand(8, n_genes) < 0.25

    out_pre = model.forward_pretrain(x, mask)
    assert out_pre["pred_expr"].shape == (8, n_genes)
    assert out_pre["proj"].shape == (8, 128)

    loss_mgm, stats = masked_gene_reconstruction_loss(out_pre["pred_expr"], x, mask)
    assert torch.isfinite(loss_mgm)
    assert "mse" in stats

    loss_c = info_nce_contrastive_loss(out_pre["proj"], out_pre["proj"])
    assert torch.isfinite(loss_c)

    out_cls = model.forward_classify(x, grl_lambda=0.5, return_cls_attn=True, return_recon=True)
    assert out_cls["logits"].shape == (8, 5)
    assert out_cls["cos_sim"].shape == (8, 5)
    assert out_cls["cls_attn"].shape == (8, n_genes)
    assert out_cls["domain_logits"].shape == (8, 3)
    assert out_cls["recon_expr"].shape == (8, n_genes)

    batches = torch.tensor([0, 0, 0, 0, 1, 1, 1, 1])
    assert torch.isfinite(coral_alignment_loss(out_cls["cell_emb"], batches))
    assert torch.isfinite(rbf_mmd_alignment_loss(out_cls["cell_emb"], batches))

    # Verify MPS GEMM attention path matches native SDPA mathematically
    attn_mod = model.blocks[0].attn
    attn_mod.eval()
    q = torch.randn(2, 4, 8, 8)
    k = torch.randn(2, 4, 16, 8)
    v = torch.randn(2, 4, 16, 8)
    out_sdpa = attn_mod._attend(q, k, v, 0.0, force_matmul=False)
    out_gemm = attn_mod._attend(q, k, v, 0.0, force_matmul=True)
    assert torch.allclose(out_sdpa, out_gemm, atol=1e-5)


def test_lora_injection_and_knockout() -> None:
    cfg = ScBridgeConfig(n_genes=48, d_model=32, n_layers=2, n_heads=4, n_classes=4)
    model = ScBridgeFM(cfg)
    before = count_parameters(model)["trainable"]
    trainable_after = apply_lora_to_backbone(model, rank=4)
    assert 0 < trainable_after < before

    vocab = ["INS", "GCG", "SST", "PPY"] + [f"GENE{i}" for i in range(44)]
    x = np.abs(np.random.randn(10, 48)).astype(np.float32) + 0.5
    res = run_in_silico_knockout(model, x, vocab, ["INS", "GCG"], target_class_idx=0, device=torch.device("cpu"))
    assert res["knocked_out_genes"] == ["INS", "GCG"]
    assert res["mean_latent_shift"] >= 0.0
    assert len(res["top_affected_genes"]) > 0


def test_markers_and_open_set_novelty() -> None:
    hit = compute_marker_hit_rate(["INS", "IAPP", "FOO", "GCG", "PDX1"], "beta", top_k=5)
    assert hit["hit_count"] == 3
    assert compute_marker_hit_rate(["INS"], "beta", top_k=0)["top_k"] == 1
    matches = offline_match_celltype_from_genes(["GHRL", "MBOAT4", "PHGR1", "ACSL1"])
    assert matches[0]["cell_type"] == "epsilon"

    rng = np.random.default_rng(0)
    c0 = np.zeros(16, dtype=np.float32); c0[0] = 3.0
    c1 = np.zeros(16, dtype=np.float32); c1[1] = 3.0
    c_unseen = np.zeros(16, dtype=np.float32); c_unseen[2] = 3.0
    z_tr = np.vstack([c0 + rng.normal(0.0, 0.25, (30, 16)), c1 + rng.normal(0.0, 0.25, (30, 16))]).astype(np.float32)
    y_tr = np.array([0] * 30 + [1] * 30)
    z_q = np.vstack([c0 + rng.normal(0.0, 0.25, (20, 16)), c_unseen + rng.normal(0.0, 0.25, (10, 16))]).astype(np.float32)
    x_q = np.abs(rng.normal(0.5, 0.2, (30, 20))).astype(np.float32)
    x_q[20:, 0] += 5.0
    is_unseen = np.array([0] * 20 + [1] * 10)
    vocab = [f"G{i}" for i in range(20)]

    res = evaluate_open_set_novelty_and_deg(z_tr, y_tr, z_q, x_q, is_unseen, vocab, n_known_classes=2)
    assert res["auroc_combined"] > 0.85
    assert res["top_degs"][0]["gene"] == "G0"


def test_offline_kb_respects_tissue_hint() -> None:
    pan_top = offline_match_celltype_from_genes(["SST"], tissue_hint="Human Pancreas")[0]["cell_type"]
    cns_top = offline_match_celltype_from_genes(["SST"], tissue_hint="Human Brain / CNS")[0]["cell_type"]
    assert pan_top == "delta"
    assert cns_top == "sst-expressing interneuron"


def test_knockout_small_reference_and_missing_genes() -> None:
    cfg = ScBridgeConfig(n_genes=32, d_model=32, n_layers=1, n_heads=4, n_classes=3)
    model = ScBridgeFM(cfg)
    vocab = ["INS", "GCG", "SST"] + [f"GENE{i}" for i in range(29)]
    x = np.abs(np.random.randn(6, 32)).astype(np.float32) + 0.5
    ref_emb = np.random.randn(5, 32).astype(np.float32)  # < 15 cells
    ref_umap = np.random.randn(5, 2).astype(np.float32)
    res = run_in_silico_knockout(
        model,
        x,
        vocab,
        ["INS", "NONEXISTENT_GENE"],
        target_class_idx=0,
        device=torch.device("cpu"),
        ref_embeddings=ref_emb,
        ref_umap=ref_umap,
    )
    assert res["knocked_out_genes"] == ["INS"]
    assert res["missing_genes"] == ["NONEXISTENT_GENE"]
    assert "umap_vectors" in res
    assert len(res["umap_vectors"]["x"]) == 6


def test_class_weights() -> None:
    y = torch.tensor([0] * 100 + [1] * 10 + [2] * 2)
    w = build_class_weights(y, n_classes=3)
    assert w[2] > w[1] > w[0]


def test_pretrain_epoch_level_resume(tmp_path) -> None:
    from scbridge_fm.train import pretrain_foundation_model

    rng = np.random.default_rng(7)
    x = np.abs(rng.normal(0.5, 0.3, (400, 32))).astype(np.float32)
    cfg = ScBridgeConfig(n_genes=32, d_model=32, n_layers=1, n_heads=4, n_programs=8, use_graph_bias=False)
    save_p = tmp_path / "pre_test.pt"

    # Run 2 epochs -> saves final checkpoint and removes .resume.pt
    _, s1 = pretrain_foundation_model(
        cfg=cfg,
        x_corpus=x,
        coexpr_bias=None,
        device=torch.device("cpu"),
        epochs=2,
        batch_size=32,
        grad_accum=1,
        use_contrastive=False,
        save_path=save_p,
        verbose=False,
        resume=True,
    )
    assert save_p.exists()
    assert not save_p.with_suffix(".resume.pt").exists()
    assert len(s1["history"]) == 2

    # Second call skips training immediately via completed checkpoint
    _, s2 = pretrain_foundation_model(
        cfg=cfg,
        x_corpus=x,
        coexpr_bias=None,
        device=torch.device("cpu"),
        epochs=2,
        batch_size=32,
        grad_accum=1,
        use_contrastive=False,
        save_path=save_p,
        verbose=False,
        resume=True,
    )
    assert s2["final_imputation_pcc"] == s1["final_imputation_pcc"]

