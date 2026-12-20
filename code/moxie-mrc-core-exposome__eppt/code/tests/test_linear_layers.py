"""Tests for the linear projection modules (LNLP and LNSwiGLU)."""

import torch
from eppt.attn_hub.linear_layers.linear_projection import LNLPConfig, LNLP
from eppt.attn_hub.linear_layers.swiglu_projection import LNSwiGLUConfig, LNSwiGLU

BATCH = 4
SEQ_LEN = 20
INPUT_DIM = 512


# ── LNLP (LayerNorm + Linear Projection) ──────────────────────────


def test_lnlp_output_shape():
    cfg = LNLPConfig(input_dim=INPUT_DIM)
    layer = LNLP(cfg)
    x = torch.randn(BATCH, SEQ_LEN, INPUT_DIM)
    out = layer(x)
    assert out.shape == (BATCH, SEQ_LEN, cfg.output_shared_dim)


def test_lnlp_custom_output_dim():
    cfg = LNLPConfig(input_dim=INPUT_DIM, output_shared_dim=256)
    layer = LNLP(cfg)
    x = torch.randn(BATCH, SEQ_LEN, INPUT_DIM)
    out = layer(x)
    assert out.shape == (BATCH, SEQ_LEN, 256)


def test_lnlp_no_nan():
    cfg = LNLPConfig(input_dim=INPUT_DIM)
    layer = LNLP(cfg)
    x = torch.randn(BATCH, SEQ_LEN, INPUT_DIM)
    out = layer(x)
    assert not torch.isnan(out).any()


def test_lnlp_gradient_flow():
    cfg = LNLPConfig(input_dim=INPUT_DIM)
    layer = LNLP(cfg)
    x = torch.randn(BATCH, SEQ_LEN, INPUT_DIM, requires_grad=True)
    out = layer(x)
    out.sum().backward()
    assert x.grad is not None
    assert not torch.isnan(x.grad).any()


# ── LNSwiGLU (LayerNorm + SwiGLU Projection) ─────────────────────


def test_lnswiglu_output_shape():
    cfg = LNSwiGLUConfig(input_dim=INPUT_DIM)
    layer = LNSwiGLU(cfg)
    x = torch.randn(BATCH, SEQ_LEN, INPUT_DIM)
    out = layer(x)
    assert out.shape == (BATCH, SEQ_LEN, cfg.output_shared_dim)


def test_lnswiglu_custom_output_dim():
    cfg = LNSwiGLUConfig(input_dim=INPUT_DIM, output_shared_dim=256)
    layer = LNSwiGLU(cfg)
    x = torch.randn(BATCH, SEQ_LEN, INPUT_DIM)
    out = layer(x)
    assert out.shape == (BATCH, SEQ_LEN, 256)


def test_lnswiglu_no_nan():
    cfg = LNSwiGLUConfig(input_dim=INPUT_DIM)
    layer = LNSwiGLU(cfg)
    x = torch.randn(BATCH, SEQ_LEN, INPUT_DIM)
    out = layer(x)
    assert not torch.isnan(out).any()


def test_lnswiglu_gradient_flow():
    cfg = LNSwiGLUConfig(input_dim=INPUT_DIM)
    layer = LNSwiGLU(cfg)
    x = torch.randn(BATCH, SEQ_LEN, INPUT_DIM, requires_grad=True)
    out = layer(x)
    out.sum().backward()
    assert x.grad is not None
    assert not torch.isnan(x.grad).any()


def test_lnswiglu_nonlinear_activation():
    """SwiGLU should be non-linear: negated input should not produce negated output."""
    cfg = LNSwiGLUConfig(input_dim=INPUT_DIM)
    layer = LNSwiGLU(cfg)
    layer.eval()
    x = torch.randn(1, 1, INPUT_DIM)
    out_pos = layer(x)
    out_neg = layer(-x)
    # SwiGLU is not odd nor even, so outputs should differ in structure
    assert not torch.allclose(out_pos, -out_neg, atol=1e-6), (
        "SwiGLU appears to be acting as a linear function"
    )
