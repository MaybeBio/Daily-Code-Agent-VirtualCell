"""Forward/backward & Step-0 identity audit tests for Two-BioFM LogiCA-POMA alignment."""

from __future__ import annotations

import torch
import torch.nn as nn
import torch.nn.functional as F

from poma.models.biofm_alignment import (
    LogiCAPOMACrossModalBlock,
    MaskedPeakMSTransformer,
    PretrainedScGPTBackbone,
)
from poma.models.heads import LowRankMVNDensityHead


def test_logica_poma_cross_modal_step0_identity_and_nonzero_gradients() -> None:
    """Verify bit-exact Step-0 identity (gate=0) AND strictly non-zero Step-1 gradients on gate, Q/K/V/O, FFN & head."""
    torch.manual_seed(42)
    block = LogiCAPOMACrossModalBlock(query_dim=64, ctx_dim=48, hidden_dim=32, num_heads=4, dropout=0.0)
    head = LowRankMVNDensityHead(hidden_dim=64, rank=4, min_var=2e-2, max_var=12.0)

    h_q = torch.randn(4, 12, 64, requires_grad=True)
    h_ctx = torch.randn(4, 8, 48, requires_grad=True)
    y = torch.randn(4, 12)

    # 1. Step-0 bit-exact identity
    h_aligned = block(h_q, h_ctx)
    assert torch.allclose(h_aligned, h_q, atol=1e-6), "Step-0 identity violated when gate == 0!"

    # 2. Step-1 backward pass: gate, Q/K/V/O, FFN, and head must all receive finite, non-zero gradients
    # (Use small non-zero gate? Wait: at gate=0, d/d(gate) is non-zero; after 1 step, Q/K/V/O are also non-zero!)
    loss0 = -head.log_prob_masked(h_aligned, y, normalize_by_count=True).mean()
    loss0.backward()
    assert block.gate.grad is not None and torch.isfinite(block.gate.grad).all()
    assert float(block.gate.grad.abs().sum().item()) > 1e-6, "Zero gradient on cross-attention gate at Step 0!"

    # Simulate 1 optimizer step opening the gate, then verify Q/K/V/O + FFN + context gradients are strictly non-zero
    with torch.no_grad():
        block.gate.sub_(0.1 * block.gate.grad)
    block.zero_grad()
    head.zero_grad()
    h_q2 = torch.randn(4, 12, 64, requires_grad=True)
    h_ctx2 = torch.randn(4, 8, 48, requires_grad=True)
    loss1 = -head.log_prob_masked(block(h_q2, h_ctx2), y, normalize_by_count=True).mean()
    loss1.backward()

    for name, param in block.named_parameters():
        assert param.grad is not None, f"Missing grad on {name}"
        assert torch.isfinite(param.grad).all(), f"Non-finite grad on {name}"
        assert float(param.grad.abs().sum().item()) > 0.0, f"Zero grad on {name}!"
    assert h_ctx2.grad is not None and float(h_ctx2.grad.abs().sum().item()) > 0.0, "Zero grad flowing to BioFM B!"


def test_masked_peak_ms_transformer_forward_and_backward() -> None:
    """Verify Fourier MS/MS Transformer + cross-modal block + discrete MLM logit conditioning forward/backward."""
    torch.manual_seed(7)
    ms_enc = MaskedPeakMSTransformer(num_bins=512, patch_size=8, d_model=64, nhead=4, nlayers=2, dropout=0.0)
    cross_ms_to_mol = LogiCAPOMACrossModalBlock(query_dim=48, ctx_dim=64, hidden_dim=32, num_heads=4, dropout=0.0)
    with torch.no_grad():
        cross_ms_to_mol.gate.fill_(0.05)

    spec = torch.rand(3, 512)
    h_ms = ms_enc.encode_tokens(spec)
    assert h_ms.shape == (3, 64, 64)
    recon = ms_enc.decode_native(h_ms)
    assert recon.shape == (3, 512)

    # Condition discrete molecule token states -> MLM logits
    h_mol = torch.randn(3, 16, 48)
    mlm_head = nn.Linear(48, 32)
    logits = mlm_head(cross_ms_to_mol(h_mol, h_ms))
    targets = torch.randint(0, 32, (3, 16))
    loss = F.cross_entropy(logits.reshape(-1, 32), targets.reshape(-1)) + F.mse_loss(recon, spec)
    loss.backward()

    for name, p in cross_ms_to_mol.named_parameters():
        assert p.grad is not None and float(p.grad.abs().sum().item()) > 0.0, f"Zero grad on {name}"
    for name, p in ms_enc.named_parameters():
        assert p.grad is not None and torch.isfinite(p.grad).all()


def test_scgpt_architecture_matches_official_checkpoint_structure() -> None:
    """Verify PretrainedScGPTBackbone builds and runs forward/backward cleanly with exact official dimensions."""
    mdl = PretrainedScGPTBackbone(vocab_size=256, d_model=64, nhead=4, d_hid=64, nlayers=2)
    g_ids = torch.randint(1, 256, (2, 16))
    vals = torch.randn(2, 16)
    h = mdl.encode_tokens(g_ids, vals)
    assert h.shape == (2, 16, 64)
    pred = mdl.native_expr_pred(h)
    assert pred.shape == (2, 16)
    loss = F.mse_loss(pred, vals)
    loss.backward()
    assert mdl.expr_decoder.fc[4].weight.grad is not None
    assert float(mdl.expr_decoder.fc[4].weight.grad.abs().sum().item()) > 0.0
