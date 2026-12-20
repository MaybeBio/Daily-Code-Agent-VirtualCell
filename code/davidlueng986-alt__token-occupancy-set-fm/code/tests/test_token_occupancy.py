"""Unit tests for token_occupancy: occupancy de-quantization, Prop 2 IS-Surv unbiasedness, and Module 2 readout."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import torch

from token_occupancy import (
    ControlSetFiLMReadout,
    benjamini_hochberg,
    build_occupancy_features,
    combined_readout_loss,
    compute_control_context,
    compute_dual_branch_scores,
    compute_survival_weighted_occupancy,
    extract_dual_branch_occupancy,
    extract_importance_sampled_survival_occupancy,
    extract_unsigned_occupancy,
    prior_scale_norm,
)
from token_occupancy.film_readout import project_nonnegative


class _MockKV:
    def __init__(self, tokens: list[int]):
        self.tokens = list(tokens)

    def get_seq_length(self) -> int:
        return len(self.tokens)

    def crop(self, max_length: int) -> None:
        if max_length < 0:
            self.tokens = self.tokens[:max_length]
        else:
            self.tokens = self.tokens[:max_length]


@dataclass
class _MockOut:
    logits: torch.Tensor
    past_key_values: _MockKV
    hidden_states: tuple[torch.Tensor, ...] | None = None


class _MockUnsignedSetLM:
    """Deterministic without-replacement mock CausalLM over items {0..V-1}, EOS=V, optional sep=V+1."""

    def __init__(self, vocab_size: int = 4, sep_id: int | None = None):
        self.V = vocab_size
        self.eos_id = vocab_size
        self.sep_id = sep_id
        self.total_vocab = vocab_size + (2 if sep_id is not None else 1)
        self.base_utilities = np.array([1.6, 1.1, 0.4, -0.2], dtype=np.float32)[:vocab_size]

    def _next_logits(self, seq: list[int]) -> torch.Tensor:
        emitted = [t for t in seq[1:] if 0 <= t < self.V]
        logits = torch.full((self.total_vocab,), -1e9, dtype=torch.float32)
        if self.sep_id is not None and len(seq) > 1 and seq[-1] < self.V:
            # Separator slot: stop probability increases with emitted count
            stop_logit = -0.6 + 0.9 * len(emitted)
            logits[self.eos_id] = stop_logit
            logits[self.sep_id] = 0.0
            return logits
        for v in range(self.V):
            if v not in emitted:
                # Mild history dependence to test path-dependent IS weighting
                bonus = 0.25 if (len(emitted) > 0 and emitted[0] == 0 and v == 2) else 0.0
                logits[v] = float(self.base_utilities[v] + bonus)
        if self.sep_id is None:
            logits[self.eos_id] = -0.4 + 0.85 * len(emitted)
        return logits

    def __call__(self, input_ids, past_key_values=None, use_cache=True, logits_to_keep=1, output_hidden_states=False):
        new_toks = input_ids[0].tolist()
        seq = list(past_key_values.tokens) + new_toks if past_key_values is not None else list(new_toks)
        kv = _MockKV(seq)
        lg = self._next_logits(seq).view(1, 1, -1)
        hs = (torch.zeros((1, 1, 8), dtype=torch.float32),) if output_hidden_states else None
        return _MockOut(logits=lg, past_key_values=kv, hidden_states=hs)


class _MockDualBranchLM:
    """Deterministic mock signed ASFM with KV rollback verification."""

    def __init__(self, num_items: int = 5):
        self.G = num_items
        self.plus_id = num_items
        self.minus_id = num_items + 1
        self.total_vocab = num_items + 2

    def __call__(self, input_ids, past_key_values=None, use_cache=True, logits_to_keep=1, output_hidden_states=False):
        new_toks = input_ids[0].tolist()
        if past_key_values is None:
            kv = _MockKV(new_toks)
        else:
            past_key_values.tokens.extend(new_toks)
            kv = past_key_values
        seq = kv.tokens
        lg = torch.full((self.total_vocab,), -5.0, dtype=torch.float32)
        if seq[-1] == self.plus_id:
            lg[: self.G] = torch.tensor([2.0, 1.0, 0.2, -1.0, -2.0])[: self.G]
        elif seq[-1] == self.minus_id:
            lg[: self.G] = torch.tensor([-2.0, -1.0, 0.0, 1.5, 2.5])[: self.G]
        else:
            step = (len(seq) - 1) // 2
            # Step 0 saturates '+' (like CellGemma), Step >= 1 opens '-'
            lg[self.plus_id] = 6.0 if step == 0 else 0.3
            lg[self.minus_id] = -6.0 if step == 0 else 0.7
        hs = (torch.ones((1, 1, 8), dtype=torch.float32),) if output_hidden_states else None
        return _MockOut(logits=lg.view(1, 1, -1), past_key_values=kv, hidden_states=hs)


def test_dual_branch_scores_and_pmi():
    p_plus = np.array([[0.4, 0.1], [0.2, 0.05]], dtype=np.float32)
    p_minus = np.array([[0.05, 0.3], [0.05, 0.25]], dtype=np.float32)
    res = compute_dual_branch_scores(p_plus, p_minus, gamma=0.95, eps=1e-8)
    expected_op = p_plus[0] + 0.95 * p_plus[1]
    expected_om = p_minus[0] + 0.95 * p_minus[1]
    assert np.allclose(res["Op"], expected_op, atol=1e-6)
    assert np.allclose(res["Om"], expected_om, atol=1e-6)
    assert res["log_ratio"][0] > 0 and res["log_ratio"][1] < 0


def test_survival_weighted_occupancy_prevents_post_eos_dilution():
    # Step 0 has true item 0, then EOS prob = 0.99; Steps 1..3 emit noise on item 1
    probs = np.array([[0.9, 0.1], [0.05, 0.95], [0.05, 0.95], [0.05, 0.95]], dtype=np.float32)
    stops = np.array([0.99, 0.99, 0.99, 0.99], dtype=np.float32)
    raw = compute_survival_weighted_occupancy(probs, stops, gamma=0.95, use_survival=False)
    surv = compute_survival_weighted_occupancy(probs, stops, gamma=0.95, use_survival=True)
    assert raw[1] > raw[0], "Raw occupancy should be corrupted by post-EOS steps"
    assert surv[0] > surv[1], "Survival weighting must preserve pre-EOS item 0"


def test_proposition2_is_survival_unbiasedness():
    """Verify Proposition 2: E_{H~q}[O_m^surv(v; H)] == E_{Y~p}[sum_{t<min(m,tau)} I(y_t=v)] at gamma=1."""
    V = 4
    m = 3
    model = _MockUnsignedSetLM(vocab_size=V, sep_id=None)
    prompt = torch.tensor([[99]], dtype=torch.long)
    item_ids = torch.arange(V, dtype=torch.long)

    # Exact analytical expectation by full tree enumeration over trajectories up to depth m
    exact_occ = np.zeros(V, dtype=np.float64)

    def _enumerate(seq: list[int], prob: float, step: int) -> None:
        if step == m:
            return
        lg = model._next_logits(seq)
        pr = torch.softmax(lg, dim=0).numpy()
        for v in range(V):
            if pr[v] > 0:
                exact_occ[v] += prob * pr[v]
                _enumerate(seq + [v], prob * pr[v], step + 1)

    _enumerate([99], 1.0, 0)

    est_occ = extract_importance_sampled_survival_occupancy(
        model,
        prompt,
        item_ids,
        stop_token_ids=[model.eos_id],
        separator_token_id=None,
        max_m=m,
        gamma=1.0,
        num_rollouts=2500,
        seed=123,
    )
    assert np.allclose(est_occ, exact_occ, atol=0.015), f"IS-Surv mismatch: {est_occ} vs {exact_occ}"


def test_unsigned_occupancy_with_separator_stop_probs():
    V = 4
    model = _MockUnsignedSetLM(vocab_size=V, sep_id=V + 1)
    prompt = torch.tensor([[99]], dtype=torch.long)
    item_ids = torch.arange(V, dtype=torch.long)
    res = extract_unsigned_occupancy(
        model,
        prompt,
        item_ids,
        stop_token_ids=[model.eos_id],
        separator_token_id=model.sep_id,
        max_m=3,
        constrained_vocab=True,
    )
    assert res.step_probs.shape == (3, V)
    assert len(set(res.emitted_items)) == 3
    # Stop probabilities between steps 0->1 and 1->2 should increase monotonically with emitted count
    assert res.stop_probs[1] > res.stop_probs[0] > 0.0


def test_dual_branch_occupancy_kv_rollback():
    G = 5
    model = _MockDualBranchLM(num_items=G)
    prompt = torch.tensor([[99]], dtype=torch.long)
    item_ids = torch.arange(G, dtype=torch.long)
    res = extract_dual_branch_occupancy(
        model,
        prompt,
        item_ids,
        sign_token_fn=lambda _step: (model.plus_id, model.minus_id),
        max_m=3,
        rollout_mode="greedy",
    )
    assert res.p_plus.shape == (3, G)
    assert res.p_minus.shape == (3, G)
    # Step 0 saturates '+', Step >= 1 unlocks '-' branch
    assert res.p_minus[0].sum() < 1e-4
    assert res.p_minus[1].sum() > 0.4
    assert len(set(item for _, item in res.emitted_items)) == 3


def test_module2_scalenorm_nonnegativity_and_zero_prior():
    rng = np.random.default_rng(0)
    N, M, G = 4, 8, 64
    p_plus = rng.uniform(0.0, 0.05, size=(N, M, G)).astype(np.float32)
    p_minus = rng.uniform(0.0, 0.05, size=(N, M, G)).astype(np.float32)
    l_plus = rng.normal(0.0, 1.0, size=(N, M, G)).astype(np.float32)
    l_minus = rng.normal(0.0, 1.0, size=(N, M, G)).astype(np.float32)
    ctrl = np.maximum(0.0, rng.normal(0.5, 0.4, size=(N, G))).astype(np.float32)
    prior = rng.normal(0.0, 0.2, size=(N, G)).astype(np.float32)
    base = np.maximum(0.0, ctrl + prior)

    feats = build_occupancy_features(p_plus, p_minus, l_plus, l_minus, ctrl, prior)
    assert feats.shape == (N, G, 26)
    ctx = compute_control_context(ctrl)
    assert ctx.shape == (12,)

    head = ControlSetFiLMReadout(in_dim=26, assay_dim=12, hidden=48, use_film=True)
    x_t = torch.from_numpy(feats)
    b_t = torch.from_numpy(base)
    c_t = torch.from_numpy(np.repeat(ctx[None, :], N, axis=0))
    raw = head.raw_logits(x_t, c_t).detach().numpy()
    loss = combined_readout_loss(head(x_t, b_t, c_t), torch.zeros_like(b_t))
    assert torch.isfinite(loss)

    # Extreme negative raw residuals must still satisfy base + pred_res >= -1e-6 (up to float32 ULP)
    extreme_raw = raw - 50.0
    sn_res = prior_scale_norm(extreme_raw, prior, kappa=0.35, ctrl_expr=ctrl, base_expr=base)
    assert float(np.min(base + sn_res)) >= -2e-6

    # Zero-prior fallback must match kappa * 0.15 * std(ctrl)
    zero_prior = np.zeros_like(prior)
    sn_zero_unproj = prior_scale_norm(raw, zero_prior, kappa=0.35, ctrl_expr=ctrl, base_expr=None, zero_prior_ratio=0.15)
    expected_std = 0.35 * 0.15 * np.std(ctrl, axis=-1)
    assert np.allclose(np.std(sn_zero_unproj, axis=-1), expected_std, rtol=1e-4)

    # Direct projection non-negativity check
    proj = project_nonnegative(np.array([-100.0, -0.5, 0.5], dtype=np.float32), np.array([0.0, 0.2, 0.2], dtype=np.float32))
    assert float(np.min(np.array([0.0, 0.2, 0.2]) + proj)) >= -2e-6


def test_benjamini_hochberg():
    q = benjamini_hochberg([0.001, 0.04, 0.02, 0.5])
    assert q.shape == (4,)
    assert np.all(q >= np.array([0.001, 0.04, 0.02, 0.5]) - 1e-12)
    assert np.all(q <= 1.0)
