#!/usr/bin/env python3
"""End-to-end quickstart showcasing the modular `poma` library API.

Demonstrates all six core POMA capabilities on CPU in a few seconds:
  1. Wrapping discrete & continuous pretrained backbones (`DiscreteBackbone`, `ContinuousBackbone`)
  2. Probabilistic prediction across structured output densities (`POMA`: MVN, MVT, GMM, Hurdle)
  3. Zero-retraining exact analytical conditional inference (`model.condition(...)`)
  4. Bayesian epistemic uncertainty, joint feasibility & EVSI/cost (`BayesianPOMA`)
  5. Continuous covariance/precision & cross-modal KL dependency maps (`DependencyMapper`)
  6. Shortcut-resistant context-matched cross-modal alignment (`CrossModalPOMA`)
     and exact-target discrete sequence generation (`POMAGenerator`)
"""

from __future__ import annotations

import torch
import torch.nn as nn

from poma import (
    BayesianPOMA,
    ContinuousBackbone,
    CrossModalPOMA,
    DependencyMapper,
    DiscreteBackbone,
    POMA,
    POMAGenerator,
    bidirectional_score,
    context_matched_log_ratio,
)


def main() -> None:
    torch.manual_seed(42)
    batch_size, n_assays, hidden_dim = 16, 6, 64

    # 1. Probabilistic output-space modeling (coupled LowRankMVN over K=6 assays)
    model = POMA(hidden_dim=hidden_dim, distribution="mvn", rank=3)
    h = torch.randn(batch_size, n_assays, hidden_dim)
    y = torch.randn(batch_size, n_assays)
    obs_mask = torch.rand(batch_size, n_assays) > 0.25
    obs_mask[:, 0] = True

    loss = model.nll(h, y, obs_mask=obs_mask)
    pred = model.predict(h[:4])
    print(f"[1] Coupled MVN masked NLL = {loss.item():.4f} | mean shape = {tuple(pred.mean.shape)}")

    # 2. Zero-retraining exact analytical Schur conditional inference
    triage_mask = torch.tensor([[False, False, True, True, True, True]] * 4)
    cond = model.condition(h[:4], y[:4], triage_mask)
    print(
        f"[2] Analytical Schur conditioning: unobserved assay-0 std "
        f"{pred.std[0, 0].item():.3f} -> {cond.std[0, 0].item():.3f}"
    )

    # 3. Bayesian epistemic closure, joint feasibility & EVSI/cost acquisition
    bayes = BayesianPOMA(model, prior_precision=3.0).fit(h, y, obs_mask=obs_mask)
    unc = bayes.decompose_uncertainty(h[:4])
    lower = torch.full((n_assays,), -1.0)
    upper = torch.full((n_assays,), 1.0)
    feas = bayes.joint_feasibility(h[:4], lower, upper, n_mc=256)
    costs = torch.tensor([10.0, 8.0, 1.0, 1.0, 2.0, 2.0])
    evsi = bayes.evsi_per_cost(h[:4], lower, upper, assay_costs=costs, n_fantasies=16)
    print(
        f"[3] Bayesian Laplace: mean epistemic var = {unc['epistemic_var'].mean().item():.4f} | "
        f"joint feasibility = {feas.tolist()[0]:.3f} | best assay to measure = {int(evsi[0].argmax())}"
    )

    # 4. Dependency maps (exact Woodbury precision & partial correlations)
    dep = DependencyMapper.continuous_dependency_map(model, h[:2])
    print(
        f"[4] Dependency map shapes: corr={tuple(dep.correlation.shape)}, "
        f"partial_corr={tuple(dep.partial_correlation.shape)}"
    )

    # 5. Cross-modal output-space alignment (discrete + continuous backbones, E12 context-matched PMI)
    disc_enc = nn.Embedding(32, 48)
    disc_lm = nn.Linear(48, 32)
    disc_bb = DiscreteBackbone.from_module(disc_enc, disc_lm, hidden_dim=48, vocab_size=32, freeze=False)
    cont_bb = ContinuousBackbone.from_module(nn.Linear(12, 32), hidden_dim=32, freeze=False)

    cross = CrossModalPOMA(primary_dim=48, partner_dim=32, adapter_dim=64, num_heads=4)
    toks = torch.randint(0, 32, (8, 10))
    cont_in = torch.randn(8, 5, 12)
    h_disc = disc_bb.encode(toks).hidden_states
    h_cont = cont_bb.encode(cont_in).hidden_states
    h_ctx = cross.contextualize(h_disc, h_cont)

    # Compute (B, B) pairwise conditional log-likelihood matrix & context-matched alignment loss
    ll_mat = torch.randn(8, 8) + 2.0 * torch.eye(8)
    pmi_matched = context_matched_log_ratio(ll_mat, reference_dim=1, aggregation="log_mean_exp")
    align_loss = cross.alignment_loss(ll_mat, ll_mat.T, temperature=0.15, context_matched=True)
    bidir = bidirectional_score(pmi_matched[0], pmi_matched[:, 0], alpha=0.5)
    print(
        f"[5] CrossModalPOMA: contextualized={tuple(h_ctx.shape)}, "
        f"context-matched alignment loss={align_loss.item():.4f}, top-1 bidir idx={int(bidir.argmax())}"
    )

    # 6. Exact-target discrete sequence generation (Exact Local MH)
    target_aa = "ACDEF"
    gen = POMAGenerator(
        log_prior_fn=lambda s: -0.2 * sum(c != "A" for c in s),
        log_utility_fn=lambda s: 2.0 * sum(a == b for a, b in zip(s, target_aa)),
        alphabet="ACDEFGHIKLMNPQRSTVWY",
        beta=1.0,
    )
    res = gen.sample_exact_local_mh("AAAAA", editable_positions=[1, 2, 3, 4], n_steps=40, seed=42)
    print(
        f"[6] Exact Local MH: best_seq={res.best_sequence} (log_target={res.best_log_target:.2f}, "
        f"accept={res.acceptance_rate:.2f}, unique={res.unique_count})"
    )


if __name__ == "__main__":
    main()
