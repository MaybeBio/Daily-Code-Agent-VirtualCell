"""Comprehensive mock forward/backward & parameter-update training audit tests.

Verifies that EVERY attention layer (Q, K, V, O projections), gate, projector, head,
LoRA adapter, and representative CPU/GPU training loop across `src/poma/models/` and
`scripts/` receives finite non-zero gradients and updates weights properly (zero dead
cross-attention slices, zero unused LoRA adapters, zero double-zero gate traps).
"""

from __future__ import annotations

import pytest
import torch
import torch.nn as nn
import torch.nn.functional as F

from poma.data.antibodies import compute_sequence_liabilities_and_biophysics
from poma.models.architecture import (
    CrossAssayContextualizer,
    LatentContrastiveBaseline,
    NumericTokenBaseline,
    POMAModel,
    RegionalSubsequenceProjector,
    RegressionTransformerBaseline,
)
from poma.models.gpu_extensions import (
    Equivariant3DConformerEncoder,
    LoRASubspaceLaplaceHead,
    collect_lora_parameters,
    compute_lora_prior_loss,
    dpo_preference_loss,
    inject_lora_into_transformer,
)
from poma.models.heads import (
    CategoricalOutputHead,
    GaussianDensityHead,
    KumaraswamyDensityHead,
    LowRankMVNDensityHead,
    LowRankMVTDensityHead,
    MixtureGaussianHead,
    QuantileCRPSHead,
    ScalarRegressionHead,
    StudentTDensityHead,
    TobitDensityHead,
    ZINBDensityHead,
)
from poma.models.logica_poma import LogiCAPOMAModel, abrank_3state_from_gaussian


def _assert_mha_qkvo_grads_nonzero(mha: nn.MultiheadAttention, name: str) -> None:
    w = mha.in_proj_weight
    assert w.grad is not None, f"{name}.in_proj_weight.grad is None"
    assert torch.isfinite(w.grad).all(), f"{name}.in_proj_weight.grad has NaN/Inf"
    d = w.shape[0] // 3
    gq = float(w.grad[:d].norm().item())
    gk = float(w.grad[d : 2 * d].norm().item())
    gv = float(w.grad[2 * d :].norm().item())
    assert gq > 1e-8, f"{name} Q-proj grad is zero ({gq:.2e})"
    assert gk > 1e-8, f"{name} K-proj grad is zero ({gk:.2e})"
    assert gv > 1e-8, f"{name} V-proj grad is zero ({gv:.2e})"
    assert mha.out_proj.weight.grad is not None
    go = float(mha.out_proj.weight.grad.norm().item())
    assert go > 1e-8, f"{name} O-proj grad is zero ({go:.2e})"


@pytest.mark.parametrize("bio_shape", [(12, 48), (12, 5, 48)])
def test_poma_model_2d_and_3d_all_cross_attention_qkvo_active(bio_shape: tuple[int, ...]) -> None:
    """Both 2D pooled and 3D multi-token inputs must produce non-zero Q/K/V/O grads on Step 1
    in CrossModalProjector, MultimodalContextualizer.fusion, and CrossAssayContextualizer."""
    torch.manual_seed(101)
    bio = torch.randn(*bio_shape)
    prm_bank = torch.randn(5, 24)
    y = torch.randn(12, 5)
    obs = torch.ones(12, 5, dtype=torch.bool)

    model = POMAModel(
        bio_dim=48,
        prompt_dim=24,
        hidden_dim=64,
        continuous_family="low_rank_mvn",
        covariance_rank=3,
        use_cross_assay_attn=True,
        dropout=0.0,
    )
    model.contextualizer.bio_std.fit_tensor(bio, freeze=True)
    model.contextualizer.prompt_std.fit_tensor(prm_bank, freeze=True)

    opt = torch.optim.AdamW(model.parameters(), lr=2e-3)
    init_params = {n: p.detach().clone() for n, p in model.named_parameters() if p.requires_grad}

    loss_first = 0.0
    loss_last = 0.0
    for step in range(5):
        opt.zero_grad()
        h = model.encode_multiproperty_readout(bio, prm_bank)
        loss = -model.cont_head.log_prob_masked(h, y, obs, normalize_by_count=True).mean()
        assert torch.isfinite(loss)
        if step == 0:
            loss_first = float(loss.item())
        loss.backward()
        if step == 0:
            _assert_mha_qkvo_grads_nonzero(model.contextualizer.bio_projector.attn, "bio_projector.attn")
            _assert_mha_qkvo_grads_nonzero(model.contextualizer.fusion.layers[0].self_attn, "fusion.self_attn")
            assert model.cross_assay is not None
            _assert_mha_qkvo_grads_nonzero(model.cross_assay.attn, "cross_assay.attn")
            assert model.contextualizer.bio_projector.prompt_q_proj.weight.grad is not None
            assert float(model.contextualizer.bio_projector.prompt_q_proj.weight.grad.norm().item()) > 1e-6
            assert model.contextualizer.bio_projector.prompt_q_gate.grad is not None
            assert model.cross_assay.gate.grad is not None
        opt.step()
        loss_last = float(loss.item())

    assert loss_last < loss_first, f"Expected loss to decrease ({loss_first:.4f} -> {loss_last:.4f})"
    for key in (
        "contextualizer.bio_projector.prompt_q_proj.weight",
        "contextualizer.bio_projector.prompt_q_gate",
        "contextualizer.bio_projector.attn.in_proj_weight",
        "cross_assay.gate",
        "cross_assay.attn.in_proj_weight",
    ):
        delta = float((model.state_dict()[key] - init_params[key]).abs().max().item())
        assert delta > 1e-5, f"Parameter {key} failed to update (max delta={delta:.2e})"


@pytest.mark.parametrize("token_mode", ["2d", "3d"])
def test_logica_poma_all_attention_and_residue_conditioner_train(token_mode: str) -> None:
    """Verify LogiCAPOMAModel updates paratope_epitope_attn, prompt_region_attn, region_gate,
    logica_gate, and LogiCAResidueConditioner.cross_attn vigorously while preserving Step-0 identity."""
    torch.manual_seed(202)
    bsz, seq_len = 16, 16
    if token_mode == "2d":
        ab_x = torch.randn(bsz, 48)
        ag_x = torch.randn(bsz, 32)
    else:
        ab_x = torch.randn(bsz, 5, 48)
        ag_x = torch.randn(bsz, 3, 32)
    prm_cont = torch.randn(4, 24)
    prm_cat = torch.randn(3, 24)
    prm_spec = torch.randn(1, 24)
    base_lps = F.log_softmax(torch.randn(bsz, seq_len, 20), dim=-1)
    aa_idx = torch.randint(0, 20, (bsz, seq_len))
    cdr_msk = torch.ones(bsz, seq_len, dtype=torch.bool)
    y_cont = torch.randn(bsz, 4)
    y_cat = torch.randint(0, 3, (bsz, 3))
    y_bin = (torch.arange(bsz) % 2).float()

    model = LogiCAPOMAModel(
        ab_dim=48, ag_dim=32, prompt_dim=24, hidden_dim=64, covariance_rank=3, num_cat_classes=3, dropout=0.0
    )
    model.fit_standardizers(ab_x, ag_x, torch.cat([prm_cont, prm_cat, prm_spec], dim=0))

    # Step-0 exact LogiCA identity
    model.eval()
    with torch.no_grad():
        assert torch.allclose(
            model.conditioned_residue_logprobs(base_lps, ab_x, ag_x, prm_spec, cdr_msk), base_lps, atol=1e-6
        )

    opt = torch.optim.AdamW(
        [
            {"params": [p for n, p in model.named_parameters() if "gate" not in n], "lr": 1.5e-3, "weight_decay": 1e-3},
            {"params": [p for n, p in model.named_parameters() if "gate" in n], "lr": 4e-3, "weight_decay": 0.0},
        ]
    )
    init_params = {n: p.detach().clone() for n, p in model.named_parameters() if p.requires_grad}
    model.train()

    loss_lg_first = 0.0
    loss_lg_last = 0.0
    for step in range(15):
        opt.zero_grad()
        hc = model.encode_assay_readouts(ab_x, ag_x, prm_cont)
        lc = -model.cont_head.log_prob_masked(hc, y_cont, torch.ones_like(y_cont, dtype=torch.bool)).mean()
        hk = model.encode_assay_readouts(ab_x, ag_x, prm_cat)
        lk = -model.cat_head.log_prob(hk, y_cat).mean()
        llr = model.logica_cdr_score(base_lps, aa_idx, cdr_msk, ab_x, ag_x, prm_spec)
        llg = F.binary_cross_entropy_with_logits(2.0 * llr, y_bin)
        if step == 0:
            loss_lg_first = float(llg.item())
        (lc + 0.5 * lk + 0.8 * llg).backward()

        if step == 0:
            # Paratope-epitope and prompt-region cross-attention must be active on Step 1!
            _assert_mha_qkvo_grads_nonzero(model.paratope_epitope_attn, "paratope_epitope_attn")
            _assert_mha_qkvo_grads_nonzero(model.prompt_region_attn, "prompt_region_attn")
            assert model.logica_head.logica_gate.grad is not None
            assert float(model.logica_head.logica_gate.grad.abs().item()) > 1e-4
        if step == 1:
            # By Step 2, logica_gate has opened and LogiCAResidueConditioner.cross_attn must have non-zero Q/K/V/O!
            _assert_mha_qkvo_grads_nonzero(model.logica_head.cross_attn, "logica_head.cross_attn")
        opt.step()
        loss_lg_last = float(llg.item())

    # Verify LogiCA discrete loss genuinely drops within 15 steps (no double-zero bottleneck!)
    assert loss_lg_last < loss_lg_first - 0.05, f"LogiCA loss barely moved: {loss_lg_first:.4f} -> {loss_lg_last:.4f}"
    assert float(model.logica_head.logica_gate.abs().item()) > 0.03
    for name, p in model.named_parameters():
        if not p.requires_grad:
            continue
        # Positional embeddings beyond active token count (4 or 5/3) are expected untouched
        if name in ("ab_pos", "ag_pos", "logica_head.pos_emb.weight"):
            delta = float((p - init_params[name]).abs().max().item())
            assert delta > 0.0, f"{name} did not update at all"
            continue
        delta = float((p - init_params[name]).abs().max().item())
        assert delta > 1e-6, f"Trainable parameter {name} stayed frozen (max delta={delta:.2e})"


def test_abrank_3state_pairwise_gradient_flow() -> None:
    """Verify AbRank 3-state Gaussian difference objective trains LogiCAPOMAModel end-to-end."""
    torch.manual_seed(303)
    ab_tok = torch.randn(10, 5, 32)
    ag_tok = torch.randn(10, 3, 24)
    prm = torch.randn(1, 16)
    i1 = torch.tensor([0, 1, 2, 3, 4, 5, 6, 7])
    i2 = torch.tensor([1, 2, 3, 4, 5, 6, 7, 8])
    lbl = torch.tensor([1, -1, 0, 1, 0, -1, 1, -1])

    m = LogiCAPOMAModel(ab_dim=32, ag_dim=24, prompt_dim=16, hidden_dim=48, covariance_rank=2, dropout=0.0)
    m.fit_standardizers(ab_tok, ag_tok, prm)
    opt = torch.optim.AdamW(m.parameters(), lr=2e-3)
    m.train()
    l0 = None
    for step in range(8):
        opt.zero_grad()
        h1 = m.encode_assay_readouts(ab_tok[i1], ag_tok[i1], prm)
        h2 = m.encode_assay_readouts(ab_tok[i2], ag_tok[i2], prm)
        m1, v1, _ = m.cont_head(h1)
        m2, v2, _ = m.cont_head(h2)
        st3 = abrank_3state_from_gaussian(m1[:, 0], v1[:, 0], m2[:, 0], v2[:, 0], m_impact=1.0, m_neutral=0.3)
        lp3 = torch.where(lbl == 1, st3["log_prob_improved"], torch.where(lbl == -1, st3["log_prob_depleted"], st3["log_prob_neutral"]))
        loss = -lp3.mean()
        if l0 is None:
            l0 = float(loss.item())
        loss.backward()
        if step == 0:
            _assert_mha_qkvo_grads_nonzero(m.paratope_epitope_attn, "abrank.pe_attn")
            _assert_mha_qkvo_grads_nonzero(m.prompt_region_attn, "abrank.pr_attn")
        opt.step()
    assert float(loss.item()) < l0


def test_all_density_heads_and_baselines_zero_dead_params() -> None:
    """Every density head, regional projector, and baseline must have 0 dead trainable parameters."""
    torch.manual_seed(404)
    h2 = torch.randn(16, 48)
    h3 = torch.randn(16, 4, 48)
    y1 = torch.randn(16)
    y3 = torch.randn(16, 4)
    y_cat = torch.randint(0, 3, (16,))
    y_cnt = torch.randint(0, 8, (16,)).float()
    y_bnd = torch.rand(16).clamp(0.05, 0.95)
    cflag = torch.randint(-1, 2, (16,))

    cases = [
        ("Gaussian", GaussianDensityHead(48), lambda m: -m.log_prob(h2, y1).mean()),
        ("StudentT", StudentTDensityHead(48), lambda m: -m.log_prob(h2, y1).mean()),
        ("MixtureGaussian", MixtureGaussianHead(48, num_components=3), lambda m: -m.log_prob(h2, y1).mean()),
        ("Categorical", CategoricalOutputHead(48, num_classes=3), lambda m: -m.log_prob(h2, y_cat).mean()),
        ("QuantileCRPS", QuantileCRPSHead(48), lambda m: m.crps_loss(h2, y1).mean()),
        ("ScalarRegression", ScalarRegressionHead(48), lambda m: F.mse_loss(m(h2), y1)),
        ("LowRankMVN", LowRankMVNDensityHead(48, rank=3), lambda m: -m.log_prob_masked(h3, y3, torch.ones(16, 4, dtype=torch.bool)).mean()),
        ("LowRankMVT", LowRankMVTDensityHead(48, rank=3), lambda m: -m.log_prob_masked(h3, y3, torch.ones(16, 4, dtype=torch.bool)).mean()),
        ("Tobit", TobitDensityHead(48), lambda m: -m.log_prob(h2, y1, censor_flag=cflag).mean()),
        ("ZINB", ZINBDensityHead(48), lambda m: -m.log_prob(h2, y_cnt).mean()),
        ("Kumaraswamy", KumaraswamyDensityHead(48), lambda m: -m.log_prob(h2, y_bnd).mean()),
        ("Equivariant3D", Equivariant3DConformerEncoder(hidden_dim=32, out_dim=32, num_layers=2), lambda m: m(torch.randint(1, 10, (8, 10)), torch.randn(8, 10, 3), torch.ones(8, 10, dtype=torch.bool)).pow(2).mean()),
        ("LatentContrastive", LatentContrastiveBaseline(bio_dim=32, prompt_dim=16, proj_dim=32), lambda m: m.similarity(torch.randn(8, 32), torch.randn(8, 16), torch.randn(8)).pow(2).mean()),
        ("NumericToken", NumericTokenBaseline(bio_dim=32, prompt_dim=16, hidden_dim=32), lambda m: m.loss(torch.randn(8, 32), torch.randn(8, 16), torch.randn(8))),
        ("RegressionTransformer", RegressionTransformerBaseline(bio_dim=32, prompt_dim=16, hidden_dim=32), lambda m: m.loss(torch.randn(8, 32), torch.randn(8, 16), torch.randn(8))),
    ]

    for name, mod, loss_fn in cases:
        opt = torch.optim.Adam(mod.parameters(), lr=1e-2)
        init_p = {n: p.detach().clone() for n, p in mod.named_parameters() if p.requires_grad}
        mod.train()
        for _ in range(4):
            opt.zero_grad()
            loss = loss_fn(mod)
            assert torch.isfinite(loss), f"{name} produced non-finite loss"
            loss.backward()
            opt.step()
        dead = [n for n, p in mod.named_parameters() if p.requires_grad and float((p - init_p[n]).abs().max().item()) == 0.0]
        assert not dead, f"{name} has dead trainable parameters: {dead}"

    # Verify RegionalSubsequenceProjector Q/K/V/O gradients
    reg = RegionalSubsequenceProjector(region_dim=24, prompt_dim=16, hidden_dim=48, num_regions=8, num_heads=4, dropout=0.0)
    h_r, attn_w = reg(torch.randn(8, 8, 24), torch.randn(4, 16))
    (h_r.pow(2).mean() + attn_w.pow(2).mean()).backward()
    _assert_mha_qkvo_grads_nonzero(reg.attn, "RegionalSubsequenceProjector.attn")

    # Verify CrossAssayContextualizer obs_val_proj updates when obs_values are passed AND preserves Step-0 identity
    ca = CrossAssayContextualizer(hidden_dim=48, num_heads=4, dropout=0.0)
    x_grid = torch.randn(6, 4, 48)
    obs_v = torch.randn(6, 4)
    obs_m = torch.ones(6, 4, dtype=torch.bool)
    ca.eval()
    with torch.no_grad():
        assert torch.allclose(ca(x_grid), ca(x_grid, obs_v, obs_m), atol=1e-6)
    ca.train()
    opt_ca = torch.optim.Adam(ca.parameters(), lr=1e-2)
    init_ca = {n: p.detach().clone() for n, p in ca.named_parameters()}
    for step in range(4):
        opt_ca.zero_grad()
        loss_ca = ca(x_grid, obs_v, obs_m).pow(2).mean()
        loss_ca.backward()
        if step == 0:
            _assert_mha_qkvo_grads_nonzero(ca.attn, "CrossAssayContextualizer.attn")
        opt_ca.step()
    dead_ca = [n for n, p in ca.named_parameters() if float((p - init_ca[n]).abs().max().item()) == 0.0]
    assert not dead_ca, f"CrossAssayContextualizer has dead params: {dead_ca}"


def test_lora_skips_pooler_and_trains_e2e_with_dpo_and_laplace() -> None:
    """Verify inject_lora_into_transformer skips unused pooler.dense, updates both lora_A and lora_B
    under POMA & DPO losses, and produces non-zero sketched Jacobians in LoRASubspaceLaplaceHead."""
    torch.manual_seed(505)

    class MockHFTransformer(nn.Module):
        def __init__(self, vocab: int = 32, d: int = 32) -> None:
            super().__init__()
            self.emb = nn.Embedding(vocab, d)
            self.encoder = nn.Module()
            self.encoder.layer = nn.ModuleList(
                [
                    nn.ModuleDict(
                        {
                            "attention": nn.ModuleDict(
                                {
                                    "self": nn.ModuleDict(
                                        {"query": nn.Linear(d, d), "key": nn.Linear(d, d), "value": nn.Linear(d, d)}
                                    ),
                                    "output": nn.ModuleDict({"dense": nn.Linear(d, d)}),
                                }
                            )
                        }
                    )
                    for _ in range(3)
                ]
            )
            self.pooler = nn.ModuleDict({"dense": nn.Linear(d, d)})
            self.lm_head = nn.Linear(d, vocab)

        def forward(self, ids: torch.Tensor) -> torch.Tensor:
            h = self.emb(ids)
            for lyr in self.encoder.layer:
                att = lyr["attention"]["self"]
                h = h + lyr["attention"]["output"]["dense"](att["query"](h) + att["key"](h) + att["value"](h))
            return self.lm_head(h)

    m = MockHFTransformer()
    n_rep = inject_lora_into_transformer(m, rank=4, alpha=8.0, last_n_layers_only=2)
    # 2 layers x 4 linears (query, key, value, output.dense) = 8; pooler.dense MUST be skipped!
    assert n_rep == 8, f"Expected 8 active LoRA adapters (skipping pooler.dense), got {n_rep}"
    assert all("pooler" not in n for n, p in m.named_parameters() if p.requires_grad)

    lora_p = collect_lora_parameters(m)
    init_p = [p.detach().clone() for p in lora_p]
    opt = torch.optim.AdamW(lora_p, lr=1e-2)
    ids_w = torch.randint(1, 30, (8, 10))
    ids_l = torch.randint(1, 30, (8, 10))
    with torch.no_grad():
        ref_w = F.log_softmax(m(ids_w), dim=-1).mean(dim=(1, 2))
        ref_l = F.log_softmax(m(ids_l), dim=-1).mean(dim=(1, 2))

    l0 = None
    for _ in range(5):
        opt.zero_grad()
        pw = F.log_softmax(m(ids_w), dim=-1).mean(dim=(1, 2))
        pl = F.log_softmax(m(ids_l), dim=-1).mean(dim=(1, 2))
        loss_d, _ = dpo_preference_loss(pw, pl, ref_w, ref_l, beta=0.5)
        loss_d = loss_d + 1e-4 * compute_lora_prior_loss(m, 1.0)
        if l0 is None:
            l0 = float(loss_d.item())
        loss_d.backward()
        opt.step()

    assert float(loss_d.item()) < l0
    for p, p0 in zip(lora_p, init_p):
        assert float((p - p0).abs().max().item()) > 1e-5, "A LoRA A/B parameter did not update!"

    head = LowRankMVNDensityHead(32, rank=2)
    jl = LoRASubspaceLaplaceHead(head, lora_subspace_dim=8)
    z_jac = jl.compute_sketched_lora_jacobian(lambda: head(m(ids_w)[:, :4, :])[0], lora_p)
    assert torch.isfinite(z_jac).all() and float(z_jac.norm().item()) > 1e-3


def test_biophysics_keys_match_gpu_exp2_contract() -> None:
    """Regression guard for scripts/25 out-of-loop biophysics key names."""
    bp = compute_sequence_liabilities_and_biophysics(
        "EVQLVESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCAKDRGYSSSWYFDYWGQGTLVTVSS",
        "DIQMTQSPSSLSASVGDRVTITCRASQSISSYLNWYQQKPGKAPKLLIYAASSLQSGVPSRFSGSGSGTDFTLTISSLQPEDFATYYCQQSYSTPLTFGGGTKVEIK",
    )
    for k in ("liability_total_burden", "seq_gravy_hydrophobicity", "seq_net_charge_ph74"):
        assert k in bp and isinstance(bp[k], float)
    assert bp["liability_total_burden"] > 0.0
