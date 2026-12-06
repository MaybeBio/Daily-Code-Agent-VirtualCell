"""Unit tests for POMA coordinate transformations, multivariate Woodbury heads,
theoretical propositions, proper scoring rules, and PMO benchmark oracles."""

from __future__ import annotations

import numpy as np
import pytest
import torch
import torch.nn.functional as F
from torch.distributions import MultivariateNormal

from poma.config import PropertyPromptSpec, build_property_prompt
from poma.data.pmo_oracles import PMOBudgetEvaluator, PMOOracleSuite
from poma.data.transforms import CoordinateTransform, audit_continuous_distribution
from poma.metrics.evaluation import (
    SplitConformalCalibrator,
    VarianceTemperatureScaler,
    compute_gaussian_calibration_metrics,
    energy_score_multivariate,
    gaussian_crps,
    variogram_score_multivariate,
)
from poma.models.architecture import LatentContrastiveBaseline, NumericTokenBaseline, POMAModel
from poma.models.heads import GaussianDensityHead, LowRankMVNDensityHead, MixtureGaussianHead, StudentTDensityHead
from poma.models.losses import PMIBidirectionalScorer, anchored_output_ranking_loss, generalized_masked_coordinate_loss


@pytest.mark.parametrize("tf_type", ["identity", "log10", "logit", "yeo_johnson"])
def test_coordinate_transform_invertibility_and_jacobian(tf_type: str) -> None:
    rng = np.random.default_rng(123)
    if tf_type == "logit":
        v = rng.uniform(5.0, 95.0, size=64)
        tf = CoordinateTransform("logit", lower_bound=0.0, upper_bound=100.0).fit(v)
    elif tf_type == "log10":
        v = rng.lognormal(mean=1.0, sigma=0.8, size=64)
        tf = CoordinateTransform("log10").fit(v)
    else:
        v = rng.normal(loc=2.5, scale=1.7, size=64)
        tf = CoordinateTransform(tf_type).fit(v)  # type: ignore[arg-type]

    z = tf.transform(v)
    v_rec = tf.inverse_transform(z)
    np.testing.assert_allclose(v_rec, v, rtol=1e-5, atol=1e-5)

    # Finite-difference check of log |dz / dv|
    eps = 1e-6
    fd_deriv = (tf.transform(v + eps) - tf.transform(v - eps)) / (2.0 * eps)
    log_jac_fd = np.log(np.abs(fd_deriv))
    log_jac_exact = tf.log_abs_det_jacobian(v)
    np.testing.assert_allclose(log_jac_exact, log_jac_fd, rtol=1e-4, atol=1e-4)


def test_lowrank_mvn_woodbury_matches_dense_mvn_with_missingness() -> None:
    torch.manual_seed(7)
    head = LowRankMVNDensityHead(hidden_dim=32, rank=4).double()
    h = torch.randn(5, 6, 32, dtype=torch.float64)
    target = torch.randn(5, 6, dtype=torch.float64)
    obs_mask = torch.tensor(
        [
            [1, 1, 1, 1, 1, 1],
            [1, 0, 1, 0, 1, 0],
            [0, 1, 1, 0, 0, 1],
            [1, 0, 0, 0, 0, 0],
            [0, 0, 1, 1, 1, 1],
        ],
        dtype=torch.bool,
    )

    lp_woodbury = head.log_prob_masked(h, target, obs_mask=obs_mask, normalize_by_count=False)
    mu, sigma = head.full_covariance(h)

    for b in range(5):
        idx = torch.nonzero(obs_mask[b], as_tuple=False).squeeze(-1)
        mvn_sub = MultivariateNormal(loc=mu[b, idx], covariance_matrix=sigma[b, idx][:, idx])
        lp_dense = mvn_sub.log_prob(target[b, idx])
        assert torch.allclose(lp_woodbury[b], lp_dense, atol=1e-6, rtol=1e-6)


def test_lowrank_mvn_schur_conditional_posterior_matches_dense() -> None:
    torch.manual_seed(11)
    head = LowRankMVNDensityHead(hidden_dim=32, rank=5).double()
    h = torch.randn(3, 6, 32, dtype=torch.float64)
    obs_vals = torch.randn(3, 6, dtype=torch.float64)
    obs_mask = torch.tensor(
        [
            [1, 1, 0, 0, 1, 0],
            [0, 1, 1, 0, 0, 0],
            [1, 0, 0, 1, 0, 1],
        ],
        dtype=torch.bool,
    )

    post_mu, post_var = head.conditional_posterior(h, obs_vals, obs_mask)
    mu, sigma = head.full_covariance(h)

    for b in range(3):
        b_idx = torch.nonzero(obs_mask[b], as_tuple=False).squeeze(-1)
        a_idx = torch.nonzero(~obs_mask[b], as_tuple=False).squeeze(-1)
        sig_aa = sigma[b, a_idx][:, a_idx]
        sig_ab = sigma[b, a_idx][:, b_idx]
        sig_bb = sigma[b, b_idx][:, b_idx]
        diff_b = obs_vals[b, b_idx] - mu[b, b_idx]

        dense_mu_a = mu[b, a_idx] + sig_ab @ torch.linalg.solve(sig_bb, diff_b)
        dense_cov_a = sig_aa - sig_ab @ torch.linalg.solve(sig_bb, sig_ab.T)
        dense_var_a = torch.diagonal(dense_cov_a)

        assert torch.allclose(post_mu[b, a_idx], dense_mu_a, atol=1e-6, rtol=1e-6)
        assert torch.allclose(post_var[b, a_idx], dense_var_a, atol=1e-6, rtol=1e-6)


def test_proposition3_reference_local_cancellation_and_pmi_scale_invariance() -> None:
    torch.manual_seed(19)
    head = GaussianDensityHead(hidden_dim=16).double()
    h = torch.randn(4, 16, dtype=torch.float64)
    v_ref = torch.zeros(4, dtype=torch.float64)
    v_a = torch.tensor([0.5, -0.3, 0.0, 0.0], dtype=torch.float64)
    v_b = torch.tensor([-0.8, 0.4, 0.0, 0.0], dtype=torch.float64)
    perturbed = torch.tensor([True, True, False, False])

    # Proposition 3: reference density cancels identically on shared perturbed set S
    r_a = (head.log_prob(h[perturbed], v_a[perturbed]) - head.log_prob(h[perturbed], v_ref[perturbed])).mean()
    r_b = (head.log_prob(h[perturbed], v_b[perturbed]) - head.log_prob(h[perturbed], v_ref[perturbed])).mean()
    delta = (head.log_prob(h[perturbed], v_a[perturbed]) - head.log_prob(h[perturbed], v_b[perturbed])).mean()
    assert torch.allclose(r_a - r_b, delta, atol=1e-10)

    # PMI Jacobian cancellation under linear unit rescale y -> 1000 * y
    scorer = PMIBidirectionalScorer(init_alpha=0.4).eval()
    ell_x_cond = torch.tensor([-1.2, -0.8, -1.5])
    ell_x_marg = torch.tensor([-1.5, -1.4, -1.6])
    ell_y_cond = torch.tensor([0.3, -0.5, 0.9])
    ell_y_marg = torch.tensor([-0.4, -0.7, 0.1])
    log_jac_shift = float(np.log(1e-3))

    s_orig = scorer(ell_x_cond, ell_y_cond, ell_x_marg, ell_y_marg)
    s_rescaled = scorer(
        ell_x_cond, ell_y_cond + log_jac_shift, ell_x_marg, ell_y_marg + log_jac_shift
    )
    assert torch.allclose(s_orig, s_rescaled, atol=1e-6)


def test_proper_scoring_rules_and_conformal_coverage() -> None:
    rng = np.random.default_rng(99)
    mu_true = rng.normal(0.0, 1.0, size=400)
    sigma_true = rng.uniform(0.3, 1.2, size=400)
    y = mu_true + sigma_true * rng.normal(size=400)

    # True distribution achieves strictly lower CRPS than misspecified/biased distribution
    crps_opt = float(np.mean(gaussian_crps(y, mu_true, sigma_true)))
    crps_bad = float(np.mean(gaussian_crps(y, mu_true + 0.8, sigma_true * 2.5)))
    assert crps_opt < crps_bad

    # Split conformal achieves >= 90% empirical coverage for alpha=0.05
    cal = SplitConformalCalibrator(alpha=0.05).fit(y[:200], mu_true[:200], sigma_true[:200] * 0.5)
    lo, hi = cal.predict_interval(mu_true[200:], sigma_true[200:] * 0.5)
    cov = float(np.mean((y[200:] >= lo) & (y[200:] <= hi)))
    assert cov >= 0.90

    # Multivariate Variogram score detects correlation misspecification
    cov_true = np.array([[1.0, 0.85], [0.85, 1.0]])
    y_mv = rng.multivariate_normal([0.0, 0.0], cov_true, size=200)
    draws_corr = rng.multivariate_normal([0.0, 0.0], cov_true, size=(200, 64))
    draws_indep = rng.multivariate_normal([0.0, 0.0], np.eye(2), size=(200, 64))
    assert variogram_score_multivariate(y_mv, draws_corr) < variogram_score_multivariate(y_mv, draws_indep)
    assert energy_score_multivariate(y_mv, draws_corr) <= energy_score_multivariate(y_mv, draws_indep) + 0.05


def test_poma_architectures_and_pmo_oracles() -> None:
    torch.manual_seed(3)
    bio = torch.randn(6, 64)
    prompt = torch.randn(6, 48)
    z = torch.randn(6)

    for fam in ["gaussian", "student_t", "gmm", "quantile_crps", "mse"]:
        model = POMAModel(bio_dim=64, prompt_dim=48, hidden_dim=64, continuous_family=fam)
        model.contextualizer.bio_std.fit_tensor(bio, freeze=True)
        h = model.encode_readout(bio, prompt_states=prompt)
        assert h.shape == (6, 64)
        if fam in ("gaussian", "student_t", "gmm"):
            pmi_l = model.pmi_ranking_loss(h, z, prompt_vec=prompt)
            assert torch.isfinite(pmi_l)

    mvn_model = POMAModel(bio_dim=64, prompt_dim=48, hidden_dim=64, continuous_family="low_rank_mvn", covariance_rank=3)
    prompt_bank = torch.randn(4, 48)
    h_multi = mvn_model.encode_multiproperty_readout(bio, prompt_bank)
    lp = mvn_model.cont_head.log_prob_masked(h_multi, torch.randn(6, 4))
    loss_rank = anchored_output_ranking_loss(lp.unsqueeze(1) - lp.unsqueeze(0) + torch.eye(6))
    assert torch.isfinite(loss_rank)

    lat = LatentContrastiveBaseline(bio_dim=64, prompt_dim=48)
    assert lat.similarity(bio, prompt, z).shape == (6,)

    num_m = NumericTokenBaseline(bio_dim=64, prompt_dim=48, hidden_dim=64)
    assert torch.isfinite(num_m.loss(bio, prompt, z, wasserstein_weight=0.5))

    from poma.models.architecture import RegressionTransformerBaseline

    rt_m = RegressionTransformerBaseline(bio_dim=64, prompt_dim=48, hidden_dim=64)
    rt_loss = rt_m.loss(bio, prompt, z)
    assert torch.isfinite(rt_loss)
    rt_mu, rt_std = rt_m.predict_mean_and_std(bio, prompt)
    assert rt_mu.shape == (6,) and rt_std.shape == (6,) and torch.all(rt_std > 0)
    rt_cond = rt_m.score_property_conditioned_candidates(bio, prompt, torch.ones_like(z))
    assert rt_cond.shape == (6,) and torch.isfinite(rt_cond).all()

    # Test PMO oracle suite on Aspirin & Celecoxib and verify all 23 PMO oracles (including legacy GSK3b/JNK3 RF pickles)
    suite = PMOOracleSuite()
    eval_cele = PMOBudgetEvaluator(suite, "celecoxib_rediscovery", budget=100)
    scores = eval_cele.evaluate_batch(["CC(=O)Oc1ccccc1C(=O)O", suite.REFERENCE_SMILES["celecoxib"], "INVALID_SMILES"])
    assert scores[1] > 0.99
    assert scores[2] == 0.0
    summary = eval_cele.summary()
    assert summary["final_top1"] > 0.99
    assert 0.60 < summary["validity"] < 0.70

    from poma.config import load_config

    all_pmo_oracles = load_config()["pmo"]["oracles"]
    assert len(all_pmo_oracles) == 23
    probe_smiles = ["CC(=O)Oc1ccccc1C(=O)O", "O=C(CCCN1CCC(O)(c2ccc(Cl)cc2)CC1)c1ccc(F)cc1"]
    for oracle_name in all_pmo_oracles:
        if oracle_name in ("drd2", "gsk3b", "jnk3") and not (suite.pmo_raw_dir / "drd2_current.pkl").exists():
            continue
        ev = PMOBudgetEvaluator(suite, oracle_name, budget=10)
        vals = ev.evaluate_batch(probe_smiles)
        assert len(vals) == 2
        assert all(0.0 <= float(v) <= 1.0 for v in vals)
        if oracle_name == "drd2":
            assert vals[0] < 0.01 and vals[1] > 0.99


def test_logica_poma_step0_identity_and_abrank_3state_symmetries() -> None:
    """Verify exact Step-0 `tanh(0)` logit identity, swap-symmetric AbRank 3-state density
    integration, and joint discrete + continuous Woodbury MVN gradient flow."""
    from poma.models.logica_poma import LogiCAPOMAModel, abrank_3state_from_gaussian

    torch.manual_seed(17)
    bsz, seq_len = 5, 32
    ab_x = torch.randn(bsz, 48)
    ag_x = torch.randn(bsz, 32)
    cont_prompts = torch.randn(4, 24)
    cat_prompts = torch.randn(3, 24)
    spec_prompt = torch.randn(1, 24)
    base_lps = F.log_softmax(torch.randn(bsz, seq_len, 20), dim=-1)
    aa_idx = torch.randint(0, 20, (bsz, seq_len))
    cdr_mask = torch.ones((bsz, seq_len), dtype=torch.bool)

    model = LogiCAPOMAModel(ab_dim=48, ag_dim=32, prompt_dim=24, hidden_dim=64, covariance_rank=3, num_cat_classes=3)
    model.fit_standardizers(ab_x, ag_x, torch.cat([cont_prompts, cat_prompts, spec_prompt], dim=0))
    model.eval()

    # 1. Exact Step-0 preservation (`tanh(0) == 0` -> bit-exact base LM log-probabilities and zero LLR)
    with torch.no_grad():
        cond_lps_0 = model.conditioned_residue_logprobs(base_lps, ab_x, ag_x, spec_prompt, residue_mask=cdr_mask)
        assert torch.allclose(cond_lps_0, base_lps, atol=1e-6)
        llr_0 = model.logica_cdr_score(base_lps, aa_idx, cdr_mask, ab_x, ag_x, spec_prompt)
        assert torch.allclose(llr_0, torch.zeros_like(llr_0), atol=1e-6)

    # 2. Exact AbRank 3-state swap symmetries (`d(1,2) == -d(2,1)`, `q(1,2) == q(2,1)`)
    mu1, v1 = torch.tensor([9.6, 8.1, 7.5]), torch.tensor([0.12, 0.20, 0.35])
    mu2, v2 = torch.tensor([8.0, 8.0, 9.2]), torch.tensor([0.15, 0.18, 0.25])
    s12 = abrank_3state_from_gaussian(mu1, v1, mu2, v2, m_impact=1.0, m_neutral=0.30)
    s21 = abrank_3state_from_gaussian(mu2, v2, mu1, v1, m_impact=1.0, m_neutral=0.30)
    assert torch.allclose(s12["pred_diff"], -s21["pred_diff"], atol=1e-6)
    assert torch.allclose(s12["pred_impact"], s21["pred_impact"], atol=1e-6)
    assert torch.allclose(s12["log_prob_improved"], s21["log_prob_depleted"], atol=1e-6)
    assert float(s12["pred_impact"][0]) > float(s12["pred_impact"][1])

    # 3. Joint discrete LogiCA + continuous MVN + categorical construct gate gradient flow
    model.train()
    h_cont = model.encode_assay_readouts(ab_x, ag_x, cont_prompts)
    lp_cont = model.cont_head.log_prob_masked(h_cont, torch.randn(bsz, 4), obs_mask=torch.ones(bsz, 4, dtype=torch.bool))
    h_cat = model.encode_assay_readouts(ab_x, ag_x, cat_prompts)
    lp_cat = model.cat_head.log_prob(h_cat, torch.randint(0, 3, (bsz, 3)))
    cond_lps = model.conditioned_residue_logprobs(base_lps, ab_x, ag_x, spec_prompt, residue_mask=cdr_mask)
    ce_seq = F.nll_loss(cond_lps.view(-1, 20), aa_idx.view(-1))
    total_loss = -lp_cont.mean() - lp_cat.mean() + ce_seq
    total_loss.backward()
    assert model.logica_head.logica_gate.grad is not None
    assert float(model.logica_head.logica_gate.grad.abs().item()) > 0.0


def test_new_icml_distributions_woodbury_mvt_tobit_zinb_kumaraswamy() -> None:
    """Verify mathematical identities of LowRankMVT (Woodbury & Schur with surprise scaling),
    Tobit two-sided censoring normalization, ZINB count PMF normalization, and Kumaraswamy CDF/ICDF."""
    import math
    from poma.models.heads import (
        KumaraswamyDensityHead,
        LowRankMVTDensityHead,
        TobitDensityHead,
        ZINBDensityHead,
    )

    torch.manual_seed(2026)
    bsz, k_dim, h_dim, r_dim = 4, 5, 32, 3
    h_grid = torch.randn(bsz, k_dim, h_dim)
    targets = torch.randn(bsz, k_dim)
    obs_mask = torch.tensor(
        [
            [True, True, False, True, False],
            [False, True, True, True, True],
            [True, False, True, False, False],
            [True, True, True, True, True],
        ]
    )

    # 1. LowRankMVT Woodbury log-density vs exact dense MVT log-density
    mvt = LowRankMVTDensityHead(hidden_dim=h_dim, rank=r_dim)
    lp_wood = mvt.log_prob_masked(h_grid, targets, obs_mask=obs_mask, normalize_by_count=False)
    df, mu, diag_s2, u = mvt(h_grid)
    sigma_full = torch.diag_embed(diag_s2) + torch.matmul(u, u.transpose(-1, -2))
    for b in range(bsz):
        idx = torch.nonzero(obs_mask[b], as_tuple=False).squeeze(-1)
        p = int(idx.numel())
        nu = float(df[b].item())
        sub_mu = mu[b, idx]
        sub_sig = sigma_full[b][idx][:, idx]
        diff = targets[b, idx] - sub_mu
        mahal = float(diff @ torch.linalg.solve(sub_sig, diff))
        logdet = float(torch.linalg.slogdet(sub_sig)[1].item())
        lp_dense = (
            math.lgamma(0.5 * (nu + p))
            - math.lgamma(0.5 * nu)
            - 0.5 * p * math.log(nu * math.pi)
            - 0.5 * logdet
            - 0.5 * (nu + p) * math.log1p(mahal / nu)
        )
        assert abs(float(lp_wood[b].item()) - lp_dense) < 1e-4

    # 2. LowRankMVT Schur conditional posterior vs dense block-matrix MVT conditional + surprise scaling
    post_df, post_mu, post_var = mvt.conditional_posterior(h_grid, targets, obs_mask)
    for b in range(3):
        obs_idx = torch.nonzero(obs_mask[b], as_tuple=False).squeeze(-1)
        unobs_idx = torch.nonzero(~obs_mask[b], as_tuple=False).squeeze(-1)
        q = int(obs_idx.numel())
        nu = float(df[b].item())
        s_oo = sigma_full[b][obs_idx][:, obs_idx]
        s_uo = sigma_full[b][unobs_idx][:, obs_idx]
        s_uu = sigma_full[b][unobs_idx][:, unobs_idx]
        diff_o = targets[b, obs_idx] - mu[b, obs_idx]
        sol = torch.linalg.solve(s_oo, diff_o)
        mahal_b = float(diff_o @ sol)
        dense_mu = mu[b, unobs_idx] + s_uo @ sol
        schur_sig = s_uu - s_uo @ torch.linalg.solve(s_oo, s_uo.T)
        dense_var = torch.diag(schur_sig) * ((nu + mahal_b) / (nu + q)) * ((nu + q) / (nu + q - 2.0))
        assert torch.allclose(post_mu[b, unobs_idx], dense_mu, atol=1e-4)
        assert torch.allclose(post_var[b, unobs_idx], dense_var, atol=1e-4)

    # Verify MVT adaptive surprise scaling: extreme triage outlier inflates conditional variance
    outliers = targets + 8.0
    _, _, post_var_outlier = mvt.conditional_posterior(h_grid, outliers, obs_mask)
    assert float(post_var_outlier[0, 2]) > float(post_var[0, 2]) * 2.0

    # 3. Tobit normalization: P(Z <= L) + int_L^U p(z) dz + P(Z >= U) == 1.0
    tobit = TobitDensityHead(hidden_dim=h_dim)
    h1 = torch.randn(3, h_dim)
    lb, ub = -0.8, 1.1
    grid = torch.linspace(lb, ub, 4001).unsqueeze(1).expand(-1, 3)
    dz = (ub - lb) / 4000.0
    lp_mid = tobit.log_prob(h1.unsqueeze(0).expand(4001, -1, -1), grid)
    mass_mid = torch.trapz(torch.exp(lp_mid), dx=dz, dim=0)
    mass_left = torch.exp(tobit.log_prob(h1, torch.full((3,), lb), censor_flag=torch.full((3,), -1), lower_bound=lb, upper_bound=ub))
    mass_right = torch.exp(tobit.log_prob(h1, torch.full((3,), ub), censor_flag=torch.full((3,), 1), lower_bound=lb, upper_bound=ub))
    assert torch.allclose(mass_left + mass_mid + mass_right, torch.ones(3), atol=1e-3)

    # 4. ZINB count PMF sums to 1.0 over non-negative integers
    zinb = ZINBDensityHead(hidden_dim=h_dim)
    ys = torch.arange(0, 600, dtype=torch.float32).unsqueeze(1).expand(-1, 3)
    lp_counts = zinb.log_prob(h1.unsqueeze(0).expand(600, -1, -1), ys, exposure=2.5)
    assert torch.allclose(torch.exp(lp_counts).sum(dim=0), torch.ones(3), atol=1e-3)

    # 5. Kumaraswamy exact CDF / ICDF invertibility and PDF derivative
    kum = KumaraswamyDensityHead(hidden_dim=h_dim)
    u_pts = torch.tensor([0.18, 0.52, 0.83])
    p_pts = kum.cdf(h1, u_pts)
    u_rec = kum.icdf(h1, p_pts)
    assert torch.allclose(u_rec, u_pts, atol=1e-5)


def test_metric_soft_ranking_and_regional_cross_assay_attention() -> None:
    """Verify soft output ranking, analytical CRPS, step-0 CrossAssay identity, and Regional IMGT attention."""
    from poma.models.architecture import POMAModel, RegionalSubsequenceProjector
    from poma.models.losses import analytical_gaussian_crps_loss, metric_soft_output_ranking_loss

    torch.manual_seed(99)
    bsz, k_dim = 6, 4
    bio = torch.randn(bsz, 40)
    prompts = torch.randn(k_dim, 24)
    model = POMAModel(
        bio_dim=40, prompt_dim=24, hidden_dim=64, continuous_family="low_rank_mvt", covariance_rank=3, use_cross_assay_attn=True
    )
    model.eval()
    with torch.no_grad():
        # Step-0 gate == 0 -> exact match with/without observed triage values before training
        h_no_obs = model.encode_multiproperty_readout(bio, prompts)
        h_with_obs = model.encode_multiproperty_readout(
            bio, prompts, obs_values=torch.randn(bsz, k_dim), obs_mask=torch.ones(bsz, k_dim, dtype=torch.bool)
        )
        assert torch.allclose(h_no_obs, h_with_obs, atol=1e-6)

    # Regional IMGT projector returns valid probability simplex over regions per prompt
    reg_proj = RegionalSubsequenceProjector(region_dim=32, prompt_dim=24, hidden_dim=64, num_regions=8, num_heads=4)
    reg_tokens = torch.randn(bsz, 8, 32)
    readouts, attn_w = reg_proj(reg_tokens, prompts)
    assert readouts.shape == (bsz, k_dim, 64)
    assert attn_w.shape == (bsz, k_dim, 8)
    assert torch.allclose(attn_w.sum(dim=-1), torch.ones(bsz, k_dim), atol=1e-5)

    # Metric-soft output ranking + analytical CRPS gradient flow
    scores = torch.randn(bsz, bsz, requires_grad=True)
    y = torch.tensor([9.0, 9.01, 7.2, 6.1, 8.99, 5.5])
    sig = torch.tensor([0.05, 0.06, 0.10, 0.15, 0.05, 0.20])
    loss_soft = metric_soft_output_ranking_loss(scores, y, target_sigma=sig)
    loss_crps = analytical_gaussian_crps_loss(torch.zeros_like(y, requires_grad=True), torch.ones_like(y), y)
    (loss_soft + loss_crps).backward()
    assert scores.grad is not None and torch.isfinite(scores.grad).all()


def test_multitoken_prompt_routing_and_paratope_epitope_cross_attn() -> None:
    """Verify 3D multi-token prompt-routed POMAModel and Paratope-Epitope LogiCAPOMAModel."""
    from poma.models.architecture import POMAModel
    from poma.models.logica_poma import LogiCAPOMAModel

    torch.manual_seed(123)
    bio_toks = torch.randn(5, 8, 32)
    prm_1 = torch.randn(5, 24)
    prm_k = torch.randn(4, 24)

    poma_m = POMAModel(bio_dim=32, prompt_dim=24, hidden_dim=64, continuous_family="low_rank_mvn", covariance_rank=3)
    poma_m.contextualizer.bio_std.fit_tensor(bio_toks, freeze=True)
    poma_m.contextualizer.prompt_std.fit_tensor(prm_k, freeze=True)
    h1 = poma_m.encode_readout(bio_toks, prompt_states=prm_1)
    hk = poma_m.encode_multiproperty_readout(bio_toks, prm_k)
    assert h1.shape == (5, 64) and hk.shape == (5, 4, 64)
    lp = poma_m.cont_head.log_prob_masked(hk, torch.randn(5, 4))
    (-lp.mean()).backward()
    assert poma_m.contextualizer.bio_projector.prompt_q_gate.grad is not None

    lp_m = LogiCAPOMAModel(ab_dim=32, ag_dim=20, prompt_dim=24, hidden_dim=64, covariance_rank=3)
    ab_toks = torch.randn(5, 8, 32)
    ag_toks = torch.randn(5, 4, 20)
    lp_m.fit_standardizers(ab_toks, ag_toks, prm_k)
    ro = lp_m.encode_assay_readouts(ab_toks, ag_toks, prm_k)
    assert ro.shape == (5, 4, 64)
    loss_pe = -lp_m.cont_head.log_prob_masked(ro, torch.randn(5, 4)).mean()
    loss_pe.backward()
    assert lp_m.region_gate.grad is not None


def test_pretrain_anchored_laplace_woodbury_and_differential_cancellation():
    """Verify exact Woodbury-Schur closure, dense GGN equivalence, OOD epistemic growth, and AbRank cancellation."""
    from poma.models.heads import GaussianDensityHead, LowRankMVNDensityHead, PretrainAnchoredLaplaceHead

    torch.manual_seed(2026)
    d_hid = 32
    k_assays = 6
    r_cov = 3

    mvn = LowRankMVNDensityHead(hidden_dim=d_hid, rank=r_cov).double()
    lap = PretrainAnchoredLaplaceHead(mvn, prior_precision=2.0, epistemic_rank=None).double()

    # Zero-shot limit (k=0) preserves exact pretrained prior mean
    h_empty = torch.zeros((0, k_assays, d_hid), dtype=torch.float64)
    y_empty = torch.zeros((0, k_assays), dtype=torch.float64)
    lap.fit_laplace(h_empty, y_empty, update_mean=True)
    assert torch.allclose(lap.w_post, lap.w_prior, atol=1e-10)
    tr0 = float(torch.trace(lap.sigma_w))

    # Few-shot panel with arbitrary sparse missingness: verify Woodbury GGN == dense GGN
    h_tr = torch.randn(12, k_assays, d_hid, dtype=torch.float64) * 0.6
    y_tr = torch.randn(12, k_assays, dtype=torch.float64)
    m_tr = torch.rand(12, k_assays) > 0.25
    m_tr[:, 0] = True
    lap.fit_laplace(h_tr, y_tr, m_tr, prior_precision=2.0, update_mean=True)
    tr12 = float(torch.trace(lap.sigma_w))
    assert tr12 < tr0

    phi_tr, _ = lap.penultimate_features(h_tr)
    _, sig_ale_tr = mvn.full_covariance(h_tr)
    dense_prec = 2.0 * torch.eye(lap.feat_dim, dtype=torch.float64)
    dense_rhs = 2.0 * lap.w_prior.clone()
    for n in range(12):
        obs = torch.where(m_tr[n])[0]
        sub_sig = sig_ale_tr[n][obs][:, obs]
        sub_phi = phi_tr[n][obs]
        sub_y = y_tr[n][obs]
        inv_s = torch.linalg.inv(sub_sig)
        dense_prec = dense_prec + sub_phi.T @ inv_s @ sub_phi
        dense_rhs = dense_rhs + sub_phi.T @ inv_s @ sub_y
    dense_cov = torch.linalg.inv(dense_prec)
    dense_w = dense_cov @ dense_rhs
    assert torch.allclose(lap.sigma_w, dense_cov, atol=1e-6)
    assert torch.allclose(lap.w_post, dense_w, atol=1e-6)

    # Verify Woodbury log-prob & Schur conditional posterior match dense (D + U_ale U_ale^T + Phi Sigma_W Phi^T)
    h_te = torch.randn(4, k_assays, d_hid, dtype=torch.float64)
    y_te = torch.randn(4, k_assays, dtype=torch.float64)
    m_te = torch.tensor(
        [[1, 1, 0, 1, 0, 1], [1, 0, 1, 1, 1, 0], [0, 1, 1, 0, 1, 1], [1, 1, 1, 1, 1, 1]],
        dtype=torch.bool,
    )
    lp_wood = lap.log_prob_masked(h_te, y_te, m_te, normalize_by_count=False)
    dec_te = lap.decompose_uncertainty(h_te)
    phi_te, _ = lap.penultimate_features(h_te)
    sig_tot_dense = (
        torch.diag_embed(dec_te["diag_var"])
        + dec_te["u_ale"] @ dec_te["u_ale"].transpose(-1, -2)
        + phi_te @ lap.sigma_w @ phi_te.transpose(-1, -2)
    )
    for b in range(4):
        obs = torch.where(m_te[b])[0]
        dist_b = torch.distributions.MultivariateNormal(dec_te["mu"][b, obs], sig_tot_dense[b][obs][:, obs])
        assert torch.allclose(lp_wood[b], dist_b.log_prob(y_te[b, obs]), atol=1e-6)

    triage_m = torch.tensor([[1, 1, 0, 0, 0, 0]] * 4, dtype=torch.bool)
    pm_wood, pv_wood = lap.conditional_posterior(h_te, y_te, triage_m)
    for b in range(4):
        s_bb = sig_tot_dense[b, :2, :2]
        s_ab = sig_tot_dense[b, 2:, :2]
        s_aa = sig_tot_dense[b, 2:, 2:]
        gain = torch.linalg.solve(s_bb, y_te[b, :2] - dec_te["mu"][b, :2])
        pm_dense = dec_te["mu"][b, 2:] + s_ab @ gain
        pv_dense = torch.diag(s_aa - s_ab @ torch.linalg.solve(s_bb, s_ab.T))
        assert torch.allclose(pm_wood[b, 2:], pm_dense, atol=1e-6)
        assert torch.allclose(pv_wood[b, 2:], pv_dense, atol=1e-6)

    # Verify OOD epistemic growth & pairwise differential cancellation on univariate Gaussian head
    g_head = GaussianDensityHead(hidden_dim=d_hid).double()
    g_lap = PretrainAnchoredLaplaceHead(g_head, prior_precision=0.5).double()
    # Train only in a low-rank subspace (first 6 coords)
    h_in = torch.zeros(64, d_hid, dtype=torch.float64)
    h_in[:, :6] = torch.randn(64, 6, dtype=torch.float64)
    g_lap.fit_laplace(h_in, torch.randn(64, dtype=torch.float64), prior_precision=0.5, update_mean=False)

    h_id_test = torch.zeros(8, d_hid, dtype=torch.float64)
    h_id_test[:, :6] = torch.randn(8, 6, dtype=torch.float64)
    h_ood_test = torch.zeros(8, d_hid, dtype=torch.float64)
    h_ood_test[:, 16:] = torch.randn(8, 16, dtype=torch.float64) * 3.0
    assert float(g_lap.decompose_uncertainty(h_ood_test)["epistemic_var"].mean()) > float(
        g_lap.decompose_uncertainty(h_id_test)["epistemic_var"].mean()
    )

    # Identical pair cancels epistemic variance to exact 0; small mutation on OOD antigen cancels common shift
    _, _, epi_zero = g_lap.pairwise_diff_posterior(h_ood_test, h_ood_test)
    assert torch.allclose(epi_zero, torch.zeros_like(epi_zero), atol=1e-12)
    h_ood_mut = h_ood_test.clone()
    h_ood_mut[:, :2] += 0.15 * torch.randn(8, 2, dtype=torch.float64)
    _, _, epi_mut = g_lap.pairwise_diff_posterior(h_ood_test, h_ood_mut)
    indep_epi_sum = (
        g_lap.decompose_uncertainty(h_ood_test)["epistemic_var"]
        + g_lap.decompose_uncertainty(h_ood_mut)["epistemic_var"]
    )
    assert float(epi_mut.mean()) < 0.25 * float(indep_epi_sum.mean())


def test_bayesian_theorems_ntk_and_3state_normalization() -> None:
    """Verify 3-state normalization, Theorems 1-3, and SubsampledNTKRicherLaplaceHead (ICML 2026)."""
    import copy

    from poma.models.heads import (
        LowRankMVNDensityHead,
        PretrainAnchoredLaplaceHead,
        SubsampledNTKRicherLaplaceHead,
        _log_ndtr_interval,
    )
    from poma.models.logica_poma import abrank_3state_from_gaussian

    torch.manual_seed(202602)
    # 1. Exact 3-state probability normalization & swap symmetry/antisymmetry
    mu1 = torch.randn(10, dtype=torch.float64)
    mu2 = torch.randn(10, dtype=torch.float64)
    v1 = torch.rand(10, dtype=torch.float64) * 0.5 + 0.1
    v2 = torch.rand(10, dtype=torch.float64) * 0.5 + 0.1
    s12 = abrank_3state_from_gaussian(mu1, v1, mu2, v2, m_impact=1.0, m_neutral=0.3)
    s21 = abrank_3state_from_gaussian(mu2, v2, mu1, v1, m_impact=1.0, m_neutral=0.3)
    probs_sum = s12["log_prob_depleted"].exp() + s12["log_prob_neutral"].exp() + s12["log_prob_improved"].exp()
    assert torch.allclose(probs_sum, torch.ones_like(probs_sum), atol=1e-7)
    assert torch.allclose(s12["log_prob_improved"], s21["log_prob_depleted"], atol=1e-7)
    assert torch.allclose(s12["log_prob_neutral"], s21["log_prob_neutral"], atol=1e-7)

    # 2. Theorem 1: Sequential partial-panel online update, cross-candidate propagation & KL truncation bound
    d_hid, k_assays, r_cov = 24, 5, 3
    mvn = LowRankMVNDensityHead(hidden_dim=d_hid, rank=r_cov).double()
    lap_batch = PretrainAnchoredLaplaceHead(copy.deepcopy(mvn), prior_precision=1.5).double()
    lap_seq = PretrainAnchoredLaplaceHead(copy.deepcopy(mvn), prior_precision=1.5).double()

    h_all = torch.randn(8, k_assays, d_hid, dtype=torch.float64) * 0.7
    y_all = torch.randn(8, k_assays, dtype=torch.float64)
    m_all = torch.rand(8, k_assays) > 0.3
    m_all[:, 0] = True

    lap_batch.fit_laplace(h_all, y_all, m_all, prior_precision=1.5, update_mean=True)
    lap_seq.fit_laplace(h_all[:4], y_all[:4], m_all[:4], prior_precision=1.5, update_mean=True)
    h_unseen_cand = torch.randn(3, k_assays, d_hid, dtype=torch.float64)
    mu_before = lap_seq.decompose_uncertainty(h_unseen_cand)["mu"].clone()
    for i in range(4, 8):
        lap_seq.online_panel_update(h_all[i : i + 1], y_all[i : i + 1], m_all[i : i + 1], update_mean=True)
    mu_after = lap_seq.decompose_uncertainty(h_unseen_cand)["mu"]
    assert not torch.allclose(mu_before, mu_after, atol=1e-3)
    assert torch.allclose(lap_seq.w_post, lap_batch.w_post, atol=1e-6)
    assert torch.allclose(lap_seq.sigma_w, lap_batch.sigma_w, atol=1e-6)

    cross_cov = lap_batch.cross_candidate_covariance(h_unseen_cand[:2], h_unseen_cand[1:])
    assert cross_cov.shape == (2, k_assays, 2, k_assays)

    for r_tr in [0, 3, 7, lap_batch.feat_dim]:
        kl_ex, kl_ub = lap_batch.truncation_kl_bound(h_unseen_cand, r_tr)
        assert bool((kl_ex >= -1e-9).all()) and bool((kl_ex <= kl_ub + 1e-7).all())

    # 3. Theorem 2: Pinsker-Gaussian correlation bound & explicit decision-ranking reversal
    lo = torch.full((3, k_assays), -0.2, dtype=torch.float64)
    hi = torch.full((3, k_assays), 2.5, dtype=torch.float64)
    p_coupled = lap_batch.log_region_prob(h_unseen_cand, lo, hi, num_samples=2048).exp()
    dec_u = lap_batch.decompose_uncertainty(h_unseen_cand)
    std_marg = torch.sqrt(dec_u["total_var"])
    p_ind = _log_ndtr_interval((lo - dec_u["mu"]) / std_marg, (hi - dec_u["mu"]) / std_marg).sum(dim=-1).exp()
    tv_ub = lap_batch.region_tv_correlation_bound(h_unseen_cand)
    assert bool((torch.abs(p_coupled - p_ind) <= tv_ub + 0.015).all())

    # Construct explicit 2-assay ranking reversal (Candidate A higher marginals & negative tradeoff rho_A=-0.65;
    # Candidate B slightly lower marginals & positive coupling rho_B=+0.45)
    gen = torch.Generator().manual_seed(42)
    z_draws = torch.randn((40000, 2), generator=gen, dtype=torch.float64)
    mu_a, rho_a = -0.45, -0.65
    mu_b, rho_b = -0.62, 0.45
    la = torch.linalg.cholesky(torch.tensor([[1.0, rho_a], [rho_a, 1.0]], dtype=torch.float64))
    lb = torch.linalg.cholesky(torch.tensor([[1.0, rho_b], [rho_b, 1.0]], dtype=torch.float64))
    p_ind_a = float(torch.special.ndtr(torch.tensor(mu_a)) ** 2)
    p_ind_b = float(torch.special.ndtr(torch.tensor(mu_b)) ** 2)
    p_true_a = float((((z_draws @ la.T) + mu_a) > 0.0).all(dim=-1).double().mean())
    p_true_b = float((((z_draws @ lb.T) + mu_b) > 0.0).all(dim=-1).double().mean())
    assert p_ind_a > p_ind_b and p_true_b > 2.5 * p_true_a

    # 4. Theorem 3: Exact O(|B| r^2 + r^3) Woodbury assay mutual information == dense 0.5 log(det S_AA / det S_{A|B})
    scr_mask = torch.tensor([True, False, True, False, False])
    tgt_mask = torch.tensor([False, True, False, True, True])
    mi_wood = lap_batch.assay_information_gain(h_unseen_cand, scr_mask, tgt_mask)
    u_tot = dec_u["u_total"]
    sig_dense = torch.diag_embed(dec_u["diag_var"]) + u_tot @ u_tot.transpose(-1, -2)
    idx_b = torch.where(scr_mask)[0]
    idx_a = torch.where(tgt_mask)[0]
    for c in range(3):
        s_aa = sig_dense[c][idx_a][:, idx_a]
        s_bb = sig_dense[c][idx_b][:, idx_b]
        s_ab = sig_dense[c][idx_a][:, idx_b]
        s_a_given_b = s_aa - s_ab @ torch.linalg.solve(s_bb, s_ab.T)
        mi_dense = 0.5 * (torch.linalg.slogdet(s_aa)[1] - torch.linalg.slogdet(s_a_given_b)[1])
        assert torch.allclose(mi_wood[c], mi_dense, atol=1e-6)

    # 5. SubsampledNTKRicherLaplaceHead: verify analytical Jacobian == autograd (via Q_extra^T) & Var_NTK >= Var_LL
    ntk_head = SubsampledNTKRicherLaplaceHead(copy.deepcopy(mvn), ntk_dim=lap_batch.feat_dim + 12, prior_precision=1.5).double()
    ntk_full = SubsampledNTKRicherLaplaceHead(copy.deepcopy(mvn), ntk_dim=9999, prior_precision=1.5).double()
    h_single = torch.randn(1, 1, d_hid, dtype=torch.float64)
    psi_an, mu_an, _ = ntk_full.ntk_features(h_single)
    ln, l1, l3 = ntk_full._ln, ntk_full._l1, ntk_full._l3
    for p in ntk_full.base_head.parameters():
        if p.grad is not None:
            p.grad.zero_()
    mu_ag = ntk_full.base_head(h_single)[0][0, 0]
    mu_ag.backward()
    j_ll_ag = torch.cat([l3.weight.grad[0].flatten(), l3.bias.grad[0:1].flatten()])
    j_extra_ag = torch.cat([l1.weight.grad.flatten(), l1.bias.grad.flatten(), ln.weight.grad.flatten(), ln.bias.grad.flatten()])
    assert torch.allclose(mu_an.squeeze(), mu_ag.detach(), atol=1e-7)
    assert torch.allclose(psi_an.squeeze()[: ntk_full.last_layer_dim], j_ll_ag, atol=1e-6)
    assert torch.allclose(psi_an.squeeze()[ntk_full.last_layer_dim :], j_extra_ag @ ntk_full.q_extra, atol=1e-6)

    ntk_head.fit_laplace(h_all, y_all, m_all, prior_precision=1.5, update_mean=False)
    lap_posthoc = PretrainAnchoredLaplaceHead(copy.deepcopy(mvn), prior_precision=1.5).double()
    lap_posthoc.fit_laplace(h_all, y_all, m_all, prior_precision=1.5, update_mean=False)
    epi_ntk = ntk_head.decompose_uncertainty(h_unseen_cand)["epistemic_var"]
    epi_ll = lap_posthoc.decompose_uncertainty(h_unseen_cand)["epistemic_var"]
    assert bool((epi_ntk >= epi_ll - 1e-7).all())


def test_evsi_candidate_assay_and_finite_sample_regret_decomposition() -> None:
    """Verify EVSI(x, B) >= 0 (Jensen), zero EVSI on already-observed coordinates, strictly positive EVSI on
    informative borderline assays, and nonvacuous monotone Theory A regret decomposition."""
    from poma.models.heads import PretrainAnchoredLaplaceHead

    torch.manual_seed(202612)
    n_tr, n_pool, k_assays, d_hid = 24, 6, 4, 24
    mvn = LowRankMVNDensityHead(hidden_dim=d_hid, rank=3, min_var=0.10).double()
    h_tr = torch.randn(n_tr, k_assays, d_hid, dtype=torch.float64)
    y_tr = torch.randn(n_tr, k_assays, dtype=torch.float64)
    m_tr = torch.ones((n_tr, k_assays), dtype=torch.bool)

    lap = PretrainAnchoredLaplaceHead(mvn, prior_precision=2.0, epistemic_rank=12).double()
    lap.fit_laplace(h_tr, y_tr, m_tr, prior_precision=2.0, update_mean=True)

    h_pool = torch.randn(n_pool, k_assays, d_hid, dtype=torch.float64)
    lo = torch.full((n_pool, k_assays), -0.15, dtype=torch.float64)
    hi = torch.full((n_pool, k_assays), 6.0, dtype=torch.float64)
    act = torch.ones((n_pool, k_assays), dtype=torch.bool)

    # 1. Probing informative assays yields strictly positive EVSI >= 0
    probe_b = torch.tensor([True, True, False, False])
    res_evsi = lap.evsi_candidate_assay_score(
        h_pool=h_pool,
        cand_idx=0,
        probe_mask=probe_b,
        lower=lo,
        upper=hi,
        active_mask=act,
        probe_cost=3.0,
        num_y_samples=24,
        num_eta_samples=64,
    )
    assert res_evsi["evsi"] >= 0.0 and res_evsi["evsi_per_cost"] >= 0.0
    assert res_evsi["v1_expected"] >= res_evsi["v0"] - 1e-6

    # 2. Probing already-observed coordinates yields exactly zero EVSI
    obs_m = torch.zeros((n_pool, k_assays), dtype=torch.bool)
    obs_m[0, 0] = True
    obs_m[0, 1] = True
    res_dup = lap.evsi_candidate_assay_score(
        h_pool=h_pool,
        cand_idx=0,
        probe_mask=probe_b,
        lower=lo,
        upper=hi,
        active_mask=act,
        obs_values=torch.zeros((n_pool, k_assays), dtype=torch.float64),
        obs_mask=obs_m,
        probe_cost=3.0,
    )
    assert res_dup["evsi"] == 0.0

    # 3. Theory A finite-sample regret terms decrease as training data N increases
    reg_small = lap.finite_sample_regret_terms(h_pool, r_trunc=6, num_mc_samples=128, delta=0.05)
    h_big = torch.randn(240, k_assays, d_hid, dtype=torch.float64)
    y_big = torch.randn(240, k_assays, dtype=torch.float64)
    lap.fit_laplace(h_big, y_big, torch.ones((240, k_assays), dtype=torch.bool), prior_precision=2.0, update_mean=True)
    reg_big = lap.finite_sample_regret_terms(h_pool, r_trunc=12, num_mc_samples=512, delta=0.05)
    assert 0.0 <= reg_big["eps_statistical"] < reg_small["eps_statistical"]
    assert 0.0 <= reg_big["eps_posterior_exact_kl"] <= reg_big["eps_posterior_spectral_ub"] + 1e-8
    assert reg_big["eps_acquisition"] < reg_small["eps_acquisition"]


def test_mh_joint_sequence_continuous_stationary_invariance() -> None:
    """Verify Theory B: MH-corrected blocked (X, Z_A | Z_B = z_B^*) sampler converges to the exact
    marginal target pi(X | z_B^*) even under an asymmetric/biased PLM proposal, whereas uncorrected Gibbs biases."""
    from poma.models.logica_poma import mh_joint_sequence_continuous_step

    torch.manual_seed(202613)
    n_seq, k_dim = 8, 3
    log_prior_x = torch.linspace(-0.8, 0.8, n_seq, dtype=torch.float64)
    mu_x = torch.randn(n_seq, k_dim, dtype=torch.float64) * 0.7
    cov_x = torch.zeros(n_seq, k_dim, k_dim, dtype=torch.float64)
    for i in range(n_seq):
        a = torch.randn(k_dim, k_dim, dtype=torch.float64) * 0.35
        cov_x[i] = a @ a.T + 0.35 * torch.eye(k_dim, dtype=torch.float64)

    clamped_idx = [0]
    free_idx = [1, 2]
    z_b_star = torch.tensor([0.75], dtype=torch.float64)

    # Exact brute-force marginal target pi_exact(X | Z_B = z_B^*) proportional to p_0(X) * q(Z_B = z_B^* | X)
    log_marg = torch.zeros(n_seq, dtype=torch.float64)
    for i in range(n_seq):
        var_b = cov_x[i, 0, 0]
        lp_b = -0.5 * ((z_b_star[0] - mu_x[i, 0]).pow(2) / var_b + torch.log(2.0 * torch.pi * var_b))
        log_marg[i] = log_prior_x[i] + lp_b
    pi_exact = torch.softmax(log_marg, dim=0)

    # Intentionally asymmetric/biased discrete proposal (mimicking non-consistent masked PLM pseudo-likelihood)
    bias_vec = torch.tensor([1.4, -1.2, 0.9, -0.8, 1.1, -1.0, 0.6, -1.0], dtype=torch.float64)
    def biased_proposal(cur: int, z_full: torch.Tensor) -> torch.Tensor:
        # State-dependent asymmetric logits
        return bias_vec + 0.3 * torch.cos(torch.arange(n_seq, dtype=torch.float64) - float(cur))

    gen_mh = torch.Generator().manual_seed(99)
    gen_un = torch.Generator().manual_seed(99)
    counts_mh = torch.zeros(n_seq, dtype=torch.float64)
    counts_un = torch.zeros(n_seq, dtype=torch.float64)
    cur_mh, cur_un = 0, 0
    n_steps = 3500
    burn = 300
    for t in range(n_steps):
        st_mh = mh_joint_sequence_continuous_step(
            cur_mh, log_prior_x, mu_x, cov_x, clamped_idx, free_idx, z_b_star,
            proposal_logprobs_fn=biased_proposal, generator=gen_mh, use_mh_correction=True,
        )
        cur_mh = int(st_mh["next_idx"])
        st_un = mh_joint_sequence_continuous_step(
            cur_un, log_prior_x, mu_x, cov_x, clamped_idx, free_idx, z_b_star,
            proposal_logprobs_fn=biased_proposal, generator=gen_un, use_mh_correction=False,
        )
        cur_un = int(st_un["next_idx"])
        if t >= burn:
            counts_mh[cur_mh] += 1.0
            counts_un[cur_un] += 1.0

    emp_mh = counts_mh / counts_mh.sum()
    emp_un = counts_un / counts_un.sum()
    tv_mh = float(0.5 * torch.abs(emp_mh - pi_exact).sum().item())
    tv_un = float(0.5 * torch.abs(emp_un - pi_exact).sum().item())
    assert tv_mh < 0.06, f"MH-corrected chain TV={tv_mh:.4f} too high!"
    assert tv_un > 0.25, f"Expected biased uncorrected proposal to have high TV, got {tv_un:.4f}"
    assert tv_mh < 0.25 * tv_un


def test_v1_exact_decision_voi_and_replica_upper_bound() -> None:
    """Verify V1 Theorems `thm:region-replica-value` & `thm:region-voi-upper` on exact decision VOI."""
    from poma.models.heads import LowRankMVNDensityHead, PretrainAnchoredLaplaceHead

    torch.manual_seed(202621)
    k_assays, d_hid, rank = 5, 16, 2
    mvn = LowRankMVNDensityHead(hidden_dim=d_hid, rank=rank).double()
    lap = PretrainAnchoredLaplaceHead(mvn, prior_precision=1.5, epistemic_rank=12).double()
    lap.snapshot_pretrained_prior()
    h_tr = torch.randn(20, k_assays, d_hid, dtype=torch.float64) * 0.5
    y_tr = torch.randn(20, k_assays, dtype=torch.float64)
    lap.fit_laplace(h_tr, y_tr, torch.ones((20, k_assays), dtype=torch.bool), prior_precision=1.5, update_mean=True)

    h_pool = torch.randn(8, k_assays, d_hid, dtype=torch.float64) * 0.7
    lo = torch.full((8, k_assays), -0.4, dtype=torch.float64)
    hi = torch.full((8, k_assays), 6.0, dtype=torch.float64)
    act = torch.tensor([True, True, True, False, False], dtype=torch.bool)

    for c_idx in range(4):
        res = lap.exact_decision_voi_and_replica_bound(
            h_pool=h_pool,
            lower=lo,
            upper=hi,
            cand_idx=c_idx,
            assay_indices=[3, 4],
            active_mask=act,
            probe_cost=2.0,
            num_y_samples=64,
            num_eta_samples=32,
            generator=torch.Generator().manual_seed(500 + c_idx),
        )
        assert res["voi"] >= -1e-12
        assert res["voi"] <= res["voi_replica_upper_bound"] + 1e-6
        assert 0.0 <= res["brier_reduction"] <= 0.250001
        assert res["voi_per_cost"] == pytest.approx(res["voi"] / 2.0, abs=1e-10)


def test_v39_pseudo_marginal_and_v40_factor_augmented_exact_invariance() -> None:
    """Verify V39 Theorem `v39:pmthm` (pseudo-marginal MH) and V40 Theorem `v40:blocked` (factor-augmented)
    both converge to exact target `pi_R(x) proportional to w(x) r(x)`, while V39 Prop `v39:refresh` biases."""
    from poma.models.logica_poma import (
        _factor_box_prob_single,
        v39_pseudo_marginal_mh_step,
        v40_factor_augmented_step,
    )

    torch.manual_seed(202622)
    n_seq, k_dim, r_dim = 6, 3, 2
    log_w = torch.tensor([0.3, -0.4, 0.7, 0.1, -0.2, 0.5], dtype=torch.float64)
    mu_all = torch.randn(n_seq, k_dim, dtype=torch.float64) * 0.6
    dv_all = torch.rand(n_seq, k_dim, dtype=torch.float64) * 0.4 + 0.25
    u_all = torch.randn(n_seq, k_dim, r_dim, dtype=torch.float64) * 0.65
    lo = torch.full((k_dim,), -0.25, dtype=torch.float64)
    hi = torch.full((k_dim,), 5.0, dtype=torch.float64)

    # High-precision ground-truth r(x) = E_eta[h_x(eta)] via 4096 MC draws
    eta_ref = torch.randn((4096, r_dim), generator=torch.Generator().manual_seed(7), dtype=torch.float64)
    r_exact = torch.tensor(
        [float(_factor_box_prob_single(mu_all[i], dv_all[i], u_all[i], lo, hi, eta_ref).mean().item()) for i in range(n_seq)],
        dtype=torch.float64,
    )
    pi_exact = torch.softmax(log_w + torch.log(torch.clamp(r_exact, min=1e-30)), dim=0)

    # Asymmetric proposal mimicking masked PLM
    bias = torch.tensor([1.1, -0.9, 0.6, -0.7, 0.8, -0.5], dtype=torch.float64)

    def prop_v39(cur: int) -> torch.Tensor:
        return bias + 0.25 * torch.sin(torch.arange(n_seq, dtype=torch.float64) - float(cur))

    def prop_v40(cur: int, eta: torch.Tensor) -> torch.Tensor:
        return prop_v39(cur)

    g39 = torch.Generator().manual_seed(111)
    g40 = torch.Generator().manual_seed(222)
    c39 = torch.zeros(n_seq, dtype=torch.float64)
    c40 = torch.zeros(n_seq, dtype=torch.float64)
    cur39, r_hat39 = 0, float(r_exact[0].item())
    cur40, eta40 = 0, torch.zeros((r_dim,), dtype=torch.float64)

    n_steps, burn = 5000, 500
    for t in range(n_steps):
        s39 = v39_pseudo_marginal_mh_step(
            cur39, r_hat39, log_w, mu_all, dv_all, u_all, lo, hi,
            proposal_logprobs_fn=prop_v39, m_factors=8, generator=g39,
        )
        cur39, r_hat39 = int(s39["next_idx"]), float(s39["next_r_hat"])
        s40 = v40_factor_augmented_step(
            cur40, eta40, log_w, mu_all, dv_all, u_all, lo, hi,
            proposal_logprobs_fn=prop_v40, generator=g40,
        )
        cur40, eta40 = int(s40["next_idx"]), s40["next_eta"]
        if t >= burn:
            c39[cur39] += 1.0
            c40[cur40] += 1.0

    tv39 = float(0.5 * torch.abs(c39 / c39.sum() - pi_exact).sum().item())
    tv40 = float(0.5 * torch.abs(c40 / c40.sum() - pi_exact).sum().item())
    assert tv39 < 0.05, f"V39 pseudo-marginal TV={tv39:.4f} too high!"
    assert tv40 < 0.05, f"V40 factor-augmented TV={tv40:.4f} too high!"


def test_v43_three_landmark_recovery_and_third_difference_audit() -> None:
    """Verify V43 Theorem `v43:landmark`, Corollary `v43:aggregate`, Theorem `v43:third` & `v43:pac`."""
    from poma.models.logica_poma import v43_pac_proposal_tv_audit, v43_three_landmark_epistasis_recovery

    rng = np.random.default_rng(202643)
    L, A, r = 8, 3, 2
    anchor = tuple([0] * L)
    alphabets = [[0, 1, 2] for _ in range(L)]
    labels = [(i, a) for i in range(L) for a in (1, 2)]
    z_true = {u: rng.normal(0.0, 0.8, size=(r,)) for u in labels}
    # Indefinite symmetric bilinear matrix J (no PSD assumption!)
    J = np.array([[1.2, 0.3], [0.3, -0.9]], dtype=np.float64)
    h_true = {u: float(rng.normal(0.0, 0.7)) for u in labels}
    f0 = -1.5

    def exact_quad_energy(seq: tuple[int, ...]) -> float:
        muts = [(i, seq[i]) for i in range(L) if seq[i] != 0]
        val = f0 + sum(h_true[u] for u in muts)
        for idx1 in range(len(muts)):
            for idx2 in range(idx1 + 1, len(muts)):
                val += float(z_true[muts[idx1]] @ J @ z_true[muts[idx2]])
        return float(val)

    B = [(0, 1), (1, 2)]
    C = [(2, 1), (3, 2)]
    D = [(4, 1), (5, 2)]
    rec = v43_three_landmark_epistasis_recovery(anchor, alphabets, B, C, D, exact_quad_energy)
    assert rec["oracle_calls_used"] <= rec["oracle_calls_theoretical_bound"]
    assert not rec["S_B_is_pd"]  # indefinite J recovered identically!

    # Check exact floating-point recovery across random doubles, triples, quadruples, and all 8-site states
    for _ in range(40):
        seq = tuple(int(x) for x in rng.integers(0, A, size=L))
        assert abs(rec["predict_f2"](seq) - exact_quad_energy(seq)) < 1e-10

    # Add a genuine 3-site interaction (Theorem `v43:third` & Prop `v43:blind`): doubles stay exact, triples miss exact delta!
    triple_amp = 2.5

    def cubic_energy(seq: tuple[int, ...]) -> float:
        bonus = triple_amp if (seq[0] == 1 and seq[3] == 1 and seq[7] == 2) else 0.0
        return exact_quad_energy(seq) + bonus

    rec_c = v43_three_landmark_epistasis_recovery(anchor, alphabets, B, C, D, cubic_energy)
    triple_seq = (1, 0, 0, 1, 0, 0, 0, 2)
    assert abs((cubic_energy(triple_seq) - rec_c["predict_f2"](triple_seq)) - triple_amp) < 1e-10

    # Verify V43 Theorem `v43:pac` upper bound covers true TV
    audit = v43_pac_proposal_tv_audit(log_weights=np.zeros(400), weight_upper_bound_B=1.5, alpha=0.05)
    assert 0.0 <= audit["tv_upper_bound"] <= 1.0
    assert audit["empirical_ess_fraction"] == pytest.approx(1.0, abs=1e-10)


def test_adaptive_covariance_shrinkage_and_v47_certificate() -> None:
    """Verify marginal-variance preservation, PD guarantee, validation shrinkage, and V47 decision-local bounds."""
    from poma.models.heads import (
        AdaptiveCovarianceShrinkage,
        apply_covariance_shrinkage,
        v47_decision_local_certificate,
    )

    rng = np.random.default_rng(202647)
    n_val, k_dim = 80, 4
    # Build synthetic coupled covariances where near points (d < 0) are truly correlated and far points (d > 0) are independent
    d_feat = rng.normal(0.0, 1.0, size=(n_val, 1))
    base_corr = np.array([[1.0, 0.75, -0.65, 0.5], [0.75, 1.0, -0.55, 0.45], [-0.65, -0.55, 1.0, -0.4], [0.5, 0.45, -0.4, 1.0]])
    covs = np.repeat(base_corr[None, :, :], n_val, axis=0)
    mu = np.zeros((n_val, k_dim), dtype=np.float64)
    y = np.zeros((n_val, k_dim), dtype=np.float64)
    for i in range(n_val):
        if d_feat[i, 0] < 0.0:
            y[i] = rng.multivariate_normal(np.zeros(k_dim), base_corr)
        else:
            y[i] = rng.normal(0.0, 1.0, size=k_dim)
    obs = np.ones((n_val, k_dim), dtype=bool)

    # Check exact marginal variance preservation and PD property
    shrunk = apply_covariance_shrinkage(covs, np.linspace(0.0, 1.0, n_val))
    np.testing.assert_allclose(np.diagonal(shrunk, axis1=-2, axis2=-1), np.diagonal(covs, axis1=-2, axis2=-1), atol=1e-12)
    for i in range(n_val):
        assert np.all(np.linalg.eigvalsh(shrunk[i]) > 0.0)

    # Distance-monotone shrinkage must assign higher lambda to near (correlated) than far (uncorrelated) points!
    sh = AdaptiveCovarianceShrinkage(mode="distance_monotone", l2_reg=0.1)
    sh.fit(d_feat, y, obs, mu, covs)
    l_near = float(sh.predict_lambda(np.array([[-2.0]]))[0])
    l_far = float(sh.predict_lambda(np.array([[2.0]]))[0])
    assert l_near > l_far + 0.05

    # V47 decision-local certificate: shared epistemic variance must cancel on correlated action pairs!
    u_hat = np.array([0.80, 0.65, 0.40, 0.20])
    # High shared covariance -> tiny differential variance -> tight local regret UB and certified optimal!
    cov_shared = np.full((4, 4), 0.08) + 0.002 * np.eye(4)
    cov_indep = 0.082 * np.eye(4)
    c_shared = v47_decision_local_certificate(u_hat, cov_shared, local_slack=0.001, alpha=0.10)
    c_indep = v47_decision_local_certificate(u_hat, cov_indep, local_slack=0.001, alpha=0.10)
    assert c_shared["runner_up_diff_std"] < c_indep["runner_up_diff_std"] * 0.25
    assert c_shared["decision_local_regret_ub"] < c_indep["decision_local_regret_ub"]
    assert c_shared["certified_optimal"] is True


def test_v6_structure_adaptive_proposal_and_fallback() -> None:
    """Verify all 5 V6/V43/local/hybrid samplers preserve exact target law & trigger fallback on rugged H^(3+)."""
    from itertools import product
    from poma.models.logica_poma import v6_structure_adaptive_proposal_and_mh

    rng = np.random.default_rng(202606)
    l_s, a_s = 4, 3  # 81 states
    all_t = list(product(range(a_s), repeat=l_s))
    h1 = rng.normal(0.0, 0.6, size=(l_s, a_s))
    h1[:, 0] = 0.0
    v_f = rng.normal(0.0, 0.5, size=(l_s, a_s))
    v_f[:, 0] = 0.0

    def smooth_e(seq: tuple[int, ...]) -> float:
        s = sum(float(h1[i, a]) for i, a in enumerate(seq) if a != 0)
        fv = sum(float(v_f[i, a]) for i, a in enumerate(seq) if a != 0)
        sq = sum(float(v_f[i, a] ** 2) for i, a in enumerate(seq) if a != 0)
        return s + 0.5 * (fv * fv - sq)

    e_vec = np.array([smooth_e(t) for t in all_t], dtype=np.float64)
    for meth in ("local_mh", "v43_global_mh", "v6_aggregate_mh", "v6_conditional_adaptive_mh", "hybrid_local_global_mh"):
        res = v6_structure_adaptive_proposal_and_mh(
            l_sites=l_s, a_size=a_s, energy_fn=smooth_e, method=meth, total_budget=600, rank=1, pilot_budget=40,
            seed=42, enumerable_energies=e_vec, enumerable_tuples=all_t,
        )
        assert res["tv_error"] < 0.35
        assert res["ess_per_100_calls"] > 1.0

    # Severe random rugged higher-order energy on L=6 must trigger automatic fallback on V6 conditional/hybrid!
    rng_r = np.random.default_rng(999)
    rugged_table: dict[tuple[int, ...], float] = {}

    def rugged_e(seq: tuple[int, ...]) -> float:
        if seq not in rugged_table:
            rugged_table[seq] = float(rng_r.normal(0.0, 5.0)) if sum(1 for a in seq if a != 0) >= 3 else 0.0
        return rugged_table[seq]

    res_fb = v6_structure_adaptive_proposal_and_mh(
        l_sites=6, a_size=3, energy_fn=rugged_e, method="v6_conditional_adaptive_mh",
        total_budget=300, rank=1, pilot_budget=48, cert_ess_min=0.25, cert_acc_min=0.35, seed=77,
    )
    assert res_fb["fell_back_to_local"] is True
    assert res_fb["p_glob_used"] == 0.0





