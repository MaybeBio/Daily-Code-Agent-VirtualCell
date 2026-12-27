"""Tier-B Formal SMT Verification (Z3 QF_NRA) for CellSeam Biological Invariants.

Provides two-phase SAT -> UNSAT verification (SeamForge Firewall L2):
  - Phase 1 (SAT): proves every hypothesis / safe regime is non-vacuous (has explicit witness)
  - Phase 2 (UNSAT): proves the negation of the safety/conservation property is unsatisfiable
  - Counterexample synthesis: emits concrete rational counterexamples exposing where
    uncalibrated NMF (`_shift_nonneg`), control-only PCA, or unconstrained simplex PCA fail.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import z3


@dataclass
class Z3CheckResult:
    name: str
    phase1_sat: str
    phase2_unsat: str
    verified: bool
    witness: dict[str, str]
    description: str

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "phase1_sat": self.phase1_sat,
            "phase2_unsat": self.phase2_unsat,
            "verified": self.verified,
            "witness": dict(self.witness),
            "description": self.description,
        }


def _model_to_dict(model: z3.ModelRef, vars_list: list[z3.ArithRef]) -> dict[str, str]:
    return {str(v): str(model.evaluate(v, model_completion=True)) for v in vars_list}


def run_z3_formal_suite() -> dict[str, Any]:
    """Execute all 6 two-phase Z3 QF_NRA formal checks for CellSeam."""
    checks: list[Z3CheckResult] = []

    # 1. Control-Only PCA Nullspace MSE Floor + Strict Improvement of Calibrated Residual
    e_par, e_perp, err_par, gamma = z3.Reals("e_par e_perp err_par gamma")
    hyp1 = z3.And(e_par >= 0, e_perp > 0, err_par >= 0, gamma > 0, gamma < 2)
    prop1 = z3.And(
        err_par + e_perp >= e_perp,
        (1 - gamma) * (1 - gamma) * e_perp < e_perp,
        (e_par / (e_par + e_perp)) + (e_perp / (e_par + e_perp)) == 1,
    )
    s1_sat = z3.Solver()
    s1_sat.add(hyp1)
    r1_sat = str(s1_sat.check())
    w1 = _model_to_dict(s1_sat.model(), [e_par, e_perp, err_par, gamma]) if r1_sat == "sat" else {}
    s1_unsat = z3.Solver()
    s1_unsat.add(hyp1, z3.Not(prop1))
    r1_unsat = str(s1_unsat.check())
    checks.append(
        Z3CheckResult(
            name="nullspace_floor_and_residual_improvement",
            phase1_sat=r1_sat,
            phase2_unsat=r1_unsat,
            verified=(r1_sat == "sat" and r1_unsat == "unsat"),
            witness=w1,
            description="EER+PFR=1, control-only MSE floor >= ||delta_perp||^2, and calibrated gamma in (0,2) strictly beats floor.",
        )
    )

    # 2. Pythagorean Scale Calibration (Solving Palla's NMF Cosine vs relMSE Paradox)
    a, b, c = z3.Reals("a b c")
    hyp2 = z3.And(a > 0, b > 0, c != a, c > 0)
    alpha_star = c / a
    mse_uncal = a - 2 * c + b
    mse_cal = alpha_star * alpha_star * a - 2 * alpha_star * c + b
    prop2 = z3.And(mse_cal < mse_uncal, mse_cal < b)
    s2_sat = z3.Solver()
    s2_sat.add(hyp2)
    r2_sat = str(s2_sat.check())
    w2 = _model_to_dict(s2_sat.model(), [a, b, c]) if r2_sat == "sat" else {}
    s2_unsat = z3.Solver()
    s2_unsat.add(hyp2, z3.Not(prop2))
    r2_unsat = str(s2_unsat.check())
    checks.append(
        Z3CheckResult(
            name="pythagorean_nmf_calibration_strict_gain",
            phase1_sat=r2_sat,
            phase2_unsat=r2_unsat,
            verified=(r2_sat == "sat" and r2_unsat == "unsat"),
            witness=w2,
            description="When c > 0 and c != a (uncalibrated NMF scale error), alpha*=c/a strictly cuts MSE and beats zero baseline.",
        )
    )

    # 3. _shift_nonneg Bias Counterexample (Palla tabicl_multiview.py line 308)
    s_shift, beta = z3.Reals("s_shift beta")
    hyp3 = z3.And(s_shift >= 2, beta > 0, beta <= z3.Q(4, 5))
    bias_sq = (beta * s_shift - s_shift) * (beta * s_shift - s_shift)
    prop3 = bias_sq >= z3.Q(4, 25)
    s3_sat = z3.Solver()
    s3_sat.add(hyp3)
    r3_sat = str(s3_sat.check())
    w3 = _model_to_dict(s3_sat.model(), [s_shift, beta]) if r3_sat == "sat" else {}
    s3_unsat = z3.Solver()
    s3_unsat.add(hyp3, z3.Not(prop3))
    r3_unsat = str(s3_unsat.check())
    checks.append(
        Z3CheckResult(
            name="shift_nonneg_quadratic_bias_lower_bound",
            phase1_sat=r3_sat,
            phase2_unsat=r3_unsat,
            verified=(r3_sat == "sat" and r3_unsat == "unsat"),
            witness=w3,
            description="For shift s >= 2 and shrinkage beta <= 0.8, _shift_nonneg injects >= 0.16 squared bias at zero true effect.",
        )
    )

    # 4. Oblique Gram Cross-Term Inflation Witness
    g11, g22, g12, e1, e2 = z3.Reals("g11 g22 g12 e1 e2")
    hyp4 = z3.And(g11 == 1, g22 == 1, g12 > z3.Q(1, 2), g12 < 1, e1 > 0, e2 > 0)
    err_oblique = g11 * e1 * e1 + 2 * g12 * e1 * e2 + g22 * e2 * e2
    err_ortho = g11 * e1 * e1 + g22 * e2 * e2
    prop4 = err_oblique > err_ortho
    s4_sat = z3.Solver()
    s4_sat.add(hyp4)
    r4_sat = str(s4_sat.check())
    w4 = _model_to_dict(s4_sat.model(), [g12, e1, e2]) if r4_sat == "sat" else {}
    s4_unsat = z3.Solver()
    s4_unsat.add(hyp4, z3.Not(prop4))
    r4_unsat = str(s4_unsat.check())
    checks.append(
        Z3CheckResult(
            name="oblique_gram_cross_term_inflation",
            phase1_sat=r4_sat,
            phase2_unsat=r4_unsat,
            verified=(r4_sat == "sat" and r4_unsat == "unsat"),
            witness=w4,
            description="Non-orthogonal NMF basis overlap g12 > 0.5 strictly inflates reconstruction MSE for aligned component errors.",
        )
    )

    # 5. Compositional Simplex Conservation (Softmax/CLR vs Unconstrained PCA)
    w_1, w_2, w_3, theta = z3.Reals("w_1 w_2 w_3 theta")
    hyp5 = z3.And(w_1 > 0, w_2 > 0, w_3 > 0, theta >= 0, theta <= 1)
    S = w_1 + w_2 + w_3
    p1, p2, p3 = w_1 / S, w_2 / S, w_3 / S
    prop5 = z3.And(p1 > 0, p2 > 0, p3 > 0, p1 + p2 + p3 == 1)
    s5_sat = z3.Solver()
    s5_sat.add(hyp5)
    r5_sat = str(s5_sat.check())
    w5 = _model_to_dict(s5_sat.model(), [w_1, w_2, w_3]) if r5_sat == "sat" else {}
    s5_unsat = z3.Solver()
    s5_unsat.add(hyp5, z3.Not(prop5))
    r5_unsat = str(s5_unsat.check())
    checks.append(
        Z3CheckResult(
            name="compositional_simplex_conservation",
            phase1_sat=r5_sat,
            phase2_unsat=r5_unsat,
            verified=(r5_sat == "sat" and r5_unsat == "unsat"),
            witness=w5,
            description="Positive normalized compositional map guarantees strict positivity and exact mass conservation sum(p)=1.",
        )
    )

    # 6. Low-SNR (CD4+) Marchenko-Pastur James-Stein Shrinkage Dominance
    sig_sq, noise_sq = z3.Reals("sig_sq noise_sq")
    hyp6 = z3.And(sig_sq > 0, noise_sq > 0)
    kappa = sig_sq / (sig_sq + noise_sq)
    mse_js = (1 - kappa) * (1 - kappa) * sig_sq + kappa * kappa * noise_sq
    prop6 = z3.And(mse_js < noise_sq, mse_js < sig_sq)
    s6_sat = z3.Solver()
    s6_sat.add(hyp6)
    r6_sat = str(s6_sat.check())
    w6 = _model_to_dict(s6_sat.model(), [sig_sq, noise_sq]) if r6_sat == "sat" else {}
    s6_unsat = z3.Solver()
    s6_unsat.add(hyp6, z3.Not(prop6))
    r6_unsat = str(s6_unsat.check())
    checks.append(
        Z3CheckResult(
            name="low_snr_shrinkage_dominance",
            phase1_sat=r6_sat,
            phase2_unsat=r6_unsat,
            verified=(r6_sat == "sat" and r6_unsat == "unsat"),
            witness=w6,
            description="In low-SNR CRISPR screens (CD4+), optimal linear shrinkage strictly beats both unshrunk and zero baselines.",
        )
    )

    # 7. Mean + Dispersion Nullspace MSE Decoupling (CellSeam-RN-OT)
    v_src, v_true, c_cov, eta = z3.Reals("v_src v_true c_cov eta")
    hyp7 = z3.And(v_src > 0, v_true >= 0, c_cov != 0, eta != 0)
    eta_star = c_cov / v_src
    err_opt = eta_star * eta_star * v_src - 2 * eta_star * c_cov + v_true
    err_dropout = eta * eta * v_src + v_true
    prop7 = z3.And(err_opt < v_true, err_dropout > v_true)
    s7_sat = z3.Solver()
    s7_sat.add(hyp7)
    r7_sat = str(s7_sat.check())
    w7 = _model_to_dict(s7_sat.model(), [v_src, v_true, c_cov, eta]) if r7_sat == "sat" else {}
    s7_unsat = z3.Solver()
    s7_unsat.add(hyp7, z3.Not(prop7))
    r7_unsat = str(s7_unsat.check())
    checks.append(
        Z3CheckResult(
            name="nullspace_mean_dispersion_decoupling",
            phase1_sat=r7_sat,
            phase2_unsat=r7_unsat,
            verified=(r7_sat == "sat" and r7_unsat == "unsat"),
            witness=w7,
            description="Calibrated dispersion eta*=c_cov/v_src strictly beats mean-only (eta=0) when c_cov!=0, while nonzero eta strictly inflates pure dropout error.",
        )
    )

    # 8. Sherman-Morrison D-Optimal Diminishing Returns & Orthogonal Super-Additivity (MP-DOpt)
    q_u, q_v, c_uv, q1, q2 = z3.Reals("q_u q_v c_uv q1 q2")
    hyp8 = z3.And(q_u >= 0, q_v >= 0, c_uv != 0, q1 > 0, q2 > 0)
    q_v_next = q_v - (c_uv * c_uv) / (1 + q_u)
    prop8 = z3.And(q_v_next < q_v, (1 + q1) * (1 + q2) > 1 + q1 + q2)
    s8_sat = z3.Solver()
    s8_sat.add(hyp8)
    r8_sat = str(s8_sat.check())
    w8 = _model_to_dict(s8_sat.model(), [q_u, q_v, c_uv, q1, q2]) if r8_sat == "sat" else {}
    s8_unsat = z3.Solver()
    s8_unsat.add(hyp8, z3.Not(prop8))
    r8_unsat = str(s8_unsat.check())
    checks.append(
        Z3CheckResult(
            name="dopt_sherman_morrison_diminishing_returns",
            phase1_sat=r8_sat,
            phase2_unsat=r8_unsat,
            verified=(r8_sat == "sat" and r8_unsat == "unsat"),
            witness=w8,
            description="Sherman-Morrison rank-1 update strictly reduces leverage of correlated candidates (c_uv!=0), and spanning orthogonal directions strictly beats concentrating leverage.",
        )
    )

    # 9. STACK-SEAM-05 Unmasking Quantile Negativity (ArcInstitute/stack inference.py:699)
    n_masked, n_total, mask_rate = z3.Reals("n_masked n_total mask_rate")
    hyp9 = z3.And(
        n_masked > 0,
        n_total > 0,
        mask_rate > 0,
        mask_rate < 1,
        n_masked < n_total * mask_rate,
    )
    unmask_rate = (n_masked / n_total - mask_rate) * n_total / n_masked
    prop9 = unmask_rate < 0
    s9_sat = z3.Solver()
    s9_sat.add(hyp9)
    r9_sat = str(s9_sat.check())
    w9 = _model_to_dict(s9_sat.model(), [n_masked, n_total, mask_rate]) if r9_sat == "sat" else {}
    s9_unsat = z3.Solver()
    s9_unsat.add(hyp9, z3.Not(prop9))
    r9_unsat = str(s9_unsat.check())
    checks.append(
        Z3CheckResult(
            name="stack_seam_05_unmask_rate_negative",
            phase1_sat=r9_sat,
            phase2_unsat=r9_unsat,
            verified=(r9_sat == "sat" and r9_unsat == "unsat"),
            witness=w9,
            description="In Arc Stack inference.py:699, n_masked < n_total * mask_rate forces unmask_rate < 0, crashing np.quantile.",
        )
    )

    # 10. V2 Three-Subspace Orthogonal Drift Isolation (Lean Theorem 23)
    r1, r2, e3, e3_new = z3.Reals("r1 r2 e3 e3_new")
    hyp10 = z3.And(r1 >= 0, r2 >= 0, e3 > 0, e3_new >= 0, e3_new < e3)
    prop10 = (r1 + r2 + e3_new) < (r1 + r2 + e3)
    s10_sat = z3.Solver()
    s10_sat.add(hyp10, prop10)
    r10_sat = str(s10_sat.check())
    w10 = _model_to_dict(s10_sat.model(), [r1, r2, e3, e3_new]) if r10_sat == "sat" else {}
    s10_unsat = z3.Solver()
    s10_unsat.add(hyp10, z3.Not(prop10))
    r10_unsat = str(s10_unsat.check())
    checks.append(
        Z3CheckResult(
            name="v2_three_subspace_orthogonal_drift_isolation",
            phase1_sat=r10_sat,
            phase2_unsat=r10_unsat,
            verified=(r10_sat == "sat" and r10_unsat == "unsat"),
            witness=w10,
            description="Orthogonal S_3 projection isolates S_1+S_2 error and guarantees strict loss drop whenever e3_new < e3.",
        )
    )

    # 11. V2 Transductive I-Optimal Sherman-Morrison Strict Variance Reduction (Lean Theorem 24)
    q_nsq, lev_i, t_old = z3.Reals("q_nsq lev_i t_old")
    delta_i = q_nsq / (1 + lev_i)
    hyp11 = z3.And(q_nsq > 0, lev_i >= 0, t_old > 0)
    prop11 = z3.And(delta_i > 0, delta_i <= q_nsq, t_old - delta_i < t_old)
    s11_sat = z3.Solver()
    s11_sat.add(hyp11, prop11)
    r11_sat = str(s11_sat.check())
    w11 = _model_to_dict(s11_sat.model(), [q_nsq, lev_i, t_old]) if r11_sat == "sat" else {}
    s11_unsat = z3.Solver()
    s11_unsat.add(hyp11, z3.Not(prop11))
    r11_unsat = str(s11_unsat.check())
    checks.append(
        Z3CheckResult(
            name="v2_transductive_iopt_strict_variance_reduction",
            phase1_sat=r11_sat,
            phase2_unsat=r11_unsat,
            verified=(r11_sat == "sat" and r11_unsat == "unsat"),
            witness=w11,
            description="MP-IOpt Sherman-Morrison update strictly lowers target predictive trace variance by q_nsq/(1+lev) in (0, q_nsq].",
        )
    )

    # 12. V2 Epistatic Fusion Bayes-Optimal Gamma Strict Gain (Lean Theorem 26)
    e_epi, b_epi = z3.Reals("e_epi b_epi")
    g_opt = e_epi / (e_epi + b_epi)
    l_rnot = e_epi
    l_fus = (1 - g_opt) ** 2 * e_epi + g_opt ** 2 * b_epi
    hyp12 = z3.And(e_epi > 0, b_epi >= 0)
    prop12 = l_fus < l_rnot
    s12_sat = z3.Solver()
    s12_sat.add(hyp12, prop12)
    r12_sat = str(s12_sat.check())
    w12 = _model_to_dict(s12_sat.model(), [e_epi, b_epi]) if r12_sat == "sat" else {}
    s12_unsat = z3.Solver()
    s12_unsat.add(hyp12, z3.Not(prop12))
    r12_unsat = str(s12_unsat.check())
    checks.append(
        Z3CheckResult(
            name="v2_epistatic_fusion_optimal_gamma_strict_gain",
            phase1_sat=r12_sat,
            phase2_unsat=r12_unsat,
            verified=(r12_sat == "sat" and r12_unsat == "unsat"),
            witness=w12,
            description="At Bayes-optimal gamma* = e_epi/(e_epi+b_epi), Three-Subspace Fusion strictly beats RN-OT whenever e_epi > 0.",
        )
    )

    n_passed = sum(1 for c in checks if c.verified)
    return {
        "z3_version": z3.get_version_string(),
        "total_checks": len(checks),
        "passed_checks": n_passed,
        "all_verified": n_passed == len(checks),
        "checks": [c.to_dict() for c in checks],
    }
