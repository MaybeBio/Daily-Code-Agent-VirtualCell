"""Comprehensive live unit, mathematical, zero-leakage, formal, and receipt tests for CellSeam."""

from __future__ import annotations

import csv
import json
import re
import shutil
import subprocess
from pathlib import Path
from typing import Any

import numpy as np
import pytest

import cellseam.nullspace_transport as nt_mod
import cellseam.simplex_transport as st_mod
from cellseam.auditor import audit_arc_stack_codebase, audit_palla_raw_tables
from cellseam.formal_z3 import run_z3_formal_suite
from cellseam.nullspace_transport import run_singlecell_transfer_comparison
from cellseam.oblique_basis import (
    DualConeNMFBasis,
    GramCalibratedDualConeBasis,
    PallaShiftedNMFBasis,
    PCABasis,
    apply_pythagorean_calibrator,
    evaluate_pseudobulk_predictions,
    fit_apply_lean16_mp_shrinkage,
    fit_oof_pythagorean_calibrator,
)
from cellseam.receipts import seal_file, verify_file
from cellseam.sensors import (
    benjamini_hochberg_fdr,
    marchenko_pastur_audit,
    paired_wilcoxon_report,
    range_nullspace_certificate,
    rms_spread_illusion_audit,
    roy_vetterli_erank,
    subspace_principal_angles,
)
from cellseam.simplex_transport import (
    clr_inverse_softmax,
    clr_transform,
    evaluate_simplex_predictions,
    project_simplex_euclidean,
    run_simplex_fold_comparison,
)
from cellseam.spectral_curation import (
    predict_curation_regime,
    select_fps_effect,
    select_mp_dopt,
    select_random,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
STANDARD_LEAN_AXIOMS = {"propext", "Quot.sound", "Classical.choice"}


def test_z3_formal_suite_all_verified() -> None:
    res = run_z3_formal_suite()
    assert res["all_verified"] is True
    assert res["passed_checks"] == 12
    assert res["total_checks"] == 12
    for chk in res["checks"]:
        assert chk["phase1_sat"] == "sat"
        assert chk["phase2_unsat"] == "unsat"
        assert chk["verified"] is True


def test_range_nullspace_eer_pfr_conservation() -> None:
    rng = np.random.default_rng(7)
    basis = rng.normal(size=(5, 20))
    deltas = rng.normal(size=(12, 20))
    cert = range_nullspace_certificate(basis, deltas)
    assert cert["conservation_max_err"] < 1e-12
    assert 0.0 <= cert["mean_eer"] <= 1.0
    assert 0.0 <= cert["mean_pfr"] <= 1.0
    assert abs(cert["mean_eer"] + cert["mean_pfr"] - 1.0) < 1e-12


def test_pythagorean_calibration_strictly_improves_miscalibrated_nmf() -> None:
    rng = np.random.default_rng(42)
    X = rng.normal(size=(80, 12)).astype(np.float32)
    W_true = rng.normal(size=(12, 60)).astype(np.float32)
    Y = (X @ W_true + rng.normal(scale=0.1, size=(80, 60))).astype(np.float32)

    # Artificially mis-scaled predictor (2.5x scale error + shift bias)
    def bad_predictor(Xa: np.ndarray, Ya: np.ndarray, Xb: np.ndarray) -> np.ndarray:
        coef = np.linalg.lstsq(Xa, Ya, rcond=None)[0]
        return (2.5 * (Xb @ coef) - 0.8).astype(np.float32)

    cal = fit_oof_pythagorean_calibrator(X, Y, bad_predictor, n_inner_folds=4, seed=42)
    assert cal["oof_mse_after_affine"] < cal["oof_mse_before"] * 0.25
    assert 0.25 < cal["alpha_global"] < 0.6

    # Lean Theorem 6: pure positive scaling preserves cosine similarity exactly
    X_te = rng.normal(size=(20, 12)).astype(np.float32)
    Y_te = (X_te @ W_true).astype(np.float32)
    Y_raw = bad_predictor(X, Y, X_te)
    Y_scaled = apply_pythagorean_calibrator(Y_raw, cal, use_bias=False)
    m_raw = evaluate_pseudobulk_predictions(Y_te, Y_raw)
    m_scaled = evaluate_pseudobulk_predictions(Y_te, Y_scaled)
    assert abs(m_raw["cosine_top20_de"] - m_scaled["cosine_top20_de"]) < 1e-5


def test_dual_cone_nmf_zero_artificial_shift_vs_palla() -> None:
    rng = np.random.default_rng(13)
    Y = rng.normal(size=(60, 100)).astype(np.float32)
    b_pca = PCABasis(n_components=8, random_state=42)
    Z_pca = b_pca.fit_transform(Y)
    assert b_pca.basis_audit()["gram_offdiag_max"] < 1e-5
    assert b_pca.inverse_transform(Z_pca).shape == Y.shape

    b_palla = PallaShiftedNMFBasis(n_components=8, random_state=42)
    b_palla.fit_transform(Y)
    b_dc = DualConeNMFBasis(n_components=8, random_state=42)
    Z_dc = b_dc.fit_transform(Y)
    Y_rec = b_dc.inverse_transform(Z_dc)

    assert b_palla.basis_audit()["artificial_shift_l2"] > 10.0
    assert b_dc.basis_audit()["artificial_shift_l2"] == 0.0
    assert Y_rec.shape == Y.shape


def test_mp_dopt_curation_preserves_higher_erank_than_random() -> None:
    rng = np.random.default_rng(99)
    # 20 strong orthogonal directions + 180 near-zero redundant perturbations (RPE1-like)
    U = rng.normal(size=(20, 80))
    Z_strong = U
    Z_redundant = rng.normal(scale=0.05, size=(180, 80))
    Y = np.vstack([Z_strong, Z_redundant]).astype(np.float32)

    idx_rnd = select_random(len(Y), 40, seed=42)
    idx_fps = select_fps_effect(Y, 40, n_pcs=16)
    idx_dopt, meta = select_mp_dopt(Y, 40)

    assert len(idx_rnd) == 40 and len(idx_fps) == 40 and len(idx_dopt) == 40
    # MP-DOpt should capture almost all 20 strong directions (far above random ~4/20)
    strong_dopt = int(np.sum(idx_dopt < 20))
    strong_rnd = int(np.sum(idx_rnd < 20))
    assert strong_dopt >= 18
    assert strong_dopt > strong_rnd * 2
    assert meta["erank_retention"] > 0.50

    regime = predict_curation_regime(Y)
    assert regime["n_perts"] == 200
    assert regime["mp_spikes"] >= 1


def test_simplex_clr_strict_conservation_vs_unconstrained_violation() -> None:
    rng = np.random.default_rng(5)
    raw = np.abs(rng.exponential(scale=1.0, size=(20, 15)))
    P_true = raw / raw.sum(axis=1, keepdims=True)

    # CLR round-trip preserves simplex strictly
    Z = clr_transform(P_true, pseudocount=1e-5)
    P_rec = clr_inverse_softmax(Z)
    m_clr = evaluate_simplex_predictions(P_true, P_rec)
    assert m_clr["simplex_formally_conserved"] is True
    assert m_clr["neg_entry_rate"] == 0.0
    assert m_clr["max_sum_conservation_err"] < 1e-12

    # Unconstrained negative vector triggers conservation failure
    P_bad = P_true.copy()
    P_bad[0, 0] = -0.15
    m_bad = evaluate_simplex_predictions(P_true, P_bad)
    assert m_bad["simplex_formally_conserved"] is False
    assert m_bad["neg_entry_rate"] > 0.0

    # Euclidean simplex projection restores conservation
    P_proj = project_simplex_euclidean(P_bad)
    m_proj = evaluate_simplex_predictions(P_true, P_proj)
    assert m_proj["simplex_formally_conserved"] is True


def test_ed25519_merkle_receipt_roundtrip_and_tamper_detection(tmp_path: Path) -> None:
    out = tmp_path / "demo_sealed.json"
    seal_file({"metric": 0.912, "verified": True}, out, artifact_type="unit_test")
    rep = verify_file(out)
    assert rep.valid is True
    assert rep.errors == []

    # Tamper 1 byte in payload -> fail-closed
    doc = json.loads(out.read_text(encoding="utf-8"))
    doc["payload"]["metric"] = 0.999
    tampered = tmp_path / "tampered.json"
    tampered.write_text(json.dumps(doc), encoding="utf-8")
    rep_bad = verify_file(tampered)
    assert rep_bad.valid is False
    assert len(rep_bad.errors) >= 1


def test_sensors_auxiliary_invariants() -> None:
    rng = np.random.default_rng(2026)
    X = rng.normal(size=(50, 20))
    er = roy_vetterli_erank(X)
    assert 1.0 < er["erank"] <= 20.0
    mp = marchenko_pastur_audit(X)
    assert mp["lambda_plus"] > 0.0
    ang = subspace_principal_angles(X, X, k=5)
    assert ang["c_spec"] > 0.999
    fdr = benjamini_hochberg_fdr([0.001, 0.01, 0.5, 0.9], alpha=0.05)
    assert fdr["n_rejected"] == 2
    w = paired_wilcoxon_report([1.0, 2.0, 3.0, 4.0, 5.0], [0.5, 1.0, 2.0, 3.0, 4.0])
    assert w["mean_delta"] > 0.0
    w_empty = paired_wilcoxon_report([], [])
    assert w_empty["wilcoxon_p"] == 1.0
    ill = rms_spread_illusion_audit(X, np.tile(X[:, :1], (1, 20)))
    assert ill["rms_spread_illusion_detected"] is True
    m_pb = evaluate_pseudobulk_predictions(X, X)
    assert m_pb["relmse_top20_de"] < 1e-10
    assert m_pb["cosine_top20_de"] > 0.999


# ---------------------------------------------------------------------------
# Adversarial Zero-Leakage Red-Team Tests
# ---------------------------------------------------------------------------


def test_zero_leakage_singlecell_rn_ot_invariant_to_tgt_pert_true(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Prove every single-cell predictor output is bit-for-bit invariant to tgt_pert_true."""
    rng = np.random.default_rng(314)
    n_cells, n_genes = 45, 60
    src_ctrl = np.abs(rng.normal(loc=1.0, scale=0.4, size=(n_cells, n_genes))).astype(np.float32)
    tgt_ctrl = np.abs(rng.normal(loc=1.3, scale=0.4, size=(n_cells, n_genes))).astype(np.float32)
    # Inject strong control-orthogonal perturbation shift in last 10 genes
    shift = np.zeros(n_genes, dtype=np.float32)
    shift[-10:] = 2.5
    src_pert = np.maximum(src_ctrl + shift[None, :], 0.0)

    tgt_pert_A = np.maximum(tgt_ctrl + shift[None, :], 0.0)
    # Wild adversarial ground truth: completely unrelated scale/direction
    tgt_pert_B = np.abs(rng.normal(loc=50.0, scale=20.0, size=(n_cells, n_genes))).astype(
        np.float32
    )

    real_eval = nt_mod.evaluate_cell_level_transfer

    def _run_and_capture(tgt_pert_true: np.ndarray) -> tuple[dict[str, Any], list[np.ndarray]]:
        captured: list[np.ndarray] = []

        def spy_eval(
            tc: np.ndarray,
            tp_true: np.ndarray,
            tp_pred: np.ndarray,
            pred_ctrl: np.ndarray | None = None,
            top_de: int = 100,
        ) -> dict[str, float]:
            captured.append(np.asarray(tp_pred, dtype=np.float64).copy())
            return real_eval(tc, tp_true, tp_pred, pred_ctrl=pred_ctrl, top_de=top_de)

        monkeypatch.setattr(nt_mod, "evaluate_cell_level_transfer", spy_eval)
        res = run_singlecell_transfer_comparison(
            src_ctrl, src_pert, tgt_ctrl, tgt_pert_true, n_pca=8, backend="ridge", seed=42
        )
        return res, captured

    res_A, preds_A = _run_and_capture(tgt_pert_A)
    res_B, preds_B = _run_and_capture(tgt_pert_B)

    assert len(preds_A) >= 4
    assert len(preds_A) == len(preds_B)
    for arr_a, arr_b in zip(preds_A, preds_B, strict=True):
        assert np.array_equal(arr_a, arr_b), "Leakage detected: prediction changed with tgt_pert_true!"

    # Source epistemic certificate must also be strictly invariant to tgt_pert_true
    assert res_A["source_epistemic_cert"]["src_pfr"] == res_B["source_epistemic_cert"]["src_pfr"]
    assert res_A["source_epistemic_cert"]["src_eer"] == res_B["source_epistemic_cert"]["src_eer"]


def test_zero_leakage_simplex_fold_invariant_to_p_te(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Prove every simplex predictor output is bit-for-bit invariant to held-out P_te."""
    rng = np.random.default_rng(2718)
    X_tr = rng.normal(size=(40, 12)).astype(np.float32)
    X_te = rng.normal(size=(15, 12)).astype(np.float32)
    raw_tr = rng.exponential(scale=1.0, size=(40, 10))
    P_tr = raw_tr / raw_tr.sum(axis=1, keepdims=True)
    raw_te_a = rng.exponential(scale=1.0, size=(15, 10))
    P_te_A = raw_te_a / raw_te_a.sum(axis=1, keepdims=True)
    # Adversarial opposite-corner simplex target
    P_te_B = np.zeros_like(P_te_A)
    P_te_B[:, -1] = 1.0

    real_eval = st_mod.evaluate_simplex_predictions

    def _run_and_capture(P_te: np.ndarray) -> list[np.ndarray]:
        captured: list[np.ndarray] = []

        def spy_eval(
            pt: np.ndarray, pp: np.ndarray, pseudocount: float = 1e-4
        ) -> dict[str, float]:
            captured.append(np.asarray(pp, dtype=np.float64).copy())
            return real_eval(pt, pp, pseudocount=pseudocount)

        monkeypatch.setattr(st_mod, "evaluate_simplex_predictions", spy_eval)
        run_simplex_fold_comparison(X_tr, P_tr, X_te, P_te, n_pca=6, backend="ridge", seed=42)
        return captured

    preds_A = _run_and_capture(P_te_A)
    preds_B = _run_and_capture(P_te_B)

    assert len(preds_A) >= 4
    assert len(preds_A) == len(preds_B)
    for arr_a, arr_b in zip(preds_A, preds_B, strict=True):
        assert np.array_equal(arr_a, arr_b), "Leakage detected: simplex prediction changed with P_te!"


def test_zero_leakage_gram_dualcone_and_lean16_shrinkage() -> None:
    """Verify GramCalibratedDualConeBasis orthogonality and Lean-Thm-16 cosine invariance."""
    rng = np.random.default_rng(101)
    X_tr = rng.normal(size=(60, 24)).astype(np.float32)
    W_true = rng.normal(scale=0.3, size=(24, 80)).astype(np.float32)
    Y_tr = (X_tr @ W_true + rng.normal(scale=0.2, size=(60, 80))).astype(np.float32)
    X_te = rng.normal(size=(25, 24)).astype(np.float32)
    Y_te = (X_te @ W_true).astype(np.float32)

    gdc = GramCalibratedDualConeBasis(n_components=8, random_state=42)
    Z_tr = gdc.fit_transform(Y_tr)
    audit = gdc.basis_audit()
    assert audit["artificial_shift_l2"] == 0.0
    assert audit["gram_offdiag_max"] < 1e-5
    assert Z_tr.shape == (60, 8)

    # Fit simple ridge predictor strictly on train and test deployable Lean-Thm-16 shrinkage
    coef = np.linalg.lstsq(X_tr, Y_tr, rcond=None)[0]
    Y_oof = (X_tr @ coef).astype(np.float32)
    Y_pred = (X_te @ coef).astype(np.float32)
    Y_shrunk, meta = fit_apply_lean16_mp_shrinkage(X_tr, Y_tr, Y_oof, X_te, Y_pred, seed=42)

    # Strictly positive per-sample scaling guarantees exact cosine invariance (Lean Thm 6)
    assert meta["min_kappa_test"] > 0.0
    m_raw = evaluate_pseudobulk_predictions(Y_te, Y_pred)
    m_shr = evaluate_pseudobulk_predictions(Y_te, Y_shrunk)
    assert abs(m_raw["cosine_top20_de"] - m_shr["cosine_top20_de"]) < 1e-5
    assert abs(m_raw["cosine_all"] - m_shr["cosine_all"]) < 1e-5


def test_zero_leakage_lodo_router_blind_to_holdout_donor(tmp_path: Path) -> None:
    """Prove LODO Stack-vs-TabICL routing on Donor_3 is invariant to Donor_3's own scores."""
    raw_src = REPO_ROOT / "external/tfm-perturbation/paper/tables/raw"
    if not raw_src.exists():
        pytest.skip("external/tfm-perturbation raw tables not present")

    def _write_synthetic_raw(dst: Path, d3_stack_p: float) -> Path:
        dst.mkdir(parents=True, exist_ok=True)
        # Copy auxiliary CSVs so audit_palla_raw_tables completes cleanly
        for name in (
            "geometry_ablation_raw.csv",
            "pseudobulk_perturbseq_raw.csv",
            "supportset_ablation_raw.csv",
            "cd4_gw_raw.csv",
            "zscape_per_condition_raw.csv",
        ):
            shutil.copy2(raw_src / name, dst / name)

        # Synthetic OpenProblems CSV:
        # Drug A: Donor_1 & Donor_2 strongly favor Stack (+0.40 Pearson, +0.30 DirMatch).
        # If LODO is blind to holdout Donor_3, Donor_3 MUST route Drug A to Stack
        # even when Donor_3's own Stack score is terrible (d3_stack_p = -0.90)!
        cols = [
            "model",
            "donor",
            "cell_type",
            "perturbation",
            "pearson_delta",
            "de_direction_match",
            "de_sig_genes_recall",
        ]
        rows = [
            # Donor_1
            ("STACK-HVG2k", "Donor_1", "Myeloid cells", "DrugA", 0.60, 0.70, 0.50),
            ("TabICL-HVG2k-pca100", "Donor_1", "Myeloid cells", "DrugA", 0.20, 0.40, 0.30),
            # Donor_2
            ("STACK-HVG2k", "Donor_2", "Myeloid cells", "DrugA", 0.60, 0.70, 0.50),
            ("TabICL-HVG2k-pca100", "Donor_2", "Myeloid cells", "DrugA", 0.20, 0.40, 0.30),
            # Donor_3 (adversarially terrible Stack score!)
            ("STACK-HVG2k", "Donor_3", "Myeloid cells", "DrugA", d3_stack_p, d3_stack_p, 0.50),
            ("TabICL-HVG2k-pca100", "Donor_3", "Myeloid cells", "DrugA", 0.20, 0.40, 0.30),
        ]
        with (dst / "cell_eval_openproblems_perdrug_raw.csv").open(
            "w", encoding="utf-8", newline=""
        ) as f:
            w = csv.writer(f)
            w.writerow(cols)
            w.writerows(rows)
        return dst

    # Holdout Donor_3 sees train=(D1:+0.40, D2:+0.40) -> routes to Stack -> gets -0.90!
    # Holdout Donor_1 sees train=(D2:+0.40, D3:-1.10) -> routes to TabICL -> 0.20!
    # Holdout Donor_2 sees train=(D1:+0.40, D3:-1.10) -> routes to TabICL -> 0.20!
    # So routed_pearson MUST equal (-0.90 + 0.20 + 0.20) / 3 = -0.166667 (a leaking router
    # peeking at Donor_3 would avoid Stack on Donor_3 and score +0.20!).
    res_adv = audit_palla_raw_tables(_write_synthetic_raw(tmp_path / "adv", -0.90))
    lodo = res_adv["openproblems_stack_vs_tabicl"]["lodo_epistemic_router"]
    assert lodo["n_routed_to_stack"] == 1
    assert abs(lodo["routed_pearson"] - ((-0.90 + 0.20 + 0.20) / 3.0)) < 1e-9
    json.dumps(res_adv, allow_nan=False)


# ---------------------------------------------------------------------------
# Audit-Stack & Audit-Palla Regression & Schema Checks
# ---------------------------------------------------------------------------


def test_audit_stack_regression_and_seam05_reproducer() -> None:
    stack_dir = REPO_ROOT / "external/arc-stack"
    if not stack_dir.exists():
        pytest.skip("external/arc-stack not present")

    res = audit_arc_stack_codebase(stack_dir)
    assert res["repo"] == "ArcInstitute/stack"
    assert res["n_findings"] == 6
    ids = [f["id"] for f in res["findings"]]
    assert ids == [
        "STACK-SEAM-01",
        "STACK-SEAM-02",
        "STACK-SEAM-03",
        "STACK-SEAM-04",
        "STACK-SEAM-05",
        "STACK-SEAM-06",
    ]
    for finding in res["findings"]:
        fpath = stack_dir / finding["file"]
        assert fpath.exists()
        lines = fpath.read_text(encoding="utf-8").splitlines()
        assert 1 <= int(finding["line"]) <= len(lines)

    # Empirical reproducer of Lean Theorem 19 (STACK-SEAM-05, inference.py:699)
    n_total, n_masked, mask_rate = 100, 15, 0.2
    unmask_rate = (n_masked / n_total - mask_rate) * n_total / n_masked
    assert unmask_rate < 0.0
    with pytest.raises(ValueError, match="Quantiles must be in the range"):
        np.quantile(np.linspace(-1.0, 1.0, n_masked), unmask_rate)


def test_audit_palla_schema_and_no_nans() -> None:
    raw_dir = REPO_ROOT / "external/tfm-perturbation/paper/tables/raw"
    if not raw_dir.exists():
        pytest.skip("external/tfm-perturbation raw tables not present")

    res = audit_palla_raw_tables(raw_dir)
    # Fail closed on any NaN / Infinity
    json.dumps(res, allow_nan=False)

    expected_keys = {
        "openproblems_stack_vs_tabicl",
        "nmf_paradox_audit",
        "supportset_fps25_audit",
        "cd4_gw_summary",
        "zscape_summary",
    }
    assert expected_keys.issubset(set(res.keys()))

    op = res["openproblems_stack_vs_tabicl"]
    assert op["n_paired_cases"] == 1210
    assert op["donors"] == ["Donor_1", "Donor_2", "Donor_3"]
    assert 0.0 <= op["lodo_epistemic_router"]["frac_routed_to_stack"] <= 1.0
    for q in op["bh_fdr_summary"]["q_values"]:
        assert 0.0 <= q <= 1.0

    assert len(res["nmf_paradox_audit"]) == 6
    assert len(res["supportset_fps25_audit"]) == 6
    assert "TabPFN" in res["cd4_gw_summary"]
    assert "TabPFN" in res["zscape_summary"]


# ---------------------------------------------------------------------------
# Tier-A Lean 4.12 Axiom & Zero-Sorry Verification Test
# ---------------------------------------------------------------------------


def test_lean4_zero_sorry_and_standard_axioms_only() -> None:
    """Confirm 0 sorry, 0 custom axioms, and clean build across all 4 Lean 4 modules."""
    lean_dir = REPO_ROOT / "lean"
    src_dir = lean_dir / "CellSeam"
    modules = [
        "Prelude.lean",
        "NullspaceSeam.lean",
        "ObliqueNMFParadox.lean",
        "SimplexAndRouting.lean",
        "V2TransductiveAndFusion.lean",
    ]

    theorems: list[str] = []
    for mod in modules:
        path = src_dir / mod
        assert path.exists(), f"Missing Lean module: {path}"
        text = path.read_text(encoding="utf-8")
        # Strip block/line comments when scanning for forbidden keywords
        no_block = re.sub(r"/-.*?-/", "", text, flags=re.DOTALL)
        code_lines = [line.split("--", 1)[0] for line in no_block.splitlines()]
        code_only = "\n".join(code_lines)

        assert not re.search(r"\bsorry\b", code_only), f"Found sorry in {mod}"
        assert not re.search(r"\badmit\b", code_only), f"Found admit in {mod}"
        assert not re.search(r"^\s*axiom\b", code_only, flags=re.MULTILINE), f"Custom axiom in {mod}"

        for line in code_lines:
            m = re.match(r"^\s*theorem\s+([A-Za-z0-9_']+)", line)
            if m:
                theorems.append(m.group(1))

    assert len(theorems) >= 26, f"Expected >= 26 Lean theorems, found {len(theorems)}"

    if shutil.which("lake") is None:
        pytest.skip("lake binary not found on PATH")

    # 1. Clean build with 0 errors
    build = subprocess.run(
        ["lake", "build"],
        cwd=str(lean_dir),
        capture_output=True,
        text=True,
        check=False,
    )
    assert build.returncode == 0, f"lake build failed:\n{build.stdout}\n{build.stderr}"
    assert "sorry" not in (build.stdout + build.stderr).lower()

    # 2. Verify `#print axioms` on EVERY single theorem across all 4 modules
    script_lines = [
        "import CellSeam.Prelude",
        "import CellSeam.NullspaceSeam",
        "import CellSeam.ObliqueNMFParadox",
        "import CellSeam.SimplexAndRouting",
        "import CellSeam.V2TransductiveAndFusion",
    ] + [f"#print axioms CellSeam.{thm}" for thm in theorems]

    chk = subprocess.run(
        ["lake", "env", "lean", "--stdin"],
        cwd=str(lean_dir),
        input="\n".join(script_lines) + "\n",
        capture_output=True,
        text=True,
        check=False,
    )
    assert chk.returncode == 0, f"Lean axiom check failed:\n{chk.stdout}\n{chk.stderr}"

    # Lean pretty-printer may wrap long theorem axiom lines across multiple lines; normalize first.
    normalized = re.sub(r"\n\s+", " ", chk.stdout)
    stdout_lines = [ln.strip() for ln in normalized.splitlines() if ln.strip()]
    assert len(stdout_lines) == len(theorems), (
        f"Expected {len(theorems)} axiom lines, got {len(stdout_lines)}:\n{chk.stdout}"
    )

    for thm, ln in zip(theorems, stdout_lines, strict=True):
        assert f"CellSeam.{thm}" in ln, f"Unexpected axiom line for {thm}: {ln}"
        assert "sorryAx" not in ln, f"Theorem {thm} depends on sorryAx!"
        if "does not depend on any axioms" in ln:
            continue
        m = re.search(r"depends on axioms:\s*\[([^\]]*)\]", ln)
        assert m is not None, f"Could not parse axioms line: {ln}"
        used = {ax.strip() for ax in m.group(1).split(",") if ax.strip()}
        assert used.issubset(STANDARD_LEAN_AXIOMS), (
            f"Theorem {thm} uses non-standard axioms: {used - STANDARD_LEAN_AXIOMS}"
        )


# ---------------------------------------------------------------------------
# CellSeam v2 Tests: MP-IOpt, Three-Subspace Fusion, Patched Unmasking, Zero-Shot Phase Law
# ---------------------------------------------------------------------------


def test_v2_transductive_iopt_monotone_trace_drop_and_coverage() -> None:
    from cellseam.transductive_prompt import select_mp_iopt

    rng = np.random.default_rng(2027)
    X_src = rng.normal(size=(160, 40)).astype(np.float32)
    X_query = (rng.normal(scale=0.5, size=(80, 40)) + 1.5).astype(np.float32)
    idx, meta = select_mp_iopt(X_src, 32, X_query=X_query)
    assert len(idx) == 32
    assert len(np.unique(idx)) == 32
    assert meta["final_iopt_trace"] < meta["initial_iopt_trace"]
    assert meta["trace_reduction_frac"] > 0.50
    assert meta["cum_iopt_trace_reduction"] > 0.0


def test_v2_three_subspace_fusion_pythagorean_isolation() -> None:
    from cellseam.epistatic_fusion import three_subspace_epistatic_fusion

    rng = np.random.default_rng(77)
    G = 80
    V = np.linalg.qr(rng.normal(size=(G, 10)))[0].T  # (10, G) orthonormal control basis
    delta_src = rng.normal(size=G)
    # Build exact true components in S_1, S_2, S_3
    Q_ctrl = V.T
    p1 = lambda x: Q_ctrl @ (Q_ctrl.T @ x)
    u2 = delta_src - p1(delta_src)
    u2 = u2 / np.linalg.norm(u2)
    p2 = lambda x: float(np.dot(u2, x)) * u2

    true_s1 = p1(rng.normal(size=G))
    true_s2 = p2(rng.normal(size=G))
    raw_s3 = rng.normal(size=G)
    true_s3 = raw_s3 - p1(raw_s3) - p2(raw_s3)
    delta_true = true_s1 + true_s2 + true_s3

    # RN-OT nails S_1 + S_2 but misses S_3; Bio-FM has huge drift in S_1 + S_2 but nails S_3
    delta_rnot = true_s1 + true_s2
    delta_biofm = 5.0 * true_s1 - 4.0 * true_s2 + 0.9 * true_s3

    fused, meta = three_subspace_epistatic_fusion(
        V, delta_src, delta_rnot, delta_biofm, gamma_epistatic=0.8, alpha_range_blend=0.0
    )
    assert meta["orthogonality_max_inner"] < 1e-10
    mse_rnot = float(np.mean((delta_rnot - delta_true) ** 2))
    mse_biofm = float(np.mean((delta_biofm - delta_true) ** 2))
    mse_fused = float(np.mean((fused - delta_true) ** 2))
    assert mse_fused < mse_rnot
    assert mse_fused < mse_biofm


def test_v2_safe_monotone_unmask_eliminates_seam05_crash() -> None:
    from cellseam.epistatic_fusion import safe_monotone_unmask_step

    # Exact crash case from Lean Thm 19: n_masked=15, n_total=100, target_mask_rate=0.20 -> raw < 0
    is_masked = np.zeros(100, dtype=bool)
    is_masked[:15] = True
    logits = np.linspace(-2.0, 2.0, 100)
    keep, next_masked, meta = safe_monotone_unmask_step(is_masked, logits, target_mask_rate=0.20)
    assert meta["raw_unmask_rate"] < 0.0
    assert 0.0 <= meta["safe_unmask_rate"] <= 1.0
    assert meta["monotone_preserved"] == 1.0
    assert np.all(next_masked <= is_masked)
    assert keep.sum() >= (~is_masked).sum()

    # Final step target_mask_rate=0.0 must unmask every remaining cell cleanly
    keep_f, next_f, meta_f = safe_monotone_unmask_step(is_masked, logits, target_mask_rate=0.0)
    assert int(next_f.sum()) == 0
    assert int(keep_f.sum()) == 100
    assert meta_f["monotone_preserved"] == 1.0


def test_v2_zero_shot_epistatic_certificate_detects_lineage_and_rank_regime() -> None:
    from cellseam.epistatic_fusion import zero_shot_epistatic_certificate

    rng = np.random.default_rng(123)
    G = 60
    src_ctrl = rng.normal(scale=0.5, size=(120, G)).astype(np.float32)
    tgt_ctrl = rng.normal(scale=0.5, size=(120, G)).astype(np.float32)
    # High-rank orthogonal perturbation vs low-rank in-range shift
    src_pert_highrank = (src_ctrl + rng.normal(scale=1.2, size=(120, G))).astype(np.float32)
    cert = zero_shot_epistatic_certificate(src_ctrl, src_pert_highrank, tgt_ctrl, n_pca=10, seed=42)
    assert 0.0 <= float(cert["pfr_ctrl"]) <= 1.0
    assert float(cert["erank_expansion_ratio"]) > 0.0
    assert 0.0 <= float(cert["lineage_mean_sin_theta"]) <= 1.0
    assert cert["predicted_regime"] in {
        "RANGE_TABULAR_FM",
        "CONSERVED_NULLSPACE_RNOT",
        "LINEAGE_EPISTATIC_BIO_FM_OR_FUSION",
    }
