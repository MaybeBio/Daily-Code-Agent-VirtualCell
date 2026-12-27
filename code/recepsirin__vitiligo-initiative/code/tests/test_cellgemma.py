"""Unit tests for CellGemma prompt formatting, residual parsing, Stage-2 decoder, and Gate 1 metrics."""

from __future__ import annotations

import numpy as np
import pytest

from vitiligo.cellgemma.baselines import GroundTruthDEG
from vitiligo.cellgemma.benchmark import (
    IFN_JAK_MODULE,
    GroupSeparationMetrics,
    GSE272551Eval,
    compute_predicted_trm_delta,
    decide_gate1_verdict,
    evaluate_group_separation,
    evaluate_gse272551_prediction,
    score_module,
)
from vitiligo.cellgemma.decoder import (
    PREAMBLE,
    build_decoder_features,
    build_prompt,
    canonicalize_smiles,
    compute_mean_baseline,
    create_expression_decoder,
    format_crispr_perturbation,
    format_cytokine_perturbation,
    format_drug_perturbation,
    normalize_to_log1p,
    parse_residual_tokens,
    reconstruct_expression,
    wrap_gemma4_turn,
)


def test_prompt_matches_official_cellgemma_template() -> None:
    genes = ["CXCL10", "STAT1", "MITF", "GAPDH"]
    ctrl = np.array([1.2, 2.5, 0.0, 4.1], dtype=np.float32)
    base = np.array([1.1, 2.6, 0.2, 4.0], dtype=np.float32)
    pert = format_drug_perturbation(
        "Ruxolitinib",
        "C1CCC(C1)C(CC#N)N2C=C(C=N2)C3=C4C=CNC4=NC=N3",
        concentration_um=1.0,
    )
    prompt = build_prompt(pert, genes, ctrl, base, top_k=1000)

    assert prompt.startswith(PREAMBLE)
    assert "Drug name: Ruxolitinib\n" in prompt
    assert "Concentration: 1 uM\n" in prompt
    assert "Source: GAPDH STAT1 CXCL10\n" in prompt  # MITF == 0 excluded
    assert "Mean Global prediction: GAPDH STAT1 CXCL10 MITF\nTarget: " in prompt

    wrapped = wrap_gemma4_turn(prompt)
    assert wrapped.startswith("<bos><|turn>user\n")
    assert wrapped.endswith("<turn|>\n<|turn>model\n")


def test_smiles_salt_stripping_and_validation() -> None:
    stripped = canonicalize_smiles("CN1CCNCC1.OS(=O)(=O)O", strip_salts=True)
    assert "." not in stripped
    assert "N" in stripped

    with pytest.raises(ValueError):
        canonicalize_smiles("")


def test_crispr_and_cytokine_formatters() -> None:
    assert (
        format_crispr_perturbation("JAK1", "JAK1 functional STAT1")
        == "Gene knockdown: JAK1 functional STAT1"
    )
    assert (
        format_cytokine_perturbation("IFNG", "IFNG signals via IFNGR1") == "IFNG signals via IFNGR1"
    )
    assert format_cytokine_perturbation("IFNG", "signals via IFNGR1") == "IFNG signals via IFNGR1"


def test_normalize_to_log1p_exact_target_sum() -> None:
    genes = ["A", "B", "C"]
    vec = normalize_to_log1p({"a": 100.0, "b": 300.0, "ignored": 999.0}, genes, target_sum=1543.0)
    assert vec.shape == (3,)
    assert vec[2] == pytest.approx(0.0)
    assert float(np.expm1(vec).sum()) == pytest.approx(1543.0, rel=1e-4)

    baseline = compute_mean_baseline(vec, genes, {"A": -100.0, "B": 0.25})
    assert baseline[0] == pytest.approx(0.0)  # clamped non-negative
    assert baseline[1] == pytest.approx(vec[1] + 0.25, rel=1e-5)


def test_parse_residual_tokens_deduplicates_and_preserves_order() -> None:
    g2i = {"CXCL10": 0, "STAT1": 1, "MITF": 2, "TYR": 3}
    raw = "+MITF -CXCL10 +MITF -UNKNOWN +TYR -STAT1 badtoken +"
    up, down = parse_residual_tokens(raw, g2i)
    assert up == ["MITF", "TYR"]
    assert down == ["CXCL10", "STAT1"]

    feats, ctrl_vals, idxs = build_decoder_features(
        up, down, g2i, np.array([1.0, 2.0, 0.5, 0.8], dtype=np.float32), is_truncated=False
    )
    assert feats.shape == (4, 12)
    assert idxs == [2, 3, 0, 1]
    assert ctrl_vals.tolist() == pytest.approx([0.5, 0.8, 1.0, 2.0])
    # First entry: is_up=1, rank=0, n_up=2, n_dn=2, task_oh=[0..0, 1]
    assert feats[0, :4].tolist() == pytest.approx([1.0, 0.0, 2.0, 2.0])
    assert feats[0, 4:].tolist() == pytest.approx([0, 0, 0, 0, 0, 0, 0, 1])


def test_expression_decoder_keeps_predictions_non_negative() -> None:
    torch = pytest.importorskip("torch")
    decoder = create_expression_decoder(12, [32, 32, 32]).eval()
    genes = ["CXCL10", "STAT1", "MITF", "TYR"]
    ctrl = np.array([1.5, 2.0, 0.3, 0.1], dtype=np.float32)
    base = np.array([1.4, 2.1, 0.3, 0.1], dtype=np.float32)
    up, down, res_vec, pred_expr, pred_lfc = reconstruct_expression(
        raw_text="+MITF +TYR -CXCL10 -STAT1",
        genes=genes,
        ctrl_expr=ctrl,
        baseline=base,
        decoder=decoder,
        is_truncated=False,
    )
    assert up == ["MITF", "TYR"]
    assert down == ["CXCL10", "STAT1"]
    assert pred_expr.shape == (4,)
    assert np.all(pred_expr >= 0.0)
    assert pred_lfc == pytest.approx(pred_expr - ctrl, rel=1e-5)
    assert res_vec.shape == (4,)
    _ = torch


def test_module_scoring_and_trm_delta() -> None:
    genes = [
        *IFN_JAK_MODULE,
        "CD8A",
        "CD8B",
        "ITGAE",
        "CD69",
        "CXCR6",
        "IL2RB",
        "IL15RA",
        "GZMB",
        "PRF1",
        "CCR7",
        "SELL",
        "S1PR1",
        "ACTB",
        "GAPDH",
        "RPLP0",
    ]
    ctrl = np.full(len(genes), 1.5, dtype=np.float32)
    pred = ctrl.copy()
    # Suppress CXCL9, CXCL10, STAT1, CD69, ITGAE
    for g in ("CXCL9", "CXCL10", "STAT1", "CD69", "ITGAE"):
        pred[genes.index(g)] = 0.2
    lfc = pred - ctrl

    mod = score_module(
        genes=genes,
        predicted_lfc=lfc,
        residual_vec=lfc,
        up_genes=[],
        down_genes=["CXCL10", "CXCL9", "STAT1"],
        module_genes=IFN_JAK_MODULE,
    )
    assert mod.mean_lfc < 0.0
    assert mod.n_down_hits == 3
    assert mod.rank_score < 0.0

    trm = compute_predicted_trm_delta(genes=genes, ctrl_expr=ctrl, predicted_expr=pred)
    assert trm["delta_trm_score"] < 0.0


def test_gse272551_eval_and_group_separation() -> None:
    genes = ["G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "G9", "G10"]
    gt = {
        g: GroundTruthDEG(gene=g, log2fc=val, padj=0.01, pvalue=0.001, base_mean=100.0)
        for g, val in zip(
            genes, [2.0, 1.5, 1.2, 0.9, 0.5, -0.6, -1.0, -1.3, -1.7, -2.2], strict=True
        )
    }
    pred_lfc = np.array([1.8, 1.4, 1.0, 0.7, 0.4, -0.5, -0.9, -1.2, -1.6, -2.0], dtype=np.float32)
    mean_lfc = np.zeros(10, dtype=np.float32)
    ev = evaluate_gse272551_prediction(
        drug_name="crisaborole",
        ground_truth_arm="crisaborole",
        concentration_um=5.0,
        genes=genes,
        predicted_lfc=pred_lfc,
        mean_shift_lfc=mean_lfc,
        up_genes=["G1", "G2", "G3", "G4", "G5"],
        down_genes=["G10", "G9", "G8", "G7", "G6"],
        ground_truth=gt,
    )
    assert ev.pearson_cellgemma > 0.95
    assert ev.residual_sign_accuracy == 1.0
    assert ev.beats_mean_shift is True

    sep = evaluate_group_separation(
        metric_name="test",
        pos_scores=[-0.4, -0.35, -0.3, -0.25, -0.2, -0.15],
        neg_scores=[0.05, 0.1, 0.2, 0.3],
        lower_is_better=True,
    )
    assert sep.auroc == 1.0
    assert sep.mannwhitney_p < 0.01


def test_gate1_decision_logic_cases() -> None:
    good_1a = GSE272551Eval(
        drug_name="crisaborole",
        ground_truth_arm="crisaborole",
        concentration_um=5.0,
        n_overlap_degs=200,
        pearson_cellgemma=0.35,
        pearson_pvalue=0.001,
        pearson_mean_shift=0.05,
        spearman_cellgemma=0.3,
        n_residual_overlap=40,
        n_residual_concordant=28,
        residual_sign_accuracy=0.70,
        residual_sign_pvalue=0.01,
        beats_mean_shift=True,
    )
    bad_1a = GSE272551Eval(
        drug_name="crisaborole",
        ground_truth_arm="crisaborole",
        concentration_um=5.0,
        n_overlap_degs=200,
        pearson_cellgemma=0.02,
        pearson_pvalue=0.8,
        pearson_mean_shift=0.05,
        spearman_cellgemma=0.01,
        n_residual_overlap=10,
        n_residual_concordant=5,
        residual_sign_accuracy=0.50,
        residual_sign_pvalue=1.0,
        beats_mean_shift=False,
    )
    good_1b = {"pbmc": GroupSeparationMetrics("pbmc", 6, 4, -0.15, 0.02, 0.88, 21.0, 0.019, True)}
    bad_1b = {"pbmc": GroupSeparationMetrics("pbmc", 6, 4, 0.01, 0.02, 0.50, 12.0, 0.5, True)}

    assert (
        decide_gate1_verdict(
            sanity_passed=True, track1a_evals=[good_1a], track1b_separations=good_1b
        )["verdict"]
        == "PASS"
    )
    assert (
        decide_gate1_verdict(
            sanity_passed=True, track1a_evals=[bad_1a], track1b_separations=good_1b
        )["verdict"]
        == "PARTIAL_PASS"
    )
    assert (
        decide_gate1_verdict(
            sanity_passed=True, track1a_evals=[bad_1a], track1b_separations=bad_1b
        )["verdict"]
        == "FAIL"
    )
    assert (
        decide_gate1_verdict(
            sanity_passed=False, track1a_evals=[good_1a], track1b_separations=good_1b
        )["verdict"]
        == "INFRASTRUCTURE_ERROR"
    )


def test_screen_enforces_gate1_stop_rule(tmp_path: object) -> None:
    import json
    from pathlib import Path

    from vitiligo.cellgemma.benchmark import run_candidate_screen

    g1_path = Path(str(tmp_path)) / "gate1.json"
    g1_path.write_text(json.dumps({"decision": {"verdict": "FAIL"}}), encoding="utf-8")
    with pytest.raises(RuntimeError, match="stop rule"):
        run_candidate_screen(gate1_json=g1_path, allow_failed_gate1=False)


def test_pseudobulk_log2fc_and_immune_gate_decision() -> None:
    from vitiligo.cellgemma.baselines import BaselineProfile, compute_pseudobulk_log2fc
    from vitiligo.cellgemma.immune_benchmark import decide_immune_gate_verdict

    case = BaselineProfile("c", "c", "GSE", "t", 10, 1, {"IFNG": 400.0, "GAPDH": 600.0})
    ctrl = BaselineProfile("k", "k", "GSE", "t", 10, 1, {"IFNG": 100.0, "GAPDH": 900.0})
    lfc = compute_pseudobulk_log2fc(case, ctrl)
    assert lfc["IFNG"] > 1.5
    assert lfc["GAPDH"] < 0.0

    rows_pass = [
        {"cytokine_label": "IFNG", "ifn_jak_module": {"mean_lfc": 0.25, "n_up_hits": 7}},
        {"cytokine_label": "IFNG+IL15", "ifn_jak_module": {"mean_lfc": 0.30, "n_up_hits": 8}},
    ]
    sep_2a_ok = GroupSeparationMetrics("2a", 4, 3, 0.22, -0.02, 1.0, 12.0, 0.028, False)
    sep_2a_bad = GroupSeparationMetrics("2a", 4, 3, 0.02, 0.01, 0.5, 6.0, 0.5, False)
    sep_2b_ok = GroupSeparationMetrics("2b", 8, 6, -0.15, 0.0, 0.90, 44.0, 0.005, True)
    sep_2b_bad = GroupSeparationMetrics("2b", 8, 6, 0.0, 0.0, 0.50, 24.0, 0.5, True)

    assert (
        decide_immune_gate_verdict(
            track2a_pbmc_rows=rows_pass,
            track2a_pbmc_sep=sep_2a_ok,
            track2b_sep_skin_cyto=sep_2b_ok,
            track2b_sep_all_cyto=sep_2b_ok,
            track2b_sep_skin_trm=sep_2b_bad,
            track2b_sep_all_trm=sep_2b_bad,
        )["verdict"]
        == "PASS"
    )
    assert (
        decide_immune_gate_verdict(
            track2a_pbmc_rows=rows_pass,
            track2a_pbmc_sep=sep_2a_ok,
            track2b_sep_skin_cyto=sep_2b_bad,
            track2b_sep_all_cyto=sep_2b_bad,
            track2b_sep_skin_trm=sep_2b_bad,
            track2b_sep_all_trm=sep_2b_bad,
        )["verdict"]
        == "PARTIAL_PASS_CYTOKINES_ONLY"
    )
    assert (
        decide_immune_gate_verdict(
            track2a_pbmc_rows=rows_pass,
            track2a_pbmc_sep=sep_2a_bad,
            track2b_sep_skin_cyto=sep_2b_ok,
            track2b_sep_all_cyto=sep_2b_ok,
            track2b_sep_skin_trm=sep_2b_bad,
            track2b_sep_all_trm=sep_2b_bad,
        )["verdict"]
        == "PARTIAL_PASS_CRISPR_ONLY"
    )
    assert (
        decide_immune_gate_verdict(
            track2a_pbmc_rows=rows_pass,
            track2a_pbmc_sep=sep_2a_bad,
            track2b_sep_skin_cyto=sep_2b_bad,
            track2b_sep_all_cyto=sep_2b_bad,
            track2b_sep_skin_trm=sep_2b_bad,
            track2b_sep_all_trm=sep_2b_bad,
        )["verdict"]
        == "FAIL"
    )


def test_cure_screen_classification_and_rescue_metrics() -> None:
    from vitiligo.cellgemma.cure_screen import (
        classify_escape_driver,
        evaluate_combinatorial_rescue,
    )

    assert classify_escape_driver(1.03, 11, 0.24) == "high_potency_escape_driver"
    assert classify_escape_driver(0.32, 3, 0.01) == "moderate_amplifier"
    assert classify_escape_driver(0.05, 1, 0.00) == "minimal_or_non_driver"

    good = evaluate_combinatorial_rescue(
        storm_ifn_lfc=1.264,
        storm_delta_trm=0.140,
        combo_ifn_lfc=0.80,
        combo_delta_trm=0.05,
        combo_cyto_up_hits=["-PRF1", "-GZMA"],
    )
    assert good["meets_rescue_bar"] is True
    assert good["rescue_tier"] == "meaningful_in_silico_rescue"
    assert good["rescue_delta_ifn_lfc"] < -0.4

    toxic = evaluate_combinatorial_rescue(
        storm_ifn_lfc=1.264,
        storm_delta_trm=0.140,
        combo_ifn_lfc=0.80,
        combo_delta_trm=0.05,
        combo_cyto_up_hits=["+GZMB"],
    )
    assert toxic["meets_rescue_bar"] is False
    assert toxic["induces_cytotoxins"] is True


def test_robustness_statistics_and_hypothesis_verdicts() -> None:
    from vitiligo.cellgemma.robustness import (
        compare_two_arms,
        evaluate_robustness_hypotheses,
        summarize_samples,
    )

    s = summarize_samples([1.20, 1.25, 1.30, 1.22, 1.28])
    assert s["n"] == 5
    assert s["mean"] == pytest.approx(1.25, abs=1e-4)
    assert s["ci95_low"] < s["mean"] < s["ci95_high"]

    c_sig = compare_two_arms([0.88, 0.92, 0.95, 0.90, 0.94], [1.22, 1.26, 1.28, 1.24, 1.27])
    assert c_sig["delta_mean"] < -0.30
    assert c_sig["welch_p"] < 0.001
    assert c_sig["mannwhitney_p"] < 0.01
    assert c_sig["pct_reduction_vs_ref"] > 0.25

    c_null = compare_two_arms([1.24, 1.25, 1.26, 1.25, 1.25], [1.24, 1.25, 1.26, 1.25, 1.25])
    assert c_null["delta_mean"] == 0.0
    assert c_null["welch_p"] == pytest.approx(1.0)

    def _mk(
        delta_ifn: float, p_ifn: float, delta_trm: float = -0.04, p_trm: float = 0.01
    ) -> dict[str, dict[str, float]]:
        return {
            "ifn_jak_lfc": {
                "delta_mean": delta_ifn,
                "pct_reduction_vs_ref": -delta_ifn / 1.25,
                "welch_p": p_ifn,
            },
            "delta_trm_score": {
                "delta_mean": delta_trm,
                "pct_reduction_vs_ref": -delta_trm / 0.14,
                "welch_p": p_trm,
            },
        }

    arm_summaries = {
        "IFNG+IL15+IL1RN": {"cytotoxic_induction_seeds": 0},
        "IFNG+IL15+IL22": {"cytotoxic_induction_seeds": 0},
        "IFNG+IL15+IL4": {"cytotoxic_induction_seeds": 0},
        "IFNG+IL15+IL1B+IL1RN": {"cytotoxic_induction_seeds": 0},
    }
    contrasts = {
        "IFNG+IL15+IL1RN": _mk(-0.30, 0.002),
        "IFNG+IL15+IL22": _mk(-0.10, 0.20, -0.01, 0.40),
        "IFNG+IL15+IL4": _mk(-0.20, 0.01, 0.05, 0.10),
        "IFNG+IL15+IL1RN+IL22": _mk(-0.50, 0.0005),
        "IFNG+IL15+IL7": _mk(0.02, 0.70, 0.01, 0.60),
    }
    hyp = evaluate_robustness_hypotheses(
        arm_summaries=arm_summaries,
        contrasts_vs_storm=contrasts,
        triple_rescue_contrast=_mk(-0.28, 0.004),
        dual_vs_best_single_contrast=_mk(-0.20, 0.01),
        best_single_rescuer="IFNG+IL15+IL1RN",
    )
    assert hyp["h1_single_rescuer_replication"]["IFNG+IL15+IL1RN"]["verdict"] == "REPLICATED"
    assert (
        hyp["h1_single_rescuer_replication"]["IFNG+IL15+IL22"]["verdict"]
        == "UNREPLICATED_DOWNGRADE"
    )
    assert hyp["h1_single_rescuer_replication"]["IFNG+IL15+IL4"]["verdict"] == "REPLICATED"
    assert hyp["h2_triple_storm_il1b_rescue"]["verdict"] == "TRIPLE_STORM_RESCUED"
    assert hyp["h3_dual_rescue_synergy"]["verdict"] == "SYNERGISTIC"
    assert hyp["h4_specificity_control"]["verdict"] == "SPECIFIC"


def test_multidecoder_small_molecule_and_dong_verdicts() -> None:
    from vitiligo.cellgemma.multidecoder import (
        evaluate_dong_hypotheses,
        evaluate_small_molecule_decoder,
    )

    good_drug = GSE272551Eval(
        "crisaborole", "crisaborole", 5.0, 120, 0.35, 0.001, 0.05, 0.3, 30, 22, 0.73, 0.01, True
    )
    neg_drug = GSE272551Eval(
        "haloperidol", "crisaborole", 5.0, 120, 0.05, 0.5, 0.05, 0.02, 10, 5, 0.5, 1.0, False
    )
    bad_drug = GSE272551Eval(
        "crisaborole", "crisaborole", 5.0, 120, 0.08, 0.3, 0.05, 0.04, 10, 5, 0.5, 1.0, False
    )

    assert evaluate_small_molecule_decoder([good_drug, neg_drug])["verdict"] == "PASS"
    assert evaluate_small_molecule_decoder([bad_drug, neg_drug])["verdict"] == "FAIL"

    cal_rows = [
        {"cytokine_label": "IFNG", "ifn_jak_module": {"mean_lfc": 0.8, "n_up_hits": 10}},
        {"cytokine_label": "IFNG+IL15", "ifn_jak_module": {"mean_lfc": 1.1, "n_up_hits": 12}},
    ]
    arm_summaries = {
        "IFNG+IL15+IL1RN": {"ifn_jak_lfc": {"sd": 0.05}, "cytotoxic_induction_seeds": 0},
        "IFNG+IL15+IL10": {"ifn_jak_lfc": {"sd": 0.06}, "cytotoxic_induction_seeds": 0},
        "IFNG+IL15+IL4": {"ifn_jak_lfc": {"sd": 0.07}, "cytotoxic_induction_seeds": 0},
        "IFNG+IL15+IL1B+IL1RN": {"ifn_jak_lfc": {"sd": 0.08}, "cytotoxic_induction_seeds": 0},
    }

    def _c(d_ifn: float, p_ifn: float) -> dict[str, dict[str, float]]:
        return {
            "ifn_jak_lfc": {"delta_mean": d_ifn, "pct_reduction_vs_ref": -d_ifn, "welch_p": p_ifn},
            "delta_trm_score": {
                "delta_mean": -0.04 if d_ifn < -0.15 else 0.0,
                "pct_reduction_vs_ref": 0.2,
                "welch_p": p_ifn,
            },
        }

    dh = evaluate_dong_hypotheses(
        cal_rows=cal_rows,
        cal_auroc=1.0,
        cal_p=0.028,
        arm_summaries=arm_summaries,
        contrasts_vs_storm={
            "IFNG+IL15+IL1RN": _c(-0.30, 0.002),
            "IFNG+IL15+IL10": _c(-0.20, 0.01),
            "IFNG+IL15+IL4": _c(-0.02, 0.8),
            "IFNG+IL15+IL7": _c(0.05, 0.5),
        },
        triple_rescue_contrast=_c(-0.25, 0.005),
    )
    assert dh["track3b_calibration_verdict"] == "PASS"
    assert dh["d1_variance_vs_parse"]["verdict"] == "LOWER_VARIANCE_THAN_PARSE"
    assert dh["d2_combinatorial_rescues"]["IFNG+IL15+IL1RN"]["verdict"] == "REPLICATED_RESCUE"
    assert dh["d2_combinatorial_rescues"]["IFNG+IL15+IL4"]["verdict"] == "NOT_REPLICATED"
    assert dh["d3_triple_storm_rescue"]["verdict"] == "TRIPLE_STORM_RESCUED"
    assert dh["d4_specificity_control"]["verdict"] == "SPECIFIC"


def test_immunome_atlas_track4a_and_track4b_evaluators() -> None:
    from vitiligo.cellgemma.baselines import (
        GSE231794_HC_DONORS,
        GSE231794_PV_DONORS,
        IMMUNOME_LINEAGES,
    )
    from vitiligo.cellgemma.immunome_atlas import (
        IMMUNOME_DECODERS,
        TRACK4A_CYTOKINES,
        TRACK4B_CD8_CYTOKINES,
        TRACK4B_PBMC_CYTOKINES,
        evaluate_track4a_hypotheses,
        evaluate_track4b_hypotheses,
    )

    # Synthetic Track 4A rows matching all biological expectations
    t4a_rows: list[dict[str, object]] = []
    base_ifn = {
        "IFNG": 0.90,
        "IL15": 0.80,
        "IL7": 0.55,
        "IL2": 0.45,
        "IL1B": 0.15,
        "IL10": -0.10,
        "TGFB1": -0.05,
    }
    for dec in IMMUNOME_DECODERS:
        scale = 1.0 if dec == "parse" else 0.85
        for grp in ("pv", "hc"):
            for lin in IMMUNOME_LINEAGES:
                for cyt in TRACK4A_CYTOKINES:
                    ifn = base_ifn[cyt] * scale + (0.05 if lin in ("cd8", "nk") else 0.0)
                    mye = 0.65 * scale if (cyt == "IL1B" and lin == "mono_dc") else 0.05 * scale
                    treg = (
                        0.40 * scale if (lin == "treg" and cyt in ("IL2", "TGFB1", "IL10")) else 0.0
                    )
                    cyto = 0.50 * scale if (lin == "cd8" and cyt in ("IFNG", "IL15")) else 0.0
                    t4a_rows.append(
                        {
                            "decoder": dec,
                            "disease_group": grp,
                            "lineage": lin,
                            "cytokine": cyt,
                            "ifn_jak_lfc": ifn,
                            "trm_score_delta": 0.10 * ifn,
                            "treg_identity_lfc": treg,
                            "cd8_cytotoxic_lfc": cyto,
                            "trm_residency_lfc": 0.05,
                            "myeloid_inflammasome_lfc": mye,
                            "bcell_activation_lfc": 0.02,
                        }
                    )

    res4a = evaluate_track4a_hypotheses(t4a_rows)
    assert res4a["h_i1_dual_decoder_concordance"]["verdict"] == "PASS"
    assert res4a["h_i2a_il1b_myeloid_specificity"]["verdict"] == "PASS"
    assert res4a["h_i2b_treg_selectivity"]["verdict"] == "PASS"
    assert res4a["h_i3_gamma_c_lineage_redundancy"]["verdict"] == "PASS"
    assert len(res4a["consensus_matrix"]) == len(IMMUNOME_LINEAGES) * len(TRACK4A_CYTOKINES) * 2

    # Synthetic Track 4B rows: PV primed on IFNG in pbmc in both decoders, discordant on IL10
    t4b_rows: list[dict[str, object]] = []
    for dec in IMMUNOME_DECODERS:
        for comp, cyts in (("pbmc", TRACK4B_PBMC_CYTOKINES), ("cd8", TRACK4B_CD8_CYTOKINES)):
            for cyt in cyts:
                for idx, d in enumerate(GSE231794_PV_DONORS):
                    if comp == "pbmc" and cyt == "IFNG":
                        ifn_v = 1.05 + 0.01 * idx
                    elif comp == "pbmc" and cyt == "IL10":
                        ifn_v = (0.80 if dec == "parse" else 0.20) + 0.01 * idx
                    else:
                        ifn_v = 0.50 + 0.01 * idx
                    t4b_rows.append(
                        {
                            "decoder": dec,
                            "lineage": comp,
                            "disease_group": "pv",
                            "donor_id": d.upper(),
                            "cytokine": cyt,
                            "ifn_jak_lfc": ifn_v,
                            "trm_score_delta": 0.05,
                            "cd8_cytotoxic_lfc": 0.10,
                            "myeloid_inflammasome_lfc": 0.05,
                            "treg_identity_lfc": 0.02,
                        }
                    )
                for idx, d in enumerate(GSE231794_HC_DONORS):
                    if comp == "pbmc" and cyt == "IFNG":
                        ifn_v = 0.70 + 0.01 * idx
                    else:
                        ifn_v = 0.50 + 0.01 * idx
                    t4b_rows.append(
                        {
                            "decoder": dec,
                            "lineage": comp,
                            "disease_group": "hc",
                            "donor_id": d.upper(),
                            "cytokine": cyt,
                            "ifn_jak_lfc": ifn_v,
                            "trm_score_delta": 0.05,
                            "cd8_cytotoxic_lfc": 0.10,
                            "myeloid_inflammasome_lfc": 0.05,
                            "treg_identity_lfc": 0.02,
                        }
                    )

    res4b = evaluate_track4b_hypotheses(t4b_rows)
    by_c = {
        (c["compartment"], c["cytokine"], c["module"]): c["status"] for c in res4b["all_contrasts"]
    }
    assert by_c[("pbmc", "IFNG", "ifn_jak_lfc")] == "VALIDATED_PRIMING"
    assert by_c[("pbmc", "IL10", "ifn_jak_lfc")] == "DECODER_DISCORDANT"
    assert res4b["n_validated_donor_shifts"] >= 1


def test_score_immunome_prediction_real_dataclass() -> None:
    from vitiligo.cellgemma.engine import PerturbationResult
    from vitiligo.cellgemma.immunome_atlas import (
        BCELL_ACTIVATION_GENES,
        CD8_CYTOTOXIC_GENES,
        MYELOID_INFLAMMASOME_GENES,
        TREG_IDENTITY_GENES,
        TRM_RESIDENCY_NEG_GENES,
        TRM_RESIDENCY_POS_GENES,
        score_immunome_prediction,
    )

    genes = sorted(
        set(
            IFN_JAK_MODULE
            + TREG_IDENTITY_GENES
            + CD8_CYTOTOXIC_GENES
            + TRM_RESIDENCY_POS_GENES
            + TRM_RESIDENCY_NEG_GENES
            + MYELOID_INFLAMMASOME_GENES
            + BCELL_ACTIVATION_GENES
            + ("CXCL9", "CXCL10", "GZMB", "FOXP3", "ITGAE", "IL1B")
        )
    )
    g2i = {g: i for i, g in enumerate(genes)}
    n = len(genes)
    ctrl = np.full(n, 1.0, dtype=np.float32)
    lfc = np.zeros(n, dtype=np.float32)
    lfc[g2i["FOXP3"]] = 1.2
    lfc[g2i["IL2RA"]] = 1.0
    lfc[g2i["CXCL9"]] = 0.8
    pred = ctrl + lfc
    res = PerturbationResult(
        cache_key="abc123",
        model_id="google/cellgemma-e4b",
        dataset="parse",
        baseline_id="gse231794_pv_lineage_treg",
        perturbation_kind="cytokine",
        perturbation_name="CYTOKINE:IL2",
        perturbation_text="IL2",
        smiles=None,
        concentration_um=None,
        seed=42,
        temperature=0.7,
        max_new_tokens=512,
        is_truncated=False,
        input_tokens=100,
        output_tokens=20,
        elapsed_s=1.0,
        device="cpu",
        dtype="float32",
        raw_text="+FOXP3 +IL2RA +CXCL9",
        up_genes=["FOXP3", "IL2RA", "CXCL9"],
        down_genes=[],
        genes=genes,
        ctrl_expr=ctrl,
        baseline_expr=ctrl,
        residual_vec=lfc,
        predicted_expr=pred,
        predicted_lfc=lfc,
    )
    scored = score_immunome_prediction(
        res,
        track="track4a_lineage_atlas",
        lineage="treg",
        disease_group="pv",
    )
    assert scored["foxp3_lfc"] == pytest.approx(1.2, abs=1e-3)
    assert scored["foxp3_direction"] == "up"
    assert scored["treg_identity_up_hits"] == 2
    assert scored["ifn_jak_hits"] == 1
    assert scored["sign_collapse_kind"] == "pure_plus"
    assert scored["has_sign_collapse"] is True


def test_classify_sign_collapse_variants() -> None:
    from vitiligo.cellgemma.decoder import classify_sign_collapse

    assert classify_sign_collapse("+STAT1 -FOS +IRF1 -S100A8")["sign_collapse_kind"] == "none"
    assert classify_sign_collapse("+STAT1 -FOS +IRF1 -S100A8")["has_sign_collapse"] is False

    pure_p = classify_sign_collapse("+CD69 +IL18RAP +GEM")
    assert pure_p["sign_collapse_kind"] == "pure_plus"
    assert pure_p["has_sign_collapse"] is True
    assert pure_p["n_down_tokens"] == 0

    mid_p = classify_sign_collapse("+STAT1 -FOS +IRF1 +CXCL9 +CXCL10")
    assert mid_p["sign_collapse_kind"] == "midway_plus_tail"
    assert mid_p["has_sign_collapse"] is True
    assert mid_p["first_break_word_idx"] == 2

    mid_m = classify_sign_collapse("+STAT1 -FOS -S100A8 -S100A9")
    assert mid_m["sign_collapse_kind"] == "midway_minus_tail"
    assert mid_m["has_sign_collapse"] is True
    assert mid_m["first_break_word_idx"] == 1

    # Non-terminal + + followed later by a - gene is NOT a terminal sign collapse
    non_term = classify_sign_collapse("+STAT1 +IRF1 -FOS +CXCL9 -S100A8")
    assert non_term["sign_collapse_kind"] == "none"
    assert non_term["has_sign_collapse"] is False

    assert classify_sign_collapse("")["sign_collapse_kind"] == "empty"
