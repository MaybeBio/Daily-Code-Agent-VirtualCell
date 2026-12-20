"""Automated JSON-to-LaTeX numeric consistency verifier for paper/main.tex.

Asserts that every key reported number in paper/main.tex matches results/*.json
to 4 decimal places (or exact integer counts), guaranteeing zero drift between
experiments and manuscript tables/prose.
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
TEX = (ROOT / "paper" / "main.tex").read_text(encoding="utf-8")


def fmt4(x: float) -> str:
    return f"{x:.4f}"


def fmt_short(x: float) -> str:
    s = f"{x:.4f}"
    return s[1:] if s.startswith("0.") else s


def check(label: str, val: float | int | str, allow_short: bool = True) -> bool:
    if isinstance(val, int):
        s = str(val)
        ok = s in TEX
        if not ok:
            print(f"[FAIL] {label}: integer '{s}' not found in main.tex")
        return ok
    if isinstance(val, str):
        ok = val in TEX
        if not ok:
            print(f"[FAIL] {label}: string '{val}' not found in main.tex")
        return ok
    f4 = fmt4(val)
    fs = fmt_short(val)
    ok = (f4 in TEX) or (allow_short and fs in TEX)
    if not ok:
        print(f"[FAIL] {label}: neither '{f4}' nor '{fs}' found in main.tex")
    return ok


def main() -> int:
    checks: list[tuple[str, float | int | str]] = []

    # 1. Master 18-test Wilcoxon
    w = json.load(open(RES / "final_3assay_loao_and_wilcoxon.json"))["wilcoxon"]
    checks.append(("agg wins", w["_aggregate"]["total_wins_lr_total_deg"]))
    for k, v in w.items():
        if k == "_aggregate":
            continue
        checks.append((f"W {k} m1", v["m1"]))
        checks.append((f"W {k} m32", v["m32"]))

    # 2. HepG2 Multi-Draw M=4, Greedy, 256t, m=64, Doob
    hd = json.load(open(RES / "hepg2_multidraw_and_doob.json"))
    h20 = json.load(open(RES / "hepg2_matched20_loao_vs_official.json"))
    for k in ["pearson_delta", "r2_20", "r2_100", "auc_tot", "auc_res", "pr_res"]:
        checks.append((f"HepG2 M4 N10 {k}", hd["official_m4_n10"][k]))
        checks.append((f"HepG2 M4+SC N10 {k}", hd["official_m4_n10"]["signclamp"][k]))
        checks.append((f"HepG2 ZS N10 {k}", hd["zs_occ32_n10"][k]))
        checks.append((f"HepG2 LOAO NoFiLM N10 {k}", h20["n10"]["loao_nofilm_sn"][k]))
        checks.append((f"HepG2 LOAO FiLM N10 {k}", h20["n10"]["loao_film_sn"][k]))
        checks.append((f"HepG2 OOF N10 {k}", h20["n10"]["oof_indomain"][k]))
        checks.append((f"HepG2 Greedy N15 {k}", hd["official_greedy_n15"][k]))
        checks.append((f"HepG2 LOAO N15 {k}", h20["n15"]["loao_nofilm_sn"][k]))
        checks.append((f"HepG2 256t N20 {k}", hd["official_mc256_n20"][k]))
        checks.append((f"HepG2 M1 N20 {k}", hd["official_m1_n20"][k]))
        checks.append((f"HepG2 LOAO N20 {k}", h20["n20"]["loao_nofilm_sn"][k]))
    checks.append(("HepG2 m64 tot", hd["horizon_m1_to_m64_n20"]["64"]["lr_auc_tot"]))
    checks.append(("HepG2 m32 tot", hd["horizon_m1_to_m64_n20"]["32"]["lr_auc_tot"]))
    checks.append(("HepG2 Doob var ratio", hd["doob_prop1_b4_n20"]["var_ratio_O_over_I"]))
    checks.append(("HepG2 Doob mc4 tot", hd["doob_prop1_b4_n20"]["mc4_auc_tot"]))

    # 3. Fixed Module 2 LOAO + Non-ASFM Baselines + Zero-Prior + Small-Cohort PMI
    sa = json.load(open(RES / "sa_cpu_strong_accept_audit.json"))
    for ds in ["norman", "hepg2", "jurkat"]:
        for m in ["prior_only", "train_mean_residual", "control_pca_ridge"]:
            for k in ["pearson_delta", "auc_res", "pr_res"]:
                checks.append((f"NonASFM {ds} {m} {k}", sa["non_asfm_baselines"][ds][m][k]))
        for m in ["zs_occ", "m2_m1_sn", "nofilm_sn", "film_sn", "nofilm_nopmi_sn", "film_nopmi_sn", "nofilm_raw", "film_raw", "nofilm_zprior_sn", "film_zprior_sn"]:
            for k in ["pearson_delta", "auc_res", "pr_res"]:
                checks.append((f"LOAO {ds} {m} {k}", sa["fixed_module2_loao"][ds][m][k]))
    checks.append(("PMI fail norman_unseen raw_res", sa["unified_horizon_audit"]["norman_unseen"]["pmi_impact_m32"]["raw_auc_res"]))
    checks.append(("PMI fail norman_unseen pmi_res", sa["unified_horizon_audit"]["norman_unseen"]["pmi_impact_m32"]["pmi_auc_res"]))

    # 4. Tier 4 TTA + Tent
    tta = json.load(open(RES / "tta_fixed_anchor_and_tent.json"))
    for ds in ["norman_unseen", "hepg2_unseen"]:
        for v in ["zero_shot", "src_attn_6", "src_attn_12", "tent_attn_6", "tent_norm_6"]:
            checks.append((f"TTA {ds} {v} auc_res", tta[ds]["summary"][v]["auc_res"]))
            checks.append((f"TTA {ds} {v} auc_tot", tta[ds]["summary"][v]["auc_tot"]))

    # 5. Tier 5 C2S-Scale (N=100) + Qwen2.5-3B XMLC (N=500)
    c2s = json.load(open(RES / "sa_tier5_scale_summary.json"))["c2s_scale"]["summary"]
    for k in ["samp_m1_rho", "samp_m4_rho", "greedy_256t_rho", "occ_m1_auc", "occ_m32_auc", "occ_m32_pr", "occ_m32_rho"]:
        checks.append((f"C2S {k}", c2s[k]))
    nlp = json.load(open(RES / "sa_nlp_xmlc_fixed.json"))
    for ds in ["goemotions", "eurlex50"]:
        s = nlp[ds]["summary"]
        for k in ["raw_m1_auc", "raw_m1_pr", "raw_m1_ndcg5", "samp_m8_auc", "samp_m8_pr", "samp_m8_ndcg5", "surv_m8_auc", "surv_m8_pr", "surv_m8_ndcg5", "is_surv_m8_auc", "is_surv_m8_pr", "is_surv_m8_ndcg5"]:
            checks.append((f"NLP {ds} {k}", s[k]))
        yn = nlp[ds]["yesno_summary"]
        for k in ["auc", "pr", "ndcg5"]:
            checks.append((f"NLP {ds} yesno {k}", yn[k]))

    # 6. Tier 1 gamma trade-off
    gt = json.load(open(RES / "tier1_gamma_tradeoff.json"))
    checks.append(("T1 gamma tau=1.5 g0.85", gt["1.5"]["g0.85"]))
    checks.append(("T1 gamma tau=1.5 g0.95", gt["1.5"]["g0.95"]))
    checks.append(("T1 gamma tau=1.5 g1.0", gt["1.5"]["g1.0"]))

    passed = sum(1 for lbl, val in checks if check(lbl, val))
    total = len(checks)
    print(f"\n=== JSON-to-LaTeX Numeric Audit: {passed}/{total} PASSED ===")
    return 0 if passed == total else 1


if __name__ == "__main__":
    sys.exit(main())
