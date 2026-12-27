"""Replicate Consensus Validation (n=5, temperature=0.7) for cart-vs-cellgemma.

Quantifies stochastic sampling variance (mean +/- SD) and Mann-Whitney / Welch t-test
significance comparing Positive Control (TET2 KO) and Top Novel Hit (PTPN2 KO) against
the Loss-of-Function Negative Control (FOXO1 KO) on clinical PD CAR-T cells.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.stats import ttest_ind

from cellgemma_engine import CellGemmaEngine
from run_benchmark import compute_metrics

N_REPS = 5
TARGETS = [
    ("TET2", "Positive Control (Jung, Sci Adv 2024)"),
    ("PTPN2", "Top Novel Hit (Stage 1 #1)"),
    ("FOXO1", "Negative / LoF Control (Jung, Nature 2024)"),
]


def main() -> None:
    data = np.load("data/gse151511_processed.npz", allow_pickle=True)
    genes = [str(g) for g in data["genes"]]
    pd_mean = data["pd_mean"].astype(np.float32)
    delta_clinical = data["delta_clinical"].astype(np.float32)

    top_deg_idx = np.argsort(np.abs(delta_clinical))[::-1][:500]
    top_deg_mask = np.zeros(len(genes), dtype=bool)
    top_deg_mask[top_deg_idx] = True

    engine = CellGemmaEngine()
    summary = {}

    for gene, role in TARGETS:
        pert_text = engine.format_knockdown(gene)
        runs = []
        print(f"\n=== [cart-vs-cellgemma] {gene} KO ({role}) — n={N_REPS} replicates ===")
        for rep in range(1, N_REPS + 1):
            res = engine.predict_from_profile(
                dataset="jurkat",
                perturbation_label=f"{gene}_KO_rep{rep}",
                perturbation_text=pert_text,
                genes=genes,
                ctrl_expr=pd_mean,
                temperature=0.7,
                max_tokens=768,
            )
            m = compute_metrics(
                res.predicted_lfc, res.up_genes, res.down_genes, genes, delta_clinical, top_deg_mask
            )
            runs.append({
                "rep": rep,
                "elapsed_sec": round(res.elapsed_sec, 2),
                "top_up_5": res.up_genes[:5],
                "top_down_5": res.down_genes[:5],
                **m,
            })
            print(
                f"  rep {rep}/{N_REPS} ({res.elapsed_sec:.1f}s) | cos={m['clinical_reversal_cosine']:+.4f} | "
                f"Stem={m['delta_stemness']:+.4f} | Ther={m['therapeutic_score']:+.4f} | "
                f"S1={m['stage1_net_reversal']:+d} | up[:3]={res.up_genes[:3]}"
            )

        cos_arr = [r["clinical_reversal_cosine"] for r in runs]
        stem_arr = [r["delta_stemness"] for r in runs]
        exh_arr = [r["delta_exhaustion"] for r in runs]
        ther_arr = [r["therapeutic_score"] for r in runs]
        s1_arr = [r["stage1_net_reversal"] for r in runs]

        summary[gene] = {
            "role": role,
            "n": N_REPS,
            "cos_mean": round(float(np.mean(cos_arr)), 4),
            "cos_sd": round(float(np.std(cos_arr, ddof=1)), 4),
            "stem_mean": round(float(np.mean(stem_arr)), 4),
            "stem_sd": round(float(np.std(stem_arr, ddof=1)), 4),
            "exh_mean": round(float(np.mean(exh_arr)), 4),
            "exh_sd": round(float(np.std(exh_arr, ddof=1)), 4),
            "ther_mean": round(float(np.mean(ther_arr)), 4),
            "ther_sd": round(float(np.std(ther_arr, ddof=1)), 4),
            "s1_mean": round(float(np.mean(s1_arr)), 2),
            "s1_sd": round(float(np.std(s1_arr, ddof=1)), 2),
            "runs": runs,
        }

    # Welch's t-tests vs FOXO1 Negative Control
    foxo_cos = [r["clinical_reversal_cosine"] for r in summary["FOXO1"]["runs"]]
    foxo_s1 = [r["stage1_net_reversal"] for r in summary["FOXO1"]["runs"]]
    tests = {}
    for g in ("TET2", "PTPN2"):
        g_cos = [r["clinical_reversal_cosine"] for r in summary[g]["runs"]]
        g_s1 = [r["stage1_net_reversal"] for r in summary[g]["runs"]]
        _, p_cos = ttest_ind(g_cos, foxo_cos, equal_var=False)
        _, p_s1 = ttest_ind(g_s1, foxo_s1, equal_var=False)
        tests[f"{g}_vs_FOXO1"] = {
            "p_cos_welch": round(float(p_cos), 5),
            "p_stage1_welch": round(float(p_s1), 5),
        }

    out = {"n_replicates": N_REPS, "temperature": 0.7, "summary": summary, "stat_tests": tests}
    Path("results/replicate_validation_n5.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print("\n=== Replicate Summary (cart-vs-cellgemma) ===")
    for g, s in summary.items():
        print(
            f"  {g:6s}: cos={s['cos_mean']:+.4f}±{s['cos_sd']:.4f} | "
            f"Stem={s['stem_mean']:+.4f}±{s['stem_sd']:.4f} | "
            f"S1={s['s1_mean']:+.1f}±{s['s1_sd']:.1f}"
        )
    print("  Welch t-tests vs FOXO1:", tests)


if __name__ == "__main__":
    main()
