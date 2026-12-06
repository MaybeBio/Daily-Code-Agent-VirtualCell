#!/usr/bin/env python3
"""Step 8: Analyze the 2x2 Adult KPMP vs Bulk Organoid x (Inorganic Drug / Organic Drug / Cytokine) Ablation."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

from cisprotect.config import load_config, resolve_path
from cisprotect.evaluation.metrics import (
    evaluate_stage1_against_ground_truth,
    rank_list_to_signed_scores,
    signature_activity_score,
)


CANONICAL_PATHWAYS: dict[str, list[str]] = {
    "IFNG_STAT1_ISG": [
        "STAT1", "IRF1", "CXCL9", "CXCL10", "CXCL11", "HLA-DRA", "HLA-DRB1",
        "HLA-A", "HLA-B", "HLA-C", "B2M", "GBP1", "GBP2", "ISG15", "IFIT1",
        "IFIT2", "IFIT3", "TAP1", "PSMB8", "PSMB9", "IDO1", "CD74", "WARS1",
        "LAP3", "SOCS1", "OAS1", "MX1", "IFI6", "IFI27", "BST2",
    ],
    "TNF_NFKB_INFLAM": [
        "NFKBIA", "TNFAIP3", "CCL2", "CXCL8", "VCAM1", "ICAM1", "RELB",
        "NFKB2", "BIRC3", "SOD2", "IL6", "CXCL1", "CXCL2", "CXCL3", "TRAF1",
        "NFKB1", "TNFRSF1A", "PTGS2", "JUNB", "FOS", "IER3", "CD83",
    ],
    "TGFB1_FIBROSIS_EMT": [
        "SERPINE1", "COL1A1", "COL1A2", "COL3A1", "FN1", "CCN2", "POSTN",
        "ACTA2", "TIMP1", "TPM1", "TAGLN", "VIM", "SNAI1", "MMP2", "MMP7",
        "TGFBI", "SMAD7", "THBS1", "LOX", "LOXL2", "TNC", "SPARC",
    ],
    "P53_CISPLATIN_DDR": [
        "CDKN1A", "MDM2", "GDF15", "BAX", "BBC3", "PMAIP1", "GADD45A",
        "BTG2", "FAS", "TNFRSF10B", "SESN1", "SESN2", "FDXR", "DDB2",
        "TP53I3", "ATF3", "DDIT3",
    ],
    "PT_HEALTHY_IDENTITY": [
        "LRP2", "CUBN", "SLC5A2", "SLC5A12", "SLC34A1", "SLC13A3", "SLC22A6",
        "SLC22A8", "HNF4A", "PPARA", "ALDOB", "PCK1", "FBP1", "G6PC1",
        "FXYD2", "GATM", "HPD", "CA2", "MIOX", "AQP1", "GPX3", "ACSM2A", "CPT1A",
    ],
    "KIDNEY_AKI_INJURY": [
        "HAVCR1", "LCN2", "SPP1", "MMP7", "VCAM1", "CLU", "SOX9", "KRT19",
        "KRT8", "KRT18", "CD44", "TIMP1", "CCL2", "CXCL8", "S100A6", "ANXA1",
    ],
    "DEX_GLUCOCORTICOID": [
        "TSC22D3", "FKBP5", "PER1", "ZBTB16", "DUSP1", "SGK1", "NFKBIA",
        "KLF9", "GLUL", "ERRFI1", "DDIT4", "TXNIP", "MT1X", "MT2A",
    ],
    "HDAC_PANOBINOSTAT": [
        "CDKN1A", "TUBA1A", "HSPA5", "HMGCS1", "IDI1", "INSIG1", "DHRS2",
        "DNAJB1", "HIST1H1C", "H1-2", "GADD45A", "TXNIP", "JUN", "FOS",
    ],
}


def main() -> None:
    cfg = load_config()
    proc_dir = resolve_path(cfg, "data_processed")
    pred_dir = resolve_path(cfg, "predictions_dir")
    res_dir = resolve_path(cfg, "results_dir")

    preds_path = pred_dir / "ablation_kpmp_vs_organoid_2x2_preds.jsonl"
    rows = [json.loads(l) for l in preds_path.open("r", encoding="utf-8") if l.strip()]

    # Load real human in vivo KPMP AKI vs Healthy PT delta!
    kpmp_profs = {
        p["profile_id"]: p
        for p in json.loads((proc_dir / "kpmp_census_ablation_profiles.json").read_text(encoding="utf-8"))
    }
    h_pt = kpmp_profs["kpmp_healthy_pt"]
    a_pt = kpmp_profs["kpmp_aki_pt"]
    assert h_pt["genes"] == a_pt["genes"]
    kpmp_aki_delta = {
        g: float(a - h)
        for g, h, a in zip(h_pt["genes"], h_pt["expression"], a_pt["expression"])
    }

    # Also load real GSE145085 cisplatin organoid delta
    org_deg = pd.read_csv(proc_dir / "gse145085_cisplatin_deg.csv")
    org_cisp_delta = dict(zip(org_deg["gene"].astype(str), org_deg["delta_log1p"].astype(float)))

    # Load mean deltas for deconfounded checks
    tahoe_md = json.loads((proc_dir / "tahoe_mean_deltas.json").read_text(encoding="utf-8"))
    parse_md = json.loads((Path(cfg["_project_root"]) / "models/cellgemma-e4b/decoders_parse_mean_delta_global.json").read_text(encoding="utf-8"))

    summary_rows = []
    print("=" * 115)
    print("2x2 ABLATION MATRIX: ADULT HUMAN KPMP (scRNA-seq) vs BULK ORGANOID x (DRUGS & CYTOKINES)")
    print("=" * 115)

    for r in rows:
        up = r["up_genes"]
        dn = r["down_genes"]
        gs = rank_list_to_signed_scores(up, dn)

        # Pathway scores + exact hit lists
        p_scores = {k: signature_activity_score(gs, v) for k, v in CANONICAL_PATHWAYS.items()}
        up_set, dn_set = set(up), set(dn)

        # Correlation against real human in vivo KPMP (AKI_PT - Healthy_PT) delta
        kpmp_eval = evaluate_stage1_against_ground_truth(up, dn, kpmp_aki_delta)
        org_eval = evaluate_stage1_against_ground_truth(up, dn, org_cisp_delta)

        # Exact expected-pathway hits for this perturbation
        expected_map = {
            "cytokine_IFNG": "IFNG_STAT1_ISG",
            "cytokine_TNF": "TNF_NFKB_INFLAM",
            "cytokine_TGFB1": "TGFB1_FIBROSIS_EMT",
            "cisplatin_10uM": "P53_CISPLATIN_DDR",
            "dexamethasone_1uM": "DEX_GLUCOCORTICOID",
            "panobinostat_0.5uM": "HDAC_PANOBINOSTAT",
        }
        exp_key = expected_map[r["pert_id"]]
        exp_genes = CANONICAL_PATHWAYS[exp_key]
        exp_up_hits = sorted(up_set & set(exp_genes))
        exp_dn_hits = sorted(dn_set & set(exp_genes))
        pt_id_dn_hits = sorted(dn_set & set(CANONICAL_PATHWAYS["PT_HEALTHY_IDENTITY"]))
        aki_up_hits = sorted(up_set & set(CANONICAL_PATHWAYS["KIDNEY_AKI_INJURY"]))

        summary_rows.append(
            {
                "profile_id": r["profile_id"],
                "pert_id": r["pert_id"],
                "pert_modality": r["pert_modality"],
                "gen_tokens": r["gen_tokens"],
                "n_up": r["n_up"],
                "n_down": r["n_down"],
                "total_genes": r["n_up"] + r["n_down"],
                "expected_pathway": exp_key,
                "expected_pathway_score": round(p_scores[exp_key], 4),
                "expected_up_hits": ",".join(exp_up_hits),
                "expected_dn_hits": ",".join(exp_dn_hits),
                "n_expected_up": len(exp_up_hits),
                "pt_identity_score": round(p_scores["PT_HEALTHY_IDENTITY"], 4),
                "pt_identity_dn_hits": ",".join(pt_id_dn_hits),
                "aki_injury_score": round(p_scores["KIDNEY_AKI_INJURY"], 4),
                "aki_up_hits": ",".join(aki_up_hits),
                "kpmp_aki_spearman_r": round(kpmp_eval["spearman_r"], 4) if np.isfinite(kpmp_eval["spearman_r"]) else np.nan,
                "kpmp_aki_dir_acc": round(kpmp_eval["directional_accuracy"], 4) if np.isfinite(kpmp_eval["directional_accuracy"]) else np.nan,
                "org_cisp_spearman_r": round(org_eval["spearman_r"], 4) if np.isfinite(org_eval["spearman_r"]) else np.nan,
                "top5_up": " ".join(up[:5]),
                "top5_dn": " ".join(dn[:5]),
                **{f"pw_{k}": round(v, 4) for k, v in p_scores.items()},
            }
        )
        print(
            f"{r['profile_id']:<24} | {r['pert_id']:<18} | genes={r['n_up']+r['n_down']:3d} (+{r['n_up']:3d}/-{r['n_down']:3d}) "
            f"| exp({exp_key[:8]})={p_scores[exp_key]:+.3f} hits+={exp_up_hits[:5]} "
            f"| PT_id={p_scores['PT_HEALTHY_IDENTITY']:+.3f} | KPMP_AKI_r={kpmp_eval['spearman_r']:+.3f}"
        )

    df = pd.DataFrame(summary_rows)
    out_csv = res_dir / "ablation_kpmp_vs_organoid_2x2_summary.csv"
    df.to_csv(out_csv, index=False)
    print(f"\nSaved full ablation summary -> {out_csv}")

    print("\n=== DETAILED TOP-10 UP & DOWN GENES FOR KEY KPMP CYTOKINE & DRUG CONDITIONS ===")
    for r in rows:
        if r["profile_id"] in {"kpmp_healthy_pt", "kpmp_aki_pt", "kpmp_healthy_ec"}:
            print(f"\n[{r['profile_id']} | {r['pert_id']}] (tok={r['gen_tokens']}, +{r['n_up']}/-{r['n_down']})")
            print("  +UP:", " ".join(r["up_genes"][:15]))
            print("  -DN:", " ".join(r["down_genes"][:15]))

    # Plot 2-panel 2x2 Ablation Summary Figure
    profs_order = ["kpmp_healthy_pt", "kpmp_aki_pt", "kpmp_healthy_ec", "gse145085_pooled_control"]
    prof_labels = ["KPMP Healthy PT\n(Adult scRNA)", "KPMP AKI PT\n(Adult scRNA)", "KPMP Endothelial\n(Adult scRNA)", "GSE145085 Organoid\n(Bulk RNA)"]
    perts_order = ["cisplatin_10uM", "panobinostat_0.5uM", "dexamethasone_1uM", "cytokine_IFNG", "cytokine_TNF", "cytokine_TGFB1"]
    pert_labels = ["Cisplatin\n(Inorganic)", "Panobinostat\n(Organic ID)", "Dexamethasone\n(Organic ID)", "IFNG\n(Cytokine)", "TNF\n(Cytokine)", "TGFB1\n(Cytokine)"]

    mat_genes = df.pivot(index="profile_id", columns="pert_id", values="total_genes").reindex(index=profs_order, columns=perts_order)
    mat_exp = df.pivot(index="profile_id", columns="pert_id", values="expected_pathway_score").reindex(index=profs_order, columns=perts_order)
    mat_kpmp = df.pivot(index="profile_id", columns="pert_id", values="kpmp_aki_spearman_r").reindex(index=profs_order, columns=perts_order)

    fig, axes = plt.subplots(1, 3, figsize=(18.5, 5.4), dpi=200)

    # Panel A: Output Gene Density (Collapse Diagnostic)
    im0 = axes[0].imshow(mat_genes.to_numpy(dtype=float), cmap="YlGnBu", vmin=0, vmax=390, aspect="auto")
    axes[0].set_xticks(range(len(pert_labels))); axes[0].set_xticklabels(pert_labels, fontsize=8, rotation=20, ha="right")
    axes[0].set_yticks(range(len(prof_labels))); axes[0].set_yticklabels(prof_labels, fontsize=8.5)
    axes[0].set_title("A. Total Emitted Residual Genes\n(Max ~384 at 768 tokens)")
    for i in range(mat_genes.shape[0]):
        for j in range(mat_genes.shape[1]):
            v = mat_genes.iloc[i, j]
            axes[0].text(j, i, f"{int(v)}", ha="center", va="center", color="white" if v > 220 else "black", fontsize=9, fontweight="bold")
    fig.colorbar(im0, ax=axes[0], fraction=0.046, pad=0.04)

    # Panel B: Expected Canonical Pathway Activation Score
    vmax_b = max(0.05, float(np.nanmax(np.abs(mat_exp.to_numpy(dtype=float)))))
    im1 = axes[1].imshow(mat_exp.to_numpy(dtype=float), cmap="RdBu_r", vmin=-vmax_b, vmax=vmax_b, aspect="auto")
    axes[1].set_xticks(range(len(pert_labels))); axes[1].set_xticklabels(pert_labels, fontsize=8, rotation=20, ha="right")
    axes[1].set_yticks(range(len(prof_labels))); axes[1].set_yticklabels([""] * len(prof_labels))
    axes[1].set_title("B. Canonical Target Pathway Score\n(+ = Expected Induction)")
    for i in range(mat_exp.shape[0]):
        for j in range(mat_exp.shape[1]):
            v = mat_exp.iloc[i, j]
            n_hits = int(df[(df["profile_id"] == profs_order[i]) & (df["pert_id"] == perts_order[j])]["n_expected_up"].iloc[0])
            axes[1].text(j, i, f"{v:+.3f}\n({n_hits} hits)", ha="center", va="center", color="white" if abs(v) > 0.16 else "black", fontsize=7.5, fontweight="bold")
    fig.colorbar(im1, ax=axes[1], fraction=0.046, pad=0.04)

    # Panel C: Alignment with Real Human In Vivo KPMP (AKI_PT - Healthy_PT) Shift
    im2 = axes[2].imshow(mat_kpmp.to_numpy(dtype=float), cmap="RdBu_r", vmin=-0.35, vmax=0.35, aspect="auto")
    axes[2].set_xticks(range(len(pert_labels))); axes[2].set_xticklabels(pert_labels, fontsize=8, rotation=20, ha="right")
    axes[2].set_yticks(range(len(prof_labels))); axes[2].set_yticklabels([""] * len(prof_labels))
    axes[2].set_title("C. Spearman r vs. Real Human KPMP\nIn Vivo AKI-PT Signature")
    for i in range(mat_kpmp.shape[0]):
        for j in range(mat_kpmp.shape[1]):
            v = mat_kpmp.iloc[i, j]
            txt = f"{v:+.2f}" if np.isfinite(v) else "NA"
            axes[2].text(j, i, txt, ha="center", va="center", color="white" if (np.isfinite(v) and abs(v) > 0.22) else "black", fontsize=8.5, fontweight="bold")
    fig.colorbar(im2, ax=axes[2], fraction=0.046, pad=0.04)

    fig.tight_layout()
    fig_path = res_dir / "kpmp_2x2_ablation_figure.png"
    fig.savefig(fig_path)
    plt.close(fig)
    print(f"Saved ablation figure -> {fig_path}")


if __name__ == "__main__":
    main()
