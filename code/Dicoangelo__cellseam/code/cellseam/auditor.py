"""Engine 5: Comprehensive Audit of Palla et al. (21 Raw Tables) & Arc Stack Source Code.

Includes:
  1. Complete audit of all 4 biological scales from `royerlab/tfm-perturbation/paper/tables/raw/`.
  2. Zero-leakage Leave-One-Donor-Out (LODO) Epistemic Router between Arc Stack and TabICL-OT
     on OpenProblems 2023 (1,210 paired drug x cell-type x donor cases), with paired Wilcoxon
     and bootstrap 95% CIs (Burstiness/LP4FM statistical protocol).
  3. Static & invariant audit of `ArcInstitute/stack` source code pinpointing 4 verified
     engineering/epistemic seams with exact line numbers.
"""

from __future__ import annotations

import csv
import math
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np

from .sensors import benjamini_hochberg_fdr, paired_wilcoxon_report


def _load_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def _parse_float(value: str | None) -> float:
    if value is None or value == "":
        return float("nan")
    try:
        return float(value)
    except (ValueError, TypeError):
        return float("nan")


# Descriptive pharmacological class map (post-hoc annotation only; NEVER used as a routing input!)
_KNOWN_DRUG_CLASSES: dict[str, str] = {
    "Belinostat": "HDAC inhibitor",
    "Vorinostat": "HDAC inhibitor",
    "Scriptaid": "HDAC inhibitor",
    "Resminostat": "HDAC inhibitor",
    "Ricolinostat": "HDAC inhibitor",
    "Panobinostat": "HDAC inhibitor",
    "Pomalidomide": "IMiD / CRBN E3 ligase modulator",
    "Lenalidomide": "IMiD / CRBN E3 ligase modulator",
    "Colchicine": "Microtubule depolymerizer",
    "CEP-37440": "FAK/ALK kinase inhibitor",
    "BMS-387032": "CDK2/7/9 inhibitor",
    "CGP 60474": "CDK1/2 inhibitor",
    "Prednisolone": "Glucocorticoid",
    "Mometasone Furoate": "Glucocorticoid",
    "Phenylbutazone": "NSAID / COX inhibitor",
    "Tacalcitol": "Vitamin D3 receptor agonist",
}


def _run_lodo_stack_vs_tfm_router(
    op_rows: list[dict[str, str]],
    stack_model: str,
    tfm_model: str,
) -> dict[str, Any]:
    """Run strictly zero-leakage Leave-One-Donor-Out (LODO) Stack-vs-TFM epistemic routing.

    Primary router (Empirical Bayes Unanimous Cross-Donor Consensus):
      For each held-out donor d_te, fit strictly on training donors D_tr = D \\ {d_te}:
        1. Empirical cell-type prior mu_c = mean_{D_tr, c}(Delta_P), where Delta_P = P_stack - P_tfm.
        2. Canonical 1-pseudo-donor Empirical Bayes posterior mean (k_prior = 1.0, zero tuned thresholds):
             post(c, drug) = (sum_{d in D_tr} Delta_P(d, c, drug) + 1.0 * mu_c) / (n_tr + 1.0)
        3. Unanimous cross-donor sign consensus: route to Stack iff
             n_tr >= 2 AND min_{d in D_tr} Delta_P(d, c, drug) > 0 AND post(c, drug) > 0.
    """
    d_map = {(r["model"], r["donor"], r["cell_type"], r["perturbation"]): r for r in op_rows}

    paired: list[dict[str, Any]] = []
    for (m, donor, ct, pert), sr in d_map.items():
        if m != stack_model:
            continue
        tr = d_map.get((tfm_model, donor, ct, pert))
        if not tr:
            continue
        sp = _parse_float(sr.get("pearson_delta"))
        tp = _parse_float(tr.get("pearson_delta"))
        sd = _parse_float(sr.get("de_direction_match"))
        td = _parse_float(tr.get("de_direction_match"))
        sr_rec = _parse_float(sr.get("de_sig_genes_recall"))
        tr_rec = _parse_float(tr.get("de_sig_genes_recall"))
        if any(math.isnan(x) for x in (sp, tp, sd, td, sr_rec, tr_rec)):
            continue
        s_auc = _parse_float(sr.get("roc_auc"))
        t_auc = _parse_float(tr.get("roc_auc"))
        s_p50 = _parse_float(sr.get("precision_at_50"))
        t_p50 = _parse_float(tr.get("precision_at_50"))
        paired.append(
            {
                "donor": donor,
                "cell_type": ct,
                "perturbation": pert,
                "stack_pearson": sp,
                "tabicl_pearson": tp,
                "stack_dir": sd,
                "tabicl_dir": td,
                "stack_recall": sr_rec,
                "tabicl_recall": tr_rec,
                "stack_roc_auc": s_auc if not math.isnan(s_auc) else 0.5,
                "tabicl_roc_auc": t_auc if not math.isnan(t_auc) else 0.5,
                "stack_prec50": s_p50 if not math.isnan(s_p50) else 0.0,
                "tabicl_prec50": t_p50 if not math.isnan(t_p50) else 0.0,
            }
        )

    donors = sorted({x["donor"] for x in paired})
    routed_p: list[float] = []
    routed_d: list[float] = []
    routed_auc: list[float] = []
    routed_p50: list[float] = []
    routed_stack_p: list[float] = []
    routed_tabicl_p: list[float] = []
    routed_stack_d: list[float] = []
    routed_tabicl_d: list[float] = []
    routed_stack_auc: list[float] = []
    routed_tabicl_auc: list[float] = []
    routed_stack_p50: list[float] = []
    routed_tabicl_p50: list[float] = []
    routed_items: list[dict[str, Any]] = []

    routed_bal_p: list[float] = []
    routed_bal_d: list[float] = []
    routed_bal_auc: list[float] = []
    routed_bal_p50: list[float] = []
    n_bal_stack = 0

    for holdout_donor in donors:
        train_items = [x for x in paired if x["donor"] != holdout_donor]
        test_items = [x for x in paired if x["donor"] == holdout_donor]

        ct_drug_p_adv: dict[tuple[str, str], list[float]] = defaultdict(list)
        ct_drug_d_adv: dict[tuple[str, str], list[float]] = defaultdict(list)
        ct_p_adv: dict[str, list[float]] = defaultdict(list)
        ct_d_adv: dict[str, list[float]] = defaultdict(list)

        for it in train_items:
            p_adv = it["stack_pearson"] - it["tabicl_pearson"]
            d_adv = it["stack_dir"] - it["tabicl_dir"]
            ct_drug_p_adv[(it["cell_type"], it["perturbation"])].append(p_adv)
            ct_drug_d_adv[(it["cell_type"], it["perturbation"])].append(d_adv)
            ct_p_adv[it["cell_type"]].append(p_adv)
            ct_d_adv[it["cell_type"]].append(d_adv)

        global_p_prior = (
            float(np.mean([it["stack_pearson"] - it["tabicl_pearson"] for it in train_items]))
            if train_items
            else 0.0
        )
        global_d_prior = (
            float(np.mean([it["stack_dir"] - it["tabicl_dir"] for it in train_items]))
            if train_items
            else 0.0
        )
        ct_p_prior = {c: float(np.mean(v)) for c, v in ct_p_adv.items()}
        ct_d_prior = {c: float(np.mean(v)) for c, v in ct_d_adv.items()}

        for it in test_items:
            key = (it["cell_type"], it["perturbation"])
            p_vals = ct_drug_p_adv.get(key, [])
            d_vals = ct_drug_d_adv.get(key, [])
            prior_p = ct_p_prior.get(it["cell_type"], global_p_prior)
            prior_d = ct_d_prior.get(it["cell_type"], global_d_prior)

            # Primary: Zero-parameter EB-k1 Unanimous Cross-Donor Consensus Router
            post_p = (sum(p_vals) + 1.0 * prior_p) / (len(p_vals) + 1.0)
            use_stack = (len(p_vals) >= 2) and (min(p_vals) > 0.0) and (post_p > 0.0)
            if use_stack:
                routed_items.append(it)
                routed_p.append(it["stack_pearson"])
                routed_d.append(it["stack_dir"])
                routed_auc.append(it["stack_roc_auc"])
                routed_p50.append(it["stack_prec50"])
            else:
                routed_p.append(it["tabicl_pearson"])
                routed_d.append(it["tabicl_dir"])
                routed_auc.append(it["tabicl_roc_auc"])
                routed_p50.append(it["tabicl_prec50"])

            # Secondary: Pareto-Safe Balanced (Pearson + Direction Match) Unanimous EB Router
            comb_vals = [pv + dv for pv, dv in zip(p_vals, d_vals)]
            post_comb = (sum(comb_vals) + 1.0 * (prior_p + prior_d)) / (len(comb_vals) + 1.0)
            use_stack_bal = (
                (len(p_vals) >= 2)
                and (min(comb_vals) > 0.0)
                and (min(p_vals) > -0.01)
                and (post_comb > 0.0)
            )
            if use_stack_bal:
                n_bal_stack += 1
                routed_bal_p.append(it["stack_pearson"])
                routed_bal_d.append(it["stack_dir"])
                routed_bal_auc.append(it["stack_roc_auc"])
                routed_bal_p50.append(it["stack_prec50"])
            else:
                routed_bal_p.append(it["tabicl_pearson"])
                routed_bal_d.append(it["tabicl_dir"])
                routed_bal_auc.append(it["tabicl_roc_auc"])
                routed_bal_p50.append(it["tabicl_prec50"])

            routed_stack_p.append(it["stack_pearson"])
            routed_tabicl_p.append(it["tabicl_pearson"])
            routed_stack_d.append(it["stack_dir"])
            routed_tabicl_d.append(it["tabicl_dir"])
            routed_stack_auc.append(it["stack_roc_auc"])
            routed_tabicl_auc.append(it["tabicl_roc_auc"])
            routed_stack_p50.append(it["stack_prec50"])
            routed_tabicl_p50.append(it["tabicl_prec50"])

    n_routed_to_stack = len(routed_items)
    hits_p = sum(1 for c in routed_items if c["stack_pearson"] > c["tabicl_pearson"])
    hits_d = sum(1 for c in routed_items if c["stack_dir"] > c["tabicl_dir"])

    routed_by_ct: dict[str, int] = defaultdict(int)
    routed_by_drug: dict[str, int] = defaultdict(int)
    routed_by_class: dict[str, int] = defaultdict(int)
    for c in routed_items:
        routed_by_ct[c["cell_type"]] += 1
        routed_by_drug[c["perturbation"]] += 1
        routed_by_class[_KNOWN_DRUG_CLASSES.get(c["perturbation"], "Other")] += 1

    w_p_vs_tabicl = paired_wilcoxon_report(routed_p, routed_tabicl_p)
    w_p_vs_stack = paired_wilcoxon_report(routed_p, routed_stack_p)
    w_d_vs_tabicl = paired_wilcoxon_report(routed_d, routed_tabicl_d)
    w_auc_vs_tabicl = paired_wilcoxon_report(routed_auc, routed_tabicl_auc)
    w_p50_vs_tabicl = paired_wilcoxon_report(routed_p50, routed_tabicl_p50)

    w_bal_p_vs_tabicl = paired_wilcoxon_report(routed_bal_p, routed_tabicl_p)
    w_bal_d_vs_tabicl = paired_wilcoxon_report(routed_bal_d, routed_tabicl_d)
    w_bal_p_vs_stack = paired_wilcoxon_report(routed_bal_p, routed_stack_p)
    w_bal_auc_vs_tabicl = paired_wilcoxon_report(routed_bal_auc, routed_tabicl_auc)
    w_bal_p50_vs_tabicl = paired_wilcoxon_report(routed_bal_p50, routed_tabicl_p50)

    # Post-hoc descriptive audit: drugs that consistently favor Stack across >= 2 donors
    # (strictly descriptive; NEVER fed into LODO routing above!)
    consistent_stack_drugs = []
    by_ct_pert: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    for it in paired:
        by_ct_pert[(it["cell_type"], it["perturbation"])].append(it)
    for (ct, pert), grp in by_ct_pert.items():
        if len(grp) >= 2 and all(g["stack_pearson"] > g["tabicl_pearson"] for g in grp):
            consistent_stack_drugs.append(
                {
                    "cell_type": ct,
                    "perturbation": pert,
                    "drug_class": _KNOWN_DRUG_CLASSES.get(pert, "Other"),
                    "n_donors": len(grp),
                    "mean_stack_pearson": float(np.mean([g["stack_pearson"] for g in grp])),
                    "mean_tabicl_pearson": float(np.mean([g["tabicl_pearson"] for g in grp])),
                    "mean_delta": float(
                        np.mean([g["stack_pearson"] - g["tabicl_pearson"] for g in grp])
                    ),
                }
            )
    consistent_stack_drugs.sort(key=lambda x: -x["mean_delta"])

    # BH-FDR across the primary paired statistical tests
    pvals = [
        w_p_vs_tabicl["wilcoxon_p"],
        w_p_vs_stack["wilcoxon_p"],
        w_d_vs_tabicl["wilcoxon_p"],
        w_auc_vs_tabicl["wilcoxon_p"],
        w_p50_vs_tabicl["wilcoxon_p"],
        w_bal_d_vs_tabicl["wilcoxon_p"],
        w_bal_p_vs_stack["wilcoxon_p"],
    ]
    fdr = benjamini_hochberg_fdr(pvals, alpha=0.05)
    fdr["test_names"] = [
        "lodo_epistemic_pearson_vs_tfm",
        "lodo_epistemic_pearson_vs_stack",
        "lodo_epistemic_dir_vs_tfm",
        "lodo_epistemic_roc_auc_vs_tfm",
        "lodo_epistemic_prec50_vs_tfm",
        "lodo_balanced_dir_vs_tfm",
        "lodo_balanced_pearson_vs_stack",
    ]

    return {
        "stack_model": stack_model,
        "tfm_model": tfm_model,
        "n_paired_cases": len(paired),
        "donors": donors,
        "stack_mean_pearson": float(np.mean(routed_stack_p)) if routed_stack_p else 0.0,
        "tabicl_mean_pearson": float(np.mean(routed_tabicl_p)) if routed_tabicl_p else 0.0,
        "stack_mean_dir_match": float(np.mean(routed_stack_d)) if routed_stack_d else 0.0,
        "tabicl_mean_dir_match": float(np.mean(routed_tabicl_d)) if routed_tabicl_d else 0.0,
        "stack_mean_roc_auc": float(np.mean(routed_stack_auc)) if routed_stack_auc else 0.0,
        "tabicl_mean_roc_auc": float(np.mean(routed_tabicl_auc)) if routed_tabicl_auc else 0.0,
        "stack_mean_precision_at_50": float(np.mean(routed_stack_p50)) if routed_stack_p50 else 0.0,
        "tabicl_mean_precision_at_50": (
            float(np.mean(routed_tabicl_p50)) if routed_tabicl_p50 else 0.0
        ),
        "oracle_route_pearson": (
            float(np.mean([max(a, b) for a, b in zip(routed_stack_p, routed_tabicl_p)]))
            if routed_stack_p
            else 0.0
        ),
        "oracle_route_dir_match": (
            float(np.mean([max(a, b) for a, b in zip(routed_stack_d, routed_tabicl_d)]))
            if routed_stack_d
            else 0.0
        ),
        "lodo_epistemic_router": {
            "rule": "unanimous_2donor_sign_consensus_and_eb_k1_celltype_prior_gt_0",
            "n_routed_to_stack": n_routed_to_stack,
            "frac_routed_to_stack": float(n_routed_to_stack / max(len(paired), 1)),
            "stack_compute_savings_frac": float(1.0 - n_routed_to_stack / max(len(paired), 1)),
            "heldout_donor_precision_pearson": float(hits_p / max(n_routed_to_stack, 1)),
            "heldout_donor_precision_dir": float(hits_d / max(n_routed_to_stack, 1)),
            "routed_pearson": float(np.mean(routed_p)) if routed_p else 0.0,
            "routed_dir_match": float(np.mean(routed_d)) if routed_d else 0.0,
            "routed_roc_auc": float(np.mean(routed_auc)) if routed_auc else 0.0,
            "routed_precision_at_50": float(np.mean(routed_p50)) if routed_p50 else 0.0,
            "routed_by_cell_type": dict(sorted(routed_by_ct.items())),
            "routed_by_drug_class": dict(
                sorted(routed_by_class.items(), key=lambda kv: (-kv[1], kv[0]))
            ),
            "routed_drugs": [
                {
                    "perturbation": drug,
                    "drug_class": _KNOWN_DRUG_CLASSES.get(drug, "Other"),
                    "n_routed_donors": cnt,
                }
                for drug, cnt in sorted(routed_by_drug.items(), key=lambda kv: (-kv[1], kv[0]))
            ],
            "wilcoxon_pearson_vs_tabicl": w_p_vs_tabicl,
            "wilcoxon_pearson_vs_stack": w_p_vs_stack,
            "wilcoxon_dir_vs_tabicl": w_d_vs_tabicl,
            "wilcoxon_roc_auc_vs_tabicl": w_auc_vs_tabicl,
            "wilcoxon_precision_at_50_vs_tabicl": w_p50_vs_tabicl,
        },
        "lodo_balanced_router": {
            "rule": "unanimous_2donor_combined_p_plus_d_eb_k1_gt_0_and_min_p_gt_neg001",
            "n_routed_to_stack": n_bal_stack,
            "frac_routed_to_stack": float(n_bal_stack / max(len(paired), 1)),
            "stack_compute_savings_frac": float(1.0 - n_bal_stack / max(len(paired), 1)),
            "routed_pearson": float(np.mean(routed_bal_p)) if routed_bal_p else 0.0,
            "routed_dir_match": float(np.mean(routed_bal_d)) if routed_bal_d else 0.0,
            "routed_roc_auc": float(np.mean(routed_bal_auc)) if routed_bal_auc else 0.0,
            "routed_precision_at_50": float(np.mean(routed_bal_p50)) if routed_bal_p50 else 0.0,
            "wilcoxon_pearson_vs_tabicl": w_bal_p_vs_tabicl,
            "wilcoxon_dir_vs_tabicl": w_bal_d_vs_tabicl,
            "wilcoxon_pearson_vs_stack": w_bal_p_vs_stack,
            "wilcoxon_roc_auc_vs_tabicl": w_bal_auc_vs_tabicl,
            "wilcoxon_precision_at_50_vs_tabicl": w_bal_p50_vs_tabicl,
        },
        "bh_fdr_summary": fdr,
        "n_consistent_stack_dominant_drug_celltypes": len(consistent_stack_drugs),
        "top_consistent_stack_dominant": consistent_stack_drugs[:10],
    }


def audit_palla_raw_tables(raw_dir: str | Path) -> dict[str, Any]:
    """Audit all 4 biological scales + run zero-leakage LODO Stack-vs-TabICL epistemic router."""
    root = Path(raw_dir)
    if not root.exists():
        raise FileNotFoundError(f"Palla raw tables dir not found: {root}")

    # --- 1. OpenProblems Cell-Level: STACK vs TabICL-OT (HVG2k primary + HVG5k replication) ---
    op_rows = _load_csv(root / "cell_eval_openproblems_perdrug_raw.csv")
    op_hvg2k = _run_lodo_stack_vs_tfm_router(op_rows, "STACK-HVG2k", "TabICL-HVG2k-pca100")

    hvg5k_path = root / "cell_eval_hvg5k_perdrug_raw.csv"
    op_hvg5k = (
        _run_lodo_stack_vs_tfm_router(_load_csv(hvg5k_path), "STACK-HVG", "TabICL-HVG-pca100")
        if hvg5k_path.exists()
        else None
    )

    # --- 2. Geometry Ablation (NMF Cosine vs relMSE Paradox) ---
    g_rows = _load_csv(root / "geometry_ablation_raw.csv")
    pb_rows = _load_csv(root / "pseudobulk_perturbseq_raw.csv")
    geom_summary: dict[str, dict[str, float]] = {}
    gb: dict[tuple[str, str, str], list[tuple[float, float]]] = defaultdict(list)
    for r in g_rows:
        gb[(r["backend"].upper(), r["dataset"], r["y_decomposition"])].append(
            (float(r["paper_relative_mse_top20_de"]), float(r["paper_cosine_top20_de"]))
        )
    for r in pb_rows:
        m = r["model"].upper()
        if m in ("TABICL", "TABPFN"):
            ds = r["dataset"]
            if ds == "replogle_rpe1_essential":
                ds = "replogle_rpe1_essential_unfiltered"
            if ds in ("nadig_hepg2", "nadig_jurkat", "replogle_rpe1_essential_unfiltered"):
                gb[(m, ds, "pca_baseline")].append(
                    (float(r["paper_relative_mse_top20_de"]), float(r["paper_cosine_top20_de"]))
                )
    nmf_paradox_cases = []
    for (b, ds, dec), vals in sorted(gb.items()):
        key = f"{b}|{ds}|{dec}"
        geom_summary[key] = {
            "relmse_top20": float(np.mean([v[0] for v in vals])),
            "cosine_top20": float(np.mean([v[1] for v in vals])),
            "n_folds": len(vals),
        }
    for b in ("TABICL", "TABPFN"):
        for ds in ("nadig_hepg2", "nadig_jurkat", "replogle_rpe1_essential_unfiltered"):
            p_base = geom_summary.get(f"{b}|{ds}|pca_baseline")
            p_nmf = geom_summary.get(f"{b}|{ds}|nmf")
            if p_base and p_nmf:
                nmf_paradox_cases.append(
                    {
                        "backend": b,
                        "dataset": ds,
                        "pca_relmse": p_base["relmse_top20"],
                        "nmf_relmse": p_nmf["relmse_top20"],
                        "delta_relmse": p_nmf["relmse_top20"] - p_base["relmse_top20"],
                        "pca_cosine": p_base["cosine_top20"],
                        "nmf_cosine": p_nmf["cosine_top20"],
                        "delta_cosine": p_nmf["cosine_top20"] - p_base["cosine_top20"],
                    }
                )

    # --- 3. Support-Set Ablation (FPS vs Random) ---
    s_rows = _load_csv(root / "supportset_ablation_raw.csv")
    sb: dict[tuple[str, str, str, str], list[tuple[float, float]]] = defaultdict(list)
    for r in s_rows:
        sb[(r["backend"].upper(), r["dataset"], r["pct_train"], r["train_selection"])].append(
            (float(r["paper_relative_mse_top20_de"]), float(r["paper_cosine_top20_de"]))
        )
    fps_25_audit = []
    for b in ("TABICL", "TABPFN"):
        for ds in ("nadig_hepg2", "nadig_jurkat", "replogle_rpe1_essential_unfiltered"):
            fps_v = sb.get((b, ds, "0.25", "fps_effect"), [])
            rnd_v = sb.get((b, ds, "0.25", "random"), [])
            if fps_v and rnd_v:
                fps_25_audit.append(
                    {
                        "backend": b,
                        "dataset": ds,
                        "fps_25_relmse": float(np.mean([v[0] for v in fps_v])),
                        "random_25_relmse": float(np.mean([v[0] for v in rnd_v])),
                        "fps_25_cosine": float(np.mean([v[1] for v in fps_v])),
                        "random_25_cosine": float(np.mean([v[1] for v in rnd_v])),
                        "delta_cosine": float(
                            np.mean([v[1] for v in fps_v]) - np.mean([v[1] for v in rnd_v])
                        ),
                    }
                )

    # --- 4. CD4+ Genome-Wide & zscape Zebrafish ---
    cd4_rows = _load_csv(root / "cd4_gw_raw.csv")
    cd4_by_m: dict[str, list[tuple[float, float]]] = defaultdict(list)
    for r in cd4_rows:
        cd4_by_m[r["model"]].append(
            (float(r["paper_relative_mse_top20_de"]), float(r["paper_cosine_top20_de"]))
        )
    cd4_summary = {
        m: {
            "relmse_top20": float(np.mean([v[0] for v in vals])),
            "cosine_top20": float(np.mean([v[1] for v in vals])),
            "n_runs": len(vals),
        }
        for m, vals in sorted(cd4_by_m.items())
    }

    z_rows = _load_csv(root / "zscape_per_condition_raw.csv")
    z_by_m: dict[str, list[tuple[float, float]]] = defaultdict(list)
    for r in z_rows:
        z_by_m[r["model"]].append((float(r["spearman"]), float(r["r2"])))
    zscape_summary = {
        m: {
            "spearman": float(np.mean([v[0] for v in vals])),
            "r2": float(np.mean([v[1] for v in vals])),
            "n_conditions": len(vals),
        }
        for m, vals in sorted(z_by_m.items())
    }

    out: dict[str, Any] = {
        "openproblems_stack_vs_tabicl": op_hvg2k,
        "nmf_paradox_audit": nmf_paradox_cases,
        "supportset_fps25_audit": fps_25_audit,
        "cd4_gw_summary": cd4_summary,
        "zscape_summary": zscape_summary,
    }
    if op_hvg5k is not None:
        out["openproblems_hvg5k_replication"] = op_hvg5k
    return out


def audit_arc_stack_codebase(stack_repo_dir: str | Path) -> dict[str, Any]:
    """Static & invariant audit of `ArcInstitute/stack` pinpointing concrete epistemic/code seams."""
    root = Path(stack_repo_dir)
    inf_path = root / "src" / "stack" / "models" / "core" / "inference.py"
    loss_path = root / "src" / "stack" / "models" / "core" / "losses.py"
    if not inf_path.exists():
        raise FileNotFoundError(f"Stack inference.py not found at {inf_path}")

    inf_lines = inf_path.read_text(encoding="utf-8").splitlines()
    loss_lines = loss_path.read_text(encoding="utf-8").splitlines()

    def _find_line(lines: list[str], needle: str) -> int | None:
        for idx, line in enumerate(lines, start=1):
            if needle in line:
                return idx
        return None

    findings = []

    ln_mask = _find_line(inf_lines, "n_genes_to_mask = 0")
    if ln_mask:
        findings.append(
            {
                "id": "STACK-SEAM-01",
                "severity": "MEDIUM",
                "file": "src/stack/models/core/inference.py",
                "line": ln_mask,
                "title": "Hardcoded n_genes_to_mask = 0 ignores mask_rate argument in get_prediction",
                "impact": "Callers requesting masked-gene reconstruction via mask_rate get unmasked forward pass.",
            }
        )

    ln_lib = _find_line(inf_lines, "observed_lib_size = features.sum(dim=-1, keepdim=True)")
    if ln_lib:
        findings.append(
            {
                "id": "STACK-SEAM-02",
                "severity": "HIGH",
                "file": "src/stack/models/core/inference.py",
                "line": ln_lib,
                "title": "Query Library-Size Conservation Lock on Perturbed Generation",
                "impact": "Forces generated perturbed cells to keep untreated query library sizes, distorting cytotoxic/transcriptional-shutdown drugs (e.g. CDK9/HDAC inhibitors) unless library shift is modeled.",
            }
        )

    ln_disp = _find_line(inf_lines, "nb_dispersion_median = nb_dispersion")
    if ln_disp:
        findings.append(
            {
                "id": "STACK-SEAM-03",
                "severity": "MEDIUM",
                "file": "src/stack/models/core/inference.py",
                "line": ln_disp,
                "title": "Prompt-Median NB Dispersion Overwrite & Raw Stochastic Count Sampling",
                "impact": "Copies median dispersion theta from prompt cells onto all query cells and samples raw NB noise, inflating single-cell variance mismatch across divergent lineages.",
            }
        )

    ln_perm = _find_line(inf_lines, "base_indices = np.random.permutation(base_adata.n_obs)")
    if ln_perm:
        findings.append(
            {
                "id": "STACK-SEAM-04",
                "severity": "HIGH",
                "file": "src/stack/models/core/inference.py",
                "line": ln_perm,
                "title": "Uniform Random Prompt Cell Sampling Without Spectral/D-Optimal Curation",
                "impact": "Context window (256 cells) is filled via blind uniform permutation, causing high context-size sensitivity (Palla Fig. 5) when rare cell types or redundant controls crowd out informative states. Fixable with CellSeam MP-DOpt curation.",
            }
        )

    ln_unmask = _find_line(inf_lines, "unmask_rate = (is_masked.sum()")
    ln_remask = _find_line(inf_lines, "is_masked[new_test_logit>0] = True")
    if ln_unmask and ln_remask:
        findings.append(
            {
                "id": "STACK-SEAM-05",
                "severity": "HIGH",
                "file": "src/stack/models/core/inference.py",
                "line": ln_unmask,
                "title": "Unbounded Unmasking Quantile & Re-Masking Livelock Seam",
                "impact": f"Line {ln_unmask} can yield negative unmask_rate if masked fraction drops below mask_rate (causing np.quantile crash), while line {ln_remask} re-masks already-unmasked cells whenever classifier logit > 0 with no oscillation/livelock guard (BoundaryCore CompactionLivelockGuard analogue).",
            }
        )

    ln_sw = _find_line(loss_lines, "self.sw_distance")
    if ln_sw:
        findings.append(
            {
                "id": "STACK-SEAM-06",
                "severity": "INFO",
                "file": "src/stack/models/core/losses.py",
                "line": ln_sw,
                "title": "Subsampled Sliced-Wasserstein Gaussian Prior Without Online eRank Certificate",
                "impact": "Pretraining regularizes 32-128 random cells via SW distance (lambda=0.01) for linear identifiability, but inference emits no Roy-Vetterli eRank or Range-Nullspace EER/PFR certificate.",
            }
        )

    return {
        "repo": "ArcInstitute/stack",
        "files_audited": [
            "src/stack/models/core/inference.py",
            "src/stack/models/core/losses.py",
        ],
        "n_findings": len(findings),
        "findings": findings,
    }
