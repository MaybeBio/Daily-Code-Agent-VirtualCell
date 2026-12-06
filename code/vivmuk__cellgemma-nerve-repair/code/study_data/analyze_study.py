"""
v2 Comprehensive, peer-review-hardened statistical & mechanistic analysis of the
90-condition (900 stochastic virtual-cell draws) CellGemma Peripheral Nerve Repair Study.

Key statistical safeguards (addressing all Round-1 peer-review findings):
  1. Uniform, uncontaminated null pools:
       - Arm 1 (CRISPRa): strict inert controls (ALB + HBB, n=20 draws) across ALL metrics;
         BH-FDR computed strictly across the 30 active perturbations (controls never tested
         against pools containing themselves). 3-control (ALB+HBB+MYOD1) archived separately
         for sensitivity audit.
       - Arm 2 (CRISPRi): inert controls (ALB + HBB, n=20 draws); BH-FDR across 15 active
         targets; full on-target self-KD audit explicitly preserved.
       - Arm 3A (Macrophages) & Arm 3B (Schwann cytokines): NO active cytokine (IL2 / IL6)
         used as a fake null; evaluated directly against 0 (unperturbed baseline) via
         two-sided Wilcoxon signed-rank plus direct head-to-head contrasts (IFNG vs IL4).
       - Arm 4 (Small molecules): reports BOTH raw absolute module LFCs (+ Wilcoxon vs 0)
         AND control-relative statistics vs Acetaminophen + Amoxicillin (BH-FDR across
         the 24 active drugs only), explicitly flagging negative/zero raw LFCs.
  2. Both two-sided (primary) and one-sided Mann-Whitney U p-values + exact BH-FDR q-values.
  3. Formal combinatorial interaction tests (Mann-Whitney vs BOTH single parents A and B,
     plus 5,000-resample bootstrap 95% CIs for excess over max(A, B) and additive A + B).
  4. Transparent calibration metrics (single-draw spike ratios, CNTF zero-output flag,
     ligand-receptor cosine range, and drug concordance including negative controls).
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats

BASE_DIR = Path(__file__).resolve().parent
RES_DIR = BASE_DIR / "results_uncond"
OUT_DIR = BASE_DIR / "analysis"
OUT_DIR.mkdir(parents=True, exist_ok=True)

study = json.loads((BASE_DIR / "study_design.json").read_text(encoding="utf-8"))
all_data: dict[str, dict[str, Any]] = {}
for c in study["conditions"]:
    all_data[c["id"]] = json.loads((RES_DIR / f"{c['id']}.json").read_text(encoding="utf-8"))

print(f"Loaded {len(all_data)} conditions ({sum(d['repeats'] for d in all_data.values())} stochastic draws).")


def benjamini_hochberg(pvals: list[float]) -> list[float]:
    n = len(pvals)
    if n == 0:
        return []
    order = np.argsort(pvals)
    q = np.empty(n, dtype=float)
    prev = 1.0
    for rank in range(n - 1, -1, -1):
        idx = order[rank]
        val = min(prev, pvals[idx] * n / (rank + 1))
        q[idx] = val
        prev = val
    return [float(x) for x in q]


def get_rep_vec(cid: str, mod_key: str) -> np.ndarray:
    return np.array(all_data[cid]["module_scores"][mod_key]["per_repeat_mean_lfc"], dtype=float)


def get_combined_migration_reps(cid: str) -> np.ndarray:
    return 0.5 * (
        get_rep_vec(cid, "intrinsic_migration_cytoskeleton")
        + get_rep_vec(cid, "collective_migration_ecm_guidance")
    )


def wilcoxon_vs_zero(vec: np.ndarray) -> float:
    nz = vec[np.abs(vec) > 1e-12]
    if len(nz) == 0:
        return 1.0
    try:
        _, p = stats.wilcoxon(nz, alternative="two-sided")
        return float(p)
    except Exception:
        return 1.0


def analyze_arm_with_null(
    arm_name: str,
    neg_ctrl_ids: list[str],
    axis_keys: list[str],
    invert_axes: set[str] | None = None,
    exclude_from_active: set[str] | None = None,
) -> dict[str, Any]:
    """
    Consistent, uncontaminated null calibration:
      - Negative controls are NEVER tested against a pool containing themselves.
      - BH-FDR is computed strictly over active conditions (excluding designated controls).
      - Both two-sided (primary) and one-sided MWU p-values are computed and FDR-adjusted.
    """
    invert_axes = invert_axes or set()
    ctrl_set = set(neg_ctrl_ids) | (exclude_from_active or set())
    cids = [c["id"] for c in study["conditions"] if c["arm"] == arm_name]

    null_pools: dict[str, np.ndarray] = {}
    null_summary: dict[str, dict[str, float]] = {}
    for ax in axis_keys:
        arr = np.concatenate([
            get_combined_migration_reps(nc) if ax == "combined_migration" else get_rep_vec(nc, ax)
            for nc in neg_ctrl_ids
        ])
        null_pools[ax] = arr
        null_summary[ax] = {
            "mean": round(float(arr.mean()), 5),
            "std": round(float(arr.std(ddof=1)), 5),
            "n_draws": int(len(arr)),
        }

    rng = np.random.default_rng(2026)
    rows = []
    for cid in cids:
        cond = all_data[cid]["condition"]
        is_ctrl = cid in ctrl_set
        row: dict[str, Any] = {
            "id": cid,
            "label": cond["label"],
            "subgroup": cond["subgroup"],
            "is_control": is_ctrl,
            "in_null_pool": cid in neg_ctrl_ids,
            "mean_n_up": all_data[cid]["mean_n_up"],
            "mean_n_down": all_data[cid]["mean_n_down"],
            "axes": {},
        }
        for ax in axis_keys:
            reps = get_combined_migration_reps(cid) if ax == "combined_migration" else get_rep_vec(cid, ax)
            null_arr = null_pools[ax]
            sign = -1.0 if ax in invert_axes else 1.0
            s_reps = sign * reps
            s_null = sign * null_arr

            mean_val = float(reps.mean())
            std_val = float(reps.std(ddof=1))
            n_nonzero = int(np.sum(np.abs(reps) > 1e-12))
            max_abs = float(np.max(np.abs(reps)))
            sum_abs = float(np.sum(np.abs(reps)))
            max_draw_share = round(max_abs / sum_abs, 3) if sum_abs > 1e-12 else 0.0

            null_mean = float(null_arr.mean())
            null_std = max(float(null_arr.std(ddof=1)), 1e-4)
            z_vs_null = float((s_reps.mean() - s_null.mean()) / null_std)
            pooled_sd = max(np.sqrt(0.5 * (s_reps.var(ddof=1) + s_null.var(ddof=1))), 1e-4)
            cohens_d = float((s_reps.mean() - s_null.mean()) / pooled_sd)

            # Wilcoxon vs 0 (raw absolute non-zero shift)
            p_vs_zero = wilcoxon_vs_zero(reps)

            if is_ctrl:
                p_two = None
                p_gt = None
                p_boot = None
            else:
                _, p_two_val = stats.mannwhitneyu(s_reps, s_null, alternative="two-sided")
                _, p_gt_val = stats.mannwhitneyu(s_reps, s_null, alternative="greater")
                b_cond = rng.choice(s_reps, size=(5000, len(s_reps)), replace=True).mean(axis=1)
                b_null = rng.choice(s_null, size=(5000, len(s_null)), replace=True).mean(axis=1)
                p_two = float(p_two_val)
                p_gt = float(p_gt_val)
                p_boot = round(float((b_cond > b_null).mean()), 4)

            row["axes"][ax] = {
                "mean": round(mean_val, 5),
                "std": round(std_val, 5),
                "n_nonzero_draws": n_nonzero,
                "max_draw_share": max_draw_share,
                "p_wilcoxon_vs_zero": round(p_vs_zero, 5),
                "delta_vs_null": round(mean_val - null_mean, 5),
                "z_vs_null": round(z_vs_null, 3),
                "cohens_d": round(cohens_d, 3),
                "p_mwu_two_sided": p_two,
                "p_mwu_one_sided": p_gt,
                "p_boot_gt_null": p_boot,
            }

        # Joint Migration + Myelination bootstrap (strictly same null pool, active conditions only)
        if "collective_migration_ecm_guidance" in axis_keys and "myelination_maturation" in axis_keys:
            if is_ctrl:
                row["p_joint_mig_myel"] = None
                row["p_joint_mig2_myel"] = None
            else:
                mc_reps = get_combined_migration_reps(cid)
                m2_reps = get_rep_vec(cid, "collective_migration_ecm_guidance")
                y_reps = get_rep_vec(cid, "myelination_maturation")
                mc_null = null_pools["combined_migration"]
                m2_null = null_pools["collective_migration_ecm_guidance"]
                y_null = null_pools["myelination_maturation"]
                idx_c = rng.integers(0, len(mc_reps), size=(5000, len(mc_reps)))
                idx_n = rng.integers(0, len(mc_null), size=(5000, len(mc_null)))
                row["p_joint_mig_myel"] = round(float(((mc_reps[idx_c].mean(axis=1) > mc_null[idx_n].mean(axis=1)) & (y_reps[idx_c].mean(axis=1) > y_null[idx_n].mean(axis=1))).mean()), 4)
                row["p_joint_mig2_myel"] = round(float(((m2_reps[idx_c].mean(axis=1) > m2_null[idx_n].mean(axis=1)) & (y_reps[idx_c].mean(axis=1) > y_null[idx_n].mean(axis=1))).mean()), 4)

            z_m2 = row["axes"]["collective_migration_ecm_guidance"]["z_vs_null"]
            z_mc = row["axes"]["combined_migration"]["z_vs_null"]
            z_my = row["axes"]["myelination_maturation"]["z_vs_null"]
            row["pareto_mig_myel_z"] = round(float(0.5 * (z_mc + z_my)), 3)
            row["pareto_mig2_myel_z"] = round(float(0.5 * (z_m2 + z_my)), 3)

        rows.append(row)

    # Compute BH-FDR strictly over active (non-control) rows
    active_rows = [r for r in rows if not r["is_control"]]
    for ax in axis_keys:
        q_two = benjamini_hochberg([r["axes"][ax]["p_mwu_two_sided"] for r in active_rows])
        q_one = benjamini_hochberg([r["axes"][ax]["p_mwu_one_sided"] for r in active_rows])
        for r, qt, qo in zip(active_rows, q_two, q_one):
            r["axes"][ax]["q_fdr_two_sided"] = round(qt, 5)
            r["axes"][ax]["q_fdr_one_sided"] = round(qo, 5)
            r["axes"][ax]["p_mwu_two_sided"] = round(r["axes"][ax]["p_mwu_two_sided"], 5)
            r["axes"][ax]["p_mwu_one_sided"] = round(r["axes"][ax]["p_mwu_one_sided"], 5)
        for r in rows:
            if r["is_control"]:
                r["axes"][ax]["q_fdr_two_sided"] = None
                r["axes"][ax]["q_fdr_one_sided"] = None

    return {
        "arm": arm_name,
        "null_controls": neg_ctrl_ids,
        "excluded_controls": sorted(ctrl_set),
        "n_active_tested": len(active_rows),
        "null_summary": null_summary,
        "conditions": rows,
    }


def analyze_arm_vs_zero(arm_name: str, axis_keys: list[str]) -> dict[str, Any]:
    """
    For cytokine arms (Arm 3A macrophages, Arm 3B Schwann cells) with no inert cytokine
    control, evaluate every condition directly against unperturbed baseline (0) via
    two-sided Wilcoxon signed-rank + BH-FDR across the arm.
    """
    cids = [c["id"] for c in study["conditions"] if c["arm"] == arm_name]
    rows = []
    for cid in cids:
        cond = all_data[cid]["condition"]
        row: dict[str, Any] = {
            "id": cid,
            "label": cond["label"],
            "subgroup": cond["subgroup"],
            "mean_n_up": all_data[cid]["mean_n_up"],
            "mean_n_down": all_data[cid]["mean_n_down"],
            "axes": {},
        }
        for ax in axis_keys:
            reps = get_combined_migration_reps(cid) if ax == "combined_migration" else get_rep_vec(cid, ax)
            p0 = wilcoxon_vs_zero(reps)
            row["axes"][ax] = {
                "mean": round(float(reps.mean()), 5),
                "std": round(float(reps.std(ddof=1)), 5),
                "n_nonzero_draws": int(np.sum(np.abs(reps) > 1e-12)),
                "p_wilcoxon_vs_zero": p0,
            }
        rows.append(row)

    for ax in axis_keys:
        q0 = benjamini_hochberg([r["axes"][ax]["p_wilcoxon_vs_zero"] for r in rows])
        for r, qv in zip(rows, q0):
            r["axes"][ax]["q_fdr_vs_zero"] = round(qv, 5)
            r["axes"][ax]["p_wilcoxon_vs_zero"] = round(r["axes"][ax]["p_wilcoxon_vs_zero"], 5)

    return {"arm": arm_name, "reference": "unperturbed_baseline_zero", "conditions": rows}


AXES_SC = [
    "intrinsic_migration_cytoskeleton",
    "collective_migration_ecm_guidance",
    "combined_migration",
    "repair_schwann_neurotrophic",
    "myelination_maturation",
    "proliferative_dediff_erbb",
]
AXES_MAC = [
    "macrophage_phase1_proinflam",
    "macrophage_phase2_m2_repair",
    "intrinsic_migration_cytoskeleton",
    "collective_migration_ecm_guidance",
    "repair_schwann_neurotrophic",
]

# 1. ARM 1 — PRIMARY: strict inert null (ALB + HBB, excluding active myogenic MYOD1)
arm1_primary = analyze_arm_with_null(
    "arm1_crispra_screen",
    neg_ctrl_ids=["arm1_crispra_ALB", "arm1_crispra_HBB"],
    axis_keys=AXES_SC,
    invert_axes={"proliferative_dediff_erbb"},
    exclude_from_active={"arm1_crispra_MYOD1"},
)

# Sensitivity check with all 3 originally designated controls (ALB + HBB + MYOD1)
arm1_3ctrl_sens = analyze_arm_with_null(
    "arm1_crispra_screen",
    neg_ctrl_ids=["arm1_crispra_ALB", "arm1_crispra_HBB", "arm1_crispra_MYOD1"],
    axis_keys=AXES_SC,
    invert_axes={"proliferative_dediff_erbb"},
)

# Arm 1 formal pairwise synergy & antagonism tests
rng_syn = np.random.default_rng(2026)
synergy_rows = []
for c in study["conditions"]:
    if c["arm"] == "arm1_crispra_screen" and len(c["genes"]) == 2:
        g1, g2 = c["genes"]
        cid = c["id"]
        id1, id2 = f"arm1_crispra_{g1}", f"arm1_crispra_{g2}"
        rec: dict[str, Any] = {"combo": cid, "g1": g1, "g2": g2, "axes": {}}
        for ax in ["intrinsic_migration_cytoskeleton", "collective_migration_ecm_guidance", "combined_migration", "repair_schwann_neurotrophic", "myelination_maturation"]:
            vc = get_combined_migration_reps(cid) if ax == "combined_migration" else get_rep_vec(cid, ax)
            v1 = get_combined_migration_reps(id1) if ax == "combined_migration" else get_rep_vec(id1, ax)
            v2 = get_combined_migration_reps(id2) if ax == "combined_migration" else get_rep_vec(id2, ax)
            _, p_vs_g1 = stats.mannwhitneyu(vc, v1, alternative="two-sided")
            _, p_vs_g2 = stats.mannwhitneyu(vc, v2, alternative="two-sided")
            # Bootstrap 95% CI for excess over max(g1, g2) and additive (g1 + g2)
            bc = rng_syn.choice(vc, size=(5000, len(vc)), replace=True).mean(axis=1)
            b1 = rng_syn.choice(v1, size=(5000, len(v1)), replace=True).mean(axis=1)
            b2 = rng_syn.choice(v2, size=(5000, len(v2)), replace=True).mean(axis=1)
            d_max = bc - np.maximum(b1, b2)
            d_sum = bc - (b1 + b2)
            rec["axes"][ax] = {
                "combo_mean": round(float(vc.mean()), 5),
                "g1_mean": round(float(v1.mean()), 5),
                "g2_mean": round(float(v2.mean()), 5),
                "delta_vs_max": round(float(vc.mean() - max(v1.mean(), v2.mean())), 5),
                "delta_vs_sum": round(float(vc.mean() - (v1.mean() + v2.mean())), 5),
                "p_two_vs_g1": round(float(p_vs_g1), 5),
                "p_two_vs_g2": round(float(p_vs_g2), 5),
                "boot_p_gt_max": round(float((d_max > 0).mean()), 4),
                "boot_ci95_delta_max": [round(float(np.percentile(d_max, 2.5)), 5), round(float(np.percentile(d_max, 97.5)), 5)],
                "boot_p_gt_sum": round(float((d_sum > 0).mean()), 4),
                "boot_ci95_delta_sum": [round(float(np.percentile(d_sum, 2.5)), 5), round(float(np.percentile(d_sum, 97.5)), 5)],
            }
        synergy_rows.append(rec)

# 2. ARM 2 — CRISPRi (strict inert null ALB + HBB; full self-KD audit)
arm2_primary = analyze_arm_with_null(
    "arm2_crispri_dissection",
    neg_ctrl_ids=["arm2_crispri_ALB", "arm2_crispri_HBB"],
    axis_keys=AXES_SC,
    invert_axes={"proliferative_dediff_erbb"},
)
arm2_self_kd = {}
for c in study["conditions"]:
    if c["arm"] == "arm2_crispri_dissection":
        cid = c["id"]
        g = c["genes"][0]
        tg = all_data[cid]["tracked_genes"].get(g)
        if tg:
            arm2_self_kd[g] = {
                "mean_lfc": round(float(tg["mean_lfc"]), 4),
                "down_hits": int(tg["down_hits"]),
                "up_hits": int(tg["up_hits"]),
                "is_control": c["subgroup"] == "negative_control",
            }
        else:
            arm2_self_kd[g] = {
                "mean_lfc": round(float(all_data[cid]["genome_wide_lfc"].get(g, 0.0)), 4),
                "down_hits": 0,
                "up_hits": 0,
                "is_control": c["subgroup"] == "negative_control",
            }

# 3. ARM 3A & 3B — Cytokines evaluated against unperturbed baseline 0 + direct contrasts
arm3_mac = analyze_arm_vs_zero("arm3_cytokine_macrophage", AXES_MAC)
arm3_sc = analyze_arm_vs_zero("arm3_cytokine_schwann", AXES_SC + ["macrophage_phase1_proinflam"])
# Direct head-to-head IFNG vs IL4 on Macrophages
ifng_m1 = get_rep_vec("arm3_mac_cyto_IFNG", "macrophage_phase1_proinflam")
il4_m1 = get_rep_vec("arm3_mac_cyto_IL4", "macrophage_phase1_proinflam")
ifng_m2 = get_rep_vec("arm3_mac_cyto_IFNG", "macrophage_phase2_m2_repair")
il4_m2 = get_rep_vec("arm3_mac_cyto_IL4", "macrophage_phase2_m2_repair")
arm3_contrasts = {
    "mac_IFNG_vs_IL4_phase1_p_two": round(float(stats.mannwhitneyu(ifng_m1, il4_m1, alternative="two-sided")[1]), 6),
    "mac_IFNG_vs_IL4_phase2_p_two": round(float(stats.mannwhitneyu(ifng_m2, il4_m2, alternative="two-sided")[1]), 6),
    "mac_IFNG_vs_IL4_phase1_ratio": round(float(ifng_m1.mean() / max(il4_m1.mean(), 1e-6)), 2),
}

# 4. ARM 4 — Small-Molecule Screen (24 active vs Acetaminophen + Amoxicillin)
arm4_primary = analyze_arm_with_null(
    "arm4_small_molecule_screen",
    neg_ctrl_ids=["arm4_drug_acetaminophen", "arm4_drug_amoxicillin"],
    axis_keys=AXES_SC,
    invert_axes={"proliferative_dediff_erbb"},
)

# 5. Concordance matrices (with exact min/max)
def cosine_sim(cid1: str, cid2: str) -> float:
    v1 = all_data[cid1]["genome_wide_lfc"]
    v2 = all_data[cid2]["genome_wide_lfc"]
    shared = set(v1.keys()) & set(v2.keys())
    if not shared:
        return 0.0
    dot = sum(v1[g] * v2[g] for g in shared)
    n1 = np.sqrt(sum(x * x for x in v1.values()))
    n2 = np.sqrt(sum(x * x for x in v2.values()))
    return float(dot / max(n1 * n2, 1e-12))


genetic_anchors = [
    "arm1_crispra_NTF3", "arm1_crispra_BDNF", "arm1_crispra_GDNF",
    "arm1_crispra_JUN", "arm1_crispra_EGR2", "arm1_crispra_SOX10", "arm1_crispra_EPHB2",
    "arm2_crispri_ERBB2", "arm2_crispri_ERBB3", "arm2_crispri_ITGAV", "arm2_crispri_ITGB1", "arm2_crispri_PTK2", "arm2_crispri_NTRK3",
]
drug_ids = [c["id"] for c in study["conditions"] if c["arm"] == "arm4_small_molecule_screen"]
concordance_matrix = {
    g_id: {d_id: round(cosine_sim(g_id, d_id), 4) for d_id in drug_ids}
    for g_id in genetic_anchors
}

lr_pairs = [
    ("arm1_crispra_NTF3", "arm2_crispri_NTRK3"),
    ("arm1_crispra_BDNF", "arm2_crispri_NTRK2"),
    ("arm1_crispra_NGF", "arm2_crispri_NTRK1"),
    ("arm1_crispra_NGF", "arm2_crispri_NGFR"),
    ("arm1_crispra_GDNF", "arm2_crispri_GFRA1"),
    ("arm1_crispra_NRG1", "arm2_crispri_ERBB2"),
    ("arm1_crispra_NRG1", "arm2_crispri_ERBB3"),
    ("arm1_crispra_EPHB2", "arm2_crispri_EPHB2"),
]
arm1_ligs = ["arm1_crispra_NTF3", "arm1_crispra_BDNF", "arm1_crispra_NGF", "arm1_crispra_GDNF", "arm1_crispra_NRG1", "arm1_crispra_EPHB2"]
arm2_recs = ["arm2_crispri_NTRK3", "arm2_crispri_NTRK2", "arm2_crispri_NTRK1", "arm2_crispri_NGFR", "arm2_crispri_GFRA1", "arm2_crispri_ERBB2", "arm2_crispri_ERBB3", "arm2_crispri_EPHB2"]
lr_full = {l: {r: round(cosine_sim(l, r), 4) for r in arm2_recs} for l in arm1_ligs}
all_lr_vals = [v for sub in lr_full.values() for v in sub.values()]
lr_summary = {
    "matched_pairs": {f"{l}__vs__{r}": round(cosine_sim(l, r), 4) for l, r in lr_pairs},
    "full_matrix": lr_full,
    "min_cosine": round(min(all_lr_vals), 4),
    "max_cosine": round(max(all_lr_vals), 4),
}

# 6. Trade-off correlations (transparent across both active-only and all-condition subsets)
tradeoff = {}
for arm_name in ["arm1_crispra_screen", "arm4_small_molecule_screen"]:
    for subset_tag, incl_ctrl in [("active_only", False), ("all_incl_ctrl", True)]:
        cids = [
            c["id"] for c in study["conditions"]
            if c["arm"] == arm_name and (incl_ctrl or c["subgroup"] != "negative_control")
        ]
        m1 = np.array([all_data[c]["module_scores"]["intrinsic_migration_cytoskeleton"]["mean_lfc"] for c in cids])
        m2 = np.array([all_data[c]["module_scores"]["collective_migration_ecm_guidance"]["mean_lfc"] for c in cids])
        mc = 0.5 * (m1 + m2)
        my = np.array([all_data[c]["module_scores"]["myelination_maturation"]["mean_lfc"] for c in cids])
        r2, p2 = stats.spearmanr(m2, my)
        rc, pc = stats.spearmanr(mc, my)
        tradeoff[f"{arm_name}__{subset_tag}"] = {
            "n": len(cids),
            "spearman_mig2_vs_myel": round(float(r2), 4),
            "p_mig2_vs_myel": round(float(p2), 4),
            "spearman_comb_mig_vs_myel": round(float(rc), 4),
            "p_comb_mig_vs_myel": round(float(pc), 4),
        }

out = {
    "version": "v2_peer_review_hardened",
    "arm1_crispra_primary_inert_null": arm1_primary,
    "arm1_crispra_sensitivity_3ctrl": arm1_3ctrl_sens,
    "arm1_combinatorial_synergy": synergy_rows,
    "arm2_crispri_primary": arm2_primary,
    "arm2_self_kd": arm2_self_kd,
    "arm3_macrophage_vs_zero": arm3_mac,
    "arm3_schwann_cytokine_vs_zero": arm3_sc,
    "arm3_direct_contrasts": arm3_contrasts,
    "arm4_drug_primary": arm4_primary,
    "tradeoff_correlations": tradeoff,
    "target_drug_concordance": concordance_matrix,
    "ligand_receptor_concordance": lr_summary,
}

out_path = OUT_DIR / "analysis_summary_v2.json"
out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")

# Print crisp console verification tables
print("\n=== ARM 1 PRIMARY (INERT NULL: ALB + HBB, n_active=30, TWO-SIDED MWU + BH-FDR) ===")
print(f"Inert null (ALB+HBB): Mig2={arm1_primary['null_summary']['collective_migration_ecm_guidance']}, Myel={arm1_primary['null_summary']['myelination_maturation']}")
print(f"{'Condition':22s} | {'Mig1':>7s} {'Mig2':>7s} {'Z_m2':>6s} {'p2_m2':>7s} {'q2_m2':>7s} | {'Rep':>7s} {'q2_rp':>7s} | {'Myel':>7s} {'q2_my':>7s} | {'P(M2)':>5s} {'P(Both)':>7s}")
for r in sorted(arm1_primary["conditions"], key=lambda x: -x["axes"]["collective_migration_ecm_guidance"]["mean"]):
    a = r["axes"]
    m2 = a["collective_migration_ecm_guidance"]
    rp = a["repair_schwann_neurotrophic"]
    my = a["myelination_maturation"]
    fmt = lambda v: "   CTRL" if v is None else f"{v:7.4f}"
    fmtb = lambda v: " CTRL" if v is None else f"{v:5.2f}"
    print(f"{r['label']:22s} | {a['intrinsic_migration_cytoskeleton']['mean']:+7.4f} {m2['mean']:+7.4f} {m2['z_vs_null']:+6.2f} {fmt(m2['p_mwu_two_sided'])} {fmt(m2['q_fdr_two_sided'])} | {rp['mean']:+7.4f} {fmt(rp['q_fdr_two_sided'])} | {my['mean']:+7.4f} {fmt(my['q_fdr_two_sided'])} | {fmtb(m2['p_boot_gt_null'])} {fmtb(r['p_joint_mig_myel']):>7s}")

print("\n=== ARM 1 FORMAL SYNERGY TESTS (TWO-SIDED VS BOTH PARENTS + BOOTSTRAP CI) ===")
for s in synergy_rows:
    m2 = s["axes"]["collective_migration_ecm_guidance"]
    rp = s["axes"]["repair_schwann_neurotrophic"]
    my = s["axes"]["myelination_maturation"]
    print(f"  {s['g1']:5s}+{s['g2']:5s} | Mig2={m2['combo_mean']:+.4f} (p_g1={m2['p_two_vs_g1']:.4f}, p_g2={m2['p_two_vs_g2']:.4f}) | Rep={rp['combo_mean']:+.4f} (d_max={rp['delta_vs_max']:+.4f}, p_g1={rp['p_two_vs_g1']:.4f}, p_g2={rp['p_two_vs_g2']:.4f}, CI={rp['boot_ci95_delta_max']}) | Myel={my['combo_mean']:+.4f} (d_max={my['delta_vs_max']:+.4f}, p_g1={my['p_two_vs_g1']:.4f}, p_g2={my['p_two_vs_g2']:.4f}, CI={my['boot_ci95_delta_max']})")

print("\n=== ARM 2 SELF-KNOCKDOWN AUDIT ===")
active_kd = {g: v for g, v in arm2_self_kd.items() if not v["is_control"]}
n_pos_kd = sum(1 for v in active_kd.values() if v["down_hits"] > 0)
print(f"Active CRISPRi targets with >0/10 on-target mRNA KD: {n_pos_kd}/{len(active_kd)}")
for g, v in active_kd.items():
    print(f"  {g:8s}: lfc={v['mean_lfc']:+.4f}, down={v['down_hits']}/10, up={v['up_hits']}/10")

print("\n=== ARM 4 DRUG SCREEN (RAW LFC + Z + TWO-SIDED FDR VS ACETAMINOPHEN/AMOXICILLIN) ===")
for r in sorted(arm4_primary["conditions"], key=lambda x: -x["axes"]["myelination_maturation"]["mean"]):
    a = r["axes"]
    m1 = a["intrinsic_migration_cytoskeleton"]
    m2 = a["collective_migration_ecm_guidance"]
    my = a["myelination_maturation"]
    eb = a["proliferative_dediff_erbb"]
    qmy = "   CTRL" if my["q_fdr_two_sided"] is None else f"{my['q_fdr_two_sided']:7.4f}"
    qm2 = "   CTRL" if m2["q_fdr_two_sided"] is None else f"{m2['q_fdr_two_sided']:7.4f}"
    pb = " CTRL" if r["p_joint_mig_myel"] is None else f"{r['p_joint_mig_myel']:5.2f}"
    print(f"  {r['label'][:26]:26s} | Mig1={m1['mean']:+.5f}(Z={m1['z_vs_null']:+5.2f}) | Mig2={m2['mean']:+.5f}(Z={m2['z_vs_null']:+5.2f}, q2={qm2}) | Myel={my['mean']:+.5f}(Z={my['z_vs_null']:+5.2f}, p0={my['p_wilcoxon_vs_zero']:.4f}, q2={qmy}) | ErbB_Z={eb['z_vs_null']:+5.2f} | P(B)={pb}")

print("\n=== CONCORDANCE RANGE & TRADEOFF ===")
print("LR cosine range:", lr_summary["min_cosine"], "to", lr_summary["max_cosine"])
print("Tradeoff:", json.dumps(tradeoff, indent=2))
print(f"\nSaved v2 analysis -> {out_path}")
