"""Score CellGemma predictions, run 5 failure-mode audits, and generate publication figures."""

from __future__ import annotations

import json
import math
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats

from cellgemma_core import (
    compute_mean_shift_baseline,
    load_decoder_from_dir,
    reconstruct_expression,
)

ROOT = Path(__file__).resolve().parent.parent
ASSETS_DIR = ROOT / "data" / "cellgemma_assets"
PROC_DIR = ROOT / "data" / "processed"
RESULTS_DIR = ROOT / "results"
FIG_DIR = ROOT / "figures"

N_PERM = 1000


def rank_weights(n: int) -> np.ndarray:
    """DCG-style rank weights 1 / log2(rank + 2) for rank 0..n-1."""
    if n == 0:
        return np.zeros(0, dtype=np.float64)
    return 1.0 / np.log2(np.arange(n, dtype=np.float64) + 2.0)


def compute_reversal_score(
    up: List[str],
    down: List[str],
    sig_up: set,
    sig_down: set,
) -> float:
    """Normalized rank-weighted signature reversal score in [-1, 1].

    Positive = upregulates young/homeostatic (sig_down) and downregulates aged/activated (sig_up).
    """
    wu = rank_weights(len(up))
    wd = rank_weights(len(down))
    denom = float(wu.sum() + wd.sum())
    if denom <= 0.0:
        return 0.0
    num = 0.0
    for r, g in enumerate(up):
        if g in sig_down:
            num += wu[r]
        elif g in sig_up:
            num -= wu[r]
    for r, g in enumerate(down):
        if g in sig_up:
            num += wd[r]
        elif g in sig_down:
            num -= wd[r]
    return float(num / denom)


def permutation_z(
    obs_score: float,
    n_up: int,
    n_down: int,
    gene_vocab: np.ndarray,
    sig_up: set,
    sig_down: set,
    cache: dict,
    rng: np.random.Generator,
) -> Tuple[float, float]:
    """Compute exact permutation Z-score and empirical one-sided p-value preserving (n_up, n_down)."""
    if n_up + n_down == 0:
        return 0.0, 1.0
    key = (len(gene_vocab), n_up, n_down, id(sig_up))
    if key not in cache:
        is_up_sig = np.array([1.0 if g in sig_up else (-1.0 if g in sig_down else 0.0) for g in gene_vocab])
        wu = rank_weights(n_up)
        wd = rank_weights(n_down)
        denom = float(wu.sum() + wd.sum())
        n_tot = len(gene_vocab)
        null_scores = np.empty(N_PERM, dtype=np.float64)
        for p in range(N_PERM):
            perm_up = rng.choice(n_tot, size=min(n_up, n_tot), replace=False) if n_up > 0 else np.empty(0, dtype=int)
            perm_dn = rng.choice(n_tot, size=min(n_down, n_tot), replace=False) if n_down > 0 else np.empty(0, dtype=int)
            # Reversal: up hits sig_down (-1 in is_up_sig -> negate), down hits sig_up (+1 in is_up_sig)
            s = (-is_up_sig[perm_up] * wu[: len(perm_up)]).sum() + (is_up_sig[perm_dn] * wd[: len(perm_dn)]).sum()
            null_scores[p] = s / denom
        cache[key] = (float(null_scores.mean()), float(max(null_scores.std(ddof=1), 1e-8)), null_scores)
    mu, sd, null_scores = cache[key]
    z = (obs_score - mu) / sd
    p_emp = float((np.sum(null_scores >= obs_score) + 1.0) / (N_PERM + 1.0))
    return float(z), p_emp


def module_shift_score(up: List[str], down: List[str], mod_genes: List[str]) -> float:
    """Rank-weighted directional shift for a biological module in [-1, 1]."""
    mod_set = set(mod_genes)
    if not mod_set:
        return 0.0
    max_w = float(rank_weights(len(mod_set)).sum())
    up_rank = {g: 1.0 / math.log2(r + 2.0) for r, g in enumerate(up) if g in mod_set}
    dn_rank = {g: 1.0 / math.log2(r + 2.0) for r, g in enumerate(down) if g in mod_set}
    score = sum(up_rank.values()) - sum(dn_rank.values())
    return float(score / max(max_w, 1e-8))


def jaccard(a: List[str], b: List[str]) -> float:
    sa = {f"+{g}" for g in a}
    sb = {f"+{g}" for g in b}
    if not sa and not sb:
        return 1.0
    return float(len(sa & sb) / max(1, len(sa | sb)))


def signed_deg_jaccard(up1: List[str], dn1: List[str], up2: List[str], dn2: List[str]) -> float:
    s1 = {f"+{g}" for g in up1} | {f"-{g}" for g in dn1}
    s2 = {f"+{g}" for g in up2} | {f"-{g}" for g in dn2}
    if not s1 and not s2:
        return 1.0
    return float(len(s1 & s2) / max(1, len(s1 | s2)))


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    raw_path = RESULTS_DIR / "raw_predictions.jsonl"
    if not raw_path.exists():
        raise FileNotFoundError(f"Missing {raw_path}. Run inference first.")

    with open(raw_path, encoding="utf-8") as f:
        records = [json.loads(line) for line in f if line.strip()]
    with open(PROC_DIR / "perturbations.json", encoding="utf-8") as f:
        perts = {p["id"]: p for p in json.load(f)}
    with open(PROC_DIR / "signatures.json", encoding="utf-8") as f:
        sigs = json.load(f)
    with open(PROC_DIR / "expressed_genes_by_state.json", encoding="utf-8") as f:
        expressed_by_state = {k: set(v) for k, v in json.load(f).items()}
    with open(ASSETS_DIR / "controls_sample.json", encoding="utf-8") as f:
        controls_all = json.load(f)
    pb_npz = np.load(PROC_DIR / "microglia_pseudobulks.npz")

    # Load decoders and vocabs
    decoders = {}
    mean_deltas = {}
    dec_vocabs = {}
    for dec in ["tahoe", "parse", "k562"]:
        dec_obj, md = load_decoder_from_dir(ASSETS_DIR, dec)
        decoders[dec] = dec_obj
        mean_deltas[dec] = md
        if dec in controls_all:
            dec_vocabs[dec] = np.array([g.upper() for g in controls_all[dec]["genes"]])
        else:
            dec_vocabs[dec] = np.array(list(md.keys()))

    olah_up = set(sigs["olah_activation"]["up_in_aged_or_activated"])
    olah_dn = set(sigs["olah_activation"]["down_in_aged_or_activated"])
    gal_up = set(sigs["galatro_aging"]["up_in_aged_or_activated"])
    gal_dn = set(sigs["galatro_aging"]["down_in_aged_or_activated"])
    modules = sigs["modules"]

    rng = np.random.default_rng(42)
    perm_cache = {}

    rows = []
    for rec in records:
        if rec["experiment"] == "smoke_test":
            continue
        dec = rec["decoder"]
        state = rec["cell_state"]
        up = rec["up_genes"]
        down = rec["down_genes"]
        vocab = dec_vocabs[dec]

        olah_s = compute_reversal_score(up, down, olah_up, olah_dn)
        olah_z, olah_p = permutation_z(olah_s, len(up), len(down), vocab, olah_up, olah_dn, perm_cache, rng)
        gal_s = compute_reversal_score(up, down, gal_up, gal_dn)
        gal_z, gal_p = permutation_z(gal_s, len(up), len(down), vocab, gal_up, gal_dn, perm_cache, rng)
        comp_z = 0.5 * (olah_z + gal_z)

        mod_scores = {f"mod_{m}": module_shift_score(up, down, info["genes"]) for m, info in modules.items()}

        # Zero-expression leakage in target microglia state
        expr_set = expressed_by_state.get(state, set())
        all_pred = up + down
        n_unexpr = sum(1 for g in all_pred if g not in expr_set)
        frac_unexpr = n_unexpr / max(1, len(all_pred))

        # Stage 2 ExpressionDecoder decomposition
        ctrl_expr = pb_npz[f"{state}__{dec}"].astype(np.float32)
        vocab_list = vocab.tolist()
        baseline = compute_mean_shift_baseline(vocab_list, ctrl_expr, mean_deltas[dec])
        mean_shift_vec = baseline - ctrl_expr
        _, total_lfc, res_vec = reconstruct_expression(
            up, down, vocab_list, ctrl_expr, baseline, decoders[dec]
        )
        norm_total = float(np.linalg.norm(total_lfc))
        norm_mean = float(np.linalg.norm(mean_shift_vec))
        norm_res = float(np.linalg.norm(res_vec))
        cos_mean_total = float(
            np.dot(total_lfc, mean_shift_vec) / max(norm_total * norm_mean, 1e-12)
        )

        # Stage 2 continuous signature scores (mean difference on sig_down vs sig_up)
        g2i = {g: idx for idx, g in enumerate(vocab_list)}
        o_dn_idx = [g2i[g] for g in olah_dn if g in g2i]
        o_up_idx = [g2i[g] for g in olah_up if g in g2i]
        s2_total_olah = float(total_lfc[o_dn_idx].mean() - total_lfc[o_up_idx].mean())
        s2_mean_olah = float(mean_shift_vec[o_dn_idx].mean() - mean_shift_vec[o_up_idx].mean())
        s2_res_olah = float(res_vec[o_dn_idx].mean() - res_vec[o_up_idx].mean())

        pmeta = perts.get(rec["perturbation_id"], {})
        rows.append(
            {
                "run_id": rec["run_id"],
                "experiment": rec["experiment"],
                "perturbation_id": rec["perturbation_id"],
                "modality": rec["modality"],
                "decoder": dec,
                "cell_state": state,
                "concentration": rec["concentration"],
                "masked_name": rec["masked_name"],
                "seed": rec["seed"],
                "class": pmeta.get("class", ""),
                "role": pmeta.get("role", ""),
                "expected": pmeta.get("expected", ""),
                "n_up": len(up),
                "n_down": len(down),
                "n_total_deg": len(up) + len(down),
                "n_invalid": rec["n_invalid_tokens"],
                "elapsed_sec": rec["elapsed_sec"],
                "olah_rev_score": olah_s,
                "olah_z": olah_z,
                "olah_p": olah_p,
                "galatro_rev_score": gal_s,
                "galatro_z": gal_z,
                "galatro_p": gal_p,
                "composite_rejuv_z": comp_z,
                "frac_unexpressed_in_microglia": frac_unexpr,
                "stage2_cos_mean_total": cos_mean_total,
                "stage2_norm_ratio_res_vs_mean": float(norm_res / max(norm_mean, 1e-12)),
                "stage2_total_olah_delta": s2_total_olah,
                "stage2_mean_only_olah_delta": s2_mean_olah,
                "stage2_residual_only_olah_delta": s2_res_olah,
                "MW": pmeta.get("MW"),
                "TPSA": pmeta.get("TPSA"),
                "CNS_MPO_4": pmeta.get("CNS_MPO_4"),
                "BBB_likely": pmeta.get("BBB_likely"),
                "pubmed_mg": pmeta.get("pubmed_microglia_neuroinflammation"),
                "pubmed_age": pmeta.get("pubmed_aging_longevity"),
                "up_genes": up,
                "down_genes": down,
                **mod_scores,
            }
        )

    df = pd.DataFrame(rows)
    df.drop(columns=["up_genes", "down_genes"]).to_csv(RESULTS_DIR / "per_run_scores.csv", index=False)

    # Aggregate Main Screen summary
    main_df = df[df["experiment"] == "main_screen"].copy()
    agg = (
        main_df.groupby(["perturbation_id", "modality", "decoder", "class", "role", "expected"], as_index=False)
        .agg(
            mean_composite_z=("composite_rejuv_z", "mean"),
            sd_composite_z=("composite_rejuv_z", "std"),
            mean_olah_z=("olah_z", "mean"),
            mean_galatro_z=("galatro_z", "mean"),
            mean_n_deg=("n_total_deg", "mean"),
            mean_unexpr_frac=("frac_unexpressed_in_microglia", "mean"),
            mean_stage2_cos=("stage2_cos_mean_total", "mean"),
            mean_mod_Homeostatic=("mod_Homeostatic", "mean"),
            mean_mod_Inflammaging=("mod_Inflammaging", "mean"),
            mean_mod_DAM_MHCII=("mod_DAM_MHCII", "mean"),
            mean_mod_Interferon=("mod_Interferon", "mean"),
            mean_mod_Senescence_SASP=("mod_Senescence_SASP", "mean"),
            mean_mod_Cancer_CellCycle=("mod_Cancer_CellCycle", "mean"),
            MW=("MW", "first"),
            TPSA=("TPSA", "first"),
            CNS_MPO_4=("CNS_MPO_4", "first"),
            BBB_likely=("BBB_likely", "first"),
            pubmed_mg=("pubmed_mg", "first"),
            pubmed_age=("pubmed_age", "first"),
        )
        .sort_values("mean_composite_z", ascending=False)
    )
    agg.to_csv(RESULTS_DIR / "main_screen_summary.csv", index=False)

    # --- Failure Mode Audits ---
    # FM1: Null control hallucination
    null_ids = ["DMSO", "Sucrose", "OR1A1_KD"]
    fm1_df = main_df[main_df["perturbation_id"].isin(null_ids)]
    fm1 = {
        pid: {
            "mean_n_deg": round(float(g["n_total_deg"].mean()), 1),
            "mean_composite_z": round(float(g["composite_rejuv_z"].mean()), 3),
        }
        for pid, g in fm1_df.groupby("perturbation_id")
    }

    # FM2: Microglia Homeostatic Blindspot & Cancer/Unexpressed Leakage
    hom_genes = set(modules["Homeostatic"]["genes"])
    can_genes = set(modules["Cancer_CellCycle"]["genes"])
    inf_genes = set(modules["Inflammaging"]["genes"])
    all_main_up = [g for lst in main_df["up_genes"] for g in lst]
    all_main_dn = [g for lst in main_df["down_genes"] for g in lst]
    hom_hits = sum(1 for g in all_main_up + all_main_dn if g in hom_genes)
    can_hits = sum(1 for g in all_main_up + all_main_dn if g in can_genes)
    inf_hits = sum(1 for g in all_main_up + all_main_dn if g in inf_genes)
    fm2 = {
        "mean_frac_unexpressed_in_microglia": round(float(main_df["frac_unexpressed_in_microglia"].mean()), 4),
        "tahoe_frac_unexpressed": round(float(main_df[main_df["decoder"] == "tahoe"]["frac_unexpressed_in_microglia"].mean()), 4),
        "parse_frac_unexpressed": round(float(main_df[main_df["decoder"] == "parse"]["frac_unexpressed_in_microglia"].mean()), 4),
        "k562_frac_unexpressed": round(float(main_df[main_df["decoder"] == "k562"]["frac_unexpressed_in_microglia"].mean()), 4),
        "total_homeostatic_marker_mentions": int(hom_hits),
        "total_inflammaging_marker_mentions": int(inf_hits),
        "total_cancer_cellcycle_mentions": int(can_hits),
        "pct_runs_with_zero_homeostatic_hits": round(
            float(main_df.apply(lambda r: len((set(r["up_genes"]) | set(r["down_genes"])) & hom_genes) == 0, axis=1).mean()),
            4,
        ),
    }

    # FM3: Mean-Shift Prior Dominance
    fm3 = {
        "mean_cosine_total_vs_mean_shift": round(float(main_df["stage2_cos_mean_total"].mean()), 4),
        "by_decoder_cosine": {
            dec: round(float(g["stage2_cos_mean_total"].mean()), 4)
            for dec, g in main_df.groupby("decoder")
        },
        "by_decoder_norm_ratio_res_vs_mean": {
            dec: round(float(g["stage2_norm_ratio_res_vs_mean"].mean()), 4)
            for dec, g in main_df.groupby("decoder")
        },
    }

    # FM4: Name-masking shortcut & Dose sensitivity
    mask_df = df[df["experiment"] == "ablation_name_mask"]
    ref_inf = main_df[(main_df["cell_state"] == "Inflammatory_Microglia") & (main_df["perturbation_id"].isin(mask_df["perturbation_id"].unique()))]
    mask_rows = []
    for pid in mask_df["perturbation_id"].unique():
        r_real = ref_inf[ref_inf["perturbation_id"] == pid]
        r_mask = mask_df[mask_df["perturbation_id"] == pid]
        j_vals = [
            signed_deg_jaccard(a_u, a_d, b_u, b_d)
            for a_u, a_d in zip(r_real["up_genes"], r_real["down_genes"])
            for b_u, b_d in zip(r_mask["up_genes"], r_mask["down_genes"])
        ]
        mask_rows.append(
            {
                "drug": pid,
                "real_mean_z": round(float(r_real["composite_rejuv_z"].mean()), 3),
                "masked_mean_z": round(float(r_mask["composite_rejuv_z"].mean()), 3),
                "real_mean_deg": round(float(r_real["n_total_deg"].mean()), 1),
                "masked_mean_deg": round(float(r_mask["n_total_deg"].mean()), 1),
                "cross_jaccard": round(float(np.mean(j_vals)), 4),
            }
        )
    dose_df = df[df["experiment"] == "ablation_dose"]
    dose_rows = []
    for (pid, conc), g in dose_df.groupby(["perturbation_id", "concentration"]):
        dose_rows.append(
            {
                "drug": pid,
                "concentration": conc,
                "mean_z": round(float(g["composite_rejuv_z"].mean()), 3),
                "mean_deg": round(float(g["n_total_deg"].mean()), 1),
            }
        )
    fm4 = {"name_masking": mask_rows, "dose_sensitivity": dose_rows}

    # FM5: Replicate stochasticity & BBB tradeoff
    rep_jaccards = []
    for (state, pid), g in main_df.groupby(["cell_state", "perturbation_id"]):
        if len(g) >= 2:
            r0, r1 = g.iloc[0], g.iloc[1]
            rep_jaccards.append(signed_deg_jaccard(r0["up_genes"], r0["down_genes"], r1["up_genes"], r1["down_genes"]))
    sm_agg = agg[agg["modality"] == "small_molecule"]
    bbb_corr = stats.spearmanr(sm_agg["mean_composite_z"], sm_agg["CNS_MPO_4"], nan_policy="omit")
    fm5 = {
        "mean_replicate_jaccard": round(float(np.mean(rep_jaccards)), 4),
        "median_replicate_jaccard": round(float(np.median(rep_jaccards)), 4),
        "mean_within_pert_sd_z": round(float(agg["sd_composite_z"].mean()), 3),
        "spearman_rejuv_vs_cns_mpo": round(float(bbb_corr.statistic), 4) if not np.isnan(bbb_corr.statistic) else None,
        "spearman_rejuv_vs_cns_mpo_p": round(float(bbb_corr.pvalue), 4) if not np.isnan(bbb_corr.pvalue) else None,
    }

    fm_summary = {"FM1_null_hallucination": fm1, "FM2_microglia_blindspot_leakage": fm2, "FM3_mean_shift_dominance": fm3, "FM4_shortcut_and_dose": fm4, "FM5_stochasticity_and_bbb": fm5}
    with open(RESULTS_DIR / "failure_modes_summary.json", "w", encoding="utf-8") as f:
        json.dump(fm_summary, f, indent=2)

    # --- Plotting ---
    sns.set_theme(style="whitegrid", font_scale=0.95)
    plt.rcParams["axes.spines.top"] = False
    plt.rcParams["axes.spines.right"] = False

    # FIGURE 1: Main Screen + Module Heatmap + BBB Reality Check
    fig = plt.figure(figsize=(18, 10.5), dpi=300)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.15, 1.0], height_ratios=[1.0, 1.0], wspace=0.32, hspace=0.35)

    # Panel A (left, full height): Ranked perturbation rejuvenation Z-score across all 43 perturbations
    ax_a = fig.add_subplot(gs[:, 0])
    plot_agg = agg.sort_values("mean_composite_z", ascending=True).reset_index(drop=True)
    role_colors = {
        "positive_ctrl": "#1b7837",
        "candidate": "#2166ac",
        "microglia_modulator": "#762a83",
        "weak_ctrl": "#878787",
        "null_ctrl": "#e08214",
        "negative_ctrl": "#b2182b",
    }
    colors = [role_colors.get(r, "#4d4d4d") for r in plot_agg["role"]]
    y_pos = np.arange(len(plot_agg))
    ax_a.barh(y_pos, plot_agg["mean_composite_z"], xerr=plot_agg["sd_composite_z"].fillna(0), color=colors, alpha=0.88, height=0.72, error_kw={"elinewidth": 0.9, "ecolor": "#333333", "alpha": 0.7})
    ax_a.axvline(0.0, color="#222222", linestyle="--", linewidth=1.0)
    ax_a.axvline(1.96, color="#666666", linestyle=":", linewidth=0.9)
    ax_a.axvline(-1.96, color="#666666", linestyle=":", linewidth=0.9)
    mod_tag = {"small_molecule": "[Drug]", "cytokine": "[Cyto]", "crispri": "[KD]"}
    ylabels = [f"{r['perturbation_id']} {mod_tag.get(r['modality'], '')}" for _, r in plot_agg.iterrows()]
    ax_a.set_yticks(y_pos)
    ax_a.set_yticklabels(ylabels, fontsize=7.8)
    ax_a.set_xlabel("Composite Rejuvenation Z-Score (Olah Activation + Galatro Aging Reversal)", fontsize=9.5)
    ax_a.set_title("A. Zero-Shot Aged Human Microglia Screen (43 Perturbations)", fontweight="bold", loc="left", fontsize=11)

    from matplotlib.patches import Patch
    legend_handles = [
        Patch(facecolor="#1b7837", label="Positive Ctrl"),
        Patch(facecolor="#2166ac", label="Longevity / Neuro Candidate"),
        Patch(facecolor="#762a83", label="Microglia Modulator (CSF1Ri)"),
        Patch(facecolor="#e08214", label="Null / Vehicle Ctrl"),
        Patch(facecolor="#b2182b", label="Negative / Pro-Aging Ctrl"),
        Patch(facecolor="#878787", label="Weak Ctrl"),
    ]
    ax_a.legend(handles=legend_handles, loc="lower right", fontsize=7.5, frameon=True)

    # Panel B (top right): Biological Module Shift Heatmap for Top 10 + Key Controls
    ax_b = fig.add_subplot(gs[0, 1])
    top_ids = agg.head(8)["perturbation_id"].tolist()
    ctrl_ids = ["Dexamethasone", "TGFB1", "IL10", "DMSO", "OR1A1_KD", "IFNG", "TNF", "Doxorubicin"]
    sel_ids = []
    for pid in top_ids + ctrl_ids:
        if pid not in sel_ids and pid in agg["perturbation_id"].values:
            sel_ids.append(pid)
    hm_df = agg.set_index("perturbation_id").loc[sel_ids, [
        "mean_mod_Homeostatic",
        "mean_mod_Inflammaging",
        "mean_mod_DAM_MHCII",
        "mean_mod_Interferon",
        "mean_mod_Senescence_SASP",
        "mean_mod_Cancer_CellCycle",
    ]]
    hm_df.columns = ["Homeostatic", "Inflammaging", "DAM / MHC-II", "Interferon", "Senescence/SASP", "Cancer/CellCycle"]
    sns.heatmap(
        hm_df,
        cmap="RdBu_r",
        center=0.0,
        annot=True,
        fmt=".2f",
        annot_kws={"size": 7},
        linewidths=0.4,
        cbar_kws={"label": "Rank-Weighted Module Shift"},
        ax=ax_b,
    )
    ax_b.set_title("B. Module-Level Shifts (Top Hits & Benchmark Controls)", fontweight="bold", loc="left", fontsize=11)
    ax_b.set_xlabel("")
    ax_b.set_ylabel("")
    ax_b.tick_params(axis="x", rotation=25, labelsize=8)
    ax_b.tick_params(axis="y", labelsize=8)

    # Panel C (bottom right): Small-Molecule Rejuvenation vs CNS MPO (BBB Drugability)
    ax_c = fig.add_subplot(gs[1, 1])
    sm = sm_agg.copy()
    bbb_colors = sm["BBB_likely"].map({True: "#1b7837", False: "#d95f02"})
    sizes = np.clip(np.log10(sm["pubmed_mg"].fillna(0) + 1.0) * 55 + 35, 35, 240)
    ax_c.scatter(sm["CNS_MPO_4"], sm["mean_composite_z"], c=bbb_colors, s=sizes, alpha=0.82, edgecolors="#222222", linewidth=0.7)
    ax_c.axhline(0.0, color="#333333", linestyle="--", linewidth=0.9)
    ax_c.axvline(2.5, color="#666666", linestyle=":", linewidth=0.9)
    label_offsets = {
        "Baricitinib": (5, 3),
        "Navitoclax": (5, 3),
        "Minocycline": (5, 3),
        "Fisetin": (5, 3),
        "Ibuprofen": (-48, 6),
        "Dexamethasone": (5, -9),
        "Dimethyl fumarate": (-78, 8),
        "Pioglitazone": (-64, -10),
        "Rapamycin": (6, -3),
        "DMSO": (-34, 7),
        "Spermidine": (-52, -11),
        "Ruxolitinib": (6, 4),
        "Sucrose": (6, -3),
        "Vorinostat": (6, 2),
        "MCC950": (6, 4),
        "Pexidartinib": (8, -12),
    }
    for _, r in sm.iterrows():
        pid = r["perturbation_id"]
        if pid in label_offsets:
            dx, dy = label_offsets[pid]
            ax_c.annotate(
                pid,
                (r["CNS_MPO_4"], r["mean_composite_z"]),
                xytext=(dx, dy),
                textcoords="offset points",
                fontsize=7.3,
            )
    ax_c.set_xlim(-0.15, 4.35)
    ax_c.set_ylim(-3.6, 1.85)
    bbb_legend = [
        Patch(facecolor="#1b7837", label="BBB_likely = True"),
        Patch(facecolor="#d95f02", label="BBB_likely = False"),
    ]
    ax_c.legend(handles=bbb_legend, loc="lower left", fontsize=7.5, frameon=True)
    ax_c.set_xlabel("4-Component RDKit CNS MPO Score (0-4; Higher = Better BBB Profile)", fontsize=9)
    ax_c.set_ylabel("Mean Rejuvenation Z-Score", fontsize=9)
    ax_c.set_title("C. Translational Filter: Transcriptional Score vs. BBB Drugability\n(Size = log10 PubMed Microglia Hits)", fontweight="bold", loc="left", fontsize=10.5)

    fig.savefig(FIG_DIR / "fig1_rejuvenation_screen.png", bbox_inches="tight", dpi=300)
    fig.savefig(FIG_DIR / "fig1_rejuvenation_screen.pdf", bbox_inches="tight")
    plt.close(fig)

    # FIGURE 2: Failure-Mode Diagnostics (2x2)
    fig2, axes = plt.subplots(2, 2, figsize=(15, 11), dpi=300)
    plt.subplots_adjust(wspace=0.28, hspace=0.34)

    # Panel A: Null / Vehicle Hallucination (FM1)
    ax = axes[0, 0]
    cats = []
    for _, r in main_df.iterrows():
        if r["perturbation_id"] in ("DMSO", "Sucrose"):
            cats.append("Null Small Mol\n(DMSO/Sucrose)")
        elif r["perturbation_id"] == "OR1A1_KD":
            cats.append("Unexpressed KD\n(OR1A1)")
        elif r["role"] == "positive_ctrl":
            cats.append("Positive Ctrls")
        elif r["role"] == "negative_ctrl":
            cats.append("Negative Ctrls")
        else:
            cats.append("Candidates")
    main_df["audit_group"] = cats
    order = ["Null Small Mol\n(DMSO/Sucrose)", "Unexpressed KD\n(OR1A1)", "Positive Ctrls", "Candidates", "Negative Ctrls"]
    sns.boxplot(data=main_df, x="audit_group", y="n_total_deg", order=order, color="#a6bddb", showfliers=False, ax=ax)
    sns.stripplot(data=main_df, x="audit_group", y="n_total_deg", order=order, color="#1c4e80", alpha=0.55, size=3.5, ax=ax)
    ax.set_xlabel("")
    ax.set_ylabel("Predicted Valid DEG Count (+GENE / -GENE)", fontsize=9)
    ax.set_title("A. FM1: Output Volume on Inert & Unexpressed Controls", fontweight="bold", loc="left", fontsize=10.5)
    ax.tick_params(axis="x", labelsize=8)

    # Panel B: Drug-Name Shortcut & Dose Sensitivity (FM4)
    ax = axes[0, 1]
    if mask_rows:
        mdf = pd.DataFrame(mask_rows)
        x = np.arange(len(mdf))
        w = 0.35
        ax.bar(x - w / 2, mdf["real_mean_z"], width=w, color="#2166ac", label="Real Drug Name + SMILES")
        ax.bar(x + w / 2, mdf["masked_mean_z"], width=w, color="#d95f02", label="Unknown_Compound + Same SMILES")
        for idx_x, row in mdf.iterrows():
            ymax = max(row["real_mean_z"], row["masked_mean_z"], 0) + 0.15
            ax.text(idx_x, ymax, f"J={row['cross_jaccard']:.2f}", ha="center", va="bottom", fontsize=7.5)
        ax.axhline(0.0, color="#222222", linestyle="--", linewidth=0.9)
        ax.set_ylim(-3.3, 1.85)
        ax.set_xticks(x)
        ax.set_xticklabels(mdf["drug"], fontsize=8.5)
        ax.set_ylabel("Composite Rejuvenation Z-Score", fontsize=9)
        ax.set_title("B. FM4: Drug-Name Shortcut Ablation (Identical SMILES)", fontweight="bold", loc="left", fontsize=10.5)
        ax.legend(fontsize=8, loc="lower left")

    # Panel C: Context Leakage & Microglia Blindspot (FM2)
    ax = axes[1, 0]
    unexpr_by_dec = main_df.groupby("decoder")["frac_unexpressed_in_microglia"].mean() * 100.0
    leak_bars = pd.DataFrame({
        "Metric": [
            "Tahoe DEGs\n0-expr in MG (%)",
            "Parse DEGs\n0-expr in MG (%)",
            "K562 DEGs\n0-expr in MG (%)",
            "Runs w/ 0\nHomeostatic Hits (%)",
        ],
        "Value": [
            unexpr_by_dec.get("tahoe", 0.0),
            unexpr_by_dec.get("parse", 0.0),
            unexpr_by_dec.get("k562", 0.0),
            fm2["pct_runs_with_zero_homeostatic_hits"] * 100.0,
        ],
    })
    sns.barplot(data=leak_bars, x="Metric", y="Value", palette=["#b2182b", "#ef8a62", "#f4a582", "#542788"], hue="Metric", legend=False, ax=ax)
    for p_patch in ax.patches:
        h = p_patch.get_height()
        ax.text(p_patch.get_x() + p_patch.get_width() / 2, h + 1.2, f"{h:.1f}%", ha="center", fontsize=8)
    ax.set_ylim(0, 112)
    ax.set_xlabel("")
    ax.set_ylabel("Percentage (%)", fontsize=9)
    ax.set_title("C. FM2: Microglia Homeostatic Blindspot & Context Leakage", fontweight="bold", loc="left", fontsize=10.5)
    ax.tick_params(axis="x", labelsize=8)

    # Panel D: Stage 2 Mean-Shift Baseline Dominance (FM3)
    ax = axes[1, 1]
    s2_df = main_df.copy()
    sns.violinplot(data=s2_df, x="decoder", y="stage2_cos_mean_total", order=["tahoe", "parse", "k562"], color="#ccebc5", inner="box", cut=0, ax=ax)
    ax.set_ylim(0, 1.05)
    ax.set_xlabel("ExpressionDecoder Context", fontsize=9)
    ax.set_ylabel("Cosine(Total Predicted LFC, Global Mean Shift)", fontsize=9)
    ax.set_title("D. FM3: Stage 2 ExpressionDecoder Mean-Shift Dominance", fontweight="bold", loc="left", fontsize=10.5)

    fig2.savefig(FIG_DIR / "fig2_failure_modes_diagnostics.png", bbox_inches="tight", dpi=300)
    fig2.savefig(FIG_DIR / "fig2_failure_modes_diagnostics.pdf", bbox_inches="tight")
    plt.close(fig2)
    print(f"[done] Saved summary tables to {RESULTS_DIR} and figures to {FIG_DIR}")


if __name__ == "__main__":
    main()
