"""Phase 2 analysis: In-silico vehicle calibration, Greedy/Consensus inference, and Wet-Lab ground-truth benchmark."""

from __future__ import annotations

import argparse
import json
import math
from collections import Counter, defaultdict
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
    if n == 0:
        return np.zeros(0, dtype=np.float64)
    return 1.0 / np.log2(np.arange(n, dtype=np.float64) + 2.0)


def compute_signed_score(up: List[str], down: List[str], target_up: set, target_dn: set) -> float:
    """Rank-weighted directional concordance in [-1, 1] (+1 = agrees with target_up/target_dn)."""
    wu = rank_weights(len(up))
    wd = rank_weights(len(down))
    denom = float(wu.sum() + wd.sum())
    if denom <= 0:
        return 0.0
    num = 0.0
    for r, g in enumerate(up):
        if g in target_up:
            num += wu[r]
        elif g in target_dn:
            num -= wu[r]
    for r, g in enumerate(down):
        if g in target_dn:
            num += wd[r]
        elif g in target_up:
            num -= wd[r]
    return float(num / denom)


def perm_z(
    obs: float,
    n_up: int,
    n_down: int,
    vocab: np.ndarray,
    target_up: set,
    target_dn: set,
    cache: dict,
    rng: np.random.Generator,
) -> Tuple[float, float]:
    """1,000-permutation null Z-score for concordance with (target_up, target_dn)."""
    if n_up + n_down == 0:
        return 0.0, 1.0
    key = (len(vocab), n_up, n_down, id(target_up), id(target_dn))
    if key not in cache:
        lab = np.array([1.0 if g in target_up else (-1.0 if g in target_dn else 0.0) for g in vocab])
        wu = rank_weights(n_up)
        wd = rank_weights(n_down)
        denom = float(wu.sum() + wd.sum())
        n_tot = len(vocab)
        null_s = np.empty(N_PERM, dtype=np.float64)
        for p in range(N_PERM):
            pu = rng.choice(n_tot, size=min(n_up, n_tot), replace=False) if n_up > 0 else np.empty(0, dtype=int)
            pdn = rng.choice(n_tot, size=min(n_down, n_tot), replace=False) if n_down > 0 else np.empty(0, dtype=int)
            null_s[p] = ((lab[pu] * wu[: len(pu)]).sum() - (lab[pdn] * wd[: len(pdn)]).sum()) / denom
        cache[key] = (float(null_s.mean()), float(max(null_s.std(ddof=1), 1e-8)), null_s)
    mu, sd, null_s = cache[key]
    return float((obs - mu) / sd), float((np.sum(null_s >= obs) + 1.0) / (N_PERM + 1.0))


def build_consensus_lists(runs: List[dict], min_votes: int = 2, max_per_side: int = 500) -> Tuple[List[str], List[str]]:
    """Aggregate multiple stochastic replicates into consensus ranked +up and -down gene lists."""
    scores: Dict[str, float] = defaultdict(float)
    up_votes: Dict[str, int] = defaultdict(int)
    dn_votes: Dict[str, int] = defaultdict(int)
    n_runs = max(1, len(runs))
    for r in runs:
        for idx, g in enumerate(r["up_genes"]):
            scores[g] += 1.0 / math.log2(idx + 2.0)
            up_votes[g] += 1
        for idx, g in enumerate(r["down_genes"]):
            scores[g] -= 1.0 / math.log2(idx + 2.0)
            dn_votes[g] += 1
    up = sorted(
        [g for g, s in scores.items() if s > 0 and up_votes[g] >= min_votes],
        key=lambda g: -scores[g],
    )[:max_per_side]
    dn = sorted(
        [g for g, s in scores.items() if s < 0 and dn_votes[g] >= min_votes],
        key=lambda g: scores[g],
    )[:max_per_side]
    return up, dn


def main(phase1_only: bool = False) -> None:
    p1_path = RESULTS_DIR / "raw_predictions.jsonl"
    p2_path = RESULTS_DIR / "phase2_predictions.jsonl"
    if not phase1_only and not p2_path.exists():
        raise FileNotFoundError(f"Missing {p2_path}. Run scripts/run_colab_phase2.sh first (or pass --phase1-only).")

    p1 = [json.loads(l) for l in open(p1_path, encoding="utf-8") if l.strip()]
    p2 = [] if phase1_only else [json.loads(l) for l in open(p2_path, encoding="utf-8") if l.strip()]

    with open(PROC_DIR / "signatures.json", encoding="utf-8") as f:
        sigs = json.load(f)
    with open(PROC_DIR / "wetlab_ground_truth.json", encoding="utf-8") as f:
        wetlab_gt = json.load(f)
    with open(ASSETS_DIR / "controls_sample.json", encoding="utf-8") as f:
        controls_all = json.load(f)

    pb_npz = np.load(PROC_DIR / "microglia_pseudobulks.npz")
    wl_npz = np.load(PROC_DIR / "wetlab_baselines.npz")

    decoders, mean_deltas, dec_vocabs = {}, {}, {}
    for dec in ["tahoe", "parse", "k562"]:
        d_obj, md = load_decoder_from_dir(ASSETS_DIR, dec)
        decoders[dec] = d_obj
        mean_deltas[dec] = md
        if dec in controls_all:
            dec_vocabs[dec] = np.array([g.upper() for g in controls_all[dec]["genes"]])
        else:
            dec_vocabs[dec] = np.array(list(md.keys()))

    # Reversal target for aging/activation: target_up = sig_down (young/homeostatic), target_dn = sig_up (aged/activated)
    olah_up = set(sigs["olah_activation"]["up_in_aged_or_activated"])
    olah_dn = set(sigs["olah_activation"]["down_in_aged_or_activated"])
    gal_up = set(sigs["galatro_aging"]["up_in_aged_or_activated"])
    gal_dn = set(sigs["galatro_aging"]["down_in_aged_or_activated"])

    rng = np.random.default_rng(123)
    cache: dict = {}

    # ------------------------------------------------------------------
    # PART 1: In-Silico Vehicle Calibration on Phase 1 (tahoe-DMSO, k562-OR1A1_KD)
    # ------------------------------------------------------------------
    main_p1 = [r for r in p1 if r["experiment"] == "main_screen"]
    null_map: Dict[Tuple[str, str], Tuple[set, set]] = {}
    for state in ["Inflammatory_Microglia", "DAM_MHCII_Microglia", "Interferon_Microglia"]:
        for dec, null_id in [("tahoe", "DMSO"), ("k562", "OR1A1_KD")]:
            matched = [r for r in main_p1 if r["cell_state"] == state and r["perturbation_id"] == null_id]
            nu = set().union(*[set(r["up_genes"]) for r in matched]) if matched else set()
            nd = set().union(*[set(r["down_genes"]) for r in matched]) if matched else set()
            null_map[(state, dec)] = (nu, nd)

    cal_rows = []
    for r in main_p1:
        dec = r["decoder"]
        if dec not in ("tahoe", "k562"):
            continue
        state = r["cell_state"]
        vocab = dec_vocabs[dec]
        nu, nd = null_map[(state, dec)]

        raw_o = compute_signed_score(r["up_genes"], r["down_genes"], olah_dn, olah_up)
        raw_oz, _ = perm_z(raw_o, len(r["up_genes"]), len(r["down_genes"]), vocab, olah_dn, olah_up, cache, rng)
        raw_g = compute_signed_score(r["up_genes"], r["down_genes"], gal_dn, gal_up)
        raw_gz, _ = perm_z(raw_g, len(r["up_genes"]), len(r["down_genes"]), vocab, gal_dn, gal_up, cache, rng)

        cal_up = [g for g in r["up_genes"] if g not in nu]
        cal_dn = [g for g in r["down_genes"] if g not in nd]
        cal_o = compute_signed_score(cal_up, cal_dn, olah_dn, olah_up)
        cal_oz, _ = perm_z(cal_o, len(cal_up), len(cal_dn), vocab, olah_dn, olah_up, cache, rng)
        cal_g = compute_signed_score(cal_up, cal_dn, gal_dn, gal_up)
        cal_gz, _ = perm_z(cal_g, len(cal_up), len(cal_dn), vocab, gal_dn, gal_up, cache, rng)

        removed_frac = 1.0 - (len(cal_up) + len(cal_dn)) / max(1, len(r["up_genes"]) + len(r["down_genes"]))
        cal_rows.append(
            {
                "perturbation_id": r["perturbation_id"],
                "modality": r["modality"],
                "decoder": dec,
                "cell_state": state,
                "raw_olah_z": raw_oz,
                "cal_olah_z": cal_oz,
                "raw_composite_z": 0.5 * (raw_oz + raw_gz),
                "cal_composite_z": 0.5 * (cal_oz + cal_gz),
                "removed_null_overlap_frac": removed_frac,
            }
        )
    cal_df = pd.DataFrame(cal_rows)
    cal_agg = (
        cal_df.groupby(["perturbation_id", "modality", "decoder"], as_index=False)
        .mean(numeric_only=True)
        .sort_values("cal_olah_z", ascending=False)
    )
    cal_agg.to_csv(RESULTS_DIR / "vehicle_calibrated_scores.csv", index=False)

    if phase1_only:
        rho, pval = stats.spearmanr(cal_agg["raw_olah_z"], cal_agg["cal_olah_z"])
        rho_comp, pval_comp = stats.spearmanr(cal_agg["raw_composite_z"], cal_agg["cal_composite_z"])
        mean_rem = float(cal_df["removed_null_overlap_frac"].mean())
        dec_means_df = cal_df.groupby("decoder")[
            ["raw_olah_z", "cal_olah_z", "raw_composite_z", "cal_composite_z", "removed_null_overlap_frac"]
        ].mean()
        per_decoder_means = {
            dec_name: {k: round(float(v), 4) for k, v in row.items()}
            for dec_name, row in dec_means_df.to_dict(orient="index").items()
        }

        inf_tahoe_runs = [
            r for r in main_p1
            if r["cell_state"] == "Inflammatory_Microglia"
            and r["decoder"] == "tahoe"
            and r["perturbation_id"] != "DMSO"
        ]
        inf_nu, inf_nd = null_map[("Inflammatory_Microglia", "tahoe")]
        up_c: Counter = Counter()
        dn_c: Counter = Counter()
        for r in inf_tahoe_runs:
            for g in set(r["up_genes"]) & inf_nu:
                up_c[g] += 1
            for g in set(r["down_genes"]) & inf_nd:
                dn_c[g] += 1

        suc_df = cal_agg[cal_agg["perturbation_id"] == "Sucrose"]
        suc_row = suc_df.iloc[0].to_dict() if not suc_df.empty else {}
        summary_out = {
            "n_perturbations": int(len(cal_agg)),
            "mean_null_overlap_removed_frac": round(mean_rem, 4),
            "per_decoder_means": per_decoder_means,
            "raw_vs_cal_olah_spearman_r": round(float(rho), 4),
            "raw_vs_cal_olah_spearman_p": float(f"{pval:.4e}"),
            "raw_vs_cal_composite_spearman_r": round(float(rho_comp), 4),
            "raw_vs_cal_composite_spearman_p": float(f"{pval_comp:.4e}"),
            "sucrose_raw_vs_cal": {
                k: (round(float(v), 4) if isinstance(v, (int, float, np.floating)) else v)
                for k, v in suc_row.items()
            },
            "top10_calibrated_olah": [
                {k: (round(float(v), 4) if isinstance(v, (int, float, np.floating)) else v) for k, v in row.items()}
                for row in cal_agg.head(10).to_dict(orient="records")
            ],
            "bottom5_calibrated_olah": [
                {k: (round(float(v), 4) if isinstance(v, (int, float, np.floating)) else v) for k, v in row.items()}
                for row in cal_agg.tail(5).to_dict(orient="records")
            ],
            "inflammatory_dmso_total_non_dmso_runs": int(len(inf_tahoe_runs)),
            "inflammatory_dmso_shared_down_top10": [
                {"gene": g, "count": int(c), "total": int(len(inf_tahoe_runs))}
                for g, c in dn_c.most_common(10)
            ],
            "inflammatory_dmso_shared_up_top10": [
                {"gene": g, "count": int(c), "total": int(len(inf_tahoe_runs))}
                for g, c in up_c.most_common(10)
            ],
        }
        with open(RESULTS_DIR / "vehicle_calibration_summary.json", "w", encoding="utf-8") as f:
            json.dump(summary_out, f, indent=2)

        # Render 2-panel Figure 3: Vehicle Calibration & Baseline Drift Removal
        sns.set_theme(style="whitegrid", font_scale=0.95)
        plt.rcParams["axes.spines.top"] = False
        plt.rcParams["axes.spines.right"] = False

        fig, axes = plt.subplots(1, 2, figsize=(15.5, 6.8), dpi=300)
        plt.subplots_adjust(wspace=0.28)

        # Panel A: Horizontal paired bar chart for 16 key perturbations
        ax = axes[0]
        sel_cal = [
            "STAT1_KD", "APOE_KD", "TGFBR1_KD", "MCC950", "Navitoclax", "Baricitinib",
            "Torin 1", "Minocycline", "Pexidartinib", "Pioglitazone", "Dexamethasone",
            "Sucrose", "DMSO", "OR1A1_KD", "Vorinostat", "CSF1R_KD",
        ]
        cplot = cal_agg[cal_agg["perturbation_id"].isin(sel_cal)].sort_values("cal_olah_z", ascending=True).reset_index(drop=True)
        y = np.arange(len(cplot))
        h = 0.36
        ax.barh(y - h / 2, cplot["raw_olah_z"], height=h, color="#9ecae1", label="Raw CellGemma (Olah Z)")
        ax.barh(y + h / 2, cplot["cal_olah_z"], height=h, color="#08519c", label="Vehicle-Calibrated (-DMSO / -OR1A1_KD)")
        ax.axvline(0.0, color="#222222", linestyle="--", linewidth=0.9)
        ax.axvline(1.96, color="#666666", linestyle=":", linewidth=0.9)
        ax.set_ylim(-0.75, len(cplot) - 0.05)
        ax.text(2.03, len(cplot) - 0.35, "p < 0.05", fontsize=7.6, color="#555555", va="center")

        suc_idx_list = cplot.index[cplot["perturbation_id"] == "Sucrose"].tolist()
        if suc_idx_list:
            si = suc_idx_list[0]
            sr = cplot.iloc[si]
            ax.annotate(
                f"Sucrose: {sr['raw_olah_z']:.2f} -> {sr['cal_olah_z']:.2f}",
                xy=(sr["cal_olah_z"], si + h / 2),
                xytext=(0.25, si + 0.15),
                fontsize=7.8,
                fontweight="bold",
                color="#08519c",
                va="center",
                arrowprops=dict(arrowstyle="->", color="#08519c", lw=0.9, shrinkA=2, shrinkB=2),
            )

        ax.set_yticks(y)
        ax.set_yticklabels(cplot["perturbation_id"], fontsize=8.5)
        ax.set_xlabel("Olah Activation Reversal Z-Score", fontsize=9.5)
        ax.set_xlim(-7.2, 5.4)
        ax.set_title("A. In-Silico Vehicle Calibration:\nRaw vs. Calibrated Olah Reversal Z", fontweight="bold", loc="left", fontsize=10.5)
        ax.legend(loc="lower right", fontsize=8, frameon=True)

        # Panel B: Scatter across all 36 perturbations
        ax = axes[1]
        palette = {"small_molecule": "#1f78b4", "crispri": "#e31a1c"}
        mod_labels = {"small_molecule": "Small molecule (tahoe)", "crispri": "CRISPRi (k562)"}
        for mod in ["small_molecule", "crispri"]:
            sub = cal_agg[cal_agg["modality"] == mod]
            ax.scatter(
                sub["raw_olah_z"],
                sub["cal_olah_z"],
                s=45 + 320 * sub["removed_null_overlap_frac"],
                c=palette[mod],
                alpha=0.82,
                edgecolors="#222222",
                linewidths=0.6,
                label=mod_labels[mod],
                zorder=3,
            )

        lims = [-7.0, 5.3]
        ax.plot(lims, lims, linestyle="--", color="#666666", linewidth=1.0, label="No change (y = x)", zorder=1)
        ax.axhline(0.0, linestyle=":", color="#888888", linewidth=0.9, zorder=1)
        ax.axvline(0.0, linestyle=":", color="#bbbbbb", linewidth=0.8, zorder=1)

        label_offsets = {
            "STAT1_KD": (-0.45, 0.22, "right"),
            "APOE_KD": (-0.40, 0.28, "right"),
            "TGFBR1_KD": (0.45, 0.32, "left"),
            "MCC950": (-0.45, 0.35, "right"),
            "Navitoclax": (0.55, -0.55, "left"),
            "Baricitinib": (0.65, -0.05, "left"),
            "Torin 1": (-0.35, 0.32, "right"),
            "Pexidartinib": (-0.45, 0.28, "right"),
            "Sucrose": (-0.45, 0.45, "right"),
            "DMSO": (-0.45, 0.95, "right"),
            "OR1A1_KD": (0.25, 1.42, "left"),
            "NFKB1_KD": (0.45, 0.25, "left"),
            "Vorinostat": (0.35, 0.65, "left"),
            "CSF1R_KD": (0.55, -0.35, "left"),
        }
        for pid, (dx, dy, ha) in label_offsets.items():
            row_df = cal_agg[cal_agg["perturbation_id"] == pid]
            if row_df.empty:
                continue
            rx = float(row_df.iloc[0]["raw_olah_z"])
            ry = float(row_df.iloc[0]["cal_olah_z"])
            ax.annotate(
                pid,
                xy=(rx, ry),
                xytext=(rx + dx, ry + dy),
                fontsize=7.6,
                ha=ha,
                va="center",
                color="#222222",
                arrowprops=dict(arrowstyle="-", color="#999999", lw=0.6, shrinkA=1, shrinkB=3),
                zorder=4,
            )

        ax.text(
            0.03, 0.96,
            f"Spearman r = {rho:.2f} (p = {pval:.1e})\nMean removed overlap = {mean_rem * 100:.1f}%\n(Point size ~ null overlap fraction)",
            transform=ax.transAxes,
            va="top",
            ha="left",
            fontsize=8.2,
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#f8f9fa", edgecolor="#cccccc", lw=0.8),
        )
        ax.set_xlim(lims)
        ax.set_ylim(-3.4, 5.4)
        ax.set_xlabel("Raw Olah Reversal Z-Score", fontsize=9.5)
        ax.set_ylabel("Vehicle-Calibrated Olah Reversal Z-Score", fontsize=9.5)
        ax.set_title("B. Baseline Drift Removal Across All 36 Drugs & CRISPRi", fontweight="bold", loc="left", fontsize=10.5)
        ax.legend(loc="lower right", fontsize=8, frameon=True)

        fig.savefig(FIG_DIR / "fig3_vehicle_calibration.png", bbox_inches="tight", dpi=300)
        fig.savefig(FIG_DIR / "fig3_vehicle_calibration.pdf", bbox_inches="tight")
        plt.close(fig)

        print(f"[phase1-only] Saved {RESULTS_DIR / 'vehicle_calibrated_scores.csv'} ({len(cal_agg)} perturbations)")
        print(f"[phase1-only] Saved {RESULTS_DIR / 'vehicle_calibration_summary.json'}")
        print(f"[phase1-only] Saved {FIG_DIR / 'fig3_vehicle_calibration.png'} and .pdf")
        print(f"[phase1-only] Mean null-overlap fraction removed: {mean_rem:.4f}")
        print(dec_means_df.to_string())
        print(f"[phase1-only] Raw vs Calibrated Olah Z Spearman r={rho:.4f} (p={pval:.4g})")
        print(f"[phase1-only] Raw vs Calibrated Composite Z Spearman r={rho_comp:.4f} (p={pval_comp:.4g})")
        return

    # ------------------------------------------------------------------
    # PART 2: Inference Engineering (T=0.7 single vs T=0.0 greedy vs n=5 consensus)
    # ------------------------------------------------------------------
    exp_a_pids = ["STAT1_KD", "Baricitinib", "Minocycline", "Dexamethasone", "DMSO", "OR1A1_KD", "IFNA2", "CSF1R_KD"]
    greedy_runs = [r for r in p2 if r["experiment"] == "phase2_greedy"]
    cons_extra = [r for r in p2 if r["experiment"] == "phase2_consensus"]

    inf_rows = []
    # Compare across all 3 states: T=0.7 mean vs T=0.0 greedy
    for r in greedy_runs:
        dec = r["decoder"]
        vocab = dec_vocabs[dec]
        oz_g, _ = perm_z(
            compute_signed_score(r["up_genes"], r["down_genes"], olah_dn, olah_up),
            len(r["up_genes"]), len(r["down_genes"]), vocab, olah_dn, olah_up, cache, rng,
        )
        gz_g, _ = perm_z(
            compute_signed_score(r["up_genes"], r["down_genes"], gal_dn, gal_up),
            len(r["up_genes"]), len(r["down_genes"]), vocab, gal_dn, gal_up, cache, rng,
        )
        inf_rows.append({
            "perturbation_id": r["perturbation_id"],
            "cell_state": r["cell_state"],
            "method": "Greedy (T=0.0)",
            "n_deg": len(r["up_genes"]) + len(r["down_genes"]),
            "olah_z": oz_g,
            "composite_z": 0.5 * (oz_g + gz_g),
        })

    for r in main_p1:
        if r["perturbation_id"] not in exp_a_pids:
            continue
        dec = r["decoder"]
        vocab = dec_vocabs[dec]
        oz_s, _ = perm_z(
            compute_signed_score(r["up_genes"], r["down_genes"], olah_dn, olah_up),
            len(r["up_genes"]), len(r["down_genes"]), vocab, olah_dn, olah_up, cache, rng,
        )
        gz_s, _ = perm_z(
            compute_signed_score(r["up_genes"], r["down_genes"], gal_dn, gal_up),
            len(r["up_genes"]), len(r["down_genes"]), vocab, gal_dn, gal_up, cache, rng,
        )
        inf_rows.append({
            "perturbation_id": r["perturbation_id"],
            "cell_state": r["cell_state"],
            "method": "Stochastic (T=0.7, single)",
            "n_deg": len(r["up_genes"]) + len(r["down_genes"]),
            "olah_z": oz_s,
            "composite_z": 0.5 * (oz_s + gz_s),
        })

    # n=5 Consensus on Inflammatory_Microglia (2 from Phase 1 + 3 from Phase 2)
    for pid in exp_a_pids:
        runs_5 = [
            r for r in (main_p1 + cons_extra)
            if r["cell_state"] == "Inflammatory_Microglia" and r["perturbation_id"] == pid
        ]
        if len(runs_5) >= 3:
            cu, cd = build_consensus_lists(runs_5, min_votes=max(2, len(runs_5) // 2 + 1))
            dec = runs_5[0]["decoder"]
            vocab = dec_vocabs[dec]
            oz_c, _ = perm_z(compute_signed_score(cu, cd, olah_dn, olah_up), len(cu), len(cd), vocab, olah_dn, olah_up, cache, rng)
            gz_c, _ = perm_z(compute_signed_score(cu, cd, gal_dn, gal_up), len(cu), len(cd), vocab, gal_dn, gal_up, cache, rng)
            inf_rows.append({
                "perturbation_id": pid,
                "cell_state": "Inflammatory_Microglia",
                "method": "Consensus (n=5, T=0.7)",
                "n_deg": len(cu) + len(cd),
                "olah_z": oz_c,
                "composite_z": 0.5 * (oz_c + gz_c),
            })

    inf_df = pd.DataFrame(inf_rows)
    inf_df.to_csv(RESULTS_DIR / "inference_engineering_comparison.csv", index=False)

    # ------------------------------------------------------------------
    # PART 3: Wet-Lab Human Microglia Ground-Truth Benchmark
    # ------------------------------------------------------------------
    wl_runs = [r for r in p2 if r["experiment"] == "phase2_wetlab"]
    # Index null runs by (cell_state, decoder)
    wl_null_by_key = defaultdict(list)
    for r in wl_runs:
        if r["perturbation_id"] in ("OR1A1_KD", "DMSO"):
            wl_null_by_key[(r["cell_state"], r["decoder"])].append(r)

    contrasts = [
        ("GSE255658_iMGL_IFNG", "IFNG", "parse", "GSE255658_WT_iMGL", None),
        ("GSE255658_iMGL_PILRA_KO", "PILRA_KD", "k562", "GSE255658_WT_iMGL", "OR1A1_KD"),
        ("GSE301269_HMC3_IFNG", "IFNG", "parse", "GSE301269_HMC3_Ctrl", None),
        ("GSE301269_HMC3_CDDO_Im", "CDDO-Im", "tahoe", "GSE301269_HMC3_Ctrl", "DMSO"),
        ("GSE301269_HMC3_IFN_CDDO_Im", "CDDO-Im", "tahoe", "GSE301269_HMC3_IFN", "DMSO"),
    ]

    wl_rows = []
    for ckey, pid, dec, state_key, null_pid in contrasts:
        gt = wetlab_gt[ckey]
        gt_up = set(gt["top_up_100"])
        gt_dn = set(gt["top_down_100"])
        lfc_map = gt["log2fc_map"]

        vocab_list = dec_vocabs[dec].tolist()
        vocab_arr = dec_vocabs[dec]
        ctrl_expr = wl_npz[f"{state_key}__{dec}"].astype(np.float32)
        baseline = compute_mean_shift_baseline(vocab_list, ctrl_expr, mean_deltas[dec])
        mean_shift_vec = baseline - ctrl_expr

        # Matched wet-lab genes present in decoder vocab
        common_idx = [i for i, g in enumerate(vocab_list) if g in lfc_map]
        true_vec = np.array([lfc_map[vocab_list[i]] for i in common_idx], dtype=np.float64)
        mean_rho = float(stats.spearmanr(mean_shift_vec[common_idx], true_vec).statistic)
        mean_pearson = float(stats.pearsonr(mean_shift_vec[common_idx], true_vec).statistic)

        c_runs = [r for r in wl_runs if f"__{ckey}__" in r["run_id"]]
        null_runs = wl_null_by_key.get((state_key, dec), [])
        null_u = set().union(*[set(nr["up_genes"]) for nr in null_runs]) if null_runs else set()
        null_d = set().union(*[set(nr["down_genes"]) for nr in null_runs]) if null_runs else set()

        # Also build average null Stage 2 LFC if null runs exist
        null_lfc_mean = np.zeros_like(ctrl_expr)
        if null_runs:
            nlfcs = []
            for nr in null_runs:
                _, nlfc, _ = reconstruct_expression(nr["up_genes"], nr["down_genes"], vocab_list, ctrl_expr, baseline, decoders[dec])
                nlfcs.append(nlfc)
            null_lfc_mean = np.mean(nlfcs, axis=0)

        for r in c_runs:
            mode = "Greedy_T0" if r["run_id"].endswith("__T0") else "Stochastic_T0.7"
            sc = compute_signed_score(r["up_genes"], r["down_genes"], gt_up, gt_dn)
            z_wl, p_wl = perm_z(sc, len(r["up_genes"]), len(r["down_genes"]), vocab_arr, gt_up, gt_dn, cache, rng)

            # Directional sign accuracy over predicted DEGs present in lfc_map
            n_match, n_eval = 0, 0
            for g in r["up_genes"]:
                if g in lfc_map and lfc_map[g] != 0:
                    n_eval += 1
                    n_match += int(lfc_map[g] > 0)
            for g in r["down_genes"]:
                if g in lfc_map and lfc_map[g] != 0:
                    n_eval += 1
                    n_match += int(lfc_map[g] < 0)
            sign_acc = n_match / max(1, n_eval)

            _, total_lfc, res_vec = reconstruct_expression(r["up_genes"], r["down_genes"], vocab_list, ctrl_expr, baseline, decoders[dec])
            s2_rho = float(stats.spearmanr(total_lfc[common_idx], true_vec).statistic)
            s2_pearson = float(stats.pearsonr(total_lfc[common_idx], true_vec).statistic)
            res_rho = float(stats.spearmanr(res_vec[common_idx], true_vec).statistic)

            # Vehicle-calibrated (if null exists)
            cal_z, cal_s2_rho = np.nan, np.nan
            if null_runs:
                cu = [g for g in r["up_genes"] if g not in null_u]
                cd = [g for g in r["down_genes"] if g not in null_d]
                csc = compute_signed_score(cu, cd, gt_up, gt_dn)
                cal_z, _ = perm_z(csc, len(cu), len(cd), vocab_arr, gt_up, gt_dn, cache, rng)
                cal_lfc = total_lfc - null_lfc_mean
                cal_s2_rho = float(stats.spearmanr(cal_lfc[common_idx], true_vec).statistic)

            wl_rows.append(
                {
                    "contrast": ckey,
                    "perturbation": pid,
                    "decoder": dec,
                    "mode": mode,
                    "n_deg": len(r["up_genes"]) + len(r["down_genes"]),
                    "wetlab_concordance_z": round(z_wl, 3),
                    "wetlab_p": round(p_wl, 4),
                    "sign_accuracy": round(sign_acc, 4),
                    "stage2_spearman": round(s2_rho, 4),
                    "stage2_pearson": round(s2_pearson, 4),
                    "residual_only_spearman": round(res_rho, 4),
                    "mean_shift_only_spearman": round(mean_rho, 4),
                    "mean_shift_only_pearson": round(mean_pearson, 4),
                    "cal_concordance_z": round(float(cal_z), 3) if not np.isnan(cal_z) else np.nan,
                    "cal_stage2_spearman": round(float(cal_s2_rho), 4) if not np.isnan(cal_s2_rho) else np.nan,
                    "top5_up": r["up_genes"][:5],
                    "top5_down": r["down_genes"][:5],
                }
            )

    wl_df = pd.DataFrame(wl_rows)
    wl_df.to_csv(RESULTS_DIR / "wetlab_benchmark_results.csv", index=False)

    # Save concise Phase 2 JSON summary
    p2_summary = {
        "vehicle_calibration_summary": {
            "mean_null_overlap_removed_frac": round(float(cal_df["removed_null_overlap_frac"].mean()), 4),
            "top_after_cal": cal_agg.head(8)[["perturbation_id", "raw_olah_z", "cal_olah_z", "raw_composite_z", "cal_composite_z"]].to_dict(orient="records"),
            "bottom_after_cal": cal_agg.tail(5)[["perturbation_id", "raw_olah_z", "cal_olah_z", "raw_composite_z", "cal_composite_z"]].to_dict(orient="records"),
        },
        "inference_engineering_means": inf_df.groupby(["method", "perturbation_id"], as_index=False)[["n_deg", "olah_z", "composite_z"]].mean().to_dict(orient="records"),
        "wetlab_summary": wl_df.groupby(["contrast", "perturbation", "decoder"], as_index=False)[[
            "wetlab_concordance_z", "sign_accuracy", "stage2_spearman", "stage2_pearson", "mean_shift_only_spearman", "cal_concordance_z", "cal_stage2_spearman"
        ]].mean().to_dict(orient="records"),
    }
    with open(RESULTS_DIR / "phase2_summary.json", "w", encoding="utf-8") as f:
        json.dump(p2_summary, f, indent=2)

    # ------------------------------------------------------------------
    # FIGURE 3: Vehicle Calibration, Inference Engineering, Wet-Lab Ground Truth
    # ------------------------------------------------------------------
    sns.set_theme(style="whitegrid", font_scale=0.92)
    plt.rcParams["axes.spines.top"] = False
    plt.rcParams["axes.spines.right"] = False

    fig, axes = plt.subplots(1, 3, figsize=(19, 6.4), dpi=300)
    plt.subplots_adjust(wspace=0.34)

    # Panel A: Raw vs Vehicle-Calibrated Olah Reversal Z-Score (top hits + key controls)
    ax = axes[0]
    sel_cal = ["STAT1_KD", "Baricitinib", "TGFBR1_KD", "Navitoclax", "MCC950", "Minocycline", "APOE_KD", "MTOR_KD", "Dexamethasone", "Panobinostat", "Rapamycin", "DMSO", "OR1A1_KD", "CSF1R_KD"]
    cplot = cal_agg[cal_agg["perturbation_id"].isin(sel_cal)].sort_values("cal_olah_z", ascending=True)
    y = np.arange(len(cplot))
    h = 0.36
    ax.barh(y - h / 2, cplot["raw_olah_z"], height=h, color="#9ecae1", label="Raw CellGemma (Olah Z)")
    ax.barh(y + h / 2, cplot["cal_olah_z"], height=h, color="#08519c", label="Vehicle-Calibrated (-DMSO / -OR1A1)")
    ax.axvline(0.0, color="#222222", linestyle="--", linewidth=0.9)
    ax.axvline(1.96, color="#666666", linestyle=":", linewidth=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels(cplot["perturbation_id"], fontsize=8)
    ax.set_xlabel("Olah Activation Reversal Z-Score", fontsize=9)
    ax.set_title("A. In-Silico Vehicle Calibration\n(Subtracting DMSO / OR1A1_KD Artifact)", fontweight="bold", loc="left", fontsize=10)
    ax.legend(loc="lower right", fontsize=7.5)

    # Panel B: Inference Engineering on Inflammatory_Microglia
    ax = axes[1]
    inf_inf = inf_df[inf_df["cell_state"] == "Inflammatory_Microglia"].groupby(["perturbation_id", "method"], as_index=False)["olah_z"].mean()
    order_b = ["STAT1_KD", "Baricitinib", "Minocycline", "Dexamethasone", "DMSO", "OR1A1_KD", "IFNA2", "CSF1R_KD"]
    sns.barplot(
        data=inf_inf,
        y="perturbation_id",
        x="olah_z",
        hue="method",
        order=order_b,
        hue_order=["Stochastic (T=0.7, single)", "Greedy (T=0.0)", "Consensus (n=5, T=0.7)"],
        palette=["#a6bddb", "#3690c0", "#034e7b"],
        ax=ax,
    )
    ax.axvline(0.0, color="#222222", linestyle="--", linewidth=0.9)
    ax.set_ylabel("")
    ax.set_xlabel("Olah Reversal Z-Score (Inflammatory Microglia)", fontsize=9)
    ax.set_title("B. Inference Engineering Comparison\n(Greedy vs n=5 Consensus vs Single T=0.7)", fontweight="bold", loc="left", fontsize=10)
    ax.tick_params(axis="y", labelsize=8)
    ax.legend(loc="lower right", fontsize=7.3, title="")

    # Panel C: Wet-Lab Ground-Truth Benchmark (Stage 1 Z & Stage 2 Spearman)
    ax = axes[2]
    w_mean = wl_df.groupby("contrast", as_index=False)[["stage2_spearman", "mean_shift_only_spearman", "wetlab_concordance_z"]].mean()
    short_names = {
        "GSE255658_iMGL_IFNG": "iMGL + IFNG\n(GSE255658)",
        "GSE255658_iMGL_PILRA_KO": "iMGL PILRA KO\n(GSE255658)",
        "GSE301269_HMC3_IFNG": "HMC3 + IFNG\n(GSE301269)",
        "GSE301269_HMC3_CDDO_Im": "HMC3 + CDDO-Im\n(GSE301269)",
        "GSE301269_HMC3_IFN_CDDO_Im": "HMC3 IFN+CDDO\n(GSE301269)",
    }
    w_mean["label"] = w_mean["contrast"].map(short_names)
    x = np.arange(len(w_mean))
    bw = 0.36
    ax.bar(x - bw / 2, w_mean["mean_shift_only_spearman"], width=bw, color="#bdbdbd", label="Mean-Shift Baseline Only")
    ax.bar(x + bw / 2, w_mean["stage2_spearman"], width=bw, color="#238b45", label="CellGemma Stage 2 Total")
    for idx_x, row in w_mean.iterrows():
        top_y = max(row["mean_shift_only_spearman"], row["stage2_spearman"], 0.0)
        ax.text(idx_x, top_y + 0.012, f"Z={row['wetlab_concordance_z']:+.1f}", ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    ax.axhline(0.0, color="#222222", linestyle="--", linewidth=0.9)
    ax.set_xticks(x)
    ax.set_xticklabels(w_mean["label"], fontsize=7.5, rotation=18, ha="right")
    ax.set_ylabel("Spearman Correlation vs. Wet-Lab log2FC", fontsize=9)
    ax.set_ylim(min(-0.22, w_mean[["stage2_spearman", "mean_shift_only_spearman"]].min().min() - 0.06), max(0.24, w_mean[["stage2_spearman", "mean_shift_only_spearman"]].max().max() + 0.08))
    ax.set_title("C. Wet-Lab Human Microglia Benchmark\n(Spearman rho & Stage 1 Concordance Z)", fontweight="bold", loc="left", fontsize=10)
    ax.legend(loc="upper right", fontsize=7.5)

    fig.savefig(FIG_DIR / "fig3_calibration_and_wetlab_benchmark.png", bbox_inches="tight", dpi=300)
    fig.savefig(FIG_DIR / "fig3_calibration_and_wetlab_benchmark.pdf", bbox_inches="tight")
    plt.close(fig)
    print("[done] Phase 2 analysis and Figure 3 saved cleanly.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Analyze Phase 2 (or Phase 1 vehicle calibration only).")
    parser.add_argument("--phase1-only", action="store_true", help="Run Part 1 (in-silico vehicle calibration) without phase2_predictions.jsonl")
    args = parser.parse_args()
    main(phase1_only=args.phase1_only)
