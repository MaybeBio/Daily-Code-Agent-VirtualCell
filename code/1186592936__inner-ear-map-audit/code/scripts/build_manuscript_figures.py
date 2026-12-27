"""Build the five main manuscript figures with publication QA exports."""

from __future__ import annotations

import json
import pathlib
import sys

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "outputs" / "manuscript_figures"
OUT.mkdir(parents=True, exist_ok=True)
FIG_SKILL = pathlib.Path(r"C:\Users\11865\.codex\skills\nature-figure")
sys.path.insert(0, str(FIG_SKILL / "scripts"))
from audit_panel_alignment import require_matplotlib_panel_alignment  # noqa: E402


TEAL = "#2D6E7E"
TAN = "#D59A62"
GREY = "#AAB7BD"
NAVY = "#173E4D"
GOLD = "#D2B44C"
BROWN = "#B8885A"
GREEN = "#5E8C61"
ORANGE = "#C96B4B"

mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "font.size": 7,
        "axes.titlesize": 7.2,
        "axes.labelsize": 7,
        "xtick.labelsize": 6.2,
        "ytick.labelsize": 6.2,
        "legend.fontsize": 6.2,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.linewidth": 0.7,
        "legend.frameon": False,
        "savefig.dpi": 600,
    }
)


def panel_label(ax, label):
    ax.text(
        -0.12,
        1.15,
        label,
        transform=ax.transAxes,
        fontsize=8,
        fontweight="bold",
        va="top",
        ha="left",
    )


def finish(fig, name, axes):
    fig.tight_layout()
    fig.canvas.draw()
    require_matplotlib_panel_alignment(
        fig,
        json_out=str(OUT / f"{name}.alignment-layout.json"),
        overlay_svg=str(OUT / f"{name}.alignment.svg"),
        tolerance_pt=1.5,
        gutter_tolerance_pt=1.5,
        strict=True,
    )
    fig.savefig(OUT / f"{name}.pdf")
    fig.savefig(OUT / f"{name}.svg")
    fig.savefig(OUT / f"{name}.tiff", dpi=600)
    fig.savefig(OUT / f"{name}.png", dpi=400)
    plt.close(fig)


def figure1():
    summary = pd.read_csv(ROOT / "work/wp1/wp1_ncbi_representability_summary.csv")
    expr = pd.read_csv(ROOT / "work/wp1/wp1_ncbi_expression_weighted.csv")
    hcop = json.loads((ROOT / "work/wp1/wp1_hcop_summary.json").read_text())
    models = [
        ("Geneformer_gc30M", "Geneformer 30M"),
        ("Geneformer_gc104M", "Geneformer 104M"),
        ("scGPT_whole_human", "scGPT whole-human"),
        ("scGPT_census", "scGPT Census"),
    ]
    cats = [
        ("A0_mouse_symbol_unresolved", "Unresolved mouse symbol", BROWN),
        ("A_no_human_ortholog", "No human ortholog", GREY),
        ("C_single_ortholog_outside_vocab", "Outside vocabulary", GOLD),
        ("D_single_ortholog_visible", "Visible", TEAL),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.75))
    ax = axes[0]
    y = np.arange(len(models))
    left = np.zeros(len(models))
    source_rows = []
    for cat, label, color in cats:
        vals = np.array(
            [summary[(summary.model == m) & (summary.category == cat)].pct.iloc[0] for m, _ in models]
        )
        ax.barh(y, vals, left=left, color=color, label=label, height=0.68)
        left += vals
        for (m, _), v in zip(models, vals):
            source_rows.append({"model": m, "category": cat, "percent": v})
    ax.set_yticks(y, [label for _, label in models])
    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    ax.set_xlabel("Detected genes (%)")
    ax.set_title("NCBI orthologue decomposition")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.25), ncol=2)
    panel_label(ax, "a")

    ax = axes[1]
    x = np.arange(len(models))
    width = 0.35
    for j, (group, label, color) in enumerate(
        [("hair_cells", "Hair cells", TEAL), ("nonhair_cells", "Non-hair cells", TAN)]
    ):
        vals = [expr[(expr.model == m) & (expr.group == group)].visible_pct.iloc[0] for m, _ in models]
        ax.bar(x + (j - 0.5) * width, vals, width, label=label, color=color)
    ax.set_xticks(x, ["GF\n30M", "GF\n104M", "scGPT\nwhole", "scGPT\nCensus"])
    ax.set_ylim(0, 100)
    ax.set_ylabel("Expression-weighted visibility (%)")
    ax.set_title("Hair-cell specificity")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.28), ncol=2)
    panel_label(ax, "b")

    ax = axes[2]
    n = 20135
    resource_rows = [
        ("NCBI", ["unique", "no orthologue", "unresolved"]),
        ("HCOP", ["unique", "multiple", "none"]),
    ]
    ncbi = [14857 / n * 100, 4166 / n * 100, 1067 / n * 100]
    hcop_vals = [
        hcop["hcop_states"]["single_hcop_human"] / n * 100,
        hcop["hcop_states"]["multiple_hcop_human"] / n * 100,
        hcop["hcop_states"]["no_hcop_human"] / n * 100,
    ]
    data = np.vstack([ncbi, hcop_vals])
    colors = [TEAL, GOLD, GREY]
    labels = ["Single", "Multiple", "None/unresolved"]
    bottom = np.zeros(2)
    for k, (label, color) in enumerate(zip(labels, colors)):
        ax.bar([0, 1], data[:, k], bottom=bottom, color=color, width=0.62, label=label)
        bottom += data[:, k]
    ax.set_xticks([0, 1], ["NCBI", "HCOP"])
    ax.set_ylim(0, 100)
    ax.set_ylabel("Detected genes (%)")
    ax.set_title("Mapping-resource policy")
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.25),
        ncol=2,
        handlelength=1.2,
        columnspacing=0.8,
    )
    panel_label(ax, "c")
    fig.subplots_adjust(bottom=0.31)
    pd.DataFrame(source_rows).to_csv(OUT / "figure1a_source_data.csv", index=False)
    expr[expr.group.isin(["hair_cells", "nonhair_cells"])].to_csv(
        OUT / "figure1b_source_data.csv", index=False
    )
    pd.DataFrame(
        {"resource": ["NCBI", "HCOP"], "single": data[:, 0], "multiple": data[:, 1], "none_unresolved": data[:, 2]}
    ).to_csv(OUT / "figure1c_source_data.csv", index=False)
    finish(fig, "figure1_mapping_representability", axes)


def figure2():
    ann = pd.read_csv(
        ROOT / "work/gse137299/reannotation/GSE137299_marker_reannotation_by_cell.csv.gz"
    )
    vis = pd.read_csv(
        ROOT / "work/gse137299/representability/GSE137299_stage_visible_expression_summary.csv"
    )
    valid = pd.read_csv(
        ROOT / "work/gse137299/reannotation/GSE137299_marker_reannotation_summary.csv"
    )
    stages = ["E14", "E16", "P1", "P7"]
    coarse = [
        "Hair_cell",
        "Prosensory_or_support",
        "Kolliker_organ",
        "Cochlear_roof",
        "Unassigned_low_confidence",
    ]
    colors = [TEAL, TAN, GREEN, GOLD, GREY]
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.85))
    ax = axes[0]
    bottom = np.zeros(len(stages))
    source_counts = []
    for label, color in zip(coarse, colors):
        vals = np.array(
            [int(((ann.stage == s) & (ann.reannotation_coarse == label)).sum()) for s in stages]
        )
        ax.bar(stages, vals, bottom=bottom, color=color, width=0.66, label=label.replace("_", " "))
        bottom += vals
        source_counts.extend({"stage": s, "label": label, "cells": int(v)} for s, v in zip(stages, vals))
    ax.set_ylabel("Cells")
    ax.set_title("Cell coverage after reannotation")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2)
    panel_label(ax, "a")

    ax = axes[1]
    for source, color, marker in [("ncbi", TEAL, "o"), ("hcop", TAN, "s")]:
        for model, ls in [("Geneformer_gc104M", "-"), ("scGPT_whole_human", "--")]:
            part = vis[(vis.source == source) & (vis.model == model)].set_index("stage").loc[stages]
            short = "GF" if model.startswith("Geneformer") else "scGPT"
            ax.plot(
                stages,
                part.visible_expression_fraction * 100,
                color=color,
                marker=marker,
                linestyle=ls,
                label=f"{source.upper()} · {short}",
                linewidth=1.2,
                markersize=4,
            )
    ax.set_ylim(60, 100)
    ax.set_ylabel("Expression-weighted visibility (%)")
    ax.set_title("Mapping sensitivity across stages")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2)
    panel_label(ax, "b")

    ax = axes[2]
    val = valid[valid.coarse_label == "withheld_validation_AUROC__Hair_cell"].set_index("stage").loc[stages]
    ax.bar(stages, val.fraction, color=[GREY, GREY, TEAL, TEAL], width=0.62)
    ax.axhline(0.5, color=NAVY, lw=0.7, ls="--")
    for i, v in enumerate(val.fraction):
        ax.text(i, v + 0.02, f"{v:.3f}", ha="center", fontsize=6)
    ax.set_ylim(0, 1.08)
    ax.set_ylabel("Withheld-marker AUROC")
    ax.set_title("Stage-dependent label maturity")
    panel_label(ax, "c")
    fig.subplots_adjust(bottom=0.33)
    pd.DataFrame(source_counts).to_csv(OUT / "figure2a_source_data.csv", index=False)
    vis.to_csv(OUT / "figure2b_source_data.csv", index=False)
    val.reset_index().to_csv(OUT / "figure2c_source_data.csv", index=False)
    finish(fig, "figure2_gse137299_scale", axes)


def figure3():
    ut = pd.read_csv(ROOT / "work/wp3/wp3_utricle_metrics.csv")
    hu = pd.read_csv(ROOT / "work/wp3/wp3_human_metrics.csv")
    pc = pd.read_csv(ROOT / "work/wp3/wp3_human_per_class.csv")
    ut = ut[ut.classifier == "logreg_balanced"]
    hu = hu[hu.classifier == "logreg_balanced"]
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.85))
    ax = axes[0]
    conditions = ["random_cell_5fold", "GroupKFold_8_samples", "od_to_vs", "vs_to_od"]
    labels = ["Random\ncells", "Leave\nsample", "od→vs", "vs→od"]
    x = np.arange(len(conditions))
    width = 0.35
    for j, (model, label, color) in enumerate(
        [("Geneformer_V2_104M", "Geneformer-V2-104M", TEAL), ("scGPT_whole_human", "scGPT whole-human", TAN)]
    ):
        vals = [ut[(ut.model == model) & (ut.train_test == c)].balanced_accuracy.iloc[0] * 100 for c in conditions]
        ax.bar(x + (j - 0.5) * width, vals, width, color=color, label=label)
    ax.set_xticks(x, labels)
    ax.set_ylim(40, 100)
    ax.set_ylabel("Balanced accuracy (%)")
    ax.set_title("Human vestibular epithelium")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.26), ncol=1)
    panel_label(ax, "a")

    ax = axes[1]
    conditions2 = [
        "tissue_leave_sample",
        "organoid_leave_sample",
        "tissue_to_organoid",
        "organoid_to_tissue",
    ]
    labels2 = ["Tissue\nLS", "Organoid\nLS", "T→O", "O→T"]
    x2 = np.arange(len(conditions2))
    for j, (model, label, color) in enumerate(
        [("Geneformer_V2_104M", "Geneformer-V2-104M", TEAL), ("scGPT_whole_human", "scGPT whole-human", TAN)]
    ):
        vals = [hu[(hu.model == model) & (hu.scheme == c)].balanced_accuracy.iloc[0] * 100 for c in conditions2]
        ax.bar(x2 + (j - 0.5) * width, vals, width, color=color, label=label)
    ax.set_xticks(x2, labels2)
    ax.set_ylim(40, 100)
    ax.set_ylabel("Balanced accuracy (%)")
    ax.set_title("Human tissue–organoid domains")
    panel_label(ax, "b")

    ax = axes[2]
    schemes = ["tissue_to_organoid", "organoid_to_tissue"]
    x3 = np.arange(2)
    for j, (model, label, color) in enumerate(
        [("Geneformer_V2_104M", "Geneformer-V2-104M", TEAL), ("scGPT_whole_human", "scGPT whole-human", TAN)]
    ):
        vals = []
        for sc in schemes:
            row = pc[
                (pc.model == model)
                & (pc.scheme == sc)
                & (pc.classifier == "logreg_balanced")
                & (pc.label == "Hair cells")
            ]
            vals.append(row.f1.iloc[0] * 100)
        ax.bar(x3 + (j - 0.5) * width, vals, width, color=color, label=label)
        for xx, vv in zip(x3 + (j - 0.5) * width, vals):
            ax.text(xx, vv + 1.0, f"{vv:.1f}", ha="center", fontsize=6)
    ax.set_xticks(x3, ["Tissue→\norganoid", "Organoid→\ntissue"])
    ax.set_ylim(0, 110)
    ax.set_ylabel("Hair-cell F1 (%)")
    ax.set_title("Class-specific transfer")
    panel_label(ax, "c")
    fig.subplots_adjust(bottom=0.34)
    ut.to_csv(OUT / "figure3a_source_data.csv", index=False)
    hu.to_csv(OUT / "figure3b_source_data.csv", index=False)
    pc[(pc.classifier == "logreg_balanced") & (pc.label == "Hair cells")].to_csv(
        OUT / "figure3c_source_data.csv", index=False
    )
    finish(fig, "figure3_human_transfer", axes)


def figure4():
    head = pd.read_csv(ROOT / "work/wp4/native_context/native_label_budget_summary.csv")
    paired = pd.read_csv(ROOT / "work/wp4/native_context/native_head_full_paired_fresh.csv")
    full = pd.read_csv(ROOT / "work/wp4/native_context/native_full_finetune_fresh_runs.csv")
    order = ["5", "10", "20", "50", "100", "200", "all"]
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.85))
    ax = axes[0]
    for model, label, color, marker in [
        ("Geneformer_V2_104M", "Geneformer-V2-104M", TEAL, "o"),
        ("scGPT_whole_human", "scGPT whole-human", TAN, "s"),
    ]:
        part = head[head.model == model].set_index("budget_per_class").loc[order]
        ax.errorbar(
            np.arange(len(order)),
            part.balanced_accuracy_mean * 100,
            yerr=part.balanced_accuracy_std * 100,
            marker=marker,
            color=color,
            lw=1.2,
            ms=4,
            capsize=2,
            label=label,
        )
    ax.set_xticks(np.arange(len(order)), order)
    ax.set_xlabel("Labeled cells per class")
    ax.set_ylabel("Balanced accuracy (%)")
    ax.set_title("Frozen-head label budget")
    ax.legend(loc="upper left")
    panel_label(ax, "a")

    ax = axes[1]
    x = np.arange(len(paired))
    colors = [TEAL if m == "geneformer" else TAN for m in paired.model]
    vals = paired.full_minus_head_balanced_accuracy * 100
    ax.bar(x, vals, color=colors, width=0.68)
    ax.axhline(0, color=NAVY, lw=0.8)
    ax.set_xticks(
        x,
        [f"{'GF' if m=='geneformer' else 'sc'}{s}" for m, s in zip(paired.model, paired.seed)],
        rotation=25,
        ha="right",
        rotation_mode="anchor",
    )
    ax.set_ylabel("Full model − frozen head (pp)")
    ax.set_title("Paired adaptation effect")
    panel_label(ax, "b")

    ax = axes[2]
    models = ["geneformer", "scgpt"]
    labels = ["Geneformer\n4,096", "scGPT\n1,200"]
    means, sds = [], []
    for i, model in enumerate(models):
        part = full[full.model == model]
        means.append(part.balanced_accuracy.mean() * 100)
        sds.append(part.balanced_accuracy.std(ddof=1) * 100)
        jitter = np.linspace(-0.12, 0.12, len(part))
        ax.scatter(i + jitter, part.balanced_accuracy * 100, color=TEAL if i == 0 else TAN, s=18, zorder=3)
    ax.bar([0, 1], means, yerr=sds, color=[TEAL, TAN], width=0.55, capsize=3, alpha=0.88)
    ax.set_xticks([0, 1], labels)
    ax.set_ylim(70, 100)
    ax.set_ylabel("Native full-model BA (%)")
    ax.set_title("Native-context retraining")
    panel_label(ax, "c")
    fig.subplots_adjust(bottom=0.34)
    head.to_csv(OUT / "figure4a_source_data.csv", index=False)
    paired.to_csv(OUT / "figure4b_source_data.csv", index=False)
    full.to_csv(OUT / "figure4c_source_data.csv", index=False)
    finish(fig, "figure4_native_adaptation", axes)


def figure5():
    pred = pd.read_csv(ROOT / "work/wp2/wp2_ncbi301_out_of_fold_predictions.csv")
    pred = pred[pred.classifier == "logreg_balanced"].copy()
    assoc2 = pd.read_csv(ROOT / "work/wp2/wp2_ncbi301_exploratory_representability_correctness.csv")
    ut3 = pd.read_csv(ROOT / "work/wp3/wp3_utricle_representability_association.csv")
    hu3 = pd.read_csv(ROOT / "work/wp3/wp3_human_representability_association.csv")
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.8))
    for ax, model, label, letter in [
        (axes[0], "Geneformer_V2_104M", "Geneformer-V2-104M", "a"),
        (axes[1], "scGPT_whole_human", "scGPT whole-human", "b"),
    ]:
        part = pred[pred.model == model]
        for flag, color, name in [(True, TEAL, "Correct"), (False, ORANGE, "Incorrect")]:
            vals = np.sort(part.loc[part.correct == flag, "invisible_TPM_fraction"].to_numpy())
            y = np.arange(1, len(vals) + 1) / len(vals)
            ax.step(vals, y, where="post", color=color, lw=1.3, label=name)
        ax.set_xlim(0, max(0.35, part.invisible_TPM_fraction.max() * 1.05))
        ax.set_ylim(0, 1.02)
        ax.set_xlabel("Invisible expression fraction")
        ax.set_ylabel("Cumulative fraction")
        ax.set_title(label)
        ax.legend(loc="lower right")
        panel_label(ax, letter)

    terms = []
    for model, name in [("Geneformer_V2_104M", "GF"), ("scGPT_whole_human", "scGPT")]:
        terms.append(
            {
                "context": "Mouse 301 cells",
                "model": name,
                "rho": assoc2[(assoc2.model == model) & (assoc2.classifier == "logreg_balanced")].spearman_rho_invisible_vs_correct.iloc[0],
            }
        )
        terms.append(
            {
                "context": "Utricle random",
                "model": name,
                "rho": ut3[(ut3.model == model) & (ut3.scheme == "stratified5") & (ut3.classifier == "logreg_balanced")].rho_invisible_vs_correct.iloc[0],
            }
        )
        terms.append(
            {
                "context": "Utricle leave-sample",
                "model": name,
                "rho": ut3[(ut3.model == model) & (ut3.scheme == "leave_one_sample") & (ut3.classifier == "logreg_balanced")].rho_invisible_vs_correct.iloc[0],
            }
        )
        terms.append(
            {
                "context": "Tissue→organoid",
                "model": name,
                "rho": hu3[(hu3.model == model) & (hu3.scheme == "tissue_to_organoid") & (hu3.classifier == "logreg_balanced")].rho_invisible_vs_correct.iloc[0],
            }
        )
        terms.append(
            {
                "context": "Organoid→tissue",
                "model": name,
                "rho": hu3[(hu3.model == model) & (hu3.scheme == "organoid_to_tissue") & (hu3.classifier == "logreg_balanced")].rho_invisible_vs_correct.iloc[0],
            }
        )
    assoc = pd.DataFrame(terms)
    ax = axes[2]
    contexts = list(dict.fromkeys(assoc.context))
    y = np.arange(len(contexts))
    for j, (model, color) in enumerate([("GF", TEAL), ("scGPT", TAN)]):
        vals = [assoc[(assoc.context == c) & (assoc.model == model)].rho.iloc[0] for c in contexts]
        ax.scatter(vals, y + (j - 0.5) * 0.18, color=color, s=24, label=model)
    ax.axvline(0, color=NAVY, lw=0.7, ls="--")
    ax.set_yticks(y, contexts)
    ax.invert_yaxis()
    ax.set_xlim(-0.18, 0.20)
    ax.set_xlabel("Spearman ρ (effect size)")
    ax.set_title("Direction is not stable")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.26), ncol=2)
    panel_label(ax, "c")
    fig.subplots_adjust(bottom=0.32)
    pd.concat([pred, assoc.rename(columns={"rho": "spearman_rho"})], ignore_index=True).to_csv(
        OUT / "figure5_source_data.csv", index=False
    )
    finish(fig, "figure5_representability_prediction", axes)


if __name__ == "__main__":
    figure1()
    figure2()
    figure3()
    figure4()
    figure5()
    print("Built five manuscript figures in", OUT)
