"""Generate main and supplementary revision-2 figures from final tables only."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
FIG = ROOT / "figures"
FIG.mkdir(exist_ok=True)
COLORS = {"full": "#1F77B4", "hd": "#1F77B4", "matched_scVI": "#555555", "scvi": "#555555",
          "joint": "#2A9D8F", "shared": "#E76F51", "raw": "#777777", "corrected": "#2A9D8F"}
plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9, "figure.titlesize": 15})


def save(fig, name):
    fig.tight_layout()
    fig.savefig(FIG / f"{name}.png", dpi=350, bbox_inches="tight")
    fig.savefig(FIG / f"{name}.svg", bbox_inches="tight")
    plt.close(fig)


def bio(frame):
    out = frame.copy()
    if "bio_primary" not in out:
        out["bio_primary"] = (out["ARI"] + out["NMI"]) / 2
    if "bio_primary" not in out and "ARI_broad" in out:
        out["bio_primary"] = (out["ARI_broad"] + out["NMI_broad"]) / 2
    return out


def grouped_bars(ax, frame, metric, title, order=None):
    data = frame.groupby("variant")[metric].agg(["mean", "std"])
    if order:
        data = data.reindex(order)
    y = np.arange(len(data))
    ax.barh(y, data["mean"], xerr=data["std"], color="#7AA6C2", alpha=0.85)
    ax.set_yticks(y, data.index, fontsize=7); ax.invert_yaxis(); ax.set_title(title); ax.set_xlabel(metric)


def figure2():
    d = pd.read_csv(ROOT / "results" / "final_true_rare_ablation_raw.csv")
    order = ["full", "matched_scVI", "no_adv", "no_cross_adv", "no_cancer_adv", "no_retention",
             "no_struct", "no_orth", "no_hierarchy", "no_residual", "split_only", "shuffle"]
    fig, ax = plt.subplots(2, 3, figsize=(16, 9))
    grouped_bars(ax[0, 0], d, "ARI_broad", "A  Broad-state recovery", order)
    m = d[d.variant.isin(["full", "matched_scVI"])].groupby("variant")[["rare_recall", "rare_isolated_f1"]].mean().reindex(["full", "matched_scVI"])
    m.plot(kind="bar", ax=ax[0, 1], color=["#1F77B4", "#E76F51"]); ax[0, 1].set_title("B  Rare-state endpoints"); ax[0, 1].tick_params(axis="x", rotation=0)
    m = d[d.variant.isin(["full", "matched_scVI"])].groupby("variant")[["rare_AUROC", "rare_average_precision"]].mean().reindex(["full", "matched_scVI"])
    m.plot(kind="bar", ax=ax[0, 2], color=["#2A9D8F", "#8E6C8A"]); ax[0, 2].set_title("C  Rare ranking metrics"); ax[0, 2].tick_params(axis="x", rotation=0)
    grouped_bars(ax[1, 0], d[d.variant != "matched_scVI"], "shared_sample_probe", "D  Shared sample probe", [x for x in order if x != "matched_scVI"])
    grouped_bars(ax[1, 1], d, "logfc_pearson", "E  Corrected logFC correlation", order)
    grouped_bars(ax[1, 2], d, "iLISI", "F  Within-stratum mixing", order)
    fig.suptitle("Controlled true-rare recovery and component ablations (mean ± SD, three seeds)")
    save(fig, "Figure2_simulation_ablation")


def real_values(table, cohort, mode, metric):
    sub = table[(table.cohort == cohort) & (table["mode"] == mode)]
    rows = [("shared HD", sub[(sub.method == "hd") & (sub.embedding == "shared_only")]),
            ("joint HD", sub[(sub.method == "hd") & (sub.embedding == "shared_plus_cancer")]),
            ("tuned scVI", sub[sub.method == "scvi"])]
    means = [float(r[metric + "_mean"].iloc[0]) for _, r in rows]
    sds = [float(r[metric + "_SD"].iloc[0]) for _, r in rows]
    return means, sds


def real_panel(ax, table, cohort, mode, metric, title):
    means, sds = real_values(table, cohort, mode, metric)
    x = np.arange(3)
    ax.bar(x, means, yerr=sds, color=[COLORS["shared"], COLORS["joint"], COLORS["scvi"]])
    ax.set_xticks(x, ["shared HD", "joint HD", "tuned scVI"]); ax.set_title(title); ax.tick_params(axis="x", rotation=15)


def figure3():
    d = pd.read_csv(ROOT / "tables" / "real_five_seed_summary.csv")
    fig, ax = plt.subplots(2, 3, figsize=(16, 9))
    real_panel(ax[0, 0], d, "validation", "grouped", "bio_primary", "A  Validation donor-held-out biology")
    real_panel(ax[0, 1], d, "discovery", "grouped", "bio_primary", "B  Discovery donor-held-out biology")
    real_panel(ax[0, 2], d, "validation", "grouped", "donor_transfer_balanced_accuracy", "C  Validation donor transfer")
    real_panel(ax[1, 0], d, "validation", "transductive", "bio_primary", "D  Validation transductive biology")
    real_panel(ax[1, 1], d, "discovery", "transductive", "bio_primary", "E  Discovery transductive biology")
    real_panel(ax[1, 2], d, "discovery", "grouped", "within_sample_logfc_pearson", "F  Discovery within-sample logFC")
    fig.suptitle("Locked five-seed real-data comparison (mean ± SD)")
    save(fig, "Figure3_real_five_seed")


def figure4():
    v = bio(pd.read_csv(ROOT / "results" / "real" / "validation_ablation.csv"))
    d = bio(pd.read_csv(ROOT / "results" / "real" / "discovery_ablation.csv"))
    for frame in [v, d]:
        frame["variant"] = frame["method"].str.replace("hd_", "", regex=False).replace({"hd": "full"})
    fig, ax = plt.subplots(2, 2, figsize=(15, 10))
    for frame, name in [(v, "validation"), (d, "discovery")]:
        frame = frame.groupby("variant")[["bio_primary", "donor_transfer_balanced_accuracy", "within_sample_logfc_pearson"]].mean()
        x = np.arange(len(frame)); width = .36
        ax[0, 0].bar(x + (0 if name == "validation" else width), frame["bio_primary"], width, label=name)
        ax[0, 1].bar(x + (0 if name == "validation" else width), frame["donor_transfer_balanced_accuracy"], width, label=name)
        ax[1, 1].bar(x + (0 if name == "validation" else width), frame["within_sample_logfc_pearson"], width, label=name)
        if name == "validation":
            for a in [ax[0, 0], ax[0, 1], ax[1, 1]]:
                a.set_xticks(x + width / 2, frame.index, rotation=60, ha="right", fontsize=7)
    ax[0, 0].set_title("A  Biological score"); ax[0, 1].set_title("B  Donor transfer"); ax[1, 1].set_title("D  Within-sample logFC")
    vr = v.groupby("variant")["rare_recall"].mean(); ax[1, 0].barh(np.arange(len(vr)), vr.values, color="#8E6C8A"); ax[1, 0].set_yticks(np.arange(len(vr)), vr.index, fontsize=7); ax[1, 0].invert_yaxis(); ax[1, 0].set_title("C  Validation rare recall")
    ax[0, 0].legend(); fig.suptitle("Real-data component sensitivity and shuffled-ID controls")
    save(fig, "Figure4_real_ablation")


def figure5():
    h = pd.read_csv(ROOT / "results" / "spatial" / "hd_metrics.csv")
    s = pd.read_csv(ROOT / "results" / "spatial" / "scvi_metrics.csv")
    m = pd.read_csv(ROOT / "results" / "spatial" / "corrected_morans_i.csv")
    fig, ax = plt.subplots(2, 2, figsize=(15, 9))
    x = np.arange(len(h))
    for metric, a, title in [("cross_slide_balanced_accuracy", ax[0, 0], "A  Cross-slide balanced accuracy"),
                             ("spatial_coherence", ax[0, 1], "B  Spatial-domain coherence"),
                             ("target_ASW_label", ax[1, 0], "C  Target label silhouette")]:
        a.plot(x, h[metric], "o-", label="HD-CC-VAE"); a.plot(x, s[metric], "s--", label="scVI")
        a.set_xticks(x, h.target, rotation=45); a.set_title(title); a.legend()
    a = ax[1, 1]; xx = np.arange(len(m)); a.bar(xx - .18, m.raw_Morans_I, .36, label="raw reference"); a.bar(xx + .18, m.corrected_Morans_I, .36, label="corrected")
    a.set_xticks(xx, m.target, rotation=45); a.set_title("D  CAF-remodelling Moran's I"); a.legend()
    fig.suptitle("Leave-one-slide-out spatial evaluation")
    save(fig, "Figure5_spatial_leave_one_out")


def supplements():
    # S1 donor allocations.
    sets = [("validation development", "validation_donor_assignments.csv"),
            ("validation locked", "validation_locked_donor_assignments.csv"),
            ("discovery development", "discovery_donor_assignments.csv")]
    fig, axes = plt.subplots(1, 3, figsize=(15, 4))
    for ax, (name, file) in zip(axes, sets):
        d = pd.read_csv(ROOT / "results" / "real" / file)
        counts = d.groupby(["Cancer_Type", "partition"])["Donor"].nunique().unstack(fill_value=0)
        counts.plot(kind="bar", stacked=True, ax=ax); ax.set_title(name); ax.tick_params(axis="x", rotation=0)
    save(fig, "FigureS1_donor_assignments")
    # S2 target-specific spatial recall.
    h = pd.read_csv(ROOT / "results" / "spatial" / "hd_metrics.csv"); s = pd.read_csv(ROOT / "results" / "spatial" / "scvi_metrics.csv")
    fig, ax = plt.subplots(1, 2, figsize=(13, 4)); x = np.arange(len(h))
    for metric, a in [("macro_class_recall", ax[0]), ("target_ASW_label", ax[1])]:
        a.plot(x, h[metric], "o-", label="HD"); a.plot(x, s[metric], "s--", label="scVI"); a.set_xticks(x, h.target, rotation=45); a.set_title(metric); a.legend()
    save(fig, "FigureS2_spatial_target_details")
    # S3 additional ablation probes.
    d = pd.read_csv(ROOT / "results" / "final_true_rare_ablation_raw.csv")
    fig, ax = plt.subplots(1, 3, figsize=(16, 6))
    for a, metric in zip(ax, ["shared_cancer_probe", "cancer_cancer_probe", "sample_sample_probe"]):
        grouped_bars(a, d[d.variant != "matched_scVI"], metric, metric)
    save(fig, "FigureS3_branch_probe_ablation")
    matrix = pd.read_csv(ROOT / "results" / "simulation_matrix_raw.csv")
    matrix["bio_primary"] = (matrix.ARI_broad + matrix.NMI_broad) / 2
    # S4 confounding.
    d = matrix[matrix.phase == "confound"]
    fig, ax = plt.subplots(2, 2, figsize=(13, 8))
    for metric, a in zip(["bio_primary", "rare_average_precision", "shared_sample_probe", "logfc_pearson"], ax.ravel()):
        for variant, group in d.groupby("variant"):
            z = group.groupby("confound")[metric].mean(); a.plot(z.index, z.values, "o-", label=variant)
        a.set_title(metric); a.legend(fontsize=7)
    save(fig, "FigureS4_confounding")
    # S5 regimes.
    d = matrix[matrix.phase == "regime"]
    fig, ax = plt.subplots(1, 3, figsize=(15, 4))
    for metric, a in zip(["bio_primary", "rare_average_precision", "logfc_pearson"], ax):
        z = d.groupby(["regime", "variant"])[metric].mean().unstack(); z.plot(kind="bar", ax=a); a.set_title(metric); a.tick_params(axis="x", rotation=25); a.legend(fontsize=7)
    save(fig, "FigureS5_regimes")
    # S6 empirical NB.
    d = matrix[matrix.phase == "empirical"]
    fig, ax = plt.subplots(2, 2, figsize=(13, 8))
    for metric, a in zip(["bio_primary", "rare_average_precision", "shared_sample_probe", "logfc_pearson"], ax.ravel()):
        for variant, group in d.groupby("variant"):
            z = group.groupby("seed")[metric].mean(); a.plot(z.index, z.values, "o-", label=variant)
        a.set_title(metric); a.legend(fontsize=7)
    save(fig, "FigureS6_empirical_NB")


if __name__ == "__main__":
    figure2(); figure3(); figure4(); figure5(); supplements()
    print("WROTE main figures 2–5 and supplementary figures S1–S6")
