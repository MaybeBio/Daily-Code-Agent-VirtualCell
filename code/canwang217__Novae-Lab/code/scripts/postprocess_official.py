#!/usr/bin/env python3
"""Exploratory diagnostics using cached official-experiment representations.

No new encoder inference, panel selection or ground-truth labels are involved.
These diagnostics were added after the primary experiment was defined, to test
whether clustering granularity or a common embedding offset explains the scores.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

for _key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_key, "2")

import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[1]


def unit(x):
    return x / np.maximum(np.linalg.norm(x, axis=1, keepdims=True), 1e-12)


def analyze(out: Path):
    threadpool_limits(limits=2)
    config = json.loads((out / "config.json").read_text())
    reference = np.load(out / "reference_models.npz")
    granularity_rows, diagnostic_rows = [], []
    inputs = list(sorted(out.glob("seed_*_retain_*.npz")))
    for method, prefix in [("Official Novae encoder", "novae"), ("Expression PCA", "pca")]:
        base = reference[f"{prefix}_full"]
        base_mean = base.mean(axis=0, keepdims=True)
        centered_base = base - base_mean
        heads = {k: KMeans(n_clusters=k, n_init=20, random_state=config["kmeans_seed"]).fit(unit(base)) for k in (4, 8, 16)}
        for path in inputs:
            _, seed, _, retained = path.stem.split("_")
            seed, retained = int(seed), float(retained)
            values = np.load(path)[f"{prefix}_latent"]
            for k, head in heads.items():
                labels0, labels = head.predict(unit(base)), head.predict(unit(values))
                granularity_rows.append({"method": method, "retention": retained, "panel_seed": seed, "n_clusters": k,
                                         "ari_vs_full_panel": adjusted_rand_score(labels0, labels),
                                         "label_agreement_vs_full_panel": np.mean(labels0 == labels),
                                         "n_occupied_clusters": len(np.unique(labels))})
            # Use the *same baseline* mean for both, preserving global shifts.
            centered_values = values - base_mean
            diagnostic_rows.append({
                "method": method, "retention": retained, "panel_seed": seed,
                "centered_cosine_vs_full_panel": np.mean(np.sum(unit(centered_base) * unit(centered_values), axis=1)),
                "relative_error_vs_baseline_variation": np.linalg.norm(values - base) / np.maximum(np.linalg.norm(centered_base), 1e-12),
                "baseline_mean_energy_fraction": float(len(base) * np.square(base_mean).sum() / np.square(base).sum()),
            })
    granularity = pd.DataFrame(granularity_rows)
    diagnostics = pd.DataFrame(diagnostic_rows)
    granularity.to_csv(out / "clustering_resolution_sensitivity.csv", index=False)
    diagnostics.to_csv(out / "representation_diagnostics.csv", index=False)
    gs = granularity.groupby(["method", "n_clusters", "retention"]).agg(ari_mean=("ari_vs_full_panel", "mean"), ari_sd=("ari_vs_full_panel", "std"), agreement_mean=("label_agreement_vs_full_panel", "mean")).reset_index()
    ds = diagnostics.groupby(["method", "retention"]).agg(centered_cosine_mean=("centered_cosine_vs_full_panel", "mean"), centered_cosine_sd=("centered_cosine_vs_full_panel", "std"), relative_error_mean=("relative_error_vs_baseline_variation", "mean"), baseline_mean_energy_fraction=("baseline_mean_energy_fraction", "first")).reset_index()
    gs.to_csv(out / "clustering_resolution_summary.csv", index=False)
    ds.to_csv(out / "representation_diagnostics_summary.csv", index=False)
    (out / "secondary_diagnostics.json").write_text(json.dumps({
        "status": "completed", "analysis_type": "Exploratory secondary diagnostics added after the primary protocol was defined",
        "no_new_encoder_inference": True, "cluster_counts": [4, 8, 16],
        "centering_rule": "Subtract the full-panel representation mean from BOTH baseline and perturbed representations; never center each panel separately",
        "primary_results_unchanged": "Primary K=8 stability metrics remain in metrics.csv and summary.csv",
    }, indent=2))
    make_figure(out, gs, ds)
    print("CLUSTERING RESOLUTION\n", gs.to_string(index=False), flush=True)
    print("CENTERED DIAGNOSTICS\n", ds.to_string(index=False), flush=True)
    return gs, ds


def make_figure(out, gs, ds):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4), constrained_layout=True)
    colors = {4: "#9ac9a7", 8: "#26796f", 16: "#16445a"}
    for ax, method in zip(axes[:2], ["Official Novae encoder", "Expression PCA"]):
        for k, group in gs[gs.method == method].groupby("n_clusters"):
            ax.errorbar(group.retention * 100, group.ari_mean, yerr=group.ari_sd, color=colors[k], fmt="o-", capsize=4, label=f"K = {k}")
        ax.set(title=method, xlabel="Genes retained (%)", ylabel="ARI vs own full-panel labels", xticks=[25, 50, 75], ylim=(-.04, 1.04))
        ax.legend(frameon=False, fontsize=9)
        ax.grid(axis="y", color="#dddddd", lw=.6)
    for method, group in ds.groupby("method"):
        axes[2].errorbar(group.retention * 100, group.centered_cosine_mean, yerr=group.centered_cosine_sd, fmt="o-", capsize=4, color="#26796f" if method.startswith("Official") else "#b47a49", label=method)
    axes[2].set(title="Common-offset diagnostic", xlabel="Genes retained (%)", ylabel="Cosine after fixed baseline centering", xticks=[25, 50, 75], ylim=(-.04, 1.04))
    axes[2].grid(axis="y", color="#dddddd", lw=.6)
    axes[2].legend(frameon=False, fontsize=8)
    fig.suptitle("Exploratory checks from cached embeddings: cluster granularity and common offset\nMean ± SD across three random panels on one ROI; no biological accuracy claims", fontsize=11)
    fig.savefig(out / "official_secondary_diagnostics.png", dpi=210)
    fig.savefig(out / "official_secondary_diagnostics.pdf")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "results" / "official")
    args = parser.parse_args()
    analyze(args.out)
