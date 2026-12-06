"""Evaluate Leiden-resolution stability from saved embeddings without retraining."""
import json
from pathlib import Path

import anndata as ad
import fitz
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled")
OUT = BASE / "resolution_stability"
CONDITIONS = [(4, 2.0, "a"), (3, 2.0, "b"), (3, 1.5, "c"), (4, 1.5, "d")]
METHODS = [("original_ccvae", "original_figure2_baseline", "Original CC-VAE"),
           ("scvi_default", "original_figure2_baseline", "Default scVI"),
           ("Harmony", "original_figure2_baseline", "Harmony"),
           ("full", "original_figure2_ablation4", "HD-CC-VAE")]
RESOLUTIONS = [0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0]
LABELS = {method: label for method, _, label in METHODS}


def main():
    OUT.mkdir(exist_ok=True)
    rows = []
    cluster_results = {}
    for organs, fc, suffix in CONDITIONS:
        run = f"organs_{organs}_fc_{fc}_rep_0"
        source = ad.read_h5ad(BASE / "original_figure2_grid" / "data" / f"{run}.h5ad")
        labels = source.obs["Detailed_Subtype"].astype(str).values
        for method, folder, label in METHODS:
            embedding_path = BASE / folder / "runs" / run / method / "biological_embedding.npy"
            z = np.load(embedding_path)
            if z.shape[0] != source.n_obs or not np.isfinite(z).all():
                raise ValueError(f"Invalid embedding: {embedding_path}")
            work = ad.AnnData(X=np.asarray(z, dtype=np.float32))
            sc.pp.neighbors(work, n_neighbors=15, use_rep="X", random_state=0)
            for resolution in RESOLUTIONS:
                key = f"resolution_{resolution}"
                sc.tl.leiden(work, resolution=resolution, key_added=key, random_state=0)
                pred = work.obs[key].astype(str).values
                cluster_results[(run, method, resolution)] = pred.copy()
                rows.append({"condition": run, "panel": suffix, "organs": organs, "fc": fc,
                             "replicate": 0, "method": method, "method_label": label,
                             "resolution": resolution, "n_neighbors": 15, "random_seed": 0,
                             "n_clusters": len(np.unique(pred)),
                             "ARI": adjusted_rand_score(labels, pred),
                             "NMI": normalized_mutual_info_score(labels, pred),
                             "embedding_sha256": __import__("hashlib").sha256(
                                 embedding_path.read_bytes()).hexdigest()})
    frame = pd.DataFrame(rows)
    frame["ARI_vs_resolution_1.0"] = np.nan
    frame["adjacent_resolution_ARI"] = np.nan
    for (condition, method), indices in frame.groupby(["condition", "method"]).groups.items():
        idx = list(indices)
        subset = frame.loc[idx].sort_values("resolution")
        reference_pred = cluster_results[(condition, method, 1.0)]
        for i, row_idx in enumerate(subset.index):
            current = subset.loc[row_idx]
            current_pred = cluster_results[(condition, method, current.resolution)]
            frame.loc[row_idx, "ARI_vs_resolution_1.0"] = adjusted_rand_score(reference_pred, current_pred)
            if i > 0:
                previous_pred = cluster_results[(condition, method, subset.iloc[i - 1].resolution)]
                frame.loc[row_idx, "adjacent_resolution_ARI"] = adjusted_rand_score(previous_pred, current_pred)
    frame.to_csv(OUT / "resolution_stability_raw.csv", index=False)
    summary = frame.groupby(["condition", "panel", "organs", "fc", "method", "method_label"]).agg(
        ARI_at_1_0=("ARI", lambda x: float(x.iloc[list(RESOLUTIONS).index(1.0)])),
        ARI_min=("ARI", "min"), ARI_max=("ARI", "max"),
        NMI_at_1_0=("NMI", lambda x: float(x.iloc[list(RESOLUTIONS).index(1.0)])),
        n_clusters_at_1_0=("n_clusters", lambda x: int(x.iloc[list(RESOLUTIONS).index(1.0)])),
        n_clusters_min=("n_clusters", "min"), n_clusters_max=("n_clusters", "max"),
        adjacent_ARI_min=("adjacent_resolution_ARI", "min"),
        adjacent_ARI_median=("adjacent_resolution_ARI", "median"),
        reference_ARI_median=("ARI_vs_resolution_1.0", "median"),
        reference_ARI_min=("ARI_vs_resolution_1.0", "min")).reset_index()
    best = frame.loc[frame.groupby(["condition", "method"])["ARI"].idxmax(),
                     ["condition", "method", "resolution"]].rename(columns={"resolution": "best_ARI_resolution"})
    summary = summary.merge(best, on=["condition", "method"], how="left")
    summary.to_csv(OUT / "resolution_stability_summary.csv", index=False)
    method_summary = frame.groupby(["method", "method_label"]).agg(
        adjacent_ARI_median=("adjacent_resolution_ARI", "median"),
        adjacent_ARI_min=("adjacent_resolution_ARI", "min"),
        reference_ARI_median=("ARI_vs_resolution_1.0", "median"),
        reference_ARI_min=("ARI_vs_resolution_1.0", "min"),
        ARI_min=("ARI", "min"), ARI_max=("ARI", "max"),
        n_clusters_min=("n_clusters", "min"), n_clusters_max=("n_clusters", "max")).reset_index()
    method_summary.to_csv(OUT / "resolution_stability_method_summary.csv", index=False)

    fig, axes = plt.subplots(3, 4, figsize=(18, 11))
    palette = dict(zip([m for m, _, _ in METHODS], ["#1F77B4", "#FF7F0E", "#40A940", "#B40426"]))
    for col, (organs, fc, suffix) in enumerate(CONDITIONS):
        condition = f"organs_{organs}_fc_{fc}_rep_0"
        for method, _, label in METHODS:
            part = frame[(frame.condition == condition) & (frame.method == method)]
            axes[0, col].plot(part.resolution, part.ARI, marker="o", label=label,
                              color=palette[method], linewidth=1.4, markersize=3)
            axes[1, col].plot(part.resolution, part.n_clusters, marker="o", label=label,
                              color=palette[method], linewidth=1.4, markersize=3)
            axes[2, col].plot(part.resolution, part.adjacent_resolution_ARI, marker="o", label=label,
                              color=palette[method], linewidth=1.4, markersize=3)
        for row, ylabel in enumerate(["ARI to reference subtype", "Number of Leiden clusters",
                                     "ARI to previous resolution"]):
            axes[row, col].axvline(1.0, color="grey", linestyle="--", linewidth=.7)
            axes[row, col].set_xlabel("Leiden resolution")
            axes[row, col].set_ylabel(ylabel)
            axes[row, col].spines[["top", "right"]].set_visible(False)
        axes[0, col].set_title(f"({suffix}) {organs} organs, FC {fc}")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(.5, .975), ncol=4, frameon=False)
    fig.suptitle("Leiden-resolution stability of saved embeddings (k = 15, seed = 0, replicate 0)", y=1.02)
    fig.tight_layout(rect=[0, 0, 1, .92])
    stem = OUT / "FigureS10_resolution_stability"
    for ext in ["png", "svg", "pdf"]:
        fig.savefig(stem.with_suffix("." + ext), dpi=350 if ext == "png" else None, bbox_inches="tight")
    plt.close(fig)
    doc = fitz.open(stem.with_suffix(".pdf")); metadata = doc.metadata
    metadata.update({"title": "Leiden-resolution stability", "author": "GPB-D-26-00334 authors",
                     "subject": "128 resolution evaluations from saved embeddings", "creator": "Scanpy and Matplotlib"})
    doc.set_metadata(metadata); doc.save(OUT / "FigureS10_resolution_stability.tmp.pdf"); doc.close()
    (OUT / "FigureS10_resolution_stability.tmp.pdf").replace(stem.with_suffix(".pdf"))
    report = {"status": "pass", "conditions": len(CONDITIONS), "methods": len(METHODS),
              "resolutions": RESOLUTIONS, "rows": len(frame), "expected_rows": 128,
              "n_neighbors": 15, "random_seed": 0, "replicate": 0,
              "note": "No model was retrained; only clustering was repeated. Results are descriptive for four representative conditions."}
    assert len(frame) == 128
    (OUT / "validation.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
