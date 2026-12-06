#!/usr/bin/env python3
"""Frozen official Novae encoder sensitivity on a public Xenium brain ROI.

This is a paired input-perturbation experiment, not an independent biological
accuracy benchmark or a rerun of the paper's pretraining. Each method is compared
with its own full-panel prediction, using one fixed downstream KMeans head.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import os
import platform
import sys
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def fetch(url: str, path: Path, expected: str | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and (expected is None or sha256(path) == expected):
        return
    tmp = path.with_suffix(path.suffix + ".part")
    print(f"Downloading {path.name}", flush=True)
    with urllib.request.urlopen(url, timeout=120) as response, tmp.open("wb") as output:
        for block in iter(lambda: response.read(1024 * 1024), b""):
            output.write(block)
    if expected and sha256(tmp) != expected:
        tmp.unlink()
        raise RuntimeError(f"Checksum mismatch for {path.name}")
    tmp.replace(path)


def download(config: dict) -> tuple[Path, Path]:
    data_dir = ROOT / "data" / "official"
    data_path = data_dir / Path(config["dataset_path"]).name
    model_dir = data_dir / "novae-brain-0"
    fetch(
        f"https://huggingface.co/datasets/{config['dataset_repo']}/resolve/"
        f"{config['dataset_revision']}/{config['dataset_path']}",
        data_path,
        config["dataset_sha256"],
    )
    for name, expected in [
        ("config.json", config["model_config_sha256"]),
        ("model.safetensors", config["model_sha256"]),
    ]:
        fetch(
            f"https://huggingface.co/{config['model_repo']}/resolve/{config['model_revision']}/{name}",
            model_dir / name,
            expected,
        )
    return data_path, model_dir


def unit_rows(values):
    import numpy as np

    return values / np.maximum(np.linalg.norm(values, axis=1, keepdims=True), 1e-12)


def neighbor_indices(values, k: int):
    import numpy as np

    values = unit_rows(values)
    similarities = values @ values.T
    np.fill_diagonal(similarities, -np.inf)
    return np.argsort(-similarities, axis=1, kind="stable")[:, :k]


def metric_row(method, retention, seed, baseline, perturbed, head, k, seconds, n_genes):
    import numpy as np
    from sklearn.metrics import adjusted_rand_score

    reference_labels = head.predict(unit_rows(baseline))
    labels = head.predict(unit_rows(perturbed))
    neighbors0 = neighbor_indices(baseline, k)
    neighbors1 = neighbor_indices(perturbed, k)
    overlap = np.array([len(set(a).intersection(b)) / k for a, b in zip(neighbors0, neighbors1)])
    cosine = np.sum(unit_rows(baseline) * unit_rows(perturbed), axis=1)
    return {
        "method": method,
        "retention": retention,
        "panel_seed": seed,
        "n_retained_genes": n_genes,
        "n_evaluation_cells": len(labels),
        "ari_vs_full_panel": adjusted_rand_score(reference_labels, labels),
        "label_agreement_vs_full_panel": float(np.mean(reference_labels == labels)),
        "mean_cosine_vs_full_panel": float(cosine.mean()),
        "median_cosine_vs_full_panel": float(np.median(cosine)),
        "mean_knn_overlap_vs_full_panel": float(overlap.mean()),
        "n_predicted_clusters": len(np.unique(labels)),
        "runtime_seconds": seconds,
    }, labels


def prepare_roi(data_path, config, known_genes):
    import anndata
    import numpy as np
    import novae
    from scipy import sparse

    full = anndata.read_h5ad(data_path)
    full_shape = full.shape
    if float(full.X.max()) >= 10 or float(full.X.min()) < 0:
        raise ValueError("Expected the pinned source's nonnegative log-normalized expression.")

    # Rebuild the graph once on the *whole* slide, before any cell selection.
    novae.spatial_neighbors(full, radius=config["radius_microns"])
    adjacency = full.obsp["spatial_distances"].tocsr()
    xy = np.asarray(full.obsm["spatial"])
    center = np.median(xy, axis=0)
    core = np.argsort(np.square(xy - center).sum(axis=1), kind="stable")[: config["core_cells"]]
    selected = set(core.tolist())
    frontier = selected.copy()
    for _ in range(config["halo_hops"]):
        neighbors = set(adjacency[list(frontier)].indices.tolist())
        frontier = neighbors - selected
        selected.update(neighbors)
    selected = np.array(sorted(selected))
    core_mask = np.isin(selected, core)
    # Structural check: every node within n_hops of every core is present.
    # Since the ROI graph is induced, this also preserves all edges in each
    # local subgraph used by the pretrained encoder.
    for origin in core:
        reached = {int(origin)}
        boundary = reached.copy()
        for _ in range(config["halo_hops"]):
            next_nodes = set(adjacency[list(boundary)].indices.tolist())
            boundary = next_nodes - reached
            reached.update(next_nodes)
        if not reached.issubset(set(selected.tolist())):
            raise AssertionError("Incomplete core neighborhood halo")

    known = {str(g).lower() for g in known_genes}
    keep_genes = np.array([str(g).lower() in known for g in full.var_names])
    roi = full[selected, keep_genes].copy()
    # Remove unrelated source analyses; keep expression, coordinates and the
    # induced full-slide graph. The 2-hop halo preserves every core subgraph.
    for key in list(roi.obsm):
        if key != "spatial":
            del roi.obsm[key]
    for key in list(roi.obsp):
        if key not in ("spatial_distances", "spatial_connectivities"):
            del roi.obsp[key]
    for key in list(roi.layers):
        # AnnData 0.13 exposes X as the None layer; preserve it explicitly.
        if key is not None:
            del roi.layers[key]
    for key in list(roi.uns):
        if key not in ("spatial_neighbors", "novae_attrs", "log1p"):
            del roi.uns[key]
    roi.obs["evaluation_core"] = core_mask
    roi.obs["source_row"] = selected
    # Keep the supplied log-normalized expression unchanged. All common genes
    # are eligible, so randomized panels do not also alter the HVG selection.
    roi.var["highly_variable"] = True
    novae.settings.auto_preprocessing = False
    x = roi.X.toarray() if sparse.issparse(roi.X) else np.asarray(roi.X)
    x = np.asarray(x, dtype=np.float32)

    metadata = {
        "full_slide_cells": full_shape[0],
        "full_slide_genes": full_shape[1],
        "known_genes": int(keep_genes.sum()),
        "roi_cells_including_halo": roi.n_obs,
        "evaluation_core_cells": int(core_mask.sum()),
        "halo_hops": config["halo_hops"],
        "center_coordinate_microns": center.tolist(),
        "selection_rule": "Nearest core_cells cells to full-slide coordinate-wise median; all 2-hop neighbors retained as halo",
        "preprocessing": "Pinned source log-normalized X preserved; no renormalization after dropping genes; all known genes eligible; Novae standardizes each retained gene over the same ROI cells",
        "coordinate_units": "microns",
        "graph": "Official novae.spatial_neighbors on the full slide; Delaunay edges truncated at 80 microns; ROI is an induced subgraph",
        "roi_limitation": "Per-gene centering/scaling uses the ROI including halo, not the full-slide population; halo cells are excluded from downstream fitting and evaluation",
        "halo_completeness_checked_for_every_core": True,
    }
    return roi, core_mask, x, metadata


def make_figures(out: Path, results, example, config, meta):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 3.8), constrained_layout=True)
    colors = {"Official Novae encoder": "#26796f", "Expression PCA": "#b47a49"}
    for ax, metric, title in zip(axes, ["ari_vs_full_panel", "mean_cosine_vs_full_panel", "mean_knn_overlap_vs_full_panel"], ["Cluster stability", "Representation similarity", "Neighbor retention (k=15)"]):
        for method, group in results.groupby("method", sort=False):
            summary = group.groupby("retention")[metric].agg(["mean", "std"]).sort_index()
            ax.errorbar(summary.index * 100, summary["mean"], yerr=summary["std"].fillna(0), fmt="o-", color=colors[method], lw=2, capsize=4, label=method)
        ax.set(xlabel="Genes retained (%)", ylabel={"ari_vs_full_panel": "ARI vs own full-panel labels", "mean_cosine_vs_full_panel": "Mean paired cosine similarity", "mean_knn_overlap_vs_full_panel": "Mean fraction of neighbors retained"}[metric], title=title)
        ax.set_xticks([25, 50, 75, 100])
        ax.set_ylim(-0.04, 1.04)
        ax.grid(axis="y", color="#dddddd", linewidth=.6)
    axes[0].legend(frameon=False, fontsize=8, loc="upper left")
    fig.suptitle(f"Official Novae: random-panel sensitivity on one Xenium brain ROI ({meta['evaluation_core_cells']} core cells)\nMean ± SD across three panel draws; scores describe stability, not biological accuracy", fontsize=11)
    fig.savefig(out / "official_panel_sensitivity.png", dpi=210)
    fig.savefig(out / "official_panel_sensitivity.pdf")
    plt.close(fig)

    xy = example["xy"]
    fig, axes = plt.subplots(2, 4, figsize=(13.5, 6.2), constrained_layout=True)
    for row, (method, prefix) in enumerate([("Official Novae encoder", "novae"), ("Expression PCA", "pca")]):
        for col, retention in enumerate(config["retentions"]):
            ax = axes[row, col]
            labels = example[f"{prefix}_{retention:g}"]
            ax.scatter(xy[:, 0], xy[:, 1], c=labels, cmap="tab10", vmin=0, vmax=9, s=7, linewidths=0)
            agreement = np.mean(labels == example[f"{prefix}_1"])
            ax.set_title(f"{round(retention*100)}% genes | agreement {agreement:.1%}", fontsize=10)
            ax.set_aspect("equal")
            ax.invert_yaxis()
            ax.set_xticks([])
            ax.set_yticks([])
            if col == 0:
                ax.set_ylabel(method)
    fig.suptitle(f"Same cells and graph; fixed full-panel cluster centroids | example panel seed {config['panel_seeds'][0]}", fontsize=12)
    fig.savefig(out / "official_spatial_panels.png", dpi=210)
    fig.savefig(out / "official_spatial_panels.pdf")
    plt.close(fig)


def run(config: dict, out: Path, max_runs: int | None = None):
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
        os.environ[key] = str(config["threads"])
    import numpy as np
    import pandas as pd
    import torch
    import novae
    from sklearn.cluster import KMeans
    from sklearn.decomposition import PCA
    from threadpoolctl import threadpool_limits

    torch.set_num_threads(config["threads"])
    torch.set_num_interop_threads(1)
    threadpool_limits(limits=config["threads"])
    np.random.seed(config["kmeans_seed"])
    torch.manual_seed(config["kmeans_seed"])
    out.mkdir(parents=True, exist_ok=True)
    (out / "config.json").write_text(json.dumps(config, indent=2))
    data_path, model_dir = download(config)
    if novae.__version__ != config["novae_version"]:
        raise RuntimeError(f"Pin novae=={config['novae_version']}; found {novae.__version__}")
    model = novae.Novae.from_pretrained(str(model_dir))
    model.eval()
    model.hparams.batch_size = config["batch_size"]
    if int(model.hparams.n_hops_local) != config["halo_hops"]:
        raise ValueError("Halo protocol must match the checkpoint's local-hop count.")
    known_genes = json.loads((model_dir / "config.json").read_text())["var_names"]
    roi, core_mask, x, meta = prepare_roi(data_path, config, known_genes)
    print("ROI", meta, flush=True)
    roi.write_h5ad(out / "roi_input.h5ad", compression="gzip")
    gene_count = roi.n_vars
    np.savez_compressed(out / "roi_selection.npz", source_rows=roi.obs["source_row"].to_numpy(), core_mask=core_mask, xy=roi.obsm["spatial"], genes=roi.var_names.to_numpy(dtype=str))

    start = time.perf_counter()
    full = roi.copy()
    model.compute_representations(full, zero_shot=False, accelerator="cpu", num_workers=0)
    baseline_runtime = time.perf_counter() - start
    if not full.obs.loc[core_mask, "neighborhood_valid"].all():
        raise RuntimeError("At least one core cell has an invalid neighborhood; change the predeclared ROI protocol.")
    baseline = np.asarray(full.obsm["novae_latent"])[core_mask]
    if not np.isfinite(baseline).all():
        raise RuntimeError("Nonfinite official representation.")
    official_key = model.assign_domains(full, n_domains=config["n_domains"], key_added="official_pretrained_domains")
    full.write_h5ad(out / "roi_full_panel_output.h5ad", compression="gzip")
    # Check the panel-to-vocabulary mapping using the same complete panel in a
    # different order. This also repeats frozen inference without retraining.
    t_control = time.perf_counter()
    permuted = roi[:, np.random.default_rng(505).permutation(gene_count)].copy()
    model.compute_representations(permuted, zero_shot=False, accelerator="cpu", num_workers=0)
    control_latent = np.asarray(permuted.obsm["novae_latent"])[core_mask]
    permutation_control = {
        "control": "Identical complete panel, reordered gene columns and gene identifiers together",
        "max_abs_embedding_difference": float(np.max(np.abs(control_latent - baseline))),
        "mean_cosine": float(np.sum(unit_rows(control_latent) * unit_rows(baseline), axis=1).mean()),
        "runtime_seconds": time.perf_counter() - t_control,
    }
    if not np.allclose(control_latent, baseline, rtol=1e-4, atol=1e-5):
        raise AssertionError(f"Gene-order control failed: {permutation_control}")
    permutation_control["passed"] = True
    (out / "permutation_control.json").write_text(json.dumps(permutation_control, indent=2))
    print("CONTROL", permutation_control, flush=True)
    head = KMeans(n_clusters=config["n_domains"], n_init=20, random_state=config["kmeans_seed"]).fit(unit_rows(baseline))

    means, stds = x.mean(0), x.std(0)
    standardized = (x - means) / (stds + 1e-8)
    pca = PCA(n_components=min(config["pca_components"], gene_count, len(baseline) - 1), svd_solver="full")
    pc_full = pca.fit_transform(standardized[core_mask])
    pca_head = KMeans(n_clusters=config["n_domains"], n_init=20, random_state=config["kmeans_seed"]).fit(unit_rows(pc_full))
    np.savez_compressed(out / "reference_models.npz", novae_centers=head.cluster_centers_, pca_centers=pca_head.cluster_centers_, pca_components=pca.components_, pca_mean=pca.mean_, expression_mean=means, expression_std=stds, novae_full=baseline, pca_full=pc_full)

    results = []
    example = {"xy": np.asarray(roi.obsm["spatial"])[core_mask]}
    panels = {}
    for method, values, classifier, runtime in [("Official Novae encoder", baseline, head, baseline_runtime), ("Expression PCA", pc_full, pca_head, 0.0)]:
        row, labels = metric_row(method, 1.0, -1, values, values, classifier, config["knn_k"], runtime, gene_count)
        results.append(row)
        example[f"{'novae' if method.startswith('Official') else 'pca'}_1"] = labels

    completed = 0
    for seed in config["panel_seeds"]:
        order = np.random.default_rng(seed).permutation(gene_count)
        for retention in config["retentions"]:
            if retention == 1:
                continue
            if max_runs is not None and completed >= max_runs:
                break
            n_keep = max(20, int(round(gene_count * retention)))
            chosen = np.sort(order[:n_keep])
            panels[f"seed_{seed}_retain_{retention:g}"] = roi.var_names[chosen].tolist()
            sub = roi[:, chosen].copy()
            t0 = time.perf_counter()
            model.compute_representations(sub, zero_shot=False, accelerator="cpu", num_workers=0)
            latent = np.asarray(sub.obsm["novae_latent"])[core_mask]
            elapsed = time.perf_counter() - t0
            row, labels = metric_row("Official Novae encoder", retention, seed, baseline, latent, head, config["knn_k"], elapsed, n_keep)
            results.append(row)
            masked = standardized[core_mask].copy()
            absent = np.ones(gene_count, dtype=bool)
            absent[chosen] = False
            masked[:, absent] = 0  # Missing genes take the baseline gene mean.
            pc = pca.transform(masked)
            row_pca, pca_labels = metric_row("Expression PCA", retention, seed, pc_full, pc, pca_head, config["knn_k"], 0.0, n_keep)
            results.append(row_pca)
            np.savez_compressed(out / f"seed_{seed}_retain_{retention:g}.npz", genes=chosen, novae_latent=latent, novae_labels=labels, pca_latent=pc, pca_labels=pca_labels)
            if seed == config["panel_seeds"][0]:
                example[f"novae_{retention:g}"] = labels
                example[f"pca_{retention:g}"] = pca_labels
            completed += 1
            print("RESULT", json.dumps(row), flush=True)
            pd.DataFrame(results).to_csv(out / "metrics.csv", index=False)
            (out / "panels.json").write_text(json.dumps(panels, indent=2))

    metrics = pd.DataFrame(results)
    metrics.to_csv(out / "metrics.csv", index=False)
    summary = metrics.groupby(["method", "retention"]).agg(
        n=("panel_seed", "count"),
        ari_mean=("ari_vs_full_panel", "mean"), ari_sd=("ari_vs_full_panel", "std"),
        agreement_mean=("label_agreement_vs_full_panel", "mean"), agreement_sd=("label_agreement_vs_full_panel", "std"),
        cosine_mean=("mean_cosine_vs_full_panel", "mean"), cosine_sd=("mean_cosine_vs_full_panel", "std"),
        knn_mean=("mean_knn_overlap_vs_full_panel", "mean"), knn_sd=("mean_knn_overlap_vs_full_panel", "std"),
    ).reset_index()
    summary.to_csv(out / "summary.csv", index=False)
    provenance = {
        "status": "completed" if completed == len(config["panel_seeds"]) * (len(config["retentions"]) - 1) else "partial",
        "experiment_level": "Official pretrained frozen encoder plus controlled same-slide gene-panel perturbation; not foundation-model pretraining reproduction",
        "metadata": meta, "config": config, "baseline_runtime_seconds": baseline_runtime,
        "completed_perturbation_runs": completed,
        "permutation_control": permutation_control,
        "versions": {name: importlib.metadata.version(name) for name in ["novae", "torch", "torch-geometric", "scanpy", "anndata", "scikit-learn", "numpy", "scipy"]},
        "python": sys.version, "platform": platform.platform(),
        "data_sha256": sha256(data_path), "model_sha256": sha256(model_dir / "model.safetensors"),
        "official_baseline_domain_key": official_key,
        "interpretation_limits": ["No independent biological ground truth; all scores are consistency vs each method's own full-panel output", "One spatial ROI from one publicly available slide, with no demonstrated training-data exclusion", "Three panel draws quantify panel sampling variation, not biological replicate uncertainty", "Gene dropout on a fixed log-normalized matrix does not simulate platform-specific capture, segmentation, or count-depth changes", "PCA is an expression-only sensitivity reference, not a matched-capacity competitor", "Common fixed KMeans head is used for comparable stability metrics; it is distinct from official hierarchical prototype domain assignment", "No min_prototypes_ratio training or fine-tuning claim is supported by this inference experiment"],
    }
    (out / "provenance.json").write_text(json.dumps(provenance, indent=2))
    (out / "panels.json").write_text(json.dumps(panels, indent=2))
    if completed >= len(config["retentions"]) - 1:
        make_figures(out, metrics, example, config, meta)
    if provenance["status"] == "completed":
        from postprocess_official import analyze
        analyze(out)
        from check_official_domains import analyze as analyze_domains
        analyze_domains(out, model=model)
    print(summary.to_string(index=False), flush=True)
    return provenance


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=ROOT / "configs" / "official_panel.json")
    parser.add_argument("--out", type=Path, default=ROOT / "results" / "official")
    parser.add_argument("--download-only", action="store_true")
    parser.add_argument("--core-cells", type=int)
    parser.add_argument("--max-runs", type=int)
    args = parser.parse_args()
    config = json.loads(args.config.read_text())
    if args.core_cells:
        config["core_cells"] = args.core_cells
    if args.download_only:
        download(config)
    else:
        run(config, args.out, args.max_runs)


if __name__ == "__main__":
    main()
