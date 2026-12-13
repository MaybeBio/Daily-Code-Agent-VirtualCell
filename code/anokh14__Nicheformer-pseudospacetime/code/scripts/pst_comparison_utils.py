"""
Utilities for stage-3 baseline PST / Nicheformer comparison analysis.

These helpers are designed to support a notebook workflow:
1. Load the stage-1 synthetic dataset.
2. Load the stage-2 Nicheformer embedding output.
3. Compute a neighborhood-based baseline representation.
4. Run Scanpy neighbors / UMAP / DPT on both representations.
5. Save figures and comparison metrics.
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, Iterable, Mapping, Optional, Sequence, Tuple

import anndata as ad
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from sklearn.cluster import KMeans, MiniBatchKMeans
from sklearn.decomposition import PCA
from sklearn.metrics import silhouette_score
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import StandardScaler


COMMON_REGION_PREFIXES = (
    "2022_Nanostring_website_04_",
    "2022_Nanostring_website_",
)

METHOD_COLORS = {
    "Neighborhood baseline": "#4C78A8",
    "Nicheformer": "#F58518",
}

NICHE_PALETTE = {
    "immune": "#0B5C8C",
    "lymphoid structure": "#A44A00",
    "macrophages": "#0F6B3C",
    "myeloid-enriched stroma": "#8F1D21",
    "neutrophils": "#5E3C99",
    "plasmablast-enriched stroma": "#6B3F1D",
    "stroma": "#A23E8A",
    "tumor interior": "#7A7F00",
    "tumor-stroma boundary": "#0E7490",
}

NEIGHBORHOOD_PALETTE = {
    "Follicular": "#145DA0",
    "Fibroblast Enriched": "#2F6F7E",
    "Neutrophil Enriched": "#C05621",
    "Epithelial Tumor": "#8C5A2B",
    "Regulatory Immune": "#1F7A3A",
    "Active Immune": "#5B8C2A",
}


def ensure_dir(path: Path | str) -> Path:
    """Create a directory and return it as a Path."""

    out = Path(path)
    out.mkdir(parents=True, exist_ok=True)
    return out


def format_group_label(label: object) -> str:
    """Shorten long group labels for plot display without altering data values."""

    text = str(label)
    for prefix in COMMON_REGION_PREFIXES:
        if text.startswith(prefix):
            text = text[len(prefix) :]
            break
    if text.count("_") >= 2:
        text = text.replace("_", " ")
    return text


def prettify_obs_key(key: str) -> str:
    """Convert an obs key into a readable plot label."""

    return key.replace("_", " ").strip().title()


def preferred_palette_for_key(key: str) -> Optional[Mapping[str, str]]:
    """Return a preferred categorical palette for known annotation keys."""

    if key == "niche":
        return NICHE_PALETTE
    if key == "neighborhood20_named":
        return NEIGHBORHOOD_PALETTE
    return None


def get_palette_for_categories(
    categories: Sequence[str],
    preferred: Optional[Mapping[str, str]] = None,
    cmap_name: str = "tab20",
) -> Dict[str, tuple]:
    """Build a palette for an ordered set of categories."""

    ordered = [str(cat) for cat in categories]
    palette: Dict[str, tuple] = {}
    preferred = preferred or {}
    missing = [cat for cat in ordered if cat not in preferred]
    cmap = plt.colormaps.get_cmap(cmap_name)
    n_missing = max(len(missing), 1)
    fallback = {
        cat: cmap(i / max(n_missing - 1, 1))
        for i, cat in enumerate(missing)
    }
    for cat in ordered:
        if cat in preferred:
            palette[cat] = preferred[cat]
        else:
            palette[cat] = fallback[cat]
    return palette


def sync_category_palette(adatas: Mapping[str, ad.AnnData], key: str) -> Dict[str, tuple]:
    """Apply one consistent categorical palette across all AnnData objects."""

    categories: list[str] = []
    seen = set()
    preferred = preferred_palette_for_key(key) or {}

    for label in preferred:
        if label not in seen:
            categories.append(label)
            seen.add(label)

    for adata in adatas.values():
        if key not in adata.obs:
            continue
        values = adata.obs[key]
        if hasattr(values.dtype, "categories"):
            current = values.astype("category").cat.categories.tolist()
        else:
            current = pd.Index(values.astype(str)).unique().tolist()
        for label in current:
            text = str(label)
            if text not in seen:
                categories.append(text)
                seen.add(text)

    palette = get_palette_for_categories(categories, preferred=preferred)
    for adata in adatas.values():
        if key not in adata.obs:
            continue
        values = adata.obs[key].astype("category")
        ordered = [str(cat) for cat in values.cat.categories]
        adata.obs[key] = values
        adata.uns[f"{key}_colors"] = [palette[label] for label in ordered]
    return palette


def _plot_embedding_categorical(
    ax: plt.Axes,
    coords: np.ndarray,
    labels: Sequence[str],
    palette: Mapping[str, tuple],
    size: float = 8.0,
) -> None:
    """Scatter an embedding with a fixed categorical palette."""

    labels = pd.Series(labels, dtype="string").fillna("missing").astype(str)
    for category in palette:
        mask = labels.eq(category).to_numpy()
        if not np.any(mask):
            continue
        ax.scatter(
            coords[mask, 0],
            coords[mask, 1],
            s=size,
            color=palette[category],
            linewidths=0,
            alpha=0.85,
            rasterized=True,
        )


def make_cell_type_mask(
    adata: ad.AnnData,
    cell_type_key: str,
    allowed: Optional[Sequence[str]] = None,
) -> np.ndarray:
    """Return a boolean mask for selected cell types."""

    if not allowed:
        return np.ones(adata.n_obs, dtype=bool)
    allowed_set = {str(x) for x in allowed}
    return adata.obs[cell_type_key].astype(str).isin(allowed_set).to_numpy()


def build_embedding_adata(
    source_adata: ad.AnnData,
    obsm_key: str,
    obs_names: Optional[Sequence[str]] = None,
) -> ad.AnnData:
    """Build an AnnData object whose `.X` is a chosen embedding from `obsm`."""

    if obsm_key not in source_adata.obsm:
        raise KeyError(f"{obsm_key!r} not found in source_adata.obsm")

    work = source_adata if obs_names is None else source_adata[obs_names].copy()
    embedding = np.asarray(work.obsm[obsm_key], dtype=np.float32)
    emb_adata = ad.AnnData(X=embedding, obs=work.obs.copy())
    emb_adata.var_names = [f"{obsm_key}_{i:03d}" for i in range(embedding.shape[1])]
    emb_adata.uns = dict(work.uns)

    for key in ["spatial", "X_nicheformer", "X_umap", "X_pca"]:
        if key in work.obsm:
            emb_adata.obsm[key] = np.asarray(work.obsm[key]).copy()
    return emb_adata


def compute_spatial_windows(
    adata: ad.AnnData,
    x_key: str = "x",
    y_key: str = "y",
    group_key: Optional[str] = "sample_id",
    cluster_key: str = "author_cell_type",
    ks: Sequence[int] = (20,),
) -> Tuple[Dict[int, pd.DataFrame], Sequence[str], Dict[int, np.ndarray]]:
    """
    Compute neighborhood composition windows for one or more k values.

    The windows are grouped by `group_key` so cells from different samples are
    not treated as spatial neighbors.
    """

    if not ks:
        raise ValueError("ks must contain at least one neighborhood size")

    max_k = max(int(k) for k in ks)
    obs = adata.obs.copy()
    dummies = pd.get_dummies(obs[cluster_key].astype(str))
    feature_names = dummies.columns.tolist()
    values = dummies.to_numpy(dtype=np.float32)

    window_arrays = {int(k): np.zeros((adata.n_obs, len(feature_names)), dtype=np.float32) for k in ks}
    neighbor_indices = {int(k): np.full((adata.n_obs, int(k)), -1, dtype=np.int32) for k in ks}

    if group_key is None or group_key not in obs.columns:
        group_items = [("__all__", np.arange(adata.n_obs, dtype=int))]
    else:
        # Use positional row indices from pandas grouping instead of casting
        # observation names, which may be string cell IDs like "1_1-2".
        group_items = [
            (name, np.asarray(idx, dtype=int))
            for name, idx in obs.groupby(group_key, sort=False).indices.items()
        ]

    coords_all = obs[[x_key, y_key]].to_numpy(dtype=np.float32)
    for _, indices in group_items:
        coords = coords_all[indices]
        effective_k = max(1, min(max_k, len(indices)))
        nn = NearestNeighbors(n_neighbors=effective_k, metric="euclidean")
        nn.fit(coords)
        _, local_neighbors = nn.kneighbors(coords)
        global_neighbors = indices[local_neighbors]

        for k in ks:
            k = int(k)
            current_neighbors = global_neighbors[:, : min(k, global_neighbors.shape[1])]
            neighbor_indices[k][indices, : current_neighbors.shape[1]] = current_neighbors
            composition = values[current_neighbors].mean(axis=1)
            window_arrays[k][indices] = composition.astype(np.float32)

    window_frames = {
        int(k): pd.DataFrame(window_arrays[int(k)], index=adata.obs_names, columns=feature_names)
        for k in ks
    }
    return window_frames, feature_names, neighbor_indices


def cluster_neighborhood_windows(
    window_df: pd.DataFrame,
    n_neighborhoods: int = 6,
    fit_mask: Optional[np.ndarray] = None,
    random_state: int = 0,
    use_minibatch: bool = True,
) -> Tuple[pd.Categorical, np.ndarray, object]:
    """Cluster neighborhood composition windows and return labels for all cells."""

    X = window_df.to_numpy(dtype=np.float32)
    if fit_mask is None:
        fit_mask = np.ones(X.shape[0], dtype=bool)

    if use_minibatch:
        model = MiniBatchKMeans(
            n_clusters=n_neighborhoods,
            batch_size=min(1024, max(128, X.shape[0])),
            random_state=random_state,
            n_init=20,
        )
    else:
        model = KMeans(n_clusters=n_neighborhoods, random_state=random_state, n_init=20)

    model.fit(X[fit_mask])
    labels = model.predict(X)
    return pd.Categorical(labels), np.asarray(model.cluster_centers_, dtype=np.float32), model


def auto_name_neighborhoods(
    centroids: np.ndarray,
    feature_names: Sequence[str],
) -> Dict[int, str]:
    """Name neighborhoods by their dominant cell-type composition."""

    counts: Dict[str, int] = {}
    names: Dict[int, str] = {}
    for idx in range(centroids.shape[0]):
        dominant = str(feature_names[int(np.argmax(centroids[idx]))])
        base = dominant.replace("_", " ").title() + " Enriched"
        counts[base] = counts.get(base, 0) + 1
        suffix = f" {counts[base]}" if counts[base] > 1 else ""
        names[idx] = base + suffix
    return names


def build_baseline_neighbor_adata(
    source_adata: ad.AnnData,
    window_df: pd.DataFrame,
    neighborhood_labels: pd.Categorical,
    neighborhood_name_map: Optional[Mapping[int, str]] = None,
    subset_mask: Optional[np.ndarray] = None,
) -> ad.AnnData:
    """Build baseline AnnData using neighborhood composition as the feature space."""

    if subset_mask is None:
        subset_mask = np.ones(source_adata.n_obs, dtype=bool)

    subset_obs_names = source_adata.obs_names[subset_mask]
    baseline = ad.AnnData(
        X=window_df.loc[subset_obs_names].to_numpy(dtype=np.float32),
        obs=source_adata.obs.loc[subset_obs_names].copy(),
        var=pd.DataFrame(index=window_df.columns.astype(str)),
    )
    baseline.obs["neighborhood20"] = pd.Categorical(np.asarray(neighborhood_labels)[subset_mask].astype(int))
    if neighborhood_name_map is not None:
        baseline.obs["neighborhood20_named"] = pd.Categorical(
            baseline.obs["neighborhood20"].astype(int).map(neighborhood_name_map)
        )

    if "spatial" in source_adata.obsm:
        baseline.obsm["spatial"] = np.asarray(source_adata.obsm["spatial"][subset_mask], dtype=np.float32)
    baseline.uns["baseline_feature_names"] = list(window_df.columns.astype(str))
    return baseline


def choose_root_cell(
    adata: ad.AnnData,
    mode: str = "column_value",
    column: str = "region",
    value: str = "stroma_perimeter",
    score_column: Optional[str] = None,
) -> Tuple[int, str]:
    """Choose a root cell for DPT."""

    if mode == "column_value":
        mask = adata.obs[column].astype(str) == str(value)
        indices = np.flatnonzero(mask.to_numpy())
        if len(indices) == 0:
            raise ValueError(f"No cells found with {column} == {value}")
        root_idx = int(indices[0])
    elif mode == "max_score":
        if score_column is None:
            raise ValueError("score_column is required when mode='max_score'")
        root_idx = int(np.argmax(adata.obs[score_column].to_numpy(dtype=float)))
    else:
        raise ValueError("mode must be 'column_value' or 'max_score'")

    adata.uns["iroot"] = root_idx
    return root_idx, str(adata.obs_names[root_idx])


def run_dpt_pipeline(
    adata: ad.AnnData,
    use_rep: Optional[str] = None,
    n_neighbors: int = 15,
    n_pcs: int = 20,
    apply_pca: bool = True,
    leiden_resolution: float = 0.5,
    cluster_key: str = "leiden",
) -> ad.AnnData:
    """Run Scanpy neighbors, UMAP, Leiden, Diffmap, and DPT."""

    effective_neighbors = max(2, min(int(n_neighbors), adata.n_obs - 1))

    if use_rep is None:
        matrix = np.asarray(adata.X, dtype=np.float32)
        if apply_pca:
            sc.pp.normalize_total(adata)
            n_components = max(2, min(int(n_pcs), adata.X.shape[0] - 1, adata.X.shape[1]))
            sc.pp.pca(adata, n_comps=5)
            sc.pp.neighbors(adata, n_neighbors=20, n_pcs=0, metric='correlation')

        else:
            adata.X = matrix
            sc.pp.neighbors(adata, n_neighbors=20, n_pcs=0, metric='correlation')

    else:
        sc.pp.neighbors(adata, n_neighbors=20, n_pcs=0, metric='correlation')


    sc.tl.umap(adata, random_state=0)
    sc.tl.leiden(adata, resolution=leiden_resolution, key_added=cluster_key)
    sc.tl.diffmap(adata, n_comps=15)
    if "iroot" not in adata.uns:
        adata.uns["iroot"] = 0
    sc.tl.dpt(adata)
    return adata


def pseudotime_summary_table(
    adatas: Mapping[str, ad.AnnData],
    groupby: str,
    statistic: str = "median",
) -> pd.DataFrame:
    """Summarize pseudotime by a grouping variable across multiple AnnData objects."""

    tables = []
    for name, adata in adatas.items():
        tmp = adata.obs[[groupby, "dpt_pseudotime"]].copy()
        tmp[groupby] = tmp[groupby].astype(str)
        grouped = getattr(tmp.groupby(groupby)["dpt_pseudotime"], statistic)()
        tables.append(grouped.rename(name))
    return pd.concat(tables, axis=1)


def cluster_purity_table(
    adata: ad.AnnData,
    cluster_key: str = "leiden",
    label_key: str = "author_cell_type",
) -> pd.DataFrame:
    """Compute dominant-label purity for clusters."""

    ct = pd.crosstab(adata.obs[cluster_key].astype(str), adata.obs[label_key].astype(str))
    purity = ct.max(axis=1) / ct.sum(axis=1)
    return pd.DataFrame(
        {
            "cluster_size": ct.sum(axis=1),
            "dominant_label": ct.idxmax(axis=1),
            "purity": purity,
        }
    ).sort_values(["purity", "cluster_size"], ascending=[False, False])


def neighbor_indices_from_graph(adata: ad.AnnData) -> list[np.ndarray]:
    """Extract neighbor indices from `adata.obsp['connectivities']`."""

    graph = adata.obsp["connectivities"].tocsr()
    neighbors = []
    for idx in range(graph.shape[0]):
        start = graph.indptr[idx]
        end = graph.indptr[idx + 1]
        neigh = graph.indices[start:end]
        neigh = neigh[neigh != idx]
        neighbors.append(neigh)
    return neighbors


def average_neighbor_purity(adata: ad.AnnData, label_key: str) -> float:
    """Average graph-neighborhood purity for a given label."""

    labels = adata.obs[label_key].astype(str).to_numpy()
    purities = []
    for idx, neigh in enumerate(neighbor_indices_from_graph(adata)):
        if len(neigh) == 0:
            continue
        purities.append(np.mean(labels[neigh] == labels[idx]))
    return float(np.mean(purities)) if purities else float("nan")


def local_pseudotime_smoothness(adata: ad.AnnData, pseudotime_key: str = "dpt_pseudotime") -> float:
    """Average absolute pseudotime jump across graph neighbors."""

    pt = adata.obs[pseudotime_key].to_numpy(dtype=np.float32)
    diffs = []
    for idx, neigh in enumerate(neighbor_indices_from_graph(adata)):
        if len(neigh) == 0:
            continue
        diffs.append(np.mean(np.abs(pt[idx] - pt[neigh])))
    return float(np.mean(diffs)) if diffs else float("nan")


def ranked_correlation(a: np.ndarray, b: np.ndarray) -> float:
    """Approximate Spearman correlation via rank transform."""

    a_rank = pd.Series(a).rank(method="average").to_numpy(dtype=np.float32)
    b_rank = pd.Series(b).rank(method="average").to_numpy(dtype=np.float32)
    if np.std(a_rank) < 1e-8 or np.std(b_rank) < 1e-8:
        return float("nan")
    return float(np.corrcoef(a_rank, b_rank)[0, 1])


def comparison_metrics_table(
    adatas: Mapping[str, ad.AnnData],
    label_key: str = "author_cell_type",
    niche_key: str = "niche",
    truth_key: str = "latent_progression",
) -> pd.DataFrame:
    """Compute a compact set of comparison metrics across representations."""

    rows = []
    for name, adata in adatas.items():
        X = np.asarray(adata.X, dtype=np.float32)
        labels = adata.obs[label_key].astype(str).to_numpy()
        niches = adata.obs[niche_key].astype(str).to_numpy()
        pt = adata.obs["dpt_pseudotime"].to_numpy(dtype=np.float32)
        row = {
            "representation": name,
            "n_cells": int(adata.n_obs),
            "embedding_dim": int(X.shape[1]),
            "n_leiden_clusters": int(adata.obs["leiden"].astype(str).nunique()) if "leiden" in adata.obs else np.nan,
            "cell_type_silhouette": float(silhouette_score(X, labels)) if len(np.unique(labels)) > 1 else np.nan,
            "niche_silhouette": float(silhouette_score(X, niches)) if len(np.unique(niches)) > 1 else np.nan,
            "cell_type_neighbor_purity": average_neighbor_purity(adata, label_key),
            "niche_neighbor_purity": average_neighbor_purity(adata, niche_key),
            "pseudotime_local_smoothness": local_pseudotime_smoothness(adata),
        }
        if truth_key in adata.obs:
            truth = adata.obs[truth_key].to_numpy(dtype=np.float32)
            row["pseudotime_vs_truth_spearman"] = ranked_correlation(pt, truth)
        rows.append(row)
    return pd.DataFrame(rows)


def save_metrics_table(metrics_df: pd.DataFrame, output_path: Path | str) -> None:
    """Save metrics to CSV."""

    Path(output_path).parent.mkdir(parents=True, exist_ok=True)
    metrics_df.to_csv(output_path, index=False)


def compare_umaps(
    adatas: Mapping[str, ad.AnnData],
    color: str,
    figure_path: Optional[Path | str] = None,
    color_map: str = "viridis",
) -> plt.Figure:
    """Plot poster-friendly UMAP panels with shared legends or colorbars."""

    n = len(adatas)
    is_continuous = color == "dpt_pseudotime"
    fig_width = 6.2 * n + (1.6 if not is_continuous else 0.8)
    fig, axes = plt.subplots(1, n, figsize=(fig_width, 5.4), sharex=True, sharey=True)
    if n == 1:
        axes = [axes]

    palette = None if is_continuous else sync_category_palette(adatas, color)
    scatter_ref = None
    for ax, (name, adata) in zip(axes, adatas.items()):
        coords = np.asarray(adata.obsm["X_umap"], dtype=float)
        if is_continuous:
            scatter_ref = ax.scatter(
                coords[:, 0],
                coords[:, 1],
                c=adata.obs[color].to_numpy(dtype=float),
                cmap=color_map,
                s=8,
                linewidths=0,
                alpha=0.90,
                rasterized=True,
            )
        else:
            _plot_embedding_categorical(
                ax,
                coords,
                adata.obs[color].astype(str).to_numpy(),
                palette=palette,
                size=8,
            )
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.set_title(name, fontsize=17, weight="semibold", pad=10)
        ax.set_xlabel("")
        ax.set_ylabel("")
        ax.set_xticks([])
        ax.set_yticks([])

    if is_continuous and scatter_ref is not None:
        cbar = fig.colorbar(scatter_ref, ax=axes, fraction=0.035, pad=0.02)
        cbar.set_label("DPT pseudotime")
        fig.tight_layout(rect=[0, 0, 0.96, 1])
    elif palette is not None:
        handles = [
            Line2D(
                [0],
                [0],
                marker="o",
                linestyle="",
                color=palette[label],
                markerfacecolor=palette[label],
                label=format_group_label(label),
                markersize=8,
            )
            for label in palette
            if any(adata.obs[color].astype(str).eq(label).any() for adata in adatas.values())
        ]
        fig.legend(
            handles=handles,
            loc="center left",
            bbox_to_anchor=(0.98, 0.5),
            frameon=False,
            title=prettify_obs_key(color),
            borderaxespad=0.0,
            labelspacing=0.8,
            handletextpad=0.5,
        )
        fig.tight_layout(rect=[0, 0, 0.86, 1])

    if figure_path is not None:
        fig.savefig(figure_path, dpi=220, bbox_inches="tight")
    return fig


def compare_spatial_panels(
    adatas: Mapping[str, ad.AnnData],
    color: str,
    figure_path: Optional[Path | str] = None,
    color_map: str = "viridis",
) -> plt.Figure:
    """Plot poster-friendly spatial panels with shared legends or colorbars."""

    n = len(adatas)
    is_continuous = color == "dpt_pseudotime"
    fig_width = 6.4 * n + (1.6 if not is_continuous else 0.8)
    fig, axes = plt.subplots(1, n, figsize=(fig_width, 5.6))
    if n == 1:
        axes = [axes]

    palette = None if is_continuous else sync_category_palette(adatas, color)
    scatter_ref = None
    for ax, (name, adata) in zip(axes, adatas.items()):
        if "spatial" not in adata.obsm:
            ax.set_axis_off()
            ax.set_title(f"{name}\n(no spatial basis)")
            continue
        coords = np.asarray(adata.obsm["spatial"], dtype=float)
        if is_continuous:
            scatter_ref = ax.scatter(
                coords[:, 0],
                coords[:, 1],
                c=adata.obs[color].to_numpy(dtype=float),
                cmap=color_map,
                s=8,
                linewidths=0,
                alpha=0.90,
                rasterized=True,
            )
        else:
            _plot_embedding_categorical(
                ax,
                coords,
                adata.obs[color].astype(str).to_numpy(),
                palette=palette,
                size=8,
            )
        ax.invert_yaxis()
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.set_title(name, fontsize=17, weight="semibold", pad=10)
        ax.set_xlabel("")
        ax.set_ylabel("")
        ax.set_xticks([])
        ax.set_yticks([])

    if is_continuous and scatter_ref is not None:
        cbar = fig.colorbar(scatter_ref, ax=axes, fraction=0.035, pad=0.02)
        cbar.set_label("DPT pseudotime")
        fig.tight_layout(rect=[0, 0, 0.96, 1])
    elif palette is not None:
        handles = [
            Line2D(
                [0],
                [0],
                marker="o",
                linestyle="",
                color=palette[label],
                markerfacecolor=palette[label],
                label=format_group_label(label),
                markersize=8,
            )
            for label in palette
            if any(adata.obs[color].astype(str).eq(label).any() for adata in adatas.values())
        ]
        fig.legend(
            handles=handles,
            loc="center left",
            bbox_to_anchor=(0.98, 0.5),
            frameon=False,
            title=prettify_obs_key(color),
            borderaxespad=0.0,
            labelspacing=0.8,
            handletextpad=0.5,
        )
        fig.tight_layout(rect=[0, 0, 0.86, 1])

    if figure_path is not None:
        fig.savefig(figure_path, dpi=220, bbox_inches="tight")
    return fig


def plot_summary_heatmap(
    summary_df: pd.DataFrame,
    title: str,
    figure_path: Optional[Path | str] = None,
    cmap: str = "viridis",
) -> plt.Figure:
    """Plot a readable summary heatmap for poster-style figures."""

    display_df = summary_df.copy()
    display_df.index = [format_group_label(idx) for idx in display_df.index]
    display_df.columns = [
        "Neighborhood\nbaseline" if str(col) == "Neighborhood baseline" else str(col)
        for col in display_df.columns
    ]

    fig, ax = plt.subplots(
        figsize=(max(6.8, display_df.shape[1] * 2.6), max(4.2, display_df.shape[0] * 0.68))
    )
    sns.heatmap(
        display_df,
        ax=ax,
        cmap=cmap,
        vmin=0,
        vmax=1,
        annot=True,
        fmt=".2f",
        linewidths=1.2,
        linecolor="white",
        cbar_kws={"fraction": 0.05, "pad": 0.03, "label": "Median pseudotime"},
    )
    ax.set_title(title, fontsize=18, weight="semibold", pad=12)
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.tick_params(axis="x", rotation=18, labelsize=12)
    ax.tick_params(axis="y", rotation=0, labelsize=13)
    if figure_path is not None:
        fig.savefig(figure_path, dpi=220, bbox_inches="tight")
    return fig


def plot_group_median_bars(
    adatas: Mapping[str, ad.AnnData],
    groupby: str,
    figure_path: Optional[Path | str] = None,
) -> plt.Figure:
    """Plot median pseudotime by group for each representation."""

    fig, axes = plt.subplots(1, len(adatas), figsize=(5 * len(adatas), 4.5), sharey=True)
    if len(adatas) == 1:
        axes = [axes]

    for ax, (name, adata) in zip(axes, adatas.items()):
        summary = (
            adata.obs[[groupby, "dpt_pseudotime"]]
            .assign(**{groupby: adata.obs[groupby].astype(str)})
            .groupby(groupby)["dpt_pseudotime"]
            .median()
            .sort_values()
        )
        ax.bar(summary.index.astype(str), summary.to_numpy(), color="steelblue", alpha=0.85)
        ax.set_title(name)
        ax.set_xlabel(groupby)
        ax.tick_params(axis="x", rotation=45)
    axes[0].set_ylabel("Median pseudotime")
    fig.tight_layout()
    if figure_path is not None:
        fig.savefig(figure_path, dpi=220, bbox_inches="tight")
    return fig
