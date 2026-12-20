#!/usr/bin/env python3

import argparse
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.manifold import TSNE


def sanitize_categories(series, top_n=10, missing_label="missing"):
    values = series.astype("string").fillna(missing_label)
    counts = values.value_counts()
    if counts.shape[0] <= top_n:
        return values.astype(str)
    keep = set(counts.head(top_n).index.tolist())
    return values.apply(lambda x: str(x) if x in keep else "other").astype(str)


def make_categorical_scatter(ax, df, x, y, color_by, title, s=18):
    categories = pd.Series(df[color_by]).astype(str)
    unique_categories = categories.unique().tolist()
    palette = sns.color_palette("tab20", n_colors=max(len(unique_categories), 3))
    color_map = {cat: palette[i % len(palette)] for i, cat in enumerate(unique_categories)}

    for cat in unique_categories:
        mask = categories == cat
        ax.scatter(
            df.loc[mask, x],
            df.loc[mask, y],
            s=s,
            alpha=0.8,
            c=[color_map[cat]],
            linewidths=0,
            label=cat,
        )

    ax.set_title(title)
    ax.set_xlabel(x)
    ax.set_ylabel(y)
    ax.legend(
        title=color_by,
        bbox_to_anchor=(1.02, 1),
        loc="upper left",
        frameon=False,
        markerscale=1.3,
    )


def make_continuous_scatter(ax, df, x, y, color_by, title, s=18):
    values = pd.to_numeric(df[color_by], errors="coerce")
    scatter = ax.scatter(
        df[x],
        df[y],
        c=values,
        cmap="viridis",
        s=s,
        alpha=0.85,
        linewidths=0,
    )
    ax.set_title(title)
    ax.set_xlabel(x)
    ax.set_ylabel(y)
    plt.colorbar(scatter, ax=ax, fraction=0.046, pad=0.04, label=color_by)


def save_figure(fig, output_path):
    fig.tight_layout()
    fig.savefig(output_path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True, help="Input .h5ad with X_nicheformer in obsm")
    parser.add_argument("--embedding-key", default="X_nicheformer", help="Embedding key in adata.obsm")
    parser.add_argument("--output-dir", default="figures/nicheformer", help="Directory for output figures")
    parser.add_argument("--output-h5ad", default=None, help="Optional output .h5ad with derived coordinates")
    parser.add_argument("--kmeans-k", type=int, default=6, help="Number of k-means clusters on the embedding")
    parser.add_argument("--top-cell-types", type=int, default=10, help="How many cell types to show before grouping others")
    args = parser.parse_args()

    sns.set_theme(style="white", context="talk")

    input_path = Path(args.input)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    adata = ad.read_h5ad(input_path)
    if args.embedding_key not in adata.obsm:
        raise KeyError(f"{args.embedding_key} not found in adata.obsm")

    embedding = np.asarray(adata.obsm[args.embedding_key])

    print(f"[info] loaded {input_path.name} with embedding shape {embedding.shape}")

    pca = PCA(n_components=2, random_state=42)
    coords_pca = pca.fit_transform(embedding)

    tsne = TSNE(
        n_components=2,
        perplexity=min(30, max(5, embedding.shape[0] // 20)),
        init="pca",
        learning_rate="auto",
        random_state=42,
    )
    coords_tsne = tsne.fit_transform(embedding)

    clusters = KMeans(n_clusters=args.kmeans_k, random_state=42, n_init=20).fit_predict(embedding)

    adata.obsm[f"{args.embedding_key}_pca2"] = coords_pca
    adata.obsm[f"{args.embedding_key}_tsne2"] = coords_tsne
    adata.obs["nicheformer_kmeans"] = pd.Categorical([f"cluster_{c}" for c in clusters])

    plot_df = pd.DataFrame(
        {
            "pca_1": coords_pca[:, 0],
            "pca_2": coords_pca[:, 1],
            "tsne_1": coords_tsne[:, 0],
            "tsne_2": coords_tsne[:, 1],
            "x": pd.to_numeric(adata.obs.get("x"), errors="coerce"),
            "y": pd.to_numeric(adata.obs.get("y"), errors="coerce"),
            "niche": sanitize_categories(adata.obs.get("niche", pd.Series(index=adata.obs_names, dtype="object"))),
            "author_cell_type": sanitize_categories(
                adata.obs.get("author_cell_type", pd.Series(index=adata.obs_names, dtype="object")),
                top_n=args.top_cell_types,
            ),
            "nicheformer_kmeans": adata.obs["nicheformer_kmeans"].astype(str),
        },
        index=adata.obs_names,
    )

    for marker in ["Mean.PanCK", "Mean.CD45", "Mean.CD3", "Mean.DAPI"]:
        if marker in adata.obs.columns:
            plot_df[marker] = pd.to_numeric(adata.obs[marker], errors="coerce")

    fig, ax = plt.subplots(figsize=(10, 8))
    make_categorical_scatter(ax, plot_df, "tsne_1", "tsne_2", "niche", "Nicheformer t-SNE colored by niche")
    save_figure(fig, output_dir / "nicheformer_tsne_by_niche.png")

    fig, ax = plt.subplots(figsize=(10, 8))
    make_categorical_scatter(
        ax,
        plot_df,
        "tsne_1",
        "tsne_2",
        "author_cell_type",
        "Nicheformer t-SNE colored by author cell type",
    )
    save_figure(fig, output_dir / "nicheformer_tsne_by_cell_type.png")

    fig, ax = plt.subplots(figsize=(10, 8))
    make_categorical_scatter(
        ax,
        plot_df,
        "tsne_1",
        "tsne_2",
        "nicheformer_kmeans",
        "Nicheformer t-SNE colored by embedding cluster",
    )
    save_figure(fig, output_dir / "nicheformer_tsne_by_cluster.png")

    fig, ax = plt.subplots(figsize=(10, 8))
    make_categorical_scatter(ax, plot_df, "pca_1", "pca_2", "niche", "Nicheformer PCA colored by niche")
    save_figure(fig, output_dir / "nicheformer_pca_by_niche.png")

    if plot_df["x"].notna().any() and plot_df["y"].notna().any():
        fig, ax = plt.subplots(figsize=(10, 6))
        make_categorical_scatter(ax, plot_df, "x", "y", "niche", "Spatial layout colored by niche", s=22)
        ax.invert_yaxis()
        save_figure(fig, output_dir / "spatial_by_niche.png")

        fig, ax = plt.subplots(figsize=(10, 6))
        make_categorical_scatter(
            ax,
            plot_df,
            "x",
            "y",
            "nicheformer_kmeans",
            "Spatial layout colored by Nicheformer cluster",
            s=22,
        )
        ax.invert_yaxis()
        save_figure(fig, output_dir / "spatial_by_nicheformer_cluster.png")

    for marker in ["Mean.PanCK", "Mean.CD45"]:
        if marker in plot_df.columns:
            fig, ax = plt.subplots(figsize=(10, 8))
            make_continuous_scatter(
                ax,
                plot_df,
                "tsne_1",
                "tsne_2",
                marker,
                f"Nicheformer t-SNE colored by {marker}",
            )
            save_figure(fig, output_dir / f"nicheformer_tsne_{marker.replace('.', '_')}.png")

    summary = (
        plot_df.groupby("nicheformer_kmeans")[["niche", "author_cell_type"]]
        .agg(lambda s: s.value_counts().index[0] if s.notna().any() else "missing")
        .rename(columns={"niche": "dominant_niche", "author_cell_type": "dominant_cell_type"})
    )
    summary["cluster_size"] = plot_df["nicheformer_kmeans"].value_counts().sort_index()
    summary.to_csv(output_dir / "nicheformer_cluster_summary.csv")

    out_h5ad = Path(args.output_h5ad) if args.output_h5ad else input_path.with_name(
        input_path.stem + "_viz.h5ad"
    )
    adata.write_h5ad(out_h5ad)

    print(f"[done] wrote figures to {output_dir}")
    print(f"[done] wrote annotated h5ad to {out_h5ad}")
    print(f"[done] wrote cluster summary to {output_dir / 'nicheformer_cluster_summary.csv'}")


if __name__ == "__main__":
    main()
