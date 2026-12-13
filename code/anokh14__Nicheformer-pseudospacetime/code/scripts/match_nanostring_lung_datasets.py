#!/usr/bin/env python3
"""
Match the NanoString lung AnnData metadata, Nicheformer output, and website CSV.

This script follows the repo's existing comparison workflow style:
- use the lung `.h5ad` as the metadata / embedding anchor
- use the website CSV coordinates as the spatial reference frame
- write QC summaries plus ready-to-plot matched tables
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import h5py
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


MARKER_COLUMNS = ["Mean.CD3", "Mean.CD45", "Mean.PanCK", "Mean.DAPI"]
RAW_METADATA_COLUMNS = ["cell_ID", "image_id", "x", "y", "author_cell_type", "niche", *MARKER_COLUMNS]


def ensure_dir(path: Path | str) -> Path:
    out = Path(path)
    out.mkdir(parents=True, exist_ok=True)
    return out


def decode_array(values: np.ndarray) -> np.ndarray:
    if values.dtype.kind in {"S", "O"}:
        return np.array(
            [x.decode("utf-8") if isinstance(x, (bytes, np.bytes_)) else str(x) for x in values],
            dtype=object,
        )
    return values


def read_obs_column(obs_group: h5py.Group, key: str) -> np.ndarray:
    obj = obs_group[key]
    if isinstance(obj, h5py.Dataset):
        return decode_array(obj[:])

    categories = decode_array(obj["categories"][:])
    codes = obj["codes"][:]
    out = np.empty(codes.shape[0], dtype=object)
    valid = codes >= 0
    out[~valid] = None
    if valid.any():
        out[valid] = categories[codes[valid]]
    return out


def load_raw_metadata(path: Path) -> pd.DataFrame:
    with h5py.File(path, "r") as handle:
        obs = handle["obs"]
        data = {"obs_index": decode_array(obs["_index"][:])}
        for key in RAW_METADATA_COLUMNS:
            data[key] = read_obs_column(obs, key)
    df = pd.DataFrame(data)
    df["raw_row_id"] = np.arange(df.shape[0], dtype=np.int64)
    df["obs_index"] = df["obs_index"].astype(str)
    df["author_cell_type"] = pd.Series(df["author_cell_type"], dtype="string")
    df["niche"] = pd.Series(df["niche"], dtype="string")
    return df


def load_embedding_preview(path: Path) -> tuple[pd.DataFrame, dict[str, bool | int]]:
    with h5py.File(path, "r") as handle:
        obs = handle["obs"]
        embedding = handle["obsm"]["X_nicheformer"]
        df = pd.DataFrame(
            {
                "obs_index": decode_array(obs["_index"][:]).astype(str),
                "embedding_x": embedding[:, 0],
                "embedding_y": embedding[:, 1],
                "embedding_x_h5ad": obs["x"][:],
                "embedding_y_h5ad": obs["y"][:],
            }
        )
        summary = {
            "n_obs": int(df.shape[0]),
            "embedding_dim": int(embedding.shape[1]),
        }
    return df, summary


def load_website_csv(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, usecols=["x", "y", "region_imaged", "cell_type"])
    df = df.rename(columns={"x": "x_csv", "y": "y_csv", "cell_type": "website_cell_type"})
    df["csv_row_id"] = np.arange(df.shape[0], dtype=np.int64)
    df["region_imaged"] = df["region_imaged"].astype(str)
    df["website_cell_type"] = df["website_cell_type"].astype("string")
    return df


def derive_region_map(raw_df: pd.DataFrame, csv_df: pd.DataFrame) -> dict[int, str]:
    raw_counts = raw_df.groupby("image_id").size().sort_index()
    csv_counts = csv_df.groupby("region_imaged").size().sort_index()
    if raw_counts.duplicated().any():
        raise ValueError("Raw image_id counts are not unique; cannot derive region map by count.")
    if csv_counts.duplicated().any():
        raise ValueError("CSV region counts are not unique; cannot derive region map by count.")

    mapping: dict[int, str] = {}
    for image_id, count in raw_counts.items():
        matches = csv_counts[csv_counts == count].index.tolist()
        if len(matches) != 1:
            raise ValueError(f"Expected exactly one CSV region with count {count}, found {matches}")
        mapping[int(image_id)] = str(matches[0])
    return mapping


def estimate_shared_scale(raw_df: pd.DataFrame, csv_df: pd.DataFrame, region_map: dict[int, str]) -> tuple[float, pd.DataFrame]:
    rows: list[dict[str, float | int | str]] = []
    for image_id, region in region_map.items():
        raw_sub = raw_df.loc[raw_df["image_id"] == image_id]
        csv_sub = csv_df.loc[csv_df["region_imaged"] == region]

        qx_raw = np.quantile(raw_sub["x"].to_numpy(dtype=float), [0.01, 0.99])
        qx_csv = np.quantile(csv_sub["x_csv"].to_numpy(dtype=float), [0.01, 0.99])
        qy_raw = np.quantile(raw_sub["y"].to_numpy(dtype=float), [0.01, 0.99])
        qy_csv = np.quantile(csv_sub["y_csv"].to_numpy(dtype=float), [0.01, 0.99])

        scale_x = float((qx_csv[1] - qx_csv[0]) / (qx_raw[1] - qx_raw[0]))
        scale_y = float((qy_csv[1] - qy_csv[0]) / (qy_raw[1] - qy_raw[0]))
        rows.append(
            {
                "image_id": int(image_id),
                "region_imaged": region,
                "n_cells": int(raw_sub.shape[0]),
                "scale_x_estimate": scale_x,
                "scale_y_estimate": scale_y,
            }
        )

    summary = pd.DataFrame(rows).sort_values("image_id").reset_index(drop=True)
    scale = round(
        float(np.median(np.concatenate([summary["scale_x_estimate"], summary["scale_y_estimate"]]))),
        8,
    )
    summary["shared_scale_used"] = scale
    return scale, summary


def make_coordinate_keys(values: np.ndarray) -> np.ndarray:
    return np.rint(values * 100000.0).astype(np.int64)


def build_crosswalk(
    raw_df: pd.DataFrame,
    csv_df: pd.DataFrame,
    region_map: dict[int, str],
    scale: float,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    matched_parts: list[pd.DataFrame] = []
    qc_rows: list[dict[str, float | int | str | bool]] = []

    for image_id, region in region_map.items():
        raw_sub = raw_df.loc[raw_df["image_id"] == image_id].copy()
        csv_sub = csv_df.loc[csv_df["region_imaged"] == region].copy()

        x_offset = round(float(csv_sub["x_csv"].median() - scale * raw_sub["x"].median()), 5)
        y_offset = round(float(csv_sub["y_csv"].median() - scale * raw_sub["y"].median()), 5)

        raw_sub["region_imaged"] = region
        raw_sub["x_csv_from_h5ad"] = scale * raw_sub["x"].to_numpy(dtype=float) + x_offset
        raw_sub["y_csv_from_h5ad"] = scale * raw_sub["y"].to_numpy(dtype=float) + y_offset
        raw_sub["x_key"] = make_coordinate_keys(raw_sub["x_csv_from_h5ad"].to_numpy(dtype=float))
        raw_sub["y_key"] = make_coordinate_keys(raw_sub["y_csv_from_h5ad"].to_numpy(dtype=float))
        raw_sub["pair_occurrence"] = raw_sub.groupby(["x_key", "y_key"]).cumcount()

        csv_sub["x_key"] = make_coordinate_keys(csv_sub["x_csv"].to_numpy(dtype=float))
        csv_sub["y_key"] = make_coordinate_keys(csv_sub["y_csv"].to_numpy(dtype=float))
        csv_sub["pair_occurrence"] = csv_sub.groupby(["x_key", "y_key"]).cumcount()

        merged = raw_sub.merge(
            csv_sub[
                [
                    "csv_row_id",
                    "region_imaged",
                    "website_cell_type",
                    "x_csv",
                    "y_csv",
                    "x_key",
                    "y_key",
                    "pair_occurrence",
                ]
            ],
            on=["region_imaged", "x_key", "y_key", "pair_occurrence"],
            how="left",
            validate="one_to_one",
        )

        merged["match_distance"] = np.sqrt(
            (merged["x_csv_from_h5ad"] - merged["x_csv"]) ** 2 + (merged["y_csv_from_h5ad"] - merged["y_csv"]) ** 2
        )
        matched_parts.append(merged)

        raw_pair_counts = (
            raw_sub.groupby(["x_key", "y_key"], sort=False).size().rename("n_raw").reset_index()
        )
        csv_pair_counts = (
            csv_sub.groupby(["x_key", "y_key"], sort=False).size().rename("n_csv").reset_index()
        )
        pair_compare = raw_pair_counts.merge(csv_pair_counts, on=["x_key", "y_key"], how="outer").fillna(0)

        qc_rows.append(
            {
                "image_id": int(image_id),
                "region_imaged": region,
                "n_raw_cells": int(raw_sub.shape[0]),
                "n_csv_cells": int(csv_sub.shape[0]),
                "x_offset": x_offset,
                "y_offset": y_offset,
                "n_unique_raw_pairs": int(raw_pair_counts.shape[0]),
                "n_unique_csv_pairs": int(csv_pair_counts.shape[0]),
                "max_pair_count_delta": int((pair_compare["n_raw"] - pair_compare["n_csv"]).abs().max()),
                "unmatched_rows_after_join": int(merged["csv_row_id"].isna().sum()),
                "duplicate_coordinate_pairs": int(raw_sub.duplicated(["x_key", "y_key"]).sum()),
                "max_match_distance": float(merged["match_distance"].max()),
                "exact_pair_multiset_match": bool((pair_compare["n_raw"] == pair_compare["n_csv"]).all()),
            }
        )

    crosswalk = pd.concat(matched_parts, ignore_index=True).sort_values("raw_row_id").reset_index(drop=True)
    qc_df = pd.DataFrame(qc_rows).sort_values("image_id").reset_index(drop=True)
    return crosswalk, qc_df


def collapse_categories(series: pd.Series, top_n: int, missing_label: str = "missing") -> pd.Series:
    values = series.astype("string").fillna(missing_label)
    counts = values.value_counts()
    if counts.shape[0] <= top_n:
        return values.astype(str)
    keep = set(counts.head(top_n).index.tolist())
    return values.apply(lambda value: str(value) if value in keep else "other").astype(str)


def palette_for(categories: list[str]) -> dict[str, tuple[float, float, float]]:
    cmap = plt.colormaps.get_cmap("tab20")
    n_colors = max(len(categories), 3)
    return {cat: cmap(i / max(n_colors - 1, 1)) for i, cat in enumerate(categories)}


def scatter_panel_figure(
    df: pd.DataFrame,
    color_by: str,
    output_path: Path,
    title: str,
    top_n: int = 14,
    point_size: float = 1.0,
) -> None:
    plot_df = df.copy()
    plot_df[color_by] = collapse_categories(plot_df[color_by], top_n=top_n)

    region_order = (
        plot_df[["image_id", "region_imaged"]].drop_duplicates().sort_values("image_id")["region_imaged"].tolist()
    )
    categories = sorted(plot_df[color_by].astype(str).unique().tolist())
    color_map = palette_for(categories)

    fig, axes = plt.subplots(2, 4, figsize=(20, 10), sharex=False, sharey=False)
    axes = axes.flatten()

    for ax, region in zip(axes, region_order):
        sub = plot_df.loc[plot_df["region_imaged"] == region]
        colors = [color_map[value] for value in sub[color_by].astype(str)]
        ax.scatter(
            sub["x_csv"],
            sub["y_csv"],
            c=colors,
            s=point_size,
            linewidths=0,
            alpha=0.75,
            rasterized=True,
        )
        ax.set_title(region.replace("2022_Nanostring_website_04_", ""), fontsize=10)
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])

    for ax in axes[len(region_order) :]:
        ax.axis("off")

    handles = [
        Line2D([0], [0], marker="o", linestyle="", markersize=6, markerfacecolor=color_map[cat], color=color_map[cat], label=cat)
        for cat in categories
    ]
    fig.suptitle(title, fontsize=16)
    fig.legend(handles=handles, loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False, title=color_by)
    fig.tight_layout(rect=[0, 0, 0.86, 0.96])
    fig.savefig(output_path, dpi=250, bbox_inches="tight")
    plt.close(fig)


def heatmap_figure(
    table: pd.DataFrame,
    output_path: Path,
    title: str,
    xlabel: str,
    ylabel: str,
    cmap: str = "magma",
) -> None:
    fig, ax = plt.subplots(figsize=(12, 10))
    image = ax.imshow(table.to_numpy(dtype=float), aspect="auto", cmap=cmap)
    ax.set_xticks(np.arange(table.shape[1]))
    ax.set_xticklabels(table.columns.tolist(), rotation=45, ha="right")
    ax.set_yticks(np.arange(table.shape[0]))
    ax.set_yticklabels(table.index.tolist())
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    fig.colorbar(image, ax=ax, fraction=0.046, pad=0.04)
    fig.tight_layout()
    fig.savefig(output_path, dpi=250, bbox_inches="tight")
    plt.close(fig)


def marker_heatmap(df: pd.DataFrame, output_path: Path) -> None:
    summary = df.groupby("website_cell_type")[MARKER_COLUMNS].median().astype(float)
    transformed = np.log1p(summary)
    z = (transformed - transformed.mean(axis=0)) / transformed.std(axis=0).replace(0, 1)
    z = z.sort_index()
    heatmap_figure(
        z,
        output_path=output_path,
        title="Matched h5ad marker signal by website cell type",
        xlabel="h5ad marker",
        ylabel="website cell type",
        cmap="coolwarm",
    )


def cell_type_heatmap(df: pd.DataFrame, output_path: Path) -> None:
    table = pd.crosstab(df["website_cell_type"], df["author_cell_type"], normalize="index")
    heatmap_figure(
        table,
        output_path=output_path,
        title="Website cell type vs h5ad author cell type",
        xlabel="h5ad author cell type",
        ylabel="website cell type",
        cmap="viridis",
    )


def embedding_sample_figure(df: pd.DataFrame, output_path: Path, sample_size: int, seed: int) -> None:
    if sample_size < df.shape[0]:
        sample_df = df.sample(n=sample_size, random_state=seed).copy()
    else:
        sample_df = df.copy()

    sample_df["plot_niche"] = collapse_categories(sample_df["niche"], top_n=10)
    sample_df["plot_website_cell_type"] = collapse_categories(sample_df["website_cell_type"], top_n=14)

    categories_left = sorted(sample_df["plot_niche"].astype(str).unique().tolist())
    categories_right = sorted(sample_df["plot_website_cell_type"].astype(str).unique().tolist())
    left_colors = palette_for(categories_left)
    right_colors = palette_for(categories_right)

    fig, axes = plt.subplots(1, 2, figsize=(18, 8))

    axes[0].scatter(
        sample_df["embedding_x"],
        sample_df["embedding_y"],
        c=[left_colors[value] for value in sample_df["plot_niche"].astype(str)],
        s=3,
        linewidths=0,
        alpha=0.7,
        rasterized=True,
    )
    axes[0].set_title("Nicheformer embedding dims 1/2 colored by h5ad niche")
    axes[0].set_xlabel("embedding dim 1")
    axes[0].set_ylabel("embedding dim 2")

    axes[1].scatter(
        sample_df["embedding_x"],
        sample_df["embedding_y"],
        c=[right_colors[value] for value in sample_df["plot_website_cell_type"].astype(str)],
        s=3,
        linewidths=0,
        alpha=0.7,
        rasterized=True,
    )
    axes[1].set_title("Nicheformer embedding dims 1/2 colored by matched website cell type")
    axes[1].set_xlabel("embedding dim 1")
    axes[1].set_ylabel("embedding dim 2")

    left_handles = [
        Line2D([0], [0], marker="o", linestyle="", markersize=6, markerfacecolor=left_colors[cat], color=left_colors[cat], label=cat)
        for cat in categories_left
    ]
    right_handles = [
        Line2D([0], [0], marker="o", linestyle="", markersize=6, markerfacecolor=right_colors[cat], color=right_colors[cat], label=cat)
        for cat in categories_right
    ]
    axes[0].legend(handles=left_handles, bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False, title="niche")
    axes[1].legend(
        handles=right_handles,
        bbox_to_anchor=(1.02, 1),
        loc="upper left",
        frameon=False,
        title="website cell type",
    )
    fig.tight_layout()
    fig.savefig(output_path, dpi=250, bbox_inches="tight")
    plt.close(fig)


def write_summary_json(path: Path, summary: dict[str, object]) -> None:
    with path.open("w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2, sort_keys=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--raw-h5ad", default="data/raw/nanostring_lung_annotated.h5ad")
    parser.add_argument("--embedding-h5ad", default="data/processed/nicheformer/nanostring_lung_annotated_nicheformer.h5ad")
    parser.add_argument("--website-csv", default="data/raw/2022_Nanostring_website_04_reformat.csv")
    parser.add_argument("--output-dir", default="data/processed/nanostring_lung_matching")
    parser.add_argument("--figure-dir", default="figures/nanostring_lung_matching")
    parser.add_argument("--embedding-sample-size", type=int, default=80000)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    output_dir = ensure_dir(args.output_dir)
    figure_dir = ensure_dir(args.figure_dir)

    raw_path = Path(args.raw_h5ad)
    embedding_path = Path(args.embedding_h5ad)
    csv_path = Path(args.website_csv)

    print(f"[info] loading raw metadata from {raw_path}")
    raw_df = load_raw_metadata(raw_path)

    print(f"[info] loading embedding preview from {embedding_path}")
    embedding_df, embedding_summary = load_embedding_preview(embedding_path)

    print(f"[info] loading website CSV from {csv_path}")
    csv_df = load_website_csv(csv_path)

    embedding_alignment_summary = {
        **embedding_summary,
        "obs_index_equal": bool(np.array_equal(raw_df["obs_index"].to_numpy(), embedding_df["obs_index"].to_numpy())),
        "x_equal": bool(np.allclose(raw_df["x"].to_numpy(dtype=float), embedding_df["embedding_x_h5ad"].to_numpy(dtype=float))),
        "y_equal": bool(np.allclose(raw_df["y"].to_numpy(dtype=float), embedding_df["embedding_y_h5ad"].to_numpy(dtype=float))),
    }
    if not all(
        [
            embedding_alignment_summary["obs_index_equal"],
            embedding_alignment_summary["x_equal"],
            embedding_alignment_summary["y_equal"],
        ]
    ):
        raise ValueError("Raw and embedding h5ad files are not aligned.")

    region_map = derive_region_map(raw_df, csv_df)
    scale, scale_summary = estimate_shared_scale(raw_df, csv_df, region_map)

    print(f"[info] derived shared spatial scale = {scale}")
    crosswalk, qc_df = build_crosswalk(raw_df, csv_df, region_map, scale)
    if crosswalk["csv_row_id"].isna().any():
        raise ValueError("Crosswalk contains unmatched rows.")

    crosswalk = crosswalk.merge(
        embedding_df[["obs_index", "embedding_x", "embedding_y"]],
        on="obs_index",
        how="left",
        validate="one_to_one",
    )
    if crosswalk[["embedding_x", "embedding_y"]].isna().any().any():
        raise ValueError("Embedding preview columns failed to join onto the crosswalk.")

    crosswalk = crosswalk.rename(columns={"x": "x_h5ad", "y": "y_h5ad"})
    ordered_columns = [
        "raw_row_id",
        "obs_index",
        "cell_ID",
        "image_id",
        "region_imaged",
        "csv_row_id",
        "x_h5ad",
        "y_h5ad",
        "x_csv_from_h5ad",
        "y_csv_from_h5ad",
        "x_csv",
        "y_csv",
        "match_distance",
        "author_cell_type",
        "website_cell_type",
        "niche",
        *MARKER_COLUMNS,
        "embedding_x",
        "embedding_y",
    ]
    crosswalk = crosswalk[ordered_columns].sort_values("raw_row_id").reset_index(drop=True)

    crosswalk_path = output_dir / "nanostring_lung_h5ad_embedding_website_crosswalk.csv.gz"
    scale_summary_path = output_dir / "region_scale_summary.csv"
    qc_path = output_dir / "region_matching_qc.csv"
    summary_json_path = output_dir / "matching_summary.json"

    print(f"[info] writing crosswalk to {crosswalk_path}")
    crosswalk.to_csv(crosswalk_path, index=False, compression="gzip")
    scale_summary.to_csv(scale_summary_path, index=False)
    qc_df.to_csv(qc_path, index=False)

    summary_payload = {
        "raw_h5ad": str(raw_path),
        "embedding_h5ad": str(embedding_path),
        "website_csv": str(csv_path),
        "n_cells": int(crosswalk.shape[0]),
        "n_regions": int(len(region_map)),
        "region_map": {str(key): value for key, value in region_map.items()},
        "shared_scale": scale,
        "embedding_alignment_summary": embedding_alignment_summary,
        "all_regions_exact_pair_multiset_match": bool(qc_df["exact_pair_multiset_match"].all()),
        "max_match_distance": float(qc_df["max_match_distance"].max()),
    }
    write_summary_json(summary_json_path, summary_payload)

    print("[info] generating figures")
    scatter_panel_figure(
        crosswalk,
        color_by="author_cell_type",
        output_path=figure_dir / "spatial_by_h5ad_author_cell_type.png",
        title="Website spatial coordinates colored by h5ad author cell type",
        top_n=16,
        point_size=1.0,
    )
    scatter_panel_figure(
        crosswalk,
        color_by="niche",
        output_path=figure_dir / "spatial_by_h5ad_niche.png",
        title="Website spatial coordinates colored by h5ad niche",
        top_n=12,
        point_size=1.0,
    )
    scatter_panel_figure(
        crosswalk,
        color_by="website_cell_type",
        output_path=figure_dir / "spatial_by_website_cell_type.png",
        title="Website spatial coordinates colored by website cell type",
        top_n=16,
        point_size=1.0,
    )
    cell_type_heatmap(crosswalk, output_path=figure_dir / "website_vs_h5ad_cell_type_heatmap.png")
    marker_heatmap(crosswalk, output_path=figure_dir / "h5ad_marker_by_website_cell_type_heatmap.png")
    embedding_sample_figure(
        crosswalk,
        output_path=figure_dir / "nicheformer_embedding_dims12_sample.png",
        sample_size=args.embedding_sample_size,
        seed=args.seed,
    )

    print(f"[done] wrote crosswalk: {crosswalk_path}")
    print(f"[done] wrote QC summary: {qc_path}")
    print(f"[done] wrote figures to: {figure_dir}")


if __name__ == "__main__":
    main()
