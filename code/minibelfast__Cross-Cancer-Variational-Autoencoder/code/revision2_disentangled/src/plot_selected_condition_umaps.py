"""Generate UMAPs from saved embeddings for four prespecified FC/organ conditions."""
import hashlib
import json
from pathlib import Path

import fitz
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
import pandas as pd
import scanpy as sc

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled")
OUT = BASE / "selected_condition_umaps"
CONDITIONS = [(4, 2.0, "a"), (3, 2.0, "b"), (3, 1.5, "c"), (4, 1.5, "d")]
METHODS = [
    ("Uncorrected", "original_figure2_baseline", "Uncorrected"),
    ("Harmony", "original_figure2_baseline", "Harmony"),
    ("BBKNN", "original_figure2_baseline", "BBKNN"),
    ("Original CC-VAE", "original_figure2_baseline", "original_ccvae"),
    ("Default scVI", "original_figure2_baseline", "scvi_default"),
    ("HD-CC-VAE", "original_figure2_ablation4", "full"),
    ("No adversarial", "original_figure2_ablation4", "no_adv"),
    ("No hierarchy", "original_figure2_ablation4", "no_hierarchy"),
    ("No residual", "original_figure2_ablation4", "no_residual"),
    ("No structure", "original_figure2_ablation4", "no_struct"),
    ("Seurat v5", "original_figure2_other_models", "seurat_v5"),
    ("scANVI", "original_figure2_other_models", "scANVI"),
    ("scPoli", "original_figure2_other_models", "scPoli"),
    ("scGPT", "original_figure2_foundation", "scgpt"),
    ("Geneformer", "original_figure2_foundation", "geneformer"),
]
COLOR_KEYS = ["leiden", "BroadType", "Detailed_Subtype", "State", "Organ", "Patient_Batch"]
CATEGORY_PALETTE = ["#1F77B4", "#FF7F0E", "#40A940", "#B40426"]
CATEGORY_ORDERS = [
    ["Liver", "Lung", "Kidney", "Bladder"],
    ["Macrophage", "T_cell", "Fibroblast", "Endothelial"],
    ["Patient_0", "Patient_1", "Patient_2"],
    ["Normal", "Resident", "Tumor"],
]


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def set_pdf_metadata(path, title):
    doc = fitz.open(path)
    metadata = doc.metadata
    metadata.update({"title": title, "author": "GPB-D-26-00334 authors",
                     "subject": "UMAP visualization of saved simulation embeddings; replicate 0",
                     "creator": "Scanpy and Matplotlib"})
    doc.set_metadata(metadata)
    doc.save(path.with_suffix(".tmp.pdf"))
    doc.close()
    path.with_suffix(".tmp.pdf").replace(path)


def colors(values):
    values = pd.Series(values).astype(str)
    unique = set(values.unique())
    categories = None
    for order in CATEGORY_ORDERS:
        if unique and unique.issubset(set(order)):
            categories = [category for category in order if category in unique]
            break
    if categories is None:
        categories = sorted(unique, key=lambda value: (0, int(value)) if value.isdigit() else (1, value))
    lookup = {category: CATEGORY_PALETTE[index % len(CATEGORY_PALETTE)]
              for index, category in enumerate(categories)}
    return values.map(lookup).to_numpy(), lookup


def scatter_panel(ax, coords, values, title, point_size=3, legend=True):
    mapped, lookup = colors(values)
    ax.scatter(coords[:, 0], coords[:, 1], c=mapped, s=point_size, linewidths=0, rasterized=True)
    ax.set_title(title, fontsize=8)
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel("UMAP1", fontsize=6); ax.set_ylabel("UMAP2", fontsize=6)
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_linewidth(.4)
    if legend:
        handles = [plt.Line2D([], [], marker="o", linestyle="", markersize=3,
                              markerfacecolor=color, markeredgecolor="none", label=label)
                   for label, color in lookup.items()]
        ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1.01, .5),
                  frameon=False, fontsize=5, borderaxespad=0, handletextpad=.2)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    manifest = {"design": "Replicate 0; fixed UMAP seed 0; n_neighbors=15; BBKNN uses its saved native-graph UMAP coordinates.",
                "palette": CATEGORY_PALETTE, "category_orders": CATEGORY_ORDERS,
                "palette_rule": "Use the four specified colours in order and cycle them for more than four categories.",
                "conditions": [], "methods": [x[0] for x in METHODS]}
    coordinate_frames = []
    for organs, fc, suffix in CONDITIONS:
        run = f"organs_{organs}_fc_{fc}_rep_0"
        input_path = BASE / "original_figure2_grid" / "data" / f"{run}.h5ad"
        source = sc.read_h5ad(input_path)
        condition_out = OUT / run
        condition_out.mkdir(exist_ok=True)
        condition_record = {"organs": organs, "fc": fc, "replicate": 0,
                            "input": str(input_path), "input_sha256": sha256(input_path), "models": []}
        summary_coords = {}
        for method_label, folder, variant in METHODS:
            embedding_path = BASE / folder / "runs" / run / variant / "biological_embedding.npy"
            embedding = np.load(embedding_path)
            if embedding.shape[0] != source.n_obs or not np.isfinite(embedding).all():
                raise ValueError(f"Invalid embedding: {embedding_path}")
            work = source.copy()
            coords_path = condition_out / f"{variant}_umap.npy"
            leiden_path = condition_out / f"{variant}_leiden.csv"
            if coords_path.exists() and leiden_path.exists():
                coords = np.load(coords_path)
                work.obsm["X_umap"] = coords
                saved_leiden = pd.read_csv(leiden_path, index_col=0)["leiden"].astype(str)
                work.obs["leiden"] = saved_leiden.reindex(work.obs_names).astype("category")
            elif variant == "BBKNN":
                if embedding.shape[1] != 2:
                    raise ValueError("Saved BBKNN output is not a two-dimensional native-graph UMAP")
                coords = embedding.copy()
                work.obsm["X_emb"] = coords
                sc.pp.neighbors(work, use_rep="X_emb", n_neighbors=15, random_state=0)
            else:
                work.obsm["X_emb"] = embedding
                sc.pp.neighbors(work, use_rep="X_emb", n_neighbors=15, random_state=0)
                sc.tl.umap(work, random_state=0)
                coords = np.asarray(work.obsm["X_umap"])
            if "leiden" not in work.obs:
                sc.tl.leiden(work, key_added="leiden", random_state=0)
            work.obsm["X_umap"] = coords
            np.save(condition_out / f"{variant}_umap.npy", coords)
            work.obs[["leiden"]].to_csv(condition_out / f"{variant}_leiden.csv")
            summary_coords[variant] = (method_label, coords, work.obs.copy())
            coordinate_frames.append(pd.DataFrame({
                "condition": run, "method": method_label, "cell": source.obs_names,
                "UMAP1": coords[:, 0], "UMAP2": coords[:, 1],
                "BroadType": source.obs["BroadType"].astype(str).values,
                "Detailed_Subtype": source.obs["Detailed_Subtype"].astype(str).values,
                "State": source.obs["State"].astype(str).values,
                "Organ": source.obs["Organ"].astype(str).values,
                "Patient_Batch": source.obs["Patient_Batch"].astype(str).values,
                "leiden": work.obs["leiden"].astype(str).values,
            }))
            fig, axes = plt.subplots(2, 3, figsize=(15, 8))
            for ax, key in zip(axes.ravel(), COLOR_KEYS):
                scatter_panel(ax, coords, work.obs[key], key.replace("_", " "), point_size=4)
            fig.suptitle(f"{method_label} | {organs} organs | FC {fc} | replicate 0", fontsize=13)
            fig.tight_layout(rect=[0, 0, 1, .96])
            for ext in ["png", "pdf"]:
                fig.savefig(condition_out / f"UMAP_{variant}_all_labels.{ext}",
                            dpi=220 if ext == "png" else None, bbox_inches="tight")
            plt.close(fig)
            set_pdf_metadata(condition_out / f"UMAP_{variant}_all_labels.pdf",
                             f"{method_label}: {organs} organs FC {fc}")
            condition_record["models"].append({"method": method_label, "variant": variant,
                                               "embedding": str(embedding_path),
                                               "embedding_sha256": sha256(embedding_path),
                                               "embedding_shape": list(embedding.shape)})
            print(f"UMAP {run} {method_label}", flush=True)

        # A readable three-page PDF and a single-page PNG summarize all methods.
        stem = OUT / f"FigureS8{suffix}_UMAP_{organs}Organs_FC{fc}"
        stem_pdf = Path(str(stem) + ".pdf")
        stem_png = Path(str(stem) + ".png")
        with PdfPages(stem_pdf) as pdf:
            for start in range(0, len(METHODS), 5):
                subset = METHODS[start:start + 5]
                fig, axes = plt.subplots(len(subset), 2, figsize=(10, 2.75 * len(subset)), squeeze=False)
                for row, (_, _, variant) in enumerate(subset):
                    method_label, coords, obs = summary_coords[variant]
                    for col, (key, title) in enumerate([("BroadType", "Broad cell type"),
                                                       ("Patient_Batch", "Patient batch")]):
                        scatter_panel(axes[row, col], coords, obs[key],
                                      f"{method_label} | {title}", point_size=5, legend=row == 0)
                fig.suptitle(f"{organs} organs, FC {fc}: saved-embedding UMAPs (replicate 0)", fontsize=12)
                fig.tight_layout(rect=[0, 0, 1, .98])
                pdf.savefig(fig, bbox_inches="tight")
                plt.close(fig)
        set_pdf_metadata(stem_pdf, f"Figure S8{suffix}: {organs} organs FC {fc} UMAPs")
        fig, axes = plt.subplots(len(METHODS), 2, figsize=(10, 41))
        for row, (_, _, variant) in enumerate(METHODS):
            method_label, coords, obs = summary_coords[variant]
            for col, (key, title) in enumerate([("BroadType", "Broad cell type"),
                                               ("Patient_Batch", "Patient batch")]):
                scatter_panel(axes[row, col], coords, obs[key], f"{method_label} | {title}",
                              point_size=2, legend=row == 0)
        fig.suptitle(f"{organs} organs, FC {fc}: saved-embedding UMAPs (replicate 0)", fontsize=14)
        fig.tight_layout(rect=[0, 0, 1, .995])
        fig.savefig(stem_png, dpi=180, bbox_inches="tight")
        plt.close(fig)
        manifest["conditions"].append(condition_record)
    pd.concat(coordinate_frames, ignore_index=True).to_csv(OUT / "umap_coordinates.csv.gz", index=False)
    (OUT / "umap_manifest.json").write_text(json.dumps(manifest, indent=2))
    print(f"WROTE {len(coordinate_frames)} condition-method UMAP outputs", flush=True)


if __name__ == "__main__":
    main()
