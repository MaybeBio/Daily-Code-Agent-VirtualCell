"""Plot target-specific Leiden domains in tissue coordinates for all 18 spatial models."""
import hashlib
import json
from pathlib import Path

import anndata as ad
import fitz
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import to_hex, to_rgb
import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score

import sys
BASE = Path("/mnt/data3/STrnaseq/script/SCbatch")
SRC = BASE / "revision2_disentangled" / "src"
OLD = BASE / "revision1_final" / "scripts"
sys.path.insert(0, str(SRC)); sys.path.insert(0, str(OLD))
from rigorous_common import leiden_labels
from evaluate_spatial import spatial_coherence
from run_spatial_all_models import METHODS
from summarize_spatial_all_models import LABELS

INPUT = BASE / "revision1_final" / "spatial" / "spatial_adata.h5ad"
ROOT = BASE / "revision2_disentangled" / "spatial" / "all_models_transductive"
OUT = BASE / "revision2_disentangled" / "spatial" / "domain_maps"
SLIDES = ["INT21", "INT23", "NCBI600", "NCBI601", "NCBI642", "NCBI643", "TENX39", "TENX53"]
REFERENCE_ORDER = ["Tumor_Epithelial", "Immune", "Fibroblast_Stroma", "Endothelial"]
REFERENCE_COLOURS = dict(zip(REFERENCE_ORDER, ["#1F77B4", "#FF7F0E", "#40A940", "#B40426"]))


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def cluster_colours(n):
    if n <= 20:
        return plt.get_cmap("tab20")(np.arange(n))
    return plt.get_cmap("turbo")(np.linspace(0, 1, n, endpoint=False))


def scatter_panel(ax, coords, categories, title, reference=False):
    categories = pd.Series(categories).astype(str)
    if reference:
        levels = [x for x in REFERENCE_ORDER if x in set(categories)]
        lookup = REFERENCE_COLOURS
    else:
        levels = sorted(categories.unique(), key=lambda x: int(x) if x.isdigit() else x)
        lookup = dict(zip(levels, cluster_colours(len(levels))))
    colours = categories.map(lookup).to_numpy()
    ax.scatter(coords[:, 0], coords[:, 1], c=colours, s=2.2, linewidths=0, rasterized=True)
    ax.set_title(title, fontsize=7)
    ax.set_aspect("equal"); ax.invert_yaxis(); ax.set_xticks([]); ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_linewidth(.3)


def plot_color_key(slide, cancer, frame):
    methods = ["Reference"] + METHODS
    fig, axes = plt.subplots(len(methods), 1, figsize=(16, 14))
    short = {"Tumor_Epithelial": "Tumour", "Immune": "Immune",
             "Fibroblast_Stroma": "Stroma", "Endothelial": "Endothelial"}
    for ax, method in zip(axes, methods):
        part = frame[frame.method == method]
        ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
        label = "Reference compartments" if method == "Reference" else LABELS[method]
        ax.text(0, .5, label, fontsize=8, va="center")
        start, available = .15, .83
        width = available / max(len(part), 1)
        for j, row in enumerate(part.itertuples()):
            x = start + j * width
            rect = plt.Rectangle((x, .15), width * .92, .7,
                                 color=row.color_hex, transform=ax.transAxes, clip_on=False)
            ax.add_patch(rect)
            rgb = to_rgb(row.color_hex)
            luminance = .299 * rgb[0] + .587 * rgb[1] + .114 * rgb[2]
            text = short.get(row.cluster, row.cluster)
            ax.text(x + width * .46, .5, text, ha="center", va="center",
                    fontsize=4 if len(part) > 20 else 5.5,
                    color="white" if luminance < .48 else "black")
    fig.suptitle(f"Cluster colour key | {slide} ({cancer})\nEach row lists every Leiden ID and its colour; IDs are arbitrary and are not matched across methods.",
                 fontsize=13)
    fig.tight_layout(rect=[0, 0, 1, .94])
    return fig


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    a = ad.read_h5ad(INPUT)
    coords = np.asarray(a.obsm["spatial_raw"])
    slides = a.obs["slide"].astype(str).values
    reference = a.obs["Marker_Compartment"].astype(str).values
    cancers = a.obs["Cancer_Type"].astype(str).values
    previous = pd.read_csv(ROOT / "all_model_target_metrics.csv")
    metrics, label_frames, manifest = [], [], {"protocol": "Target-specific Leiden domains; k=15; resolution=1.0; seed=0",
                                              "cluster_id_note": "IDs are arbitrary within each method and target",
                                              "reference_colours": REFERENCE_COLOURS, "models": [],
                                              "input": str(INPUT), "input_sha256": sha256(INPUT)}
    label_lookup = {}
    colour_rows = []
    for slide in SLIDES:
        test = np.flatnonzero(slides == slide)
        ref = reference[test]
        for compartment, colour in REFERENCE_COLOURS.items():
            n_spots = int(np.sum(ref == compartment))
            if n_spots:
                colour_rows.append({"method": "Reference", "method_label": "Reference compartments",
                                    "target": slide, "cluster": compartment, "color_hex": colour,
                                    "n_spots": n_spots})
        label_frames.append(pd.DataFrame({"method": "Reference", "target": slide,
                                          "cell": a.obs_names[test], "cluster": ref,
                                          "reference_compartment": ref,
                                          "x": coords[test, 0], "y": coords[test, 1]}))
        for method in METHODS:
            model_dir = ROOT / "embeddings" / method / slide if method == "scANVI" else ROOT / "embeddings" / method
            embedding_path = model_dir / "biological_embedding.npy"
            z = np.load(embedding_path)[test]
            domains = leiden_labels(z, resolution=1.0, k=15, seed=0)
            levels = sorted(np.unique(domains), key=lambda x: int(x) if x.isdigit() else x)
            for level, colour in zip(levels, cluster_colours(len(levels))):
                colour_rows.append({"method": method, "method_label": LABELS[method], "target": slide,
                                    "cluster": level, "color_hex": to_hex(colour),
                                    "n_spots": int(np.sum(domains == level))})
            obs = a.obs.iloc[test]
            coherence = float(spatial_coherence(domains, obs, coords[test], k=6)["coherence"].iloc[0])
            old = previous[(previous.method == method) & (previous.target == slide)].iloc[0]
            if abs(coherence - old.spatial_coherence) > 1e-10:
                raise ValueError(f"Coherence mismatch for {method} {slide}")
            metrics.append({"method": method, "method_label": LABELS[method], "target": slide,
                            "n_spots": len(test), "n_clusters": len(np.unique(domains)),
                            "ARI_to_marker_compartment": adjusted_rand_score(ref, domains),
                            "NMI_to_marker_compartment": normalized_mutual_info_score(ref, domains),
                            "spatial_coherence": coherence,
                            "cross_slide_balanced_accuracy": old.cross_slide_balanced_accuracy,
                            "embedding_sha256": sha256(embedding_path)})
            label_frames.append(pd.DataFrame({"method": method, "target": slide,
                                              "cell": a.obs_names[test], "cluster": domains,
                                              "reference_compartment": ref,
                                              "x": coords[test, 0], "y": coords[test, 1]}))
            manifest["models"].append({"method": method, "target": slide,
                                       "embedding": str(embedding_path),
                                       "embedding_sha256": sha256(embedding_path),
                                       "n_spots": len(test), "n_clusters": len(np.unique(domains))})
            print(f"DOMAINS {slide} {method} K={len(np.unique(domains))}", flush=True)
    metrics = pd.DataFrame(metrics)
    metrics.to_csv(OUT / "domain_metrics.csv", index=False)
    all_labels = pd.concat(label_frames, ignore_index=True)
    all_labels.to_csv(OUT / "domain_labels.csv.gz", index=False)
    colour_frame = pd.DataFrame(colour_rows)
    colour_frame.to_csv(OUT / "domain_color_key.csv", index=False)
    label_lookup = {(method, target): part for (method, target), part in
                    all_labels.groupby(["method", "target"], sort=False)}

    # One page per slide, with reference compartments and all 18 model-specific domain maps.
    with PdfPages(OUT / "FigureS11_spatial_domain_maps.pdf") as pdf:
        for index, slide in enumerate(SLIDES):
            test = np.flatnonzero(slides == slide)
            xy = coords[test]
            cancer = cancers[test[0]]
            fig, axes = plt.subplots(4, 5, figsize=(16, 12.5))
            axes = axes.ravel()
            scatter_panel(axes[0], xy, reference[test], "Reference marker compartments", reference=True)
            for ax, method in zip(axes[1:], METHODS):
                row = metrics[(metrics.method == method) & (metrics.target == slide)].iloc[0]
                part = label_lookup[(method, slide)]
                scatter_panel(ax, part[["x", "y"]].to_numpy(), part.cluster,
                              f"{LABELS[method]}\nK = {int(row.n_clusters)}")
            handles = [plt.Line2D([], [], marker="o", linestyle="", markersize=5,
                                  color=REFERENCE_COLOURS[x], label=x.replace("_", " "))
                       for x in REFERENCE_ORDER if x in set(reference[test])]
            axes[-1].axis("off")
            axes[-1].legend(handles=handles, loc="upper left", frameon=False, fontsize=8)
            axes[-1].text(0, .55, "Colours denote Leiden IDs within each panel; see the next page for the full cluster-colour key.\nLeiden: k = 15, resolution = 1.0, seed = 0. IDs are not matched across methods.",
                          fontsize=8, va="top")
            fig.suptitle(f"Figure S11{chr(97 + index)} | {slide} ({cancer}); {len(test):,} spots", fontsize=14)
            fig.tight_layout(rect=[0, 0, 1, .95])
            stem = OUT / f"FigureS11{chr(97 + index)}_spatial_domains_{slide}"
            fig.savefig(stem.with_suffix(".png"), dpi=300, bbox_inches="tight")
            key_fig = plot_color_key(slide, cancer, colour_frame[colour_frame.target == slide])
            key_fig.savefig(stem.with_name(stem.name + "_color_key.png"), dpi=300, bbox_inches="tight")
            with PdfPages(stem.with_suffix(".pdf")) as slide_pdf:
                slide_pdf.savefig(fig, bbox_inches="tight")
                slide_pdf.savefig(key_fig, bbox_inches="tight")
            pdf.savefig(fig, bbox_inches="tight")
            pdf.savefig(key_fig, bbox_inches="tight")
            plt.close(fig); plt.close(key_fig)
    doc = fitz.open(OUT / "FigureS11_spatial_domain_maps.pdf")
    meta = doc.metadata
    meta.update({"title": "Spatial domain maps and cluster colour keys for 18 models and eight HEST Visium targets",
                 "author": "GPB-D-26-00334 authors", "subject": "Target-specific Leiden domains in tissue coordinates with full cluster colour keys",
                 "creator": "Scanpy and Matplotlib"})
    doc.set_metadata(meta); doc.save(OUT / "FigureS11_spatial_domain_maps.tmp.pdf"); doc.close()
    (OUT / "FigureS11_spatial_domain_maps.tmp.pdf").replace(OUT / "FigureS11_spatial_domain_maps.pdf")
    report = {"status": "pass", "models": len(METHODS), "targets": len(SLIDES),
              "domain_metric_rows": len(metrics), "model_spot_label_rows": sum(len(x) for x in label_frames if x.method.iloc[0] != "Reference"),
              "reference_spot_label_rows": int(sum(len(x) for x in label_frames if x.method.iloc[0] == "Reference")),
              "coherence_reproduction": "exact", "figure_pages": 16, "individual_pdf_pages": 2,
              "colour_key_pages": 8, "colour_key_rows": len(colour_frame)}
    expected_model_labels = len(METHODS) * a.n_obs
    assert len(metrics) == 144 and report["model_spot_label_rows"] == expected_model_labels
    (OUT / "validation.json").write_text(json.dumps(report, indent=2))
    (OUT / "domain_map_manifest.json").write_text(json.dumps(manifest, indent=2))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
