#!/usr/bin/env python3
"""
Stage-1 synthetic spatial transcriptomics dataset generator.

This generator is intentionally shaped after the local NSCLC/CosMX-style data in
this repository:
  - fine-grained `author_cell_type` labels matching the observed 22-cell-type
    vocabulary from the local annotated lung / CosMX files
  - niche labels matching the observed 9-niche vocabulary
  - spatial architecture with tumor nests, invasive boundary, vasculature,
    tertiary lymphoid structures, stromal perimeter, neutrophil hot spots, and
    macrophage-enriched arcs
  - expression counts with marker-consistent signal, dropout, library-size
    variation, and spatially varying programs

Stage 2:
  Run your existing `scripts/run_local_nichformer.py` on the generated h5ad.

Stage 3:
  Use the comparison notebook to compute the neighborhood-based PST baseline and
  compare it to Nicheformer embeddings.
"""

from __future__ import annotations

import argparse
import json
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, Sequence, Tuple

print("[info] stage-1 synthetic dataset script starting", flush=True)

import anndata as ad
import numpy as np
import pandas as pd


FINE_CELL_TYPES: Tuple[str, ...] = (
    "B-cell",
    "NK",
    "T CD4 memory",
    "T CD4 naive",
    "T CD8 memory",
    "T CD8 naive",
    "Treg",
    "endothelial",
    "epithelial",
    "fibroblast",
    "mDC",
    "macrophage",
    "mast",
    "monocyte",
    "neutrophil",
    "pDC",
    "plasmablast",
    "tumor 5",
    "tumor 6",
    "tumor 9",
    "tumor 12",
    "tumor 13",
)

NICHE_TYPES: Tuple[str, ...] = (
    "immune",
    "lymphoid structure",
    "macrophages",
    "myeloid-enriched stroma",
    "neutrophils",
    "plasmablast-enriched stroma",
    "stroma",
    "tumor interior",
    "tumor-stroma boundary",
)

MAJOR_COMPARTMENT_MAP: Dict[str, str] = {
    "B-cell": "lymphoid",
    "NK": "lymphoid",
    "T CD4 memory": "lymphoid",
    "T CD4 naive": "lymphoid",
    "T CD8 memory": "lymphoid",
    "T CD8 naive": "lymphoid",
    "Treg": "lymphoid",
    "plasmablast": "lymphoid",
    "mDC": "myeloid",
    "macrophage": "myeloid",
    "mast": "myeloid",
    "monocyte": "myeloid",
    "neutrophil": "myeloid",
    "pDC": "myeloid",
    "fibroblast": "stromal",
    "endothelial": "vascular",
    "epithelial": "epithelial",
    "tumor 5": "tumor",
    "tumor 6": "tumor",
    "tumor 9": "tumor",
    "tumor 12": "tumor",
    "tumor 13": "tumor",
}

CELL_TYPE_MARKERS: Dict[str, List[str]] = {
    "B-cell": ["MS4A1", "CD79A", "CD74", "HLA-DRA", "HLA-DPA1", "B2M"],
    "NK": ["NKG7", "PRF1", "CCL5", "IFNG", "TYROBP", "FCER1G"],
    "T CD4 memory": ["CD3D", "CD3E", "TRAC", "IL7R", "LTB", "IL32"],
    "T CD4 naive": ["CD3D", "CD3E", "TRAC", "IL7R", "LTB", "MALAT1"],
    "T CD8 memory": ["CD3D", "CD3E", "TRAC", "CD8A", "CCL5", "NKG7", "PRF1"],
    "T CD8 naive": ["CD3D", "CD3E", "TRAC", "CD8A", "IL7R", "LTB"],
    "Treg": ["CD3D", "CD3E", "IL32", "IL7R", "TIGIT", "CTLA4", "LAG3"],
    "endothelial": ["PECAM1", "VWF", "KDR", "ENG", "ICAM1", "VCAM1"],
    "epithelial": ["EPCAM", "KRT8", "KRT18", "KRT19", "MUC1", "CEACAM5"],
    "fibroblast": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "THY1", "FN1", "SPARC"],
    "mDC": ["HLA-DRA", "HLA-DPA1", "CD74", "IFI30", "FCER1G", "BST2"],
    "macrophage": ["LST1", "TYROBP", "FCER1G", "C1QC", "AIF1", "CSF1R", "SPP1"],
    "mast": ["KIT", "HDC", "TPSAB1", "CPA3", "MS4A2", "IL6"],
    "monocyte": ["LST1", "FCER1G", "S100A8", "S100A9", "ITGAM", "CXCL3"],
    "neutrophil": ["S100A8", "S100A9", "CXCL1", "CXCL2", "CXCL3", "IL6"],
    "pDC": ["IFITM1", "IRF7", "IFI6", "BST2", "GZMB", "JCHAIN"],
    "plasmablast": ["JCHAIN", "IGHG1", "MZB1", "XBP1", "SDC1", "CD79A"],
    "tumor 5": ["EPCAM", "KRT8", "KRT18", "KRT19", "CEACAM5", "MUC1"],
    "tumor 6": ["EPCAM", "KRT8", "KRT18", "MUC16", "CLU", "SAT1", "CAV1"],
    "tumor 9": ["KRT17", "KRT5", "LAMC2", "MMP7", "VIM", "SNAI2", "ZEB1"],
    "tumor 12": ["EPCAM", "MKI67", "TOP2A", "PCNA", "AURKA", "UBE2C"],
    "tumor 13": ["IFITM1", "CXCL9", "CXCL10", "STAT1", "IRF1", "BST2", "VIM"],
}

PROGRAM_GENES: Dict[str, List[str]] = {
    "tumor_epithelial_program": ["EPCAM", "KRT8", "KRT18", "KRT19", "MUC1", "CEACAM5"],
    "tumor_invasive_program": ["KRT17", "KRT5", "LAMC2", "MMP7", "VIM", "SNAI2", "ZEB1"],
    "proliferation_program": ["MKI67", "TOP2A", "PCNA", "AURKA", "UBE2C"],
    "interferon_program": ["IFITM1", "CXCL9", "CXCL10", "STAT1", "IRF1", "BST2", "IFI6"],
    "cd8_program": ["CD3D", "CD3E", "TRAC", "CD8A", "CCL5", "NKG7", "PRF1"],
    "cd4_program": ["CD3D", "CD3E", "TRAC", "IL7R", "LTB", "IL32"],
    "bcell_program": ["MS4A1", "CD79A", "CD74", "HLA-DRA", "HLA-DPA1", "B2M"],
    "plasma_program": ["JCHAIN", "IGHG1", "MZB1", "XBP1", "SDC1"],
    "myeloid_program": ["LST1", "TYROBP", "FCER1G", "CSF1R", "AIF1", "IFI30"],
    "neutrophil_program": ["S100A8", "S100A9", "CXCL1", "CXCL2", "CXCL3", "IL6"],
    "stromal_program": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "FN1", "SPARC"],
    "vascular_program": ["PECAM1", "VWF", "KDR", "ENG", "ICAM1", "VCAM1"],
}

BACKGROUND_GENES: List[str] = [
    "GAPDH",
    "ACTB",
    "MALAT1",
    "RPLP0",
    "RPL3",
    "RPL5",
    "RPL7",
    "RPS3",
    "RPS6",
    "RPS18",
    "B2M",
    "HSP90AA1",
    "HSP90AB1",
    "HSPA1A",
    "HSPA8",
    "JUN",
    "FOS",
    "NFKBIA",
    "CXCL12",
    "CXCL14",
    "STAT1",
    "STAT3",
    "ISG15",
    "IFI6",
    "IFI27",
    "IFI44L",
    "BST2",
    "LGALS3",
    "S100A8",
    "S100A9",
    "PECAM1",
    "VWF",
    "KDR",
    "ENG",
    "PDPN",
    "ALDH1A1",
    "KLF4",
    "MMP2",
    "MMP9",
    "CXCR3",
    "CXCR4",
    "ITGAM",
    "ITGAX",
    "ICAM1",
    "VCAM1",
    "LAMC2",
    "KRT17",
    "KRT5",
    "MMP7",
    "MUC16",
    "SNAI1",
    "SNAI2",
    "ZEB1",
    "ZEB2",
    "CLU",
    "SPP1",
    "CST3",
    "MARCO",
    "MS4A1",
    "CD79A",
    "IGHG1",
    "MS4A7",
    "IL32",
    "TIGIT",
    "LAG3",
    "PDCD1",
    "CTLA4",
    "CXCL11",
    "IRF1",
    "IRF7",
    "GBP1",
    "GBP5",
    "COL6A1",
    "COL6A2",
    "FAP",
    "CXCL1",
    "CXCL2",
    "CXCL3",
    "IL6",
    "TGFB1",
    "TGFBI",
    "SERPINE1",
    "SPARC",
    "POSTN",
    "LAMA2",
    "LAMB1",
    "THBS1",
    "CAV1",
    "CAV2",
    "ANXA1",
    "ANXA2",
    "EMP3",
    "CD44",
    "SAT1",
    "PPIA",
    "YWHAZ",
    "SF3B1",
    "EEF1A1",
    "CD74",
    "IFI30",
    "C1QC",
    "AIF1",
    "CSF1R",
    "KIT",
    "HDC",
    "TPSAB1",
    "CPA3",
    "MS4A2",
    "FCGR3A",
    "GZMB",
    "GNLY",
    "JCHAIN",
    "MZB1",
    "XBP1",
    "SDC1",
    "FCER1G",
    "TYROBP",
    "TRAC",
    "CD8A",
    "CD8B",
    "CD3D",
    "CD3E",
    "IL7R",
    "LTB",
    "IFNG",
    "CCL5",
    "NKG7",
    "PRF1",
    "CEACAM5",
    "MUC1",
    "EGFR",
    "SOX9",
    "MSLN",
    "PCNA",
    "MKI67",
    "TOP2A",
    "AURKA",
    "UBE2C",
]


@dataclass
class SimulationConfig:
    """Top-level parameters for stage-1 synthetic dataset generation."""

    run_name: str = "synthetic_nsclc_architecture_v2"
    random_seed: int = 13
    n_cells: int = 5000
    n_genes: int = 220
    tissue_radius_x: float = 1.0
    tissue_radius_y: float = 0.84
    tumor_radius: float = 0.42
    core_margin: float = 0.09
    boundary_width: float = 0.10
    infiltration_band_width: float = 0.18
    transition_band_width: float = 0.14
    library_sigma: float = 0.30
    dropout_base: float = 0.05
    dropout_scale: float = 0.40
    spatial_heterogeneity_strength: float = 0.18
    sample_id: str = "synthetic_sample_01"
    donor_id: str = "synthetic_donor_01"
    batch_id: str = "synthetic_batch_01"
    image_id: str = "synthetic_nsclc_region_01"
    dataset: str = "synthetic_cosmx_nsclc_like"
    library_key: str = "synthetic_panel_960"
    specie: str = "human"
    organism: str = "human"
    assay: str = "cosmx"
    modality: str = "spatial"
    tissue: str = "lung"
    region: str = "nsclc_synthetic"
    processed_root: str = "data/processed/nicheformer/synthetic_data"
    figure_root: str = "figures/nicheformer/synthetic_data"
    nicheformer_reference_h5ad: str = "models/Nicheformer/model.h5ad"
    generate_preview_figure: bool = True


def unique_preserve_order(items: Iterable[str]) -> List[str]:
    """Return unique items while preserving original order."""

    seen = set()
    ordered: List[str] = []
    for item in items:
        if item and item not in seen:
            seen.add(item)
            ordered.append(item)
    return ordered


def load_reference_var_names(reference_h5ad: Path) -> List[str]:
    """Load local Nicheformer reference genes when available."""

    if not reference_h5ad.exists():
        return []
    try:
        ref = ad.read_h5ad(reference_h5ad, backed="r")
        try:
            return ref.var_names.astype(str).tolist()
        finally:
            if getattr(ref, "isbacked", False):
                ref.file.close()
    except Exception:
        return []


def build_gene_panel(config: SimulationConfig) -> Tuple[List[str], pd.DataFrame]:
    """
    Build a marker-rich panel with strong overlap to the local reference genes.

    If the Nicheformer reference h5ad is present, marker genes are filtered to
    overlapping genes first and the remainder of the panel is filled from the
    reference var_names.
    """

    reference_genes = load_reference_var_names(Path(config.nicheformer_reference_h5ad))
    reference_set = set(reference_genes)

    marker_genes = unique_preserve_order(
        gene for genes in list(CELL_TYPE_MARKERS.values()) + list(PROGRAM_GENES.values()) for gene in genes
    )
    background_genes = unique_preserve_order(BACKGROUND_GENES)

    genes: List[str] = []
    if reference_genes:
        genes.extend([gene for gene in marker_genes if gene in reference_set])
        genes.extend([gene for gene in background_genes if gene in reference_set and gene not in genes])
        if len(genes) < config.n_genes:
            genes.extend([gene for gene in reference_genes if gene not in genes][: config.n_genes - len(genes)])
    else:
        genes.extend(marker_genes)
        genes.extend([gene for gene in background_genes if gene not in genes])

    genes = unique_preserve_order(genes)[: config.n_genes]
    if len(genes) < config.n_genes:
        raise ValueError(f"Could not assemble {config.n_genes} genes for the synthetic panel.")

    var = pd.DataFrame(index=pd.Index(genes, name="gene_symbol"))
    marker_set = set(marker_genes)
    background_set = set(background_genes)
    var["gene_role"] = [
        "marker" if gene in marker_set else "background" if gene in background_set else "reference_fill"
        for gene in genes
    ]
    var["is_reference_overlap"] = [gene in reference_set if reference_set else True for gene in genes]
    return genes, var


def sample_points_in_ellipse(
    n_cells: int,
    radius_x: float,
    radius_y: float,
    rng: np.random.Generator,
) -> np.ndarray:
    """Sample approximately uniform points inside an ellipse."""

    coords = np.empty((n_cells, 2), dtype=np.float32)
    accepted = 0
    while accepted < n_cells:
        batch_size = max(512, int((n_cells - accepted) * 2.5))
        candidates = rng.uniform(
            low=[-radius_x, -radius_y],
            high=[radius_x, radius_y],
            size=(batch_size, 2),
        ).astype(np.float32)
        inside = ((candidates[:, 0] / radius_x) ** 2 + (candidates[:, 1] / radius_y) ** 2) <= 1.0
        selected = candidates[inside]
        n_take = min(n_cells - accepted, selected.shape[0])
        coords[accepted : accepted + n_take] = selected[:n_take]
        accepted += n_take
    return coords


def irregular_tumor_boundary(x_norm: np.ndarray, y_norm: np.ndarray, config: SimulationConfig) -> np.ndarray:
    """Define a non-circular tumor boundary."""

    theta = np.arctan2(y_norm, x_norm)
    wobble = (
        0.050 * np.sin(3.0 * theta + 0.6)
        + 0.026 * np.cos(5.0 * theta - 0.8)
        + 0.022 * np.sin(2.0 * theta + 2.0)
    )
    dent = -0.040 * np.exp(-((theta - 1.0) ** 2) / 0.35)
    return np.clip(config.tumor_radius + wobble + dent, 0.26, 0.60)


def gaussian_field(x: np.ndarray, y: np.ndarray, centers: Sequence[Tuple[float, float]], sigma: float) -> np.ndarray:
    """Max of isotropic Gaussian fields around supplied centers."""

    out = np.zeros_like(x, dtype=np.float32)
    for cx, cy in centers:
        out = np.maximum(out, np.exp(-(((x - cx) ** 2 + (y - cy) ** 2) / (2.0 * sigma**2))).astype(np.float32))
    return out


def vessel_field(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Create vessel-like stripes across the tissue."""

    line_1 = np.exp(-((x + 0.62) ** 2) / (2.0 * 0.05**2))
    line_2 = np.exp(-((0.55 * x - y - 0.05) ** 2) / (2.0 * 0.06**2))
    line_3 = np.exp(-((0.40 * x + y + 0.40) ** 2) / (2.0 * 0.05**2))
    return np.clip(np.maximum.reduce([line_1, line_2, line_3]), 0.0, 1.0).astype(np.float32)


def simulate_tissue_fields(config: SimulationConfig, obs: pd.DataFrame) -> pd.DataFrame:
    """Add architecture-driving latent fields used for niche and cell-type assignment."""

    x = obs["x_norm"].to_numpy(dtype=np.float32)
    y = obs["y_norm"].to_numpy(dtype=np.float32)
    theta = np.arctan2(y, x)
    tumor_edge = obs["signed_distance_to_tumor_edge"].to_numpy(dtype=np.float32)

    tls_centers = [(-0.62, 0.38), (0.58, -0.18)]
    tumor_satellite_centers = [(0.48, 0.38), (-0.18, -0.46)]
    neutrophil_centers = [(0.22, -0.28)]

    tls_core = gaussian_field(x, y, tls_centers, sigma=0.10)
    plasmablast_ring = np.clip(gaussian_field(x, y, tls_centers, sigma=0.16) - tls_core, 0.0, 1.0)
    vessel = vessel_field(x, y)
    neutrophil_hotspot = gaussian_field(x, y, neutrophil_centers, sigma=0.11)
    tumor_satellite = gaussian_field(x, y, tumor_satellite_centers, sigma=0.10)
    macrophage_arc = np.exp(-((theta + 0.55) ** 2) / (2.0 * 0.45**2)) * np.exp(-((tumor_edge - 0.05) ** 2) / (2.0 * 0.10**2))
    immune_band = np.exp(-((tumor_edge - 0.08) ** 2) / (2.0 * 0.12**2))

    obs["tls_core_score"] = np.clip(tls_core, 0.0, 1.0).astype(np.float32)
    obs["plasmablast_ring_score"] = np.clip(plasmablast_ring, 0.0, 1.0).astype(np.float32)
    obs["vessel_score"] = vessel.astype(np.float32)
    obs["neutrophil_score"] = neutrophil_hotspot.astype(np.float32)
    obs["macrophage_score"] = np.clip(macrophage_arc, 0.0, 1.0).astype(np.float32)
    obs["immune_band_score"] = np.clip(immune_band, 0.0, 1.0).astype(np.float32)
    obs["tumor_satellite_score"] = np.clip(tumor_satellite, 0.0, 1.0).astype(np.float32)
    return obs


def assign_niches(obs: pd.DataFrame, config: SimulationConfig) -> pd.Categorical:
    """Assign NSCLC-like niche labels using region geometry and latent fields."""

    signed_distance = obs["signed_distance_to_tumor_edge"].to_numpy(dtype=np.float32)
    radial_position = obs["radial_position"].to_numpy(dtype=np.float32)
    tumor_boundary = obs["tumor_boundary_radius"].to_numpy(dtype=np.float32)
    tls = obs["tls_core_score"].to_numpy(dtype=np.float32)
    plasmablast_ring = obs["plasmablast_ring_score"].to_numpy(dtype=np.float32)
    vessel = obs["vessel_score"].to_numpy(dtype=np.float32)
    neutro = obs["neutrophil_score"].to_numpy(dtype=np.float32)
    macro = obs["macrophage_score"].to_numpy(dtype=np.float32)
    immune_band = obs["immune_band_score"].to_numpy(dtype=np.float32)

    niche = np.full(obs.shape[0], "stroma", dtype=object)
    niche[radial_position <= (tumor_boundary - config.core_margin)] = "tumor interior"
    niche[np.abs(signed_distance) <= (config.boundary_width / 2.0)] = "tumor-stroma boundary"

    outer_mask = signed_distance > (config.boundary_width / 2.0)
    niche[outer_mask & (immune_band > 0.55)] = "immune"
    niche[outer_mask & (vessel > 0.62)] = "myeloid-enriched stroma"
    niche[outer_mask & (macro > 0.58)] = "macrophages"
    niche[outer_mask & (neutro > 0.60)] = "neutrophils"
    niche[outer_mask & (plasmablast_ring > 0.45)] = "plasmablast-enriched stroma"
    niche[outer_mask & (tls > 0.52)] = "lymphoid structure"
    niche[(np.abs(signed_distance) <= (config.boundary_width / 2.0 + 0.04)) & (macro > 0.68)] = "macrophages"
    niche[(np.abs(signed_distance) <= (config.boundary_width / 2.0 + 0.05)) & (neutro > 0.70)] = "neutrophils"
    niche[(radial_position <= (tumor_boundary - config.core_margin)) & (immune_band > 0.62)] = "tumor-stroma boundary"
    return pd.Categorical(niche, categories=NICHE_TYPES)


def sample_fine_cell_types(obs: pd.DataFrame, rng: np.random.Generator) -> Tuple[pd.Categorical, pd.Categorical]:
    """Sample fine-grained cell types using the real CosMX vocabulary."""

    niche_probs: Dict[str, Tuple[Sequence[str], Sequence[float]]] = {
        "tumor interior": (
            ["tumor 5", "tumor 6", "tumor 12", "epithelial", "macrophage", "endothelial", "tumor 13"],
            [0.30, 0.22, 0.17, 0.12, 0.08, 0.05, 0.06],
        ),
        "tumor-stroma boundary": (
            ["tumor 13", "tumor 9", "tumor 5", "fibroblast", "macrophage", "T CD8 memory", "endothelial", "neutrophil"],
            [0.18, 0.16, 0.12, 0.16, 0.13, 0.10, 0.07, 0.08],
        ),
        "immune": (
            ["T CD8 memory", "T CD8 naive", "T CD4 memory", "T CD4 naive", "NK", "Treg", "mDC", "B-cell", "macrophage"],
            [0.23, 0.10, 0.15, 0.08, 0.14, 0.08, 0.08, 0.07, 0.07],
        ),
        "lymphoid structure": (
            ["B-cell", "plasmablast", "T CD4 naive", "T CD4 memory", "T CD8 naive", "Treg", "mDC", "pDC"],
            [0.23, 0.16, 0.14, 0.13, 0.11, 0.10, 0.08, 0.05],
        ),
        "macrophages": (
            ["macrophage", "monocyte", "mDC", "fibroblast", "tumor 13", "neutrophil", "mast"],
            [0.34, 0.17, 0.11, 0.12, 0.10, 0.10, 0.06],
        ),
        "myeloid-enriched stroma": (
            ["macrophage", "monocyte", "fibroblast", "endothelial", "neutrophil", "mDC", "mast", "pDC"],
            [0.20, 0.15, 0.19, 0.15, 0.11, 0.10, 0.06, 0.04],
        ),
        "neutrophils": (
            ["neutrophil", "monocyte", "macrophage", "mast", "tumor 13"],
            [0.48, 0.16, 0.17, 0.07, 0.12],
        ),
        "plasmablast-enriched stroma": (
            ["plasmablast", "B-cell", "T CD4 memory", "Treg", "fibroblast", "mDC"],
            [0.32, 0.21, 0.13, 0.12, 0.12, 0.10],
        ),
        "stroma": (
            ["fibroblast", "endothelial", "epithelial", "macrophage", "monocyte", "mast", "B-cell", "pDC"],
            [0.31, 0.19, 0.12, 0.12, 0.08, 0.07, 0.06, 0.05],
        ),
    }

    types: List[str] = []
    for idx, row in obs.iterrows():
        niche = str(row["niche"])
        labels, probs = niche_probs[niche]
        probs_arr = np.asarray(probs, dtype=np.float32).copy()

        if niche == "tumor interior":
            probs_arr[labels.index("tumor 12")] += 0.10 * float(row["tumor_satellite_score"])
            probs_arr[labels.index("tumor 6")] += 0.08 * float(row["vessel_score"])
        if niche == "tumor-stroma boundary":
            probs_arr[labels.index("tumor 13")] += 0.15 * float(row["immune_band_score"])
            probs_arr[labels.index("tumor 9")] += 0.15 * float(row["tumor_satellite_score"])
        if niche == "immune":
            probs_arr[labels.index("T CD8 memory")] += 0.14 * float(row["immune_band_score"])
            probs_arr[labels.index("NK")] += 0.08 * float(row["immune_band_score"])
        if niche == "lymphoid structure":
            probs_arr[labels.index("plasmablast")] += 0.12 * float(row["plasmablast_ring_score"])
            probs_arr[labels.index("B-cell")] += 0.10 * float(row["tls_core_score"])
        if niche == "macrophages":
            probs_arr[labels.index("macrophage")] += 0.16 * float(row["macrophage_score"])
        if niche == "myeloid-enriched stroma":
            probs_arr[labels.index("endothelial")] += 0.10 * float(row["vessel_score"])
            probs_arr[labels.index("fibroblast")] += 0.06 * float(row["vessel_score"])
        if niche == "neutrophils":
            probs_arr[labels.index("neutrophil")] += 0.18 * float(row["neutrophil_score"])
        if niche == "plasmablast-enriched stroma":
            probs_arr[labels.index("plasmablast")] += 0.20 * float(row["plasmablast_ring_score"])
        if niche == "stroma":
            probs_arr[labels.index("endothelial")] += 0.08 * float(row["vessel_score"])

        probs_arr = np.clip(probs_arr, 0.001, None)
        probs_arr = probs_arr / probs_arr.sum()
        chosen = str(rng.choice(labels, p=probs_arr))
        types.append(chosen)

    major = [MAJOR_COMPARTMENT_MAP[cell_type] for cell_type in types]
    return pd.Categorical(types, categories=FINE_CELL_TYPES), pd.Categorical(major)


def generate_spatial_metadata(config: SimulationConfig, rng: np.random.Generator) -> pd.DataFrame:
    """Generate NSCLC-like spatial metadata and fine-grained labels."""

    coords = sample_points_in_ellipse(config.n_cells, config.tissue_radius_x, config.tissue_radius_y, rng)
    x = coords[:, 0]
    y = coords[:, 1]
    x_norm = x / config.tissue_radius_x
    y_norm = y / config.tissue_radius_y
    radial_position = np.sqrt(x_norm**2 + y_norm**2)
    boundary = irregular_tumor_boundary(x_norm, y_norm, config)
    signed_distance = radial_position - boundary
    latent_progression = np.clip(
        1.0
        - (
            signed_distance
            + config.infiltration_band_width
            + config.transition_band_width
            + 0.16
        )
        / (
            config.tumor_radius
            + config.infiltration_band_width
            + config.transition_band_width
            + 0.32
        ),
        0.0,
        1.0,
    )

    obs = pd.DataFrame(
        {
            "cell_id": [f"cell_{i:06d}" for i in range(config.n_cells)],
            "cell_ID": [f"SYN_{i:06d}" for i in range(config.n_cells)],
            "sample_id": config.sample_id,
            "donor_id": config.donor_id,
            "condition_id": "synthetic_condition_01",
            "batch_id": config.batch_id,
            "image_id": config.image_id,
            "library_key": config.library_key,
            "dataset": config.dataset,
            "region": config.region,
            "organism": config.organism,
            "tissue": config.tissue,
            "sex": "unknown",
            "specie": config.specie,
            "assay": config.assay,
            "modality": config.modality,
            "nicheformer_split": "train",
            "x": x.astype(np.float32),
            "y": y.astype(np.float32),
            "x_norm": x_norm.astype(np.float32),
            "y_norm": y_norm.astype(np.float32),
            "radial_position": radial_position.astype(np.float32),
            "tumor_boundary_radius": boundary.astype(np.float32),
            "signed_distance_to_tumor_edge": signed_distance.astype(np.float32),
            "latent_progression": latent_progression.astype(np.float32),
            "AspectRatio": rng.uniform(0.65, 1.75, size=config.n_cells).astype(np.float32),
            "Width": rng.uniform(7.0, 18.0, size=config.n_cells).astype(np.float32),
            "Height": rng.uniform(7.0, 19.0, size=config.n_cells).astype(np.float32),
        }
    ).set_index("cell_id")

    obs = simulate_tissue_fields(config, obs)
    obs["niche"] = assign_niches(obs, config)
    author_cell_type, major_compartment = sample_fine_cell_types(obs, rng)
    obs["author_cell_type"] = author_cell_type
    obs["major_cell_type"] = major_compartment

    obs["tumor_subclone"] = np.where(
        obs["author_cell_type"].astype(str).str.startswith("tumor"),
        obs["author_cell_type"].astype(str),
        "non_tumor",
    )
    return obs


def build_weight_templates(genes: Sequence[str]) -> Dict[str, np.ndarray]:
    """Create one-hot template vectors for markers and programs."""

    gene_to_idx = {gene: idx for idx, gene in enumerate(genes)}
    templates: Dict[str, np.ndarray] = {}
    for label, gene_list in {**CELL_TYPE_MARKERS, **PROGRAM_GENES}.items():
        vec = np.zeros(len(genes), dtype=np.float32)
        for gene in gene_list:
            if gene in gene_to_idx:
                vec[gene_to_idx[gene]] = 1.0
        templates[label] = vec
    return templates


def simulate_expression(
    obs: pd.DataFrame,
    genes: Sequence[str],
    config: SimulationConfig,
    rng: np.random.Generator,
) -> Tuple[np.ndarray, pd.DataFrame]:
    """Simulate counts with niche-aware programs and richer cell-type structure."""

    n_cells = obs.shape[0]
    n_genes = len(genes)
    templates = build_weight_templates(genes)
    base_rates = rng.uniform(0.03, 0.14, size=n_genes).astype(np.float32)

    housekeeping = {"GAPDH", "ACTB", "MALAT1", "RPLP0", "RPS3", "RPS6", "B2M"}
    for idx, gene in enumerate(genes):
        if gene in housekeeping:
            base_rates[idx] += 0.52

    niche_program_weights: Dict[str, np.ndarray] = {
        "tumor interior": 0.45 * templates["tumor_epithelial_program"] + 0.28 * templates["proliferation_program"],
        "tumor-stroma boundary": 0.25 * templates["tumor_invasive_program"] + 0.22 * templates["interferon_program"],
        "immune": 0.22 * templates["cd8_program"] + 0.18 * templates["cd4_program"],
        "lymphoid structure": 0.22 * templates["bcell_program"] + 0.18 * templates["plasma_program"],
        "macrophages": 0.28 * templates["myeloid_program"],
        "myeloid-enriched stroma": 0.22 * templates["myeloid_program"] + 0.16 * templates["vascular_program"],
        "neutrophils": 0.34 * templates["neutrophil_program"],
        "plasmablast-enriched stroma": 0.22 * templates["plasma_program"] + 0.12 * templates["bcell_program"],
        "stroma": 0.24 * templates["stromal_program"] + 0.14 * templates["vascular_program"],
    }

    counts = np.zeros((n_cells, n_genes), dtype=np.int32)
    library_factor = rng.lognormal(mean=0.0, sigma=config.library_sigma, size=n_cells).astype(np.float32)
    angular_field = (
        np.sin(2.8 * obs["x_norm"].to_numpy(dtype=np.float32) + 0.15)
        * np.cos(2.1 * obs["y_norm"].to_numpy(dtype=np.float32) - 0.35)
    ).astype(np.float32)
    wave_weights = rng.normal(loc=0.0, scale=0.12, size=n_genes).astype(np.float32)

    for idx in range(n_cells):
        cell_type = str(obs.iloc[idx]["author_cell_type"])
        niche = str(obs.iloc[idx]["niche"])
        rate = base_rates.copy()
        rate += 1.12 * templates.get(cell_type, np.zeros(n_genes, dtype=np.float32))
        rate += niche_program_weights[niche]

        rate += 0.28 * float(obs.iloc[idx]["latent_progression"]) * templates["tumor_epithelial_program"]
        rate += 0.25 * float(obs.iloc[idx]["immune_band_score"]) * templates["cd8_program"]
        rate += 0.22 * float(obs.iloc[idx]["tls_core_score"]) * templates["bcell_program"]
        rate += 0.24 * float(obs.iloc[idx]["plasmablast_ring_score"]) * templates["plasma_program"]
        rate += 0.25 * float(obs.iloc[idx]["vessel_score"]) * templates["vascular_program"]
        rate += 0.22 * float(obs.iloc[idx]["macrophage_score"]) * templates["myeloid_program"]
        rate += 0.28 * float(obs.iloc[idx]["neutrophil_score"]) * templates["neutrophil_program"]
        rate += 0.16 * (1.0 - float(obs.iloc[idx]["latent_progression"])) * templates["stromal_program"]

        if cell_type in {"tumor 9", "tumor 13"}:
            rate += 0.36 * templates["tumor_invasive_program"]
        if cell_type == "tumor 12":
            rate += 0.52 * templates["proliferation_program"]
        if cell_type in {"T CD8 memory", "NK"}:
            rate += 0.34 * templates["cd8_program"]
        if cell_type in {"T CD4 memory", "T CD4 naive", "Treg"}:
            rate += 0.28 * templates["cd4_program"]
        if cell_type in {"B-cell", "plasmablast"}:
            rate += 0.30 * templates["bcell_program"]
        if cell_type == "plasmablast":
            rate += 0.38 * templates["plasma_program"]
        if cell_type in {"macrophage", "monocyte", "mDC", "pDC"}:
            rate += 0.28 * templates["myeloid_program"]
        if cell_type == "neutrophil":
            rate += 0.42 * templates["neutrophil_program"]
        if cell_type == "fibroblast":
            rate += 0.34 * templates["stromal_program"]
        if cell_type == "endothelial":
            rate += 0.36 * templates["vascular_program"]
        if cell_type == "epithelial":
            rate += 0.28 * templates["tumor_epithelial_program"]

        spatial_multiplier = 1.0 + config.spatial_heterogeneity_strength * angular_field[idx] * wave_weights
        rate = rate * np.clip(spatial_multiplier, 0.70, 1.35)
        gene_noise = rng.lognormal(mean=0.0, sigma=0.22, size=n_genes).astype(np.float32)
        rate = np.clip(rate * gene_noise * library_factor[idx], 1e-4, None)

        sampled = rng.poisson(rate).astype(np.int32)
        dropout_prob = config.dropout_base + config.dropout_scale * np.exp(-np.minimum(rate, 4.0) / 1.15)
        dropout_prob = np.clip(dropout_prob, 0.02, 0.86)
        dropout_mask = rng.random(n_genes) < dropout_prob
        sampled[(sampled > 0) & dropout_mask] = 0
        counts[idx, :] = sampled

    obs["library_size_factor"] = library_factor.astype(np.float32)

    marker_set = set(unique_preserve_order(g for values in CELL_TYPE_MARKERS.values() for g in values))
    var = pd.DataFrame(index=pd.Index(genes, name="gene_symbol"))
    var["mean_counts"] = counts.mean(axis=0).astype(np.float32)
    var["dropout_rate"] = (counts == 0).mean(axis=0).astype(np.float32)
    var["is_marker"] = [gene in marker_set for gene in genes]
    return counts, var


def compute_log1p_cp10k(counts: np.ndarray) -> np.ndarray:
    """Normalize counts to counts-per-10k then log1p transform."""

    lib = counts.sum(axis=1, keepdims=True).astype(np.float32)
    lib = np.maximum(lib, 1.0)
    norm = counts.astype(np.float32) / lib * 1.0e4
    return np.log1p(norm).astype(np.float32)


def score_programs(adata: ad.AnnData) -> None:
    """Add program scores to `obs` from the simulated log counts."""

    matrix = np.asarray(adata.layers["log1p_cp10k"], dtype=np.float32)
    gene_to_idx = {gene: idx for idx, gene in enumerate(adata.var_names)}
    for program_name, genes in PROGRAM_GENES.items():
        idx = [gene_to_idx[g] for g in genes if g in gene_to_idx]
        adata.obs[program_name] = matrix[:, idx].mean(axis=1).astype(np.float32) if idx else 0.0


def simulate_protein_like_metadata(adata: ad.AnnData, rng: np.random.Generator) -> None:
    """Add CosMX-like protein intensity columns for visualization convenience."""

    obs = adata.obs
    panck = (
        0.55 * obs["tumor_epithelial_program"].to_numpy(dtype=np.float32)
        + 0.30 * obs["tumor_invasive_program"].to_numpy(dtype=np.float32)
        + 0.18 * (obs["author_cell_type"].astype(str).isin(["epithelial", "tumor 5", "tumor 6", "tumor 9", "tumor 12", "tumor 13"]).to_numpy().astype(np.float32))
    )
    cd45 = (
        0.50 * obs["cd8_program"].to_numpy(dtype=np.float32)
        + 0.45 * obs["cd4_program"].to_numpy(dtype=np.float32)
        + 0.48 * obs["myeloid_program"].to_numpy(dtype=np.float32)
        + 0.42 * obs["bcell_program"].to_numpy(dtype=np.float32)
    )
    cd3 = (
        0.58 * obs["cd8_program"].to_numpy(dtype=np.float32)
        + 0.62 * obs["cd4_program"].to_numpy(dtype=np.float32)
    )
    dapi = rng.normal(loc=2.8, scale=0.35, size=adata.n_obs).astype(np.float32)

    obs["Mean.PanCK"] = np.clip(15.0 + 18.0 * panck + rng.normal(0.0, 1.2, adata.n_obs), 0.0, None).astype(np.float32)
    obs["Mean.CD45"] = np.clip(12.0 + 18.0 * cd45 + rng.normal(0.0, 1.2, adata.n_obs), 0.0, None).astype(np.float32)
    obs["Mean.CD3"] = np.clip(10.0 + 20.0 * cd3 + rng.normal(0.0, 1.2, adata.n_obs), 0.0, None).astype(np.float32)
    obs["Mean.DAPI"] = np.clip(dapi, 0.0, None).astype(np.float32)
    obs["Max.PanCK"] = (obs["Mean.PanCK"].to_numpy(dtype=np.float32) * rng.uniform(1.15, 1.55, size=adata.n_obs)).astype(np.float32)
    obs["Max.CD45"] = (obs["Mean.CD45"].to_numpy(dtype=np.float32) * rng.uniform(1.15, 1.55, size=adata.n_obs)).astype(np.float32)
    obs["Max.CD3"] = (obs["Mean.CD3"].to_numpy(dtype=np.float32) * rng.uniform(1.15, 1.55, size=adata.n_obs)).astype(np.float32)
    obs["Max.DAPI"] = (obs["Mean.DAPI"].to_numpy(dtype=np.float32) * rng.uniform(1.15, 1.55, size=adata.n_obs)).astype(np.float32)
    obs["Mean.MembraneStain"] = np.clip(8.0 + 0.35 * obs["Mean.PanCK"].to_numpy(dtype=np.float32) + rng.normal(0.0, 1.0, adata.n_obs), 0.0, None).astype(np.float32)
    obs["Max.MembraneStain"] = (obs["Mean.MembraneStain"].to_numpy(dtype=np.float32) * rng.uniform(1.10, 1.50, size=adata.n_obs)).astype(np.float32)
    obs["CenterX_global_px"] = (4000.0 + 1800.0 * obs["x_norm"].to_numpy(dtype=np.float32)).astype(np.float32)
    obs["CenterY_global_px"] = (4000.0 + 1800.0 * obs["y_norm"].to_numpy(dtype=np.float32)).astype(np.float32)


def build_anndata(
    counts: np.ndarray,
    obs: pd.DataFrame,
    gene_panel_var: pd.DataFrame,
    expression_var: pd.DataFrame,
    config: SimulationConfig,
    rng: np.random.Generator,
) -> ad.AnnData:
    """Construct the final stage-1 AnnData object."""

    var = gene_panel_var.join(expression_var, how="left")
    adata = ad.AnnData(X=counts.astype(np.float32), obs=obs.copy(), var=var)
    adata.layers["counts"] = counts.astype(np.int32)
    adata.layers["raw"] = counts.astype(np.int32)
    adata.layers["log1p_cp10k"] = compute_log1p_cp10k(counts)
    adata.obsm["spatial"] = adata.obs[["x", "y"]].to_numpy(dtype=np.float32)
    score_programs(adata)
    simulate_protein_like_metadata(adata, rng)

    adata.uns["simulation"] = {
        "design": {
            "layout": (
                "NSCLC-like synthetic architecture with irregular tumor nests, invasive boundary, "
                "vascular corridors, TLS pockets, macrophage arcs, neutrophil hot spots, and stromal perimeter."
            ),
            "labels": "Fine-grained 22-cell-type vocabulary and 9 niche vocabulary derived from local CosMX-style data.",
            "pseudotime_truth": "latent_progression increases from outer stroma toward tumor interior.",
        },
        "cell_type_markers": CELL_TYPE_MARKERS,
        "program_genes": PROGRAM_GENES,
        "config": asdict(config),
    }
    return adata


def make_output_dirs(config: SimulationConfig) -> Tuple[Path, Path]:
    """Create stage-1 output directories."""

    run_dir = Path(config.processed_root) / config.run_name
    figure_dir = Path(config.figure_root) / config.run_name
    run_dir.mkdir(parents=True, exist_ok=True)
    figure_dir.mkdir(parents=True, exist_ok=True)
    return run_dir, figure_dir


def save_spatial_preview(adata: ad.AnnData, figure_dir: Path) -> None:
    """Save a quick preview of the synthetic tissue layout."""

    import matplotlib.pyplot as plt

    spatial = np.asarray(adata.obsm["spatial"], dtype=np.float32)
    figure_specs = [
        ("author_cell_type", "Synthetic tissue by fine cell type"),
        ("niche", "Synthetic tissue by niche"),
    ]

    fig, axes = plt.subplots(1, 2, figsize=(15, 5.5))
    for ax, (column, title) in zip(axes, figure_specs):
        labels = adata.obs[column].astype(str).to_numpy()
        unique_labels = pd.unique(labels)
        cmap = plt.cm.get_cmap("tab20", len(unique_labels))
        for idx, label in enumerate(unique_labels):
            mask = labels == label
            ax.scatter(spatial[mask, 0], spatial[mask, 1], s=8, alpha=0.82, color=cmap(idx), label=str(label))
        ax.set_title(title)
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ax.invert_yaxis()
        ax.legend(frameon=False, fontsize=7, loc="best", ncol=2)

    fig.tight_layout()
    fig.savefig(figure_dir / "synthetic_spatial_overview.png", dpi=220, bbox_inches="tight")
    plt.close(fig)


def write_stage2_command(run_dir: Path, dataset_path: Path) -> str:
    """Write a helper file showing the stage-2 Nicheformer command."""

    output_prefix = run_dir / "synthetic_nicheformer_embedding"
    command = (
        f"python scripts/run_local_nichformer.py "
        f"--input {dataset_path} "
        f"--output-prefix {output_prefix} "
        f"--counts-layer counts "
        f"--local-files-only "
        f"--h5ad-output full "
        f"--save-csv"
    )
    (run_dir / "run_stage2_nicheformer_command.txt").write_text(command + "\n", encoding="utf-8")
    return command


def save_metadata_json(config: SimulationConfig, run_dir: Path, dataset_path: Path, stage2_command: str) -> None:
    """Write a compact manifest describing the stage-1 outputs."""

    manifest = {
        "config": asdict(config),
        "stage_outputs": {
            "dataset_h5ad": str(dataset_path),
            "cell_metadata_csv": str(run_dir / "cell_metadata.csv"),
            "gene_metadata_csv": str(run_dir / "gene_metadata.csv"),
            "stage2_command_file": str(run_dir / "run_stage2_nicheformer_command.txt"),
        },
        "local_reference_inspiration": {
            "fine_cell_types": list(FINE_CELL_TYPES),
            "niches": list(NICHE_TYPES),
        },
        "stage2_nicheformer_command": stage2_command,
    }
    with open(run_dir / "simulation_metadata.json", "w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2)


def parse_args() -> SimulationConfig:
    """Parse CLI arguments into a SimulationConfig."""

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-name", default=SimulationConfig.run_name)
    parser.add_argument("--random-seed", type=int, default=SimulationConfig.random_seed)
    parser.add_argument("--n-cells", type=int, default=SimulationConfig.n_cells)
    parser.add_argument("--n-genes", type=int, default=SimulationConfig.n_genes)
    parser.add_argument("--processed-root", default=SimulationConfig.processed_root)
    parser.add_argument("--figure-root", default=SimulationConfig.figure_root)
    parser.add_argument("--sample-id", default=SimulationConfig.sample_id)
    parser.add_argument("--batch-id", default=SimulationConfig.batch_id)
    parser.add_argument("--specie", default=SimulationConfig.specie)
    parser.add_argument("--assay", default=SimulationConfig.assay)
    parser.add_argument("--modality", default=SimulationConfig.modality)
    parser.add_argument(
        "--nicheformer-reference-h5ad",
        default=SimulationConfig.nicheformer_reference_h5ad,
        help="Optional local reference AnnData used to maximize overlap with the Nicheformer model genes.",
    )
    parser.add_argument("--skip-preview-figure", action="store_true")
    args = parser.parse_args()

    return SimulationConfig(
        run_name=args.run_name,
        random_seed=args.random_seed,
        n_cells=args.n_cells,
        n_genes=args.n_genes,
        sample_id=args.sample_id,
        batch_id=args.batch_id,
        specie=args.specie,
        assay=args.assay,
        modality=args.modality,
        processed_root=args.processed_root,
        figure_root=args.figure_root,
        nicheformer_reference_h5ad=args.nicheformer_reference_h5ad,
        generate_preview_figure=not args.skip_preview_figure,
    )


def main() -> None:
    """Generate and save the synthetic dataset for staged downstream analysis."""

    config = parse_args()
    rng = np.random.default_rng(config.random_seed)
    print(f"[info] parsed args for run_name={config.run_name}", flush=True)
    run_dir, figure_dir = make_output_dirs(config)
    print(f"[info] output directory ready: {run_dir}", flush=True)

    print("[info] building gene panel", flush=True)
    genes, gene_panel_var = build_gene_panel(config)
    print(f"[info] gene panel ready with {len(genes)} genes", flush=True)

    print("[info] generating spatial metadata", flush=True)
    obs = generate_spatial_metadata(config, rng)
    print(f"[info] spatial metadata ready with {obs.shape[0]} cells", flush=True)
    print("[info] cell-type composition preview:", flush=True)
    print(obs["author_cell_type"].astype(str).value_counts().head(12).to_string(), flush=True)

    print("[info] simulating expression matrix", flush=True)
    counts, expression_var = simulate_expression(obs, genes, config, rng)
    print(f"[info] expression matrix ready with shape {counts.shape}", flush=True)

    print("[info] building AnnData object", flush=True)
    adata = build_anndata(counts, obs, gene_panel_var, expression_var, config, rng)

    dataset_path = run_dir / "synthetic_spatial_dataset.h5ad"
    print(f"[info] writing dataset to {dataset_path}", flush=True)
    adata.write_h5ad(dataset_path)
    adata.obs.to_csv(run_dir / "cell_metadata.csv")
    pd.DataFrame(adata.var).to_csv(run_dir / "gene_metadata.csv")

    if config.generate_preview_figure:
        print("[info] saving preview figure", flush=True)
        save_spatial_preview(adata, figure_dir)

    print("[info] writing stage-2 helper files", flush=True)
    stage2_command = write_stage2_command(run_dir, dataset_path)
    save_metadata_json(config, run_dir, dataset_path, stage2_command)

    print(f"[done] wrote synthetic dataset to: {dataset_path}", flush=True)
    print(f"[done] wrote cell metadata to: {run_dir / 'cell_metadata.csv'}", flush=True)
    print(f"[done] wrote gene metadata to: {run_dir / 'gene_metadata.csv'}", flush=True)
    print(f"[done] wrote metadata manifest to: {run_dir / 'simulation_metadata.json'}", flush=True)
    if config.generate_preview_figure:
        print(f"[done] wrote preview figure to: {figure_dir / 'synthetic_spatial_overview.png'}", flush=True)
    print(f"[info] next run stage 2 with: {stage2_command}", flush=True)


if __name__ == "__main__":
    main()
