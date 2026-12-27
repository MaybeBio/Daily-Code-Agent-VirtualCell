"""Pre-registered 8 um Visium HD spatial compartment validation (GSE326094).

Implements ``PREREG-SPATIAL-NICHE-2026-V1`` (sealed in
``forecasts/spatial-visium-preregistration.sha256``) before inspecting
``matrix.mtx.gz`` in ``GSE326094_RAW.tar``.

Tests four pre-registered anatomical spatial hypotheses in intact human
vitiligo skin at native 8 um resolution, 32 um (4x4) macro-tiles, and
autocorrelation-controlled 256 um (32x32) spatial blocks:
- S1: Dermal vascular ``S1PR1`` compartmentalization (3rd orthogonal modality
      after bulk 1 mm biopsy and dissociated single-cell RNA-seq).
- S2: Spatial epidermal/appendageal localization of locked 12-gene ``S_McSC``
      and quantifiability inside pigment-depleted (``MEL_DIFF == 0``) zones.
- S3: Spatial proximity of chemokine/cytotoxic interface
      (``CXCL9 + CXCL10 + CD8A``) to the dermo-epidermal junction.
- S4: Laminin-332 (``LAMA3/LAMB3/LAMC2``) basement-membrane axis enrichment
      and block-level co-localization with pigment, ``S_McSC``, chemokine,
      and ``PDE4B`` axes.
"""

from __future__ import annotations

import gzip
import io
import math
import re
import tarfile
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np
from scipy.io import mmread
from scipy.sparse import csc_array
from scipy.spatial import cKDTree
from scipy.stats import binomtest, mannwhitneyu, spearmanr, wilcoxon

from vitiligo.models.follicular_score import MCSC_CORE_GENES, MEL_DIFF_GENES
from vitiligo.models.trm_deconvolution import ENDO_PRIMARY, ENDO_SUPPORT
from vitiligo.models.trm_score import CIRCULATING_EGRESS_GENES, HOUSEKEEPING_GENES, TRM_CORE_GENES

DEFAULT_GSE326094_TAR = Path("data/geo/GSE326094/GSE326094_RAW.tar")
DEFAULT_PREREG_DOC = Path("docs/durability/spatial-visium-preregistration.md")
DEFAULT_PREREG_SEAL = Path("forecasts/spatial-visium-preregistration.sha256")
DEFAULT_OUTPUT_JSON = Path("docs/durability/data/spatial-visium-validation.json")

BIN_SIZE_UM = 8.0
TILE_BIN_FACTOR = 4  # 4x4 8 um bins -> 32 um x 32 um tiles
TILE_SIZE_UM = BIN_SIZE_UM * TILE_BIN_FACTOR  # 32.0 um
BLOCK_TILE_FACTOR = 8  # 8x8 32 um tiles -> 256 um x 256 um spatial blocks
MAP_TILE_FACTOR = 2  # 2x2 32 um tiles -> 64 um x 64 um summary grid for plotting
MIN_TILE_UMI = 100.0

EPI_GENES: tuple[str, ...] = ("KRT14", "KRT5", "KRT10", "KRT1")
ENDO_GENES: tuple[str, ...] = (ENDO_PRIMARY, *ENDO_SUPPORT)  # PECAM1, CLDN5, CDH5, VWF
FIBRO_GENES: tuple[str, ...] = ("COL1A1", "COL1A2", "DCN", "LUM")
TCELL_GENES: tuple[str, ...] = ("CD3D", "CD3E", "CD8A")
LAM332_GENES: tuple[str, ...] = ("LAMA3", "LAMB3", "LAMC2")
INTEGRIN_GENES: tuple[str, ...] = ("ITGA6", "ITGB4")
CHEMOKINE_INTERFACE_GENES: tuple[str, ...] = ("CXCL9", "CXCL10", "CD8A")
EXTRA_GENES: tuple[str, ...] = ("IL15", "PDE4B")

ALL_SPATIAL_TRACKED_GENES: frozenset[str] = frozenset(
    EPI_GENES
    + ENDO_GENES
    + FIBRO_GENES
    + TCELL_GENES
    + TRM_CORE_GENES
    + CIRCULATING_EGRESS_GENES
    + HOUSEKEEPING_GENES
    + MCSC_CORE_GENES
    + MEL_DIFF_GENES
    + LAM332_GENES
    + INTEGRIN_GENES
    + EXTRA_GENES
)

_VISIUM_HD_BARCODE_RE = re.compile(r"^s_\d+um_(\d+)_(\d+)(?:-\d+)?$")

ZONES: tuple[str, ...] = ("epidermis", "dermal_vascular", "dermal_stroma", "other")


@dataclass(frozen=True)
class VisiumHDTrackedData:
    """Compact tracked-gene representation of a Visium HD 8 um tissue section."""

    sample_id: str
    n_bins: int
    rows_8um: np.ndarray  # int32 shape (n_bins,)
    cols_8um: np.ndarray  # int32 shape (n_bins,)
    total_umi_8um: np.ndarray  # float64 shape (n_bins,)
    gene_counts_8um: dict[str, np.ndarray]  # gene -> float64 shape (n_bins,)
    probe_presence: dict[str, list[str]]  # panel_name -> present genes
    probe_missing: dict[str, list[str]]  # panel_name -> missing genes


def parse_visium_hd_barcodes(barcodes: list[str]) -> tuple[np.ndarray, np.ndarray]:
    """Parse ``s_008um_{row:05d}_{col:05d}-1`` barcodes into integer ``(row, col)`` arrays."""
    rows = np.empty(len(barcodes), dtype=np.int32)
    cols = np.empty(len(barcodes), dtype=np.int32)
    for i, bc in enumerate(barcodes):
        m = _VISIUM_HD_BARCODE_RE.match(bc.strip())
        if not m:
            raise ValueError(f"Unrecognized Visium HD barcode format: {bc!r}")
        rows[i] = int(m.group(1))
        cols[i] = int(m.group(2))
    return rows, cols


def extract_tracked_visium_hd(
    *,
    sample_id: str,
    barcodes: list[str],
    gene_symbols: list[str],
    count_matrix: csc_array,
) -> VisiumHDTrackedData:
    """Extract total UMIs and tracked gene vectors from a 10x Visium HD matrix."""
    rows, cols = parse_visium_hd_barcodes(barcodes)
    n_bins = int(count_matrix.shape[1])
    if n_bins != len(barcodes):
        raise ValueError(f"Matrix columns ({n_bins}) != barcodes ({len(barcodes)})")

    total_umi = np.asarray(count_matrix.sum(axis=0), dtype=np.float64).ravel()

    gene_rows: dict[str, list[int]] = {}
    all_syms: set[str] = set()
    for idx, sym in enumerate(gene_symbols):
        up = sym.strip().upper()
        all_syms.add(up)
        if up in ALL_SPATIAL_TRACKED_GENES:
            gene_rows.setdefault(up, []).append(idx)

    gene_counts: dict[str, np.ndarray] = {}
    for g in sorted(ALL_SPATIAL_TRACKED_GENES):
        rlist = gene_rows.get(g)
        if not rlist:
            gene_counts[g] = np.zeros(n_bins, dtype=np.float64)
        elif len(rlist) == 1:
            gene_counts[g] = np.asarray(
                count_matrix[rlist[0], :].toarray(), dtype=np.float64
            ).ravel()
        else:
            gene_counts[g] = np.asarray(
                count_matrix[rlist, :].sum(axis=0), dtype=np.float64
            ).ravel()

    panels = {
        "TRM_CORE_GENES": TRM_CORE_GENES,
        "CIRCULATING_EGRESS_GENES": CIRCULATING_EGRESS_GENES,
        "HOUSEKEEPING_GENES": HOUSEKEEPING_GENES,
        "MCSC_CORE_GENES": MCSC_CORE_GENES,
        "MEL_DIFF_GENES": MEL_DIFF_GENES,
        "ENDO_GENES": ENDO_GENES,
        "EPI_GENES": EPI_GENES,
        "FIBRO_GENES": FIBRO_GENES,
        "LAM332_GENES": LAM332_GENES,
    }
    probe_presence = {k: [g for g in gs if g in all_syms] for k, gs in panels.items()}
    probe_missing = {k: [g for g in gs if g not in all_syms] for k, gs in panels.items()}

    return VisiumHDTrackedData(
        sample_id=sample_id,
        n_bins=n_bins,
        rows_8um=rows,
        cols_8um=cols,
        total_umi_8um=total_umi,
        gene_counts_8um=gene_counts,
        probe_presence=probe_presence,
        probe_missing=probe_missing,
    )


def load_gse326094_visium_hd(
    tar_path: Path = DEFAULT_GSE326094_TAR,
) -> VisiumHDTrackedData:
    """Stream the 8 um Visium HD matrix directly from ``GSE326094_RAW.tar``."""
    if not tar_path.is_file():
        raise FileNotFoundError(f"Missing GSE326094 archive: {tar_path}")

    with tarfile.open(tar_path, "r") as outer:
        tar_members = [
            m for m in outer.getmembers() if m.isfile() and m.name.endswith("_processed.tar.gz")
        ]
        if not tar_members:
            raise FileNotFoundError(f"No *_processed.tar.gz found inside {tar_path}")
        inner_member = tar_members[0]
        sample_id = Path(inner_member.name).name.replace("_processed.tar.gz", "")
        inner_fh = outer.extractfile(inner_member)
        if inner_fh is None:
            raise RuntimeError(f"Could not extract {inner_member.name}")
        inner_bytes = inner_fh.read()

    bc_bytes: bytes | None = None
    feat_bytes: bytes | None = None
    mtx_bytes: bytes | None = None
    with tarfile.open(fileobj=io.BytesIO(inner_bytes), mode="r:gz") as inner:
        for im in inner.getmembers():
            if not im.isfile():
                continue
            low = Path(im.name).name.lower()
            if low == "barcodes.tsv.gz":
                fh = inner.extractfile(im)
                if fh is not None:
                    bc_bytes = fh.read()
            elif low == "features.tsv.gz":
                fh = inner.extractfile(im)
                if fh is not None:
                    feat_bytes = fh.read()
            elif low == "matrix.mtx.gz":
                fh = inner.extractfile(im)
                if fh is not None:
                    mtx_bytes = fh.read()

    if bc_bytes is None or feat_bytes is None or mtx_bytes is None:
        raise RuntimeError(f"Incomplete Visium HD matrix files inside {inner_member.name}")

    with gzip.GzipFile(fileobj=io.BytesIO(bc_bytes), mode="rb") as gz_b:
        barcodes = [line.decode("utf-8", errors="replace").strip() for line in gz_b if line.strip()]
    with gzip.GzipFile(fileobj=io.BytesIO(feat_bytes), mode="rb") as gz_f:
        gene_symbols = [
            (parts[1] if len(parts) >= 2 else parts[0]).strip().upper()
            for line in gz_f
            if (parts := line.decode("utf-8", errors="replace").rstrip("\r\n").split("\t"))
        ]
    with gzip.GzipFile(fileobj=io.BytesIO(mtx_bytes), mode="rb") as gz_m:
        mat = csc_array(mmread(gz_m, spmatrix=False), dtype=np.float64)

    return extract_tracked_visium_hd(
        sample_id=sample_id,
        barcodes=barcodes,
        gene_symbols=gene_symbols,
        count_matrix=mat,
    )


def _sum_panel(counts: dict[str, np.ndarray], genes: tuple[str, ...]) -> np.ndarray:
    n = len(next(iter(counts.values())))
    out = np.zeros(n, dtype=np.float64)
    for g in genes:
        if g in counts:
            out += counts[g]
    return out


def _paired_block_wilcoxon(
    block_ids: np.ndarray,
    values: np.ndarray,
    mask_a: np.ndarray,
    mask_b: np.ndarray,
    *,
    alternative: str = "greater",
) -> dict[str, Any]:
    """Compute paired within-256-um-block Wilcoxon test (group A vs group B)."""
    uniq_blocks = np.unique(block_ids[mask_a | mask_b])
    vals_a: list[float] = []
    vals_b: list[float] = []
    for bid in uniq_blocks:
        in_b = block_ids == bid
        ma = in_b & mask_a
        mb = in_b & mask_b
        if np.any(ma) and np.any(mb):
            vals_a.append(float(np.mean(values[ma])))
            vals_b.append(float(np.mean(values[mb])))

    n_blocks = len(vals_a)
    if n_blocks == 0:
        return {
            "n_paired_blocks": 0,
            "mean_a": float("nan"),
            "mean_b": float("nan"),
            "median_diff": float("nan"),
            "frac_a_gt_b": float("nan"),
            "p_value": 1.0,
        }

    arr_a = np.asarray(vals_a, dtype=np.float64)
    arr_b = np.asarray(vals_b, dtype=np.float64)
    diffs = arr_a - arr_b
    non_zero = diffs[diffs != 0.0]
    if len(non_zero) == 0:
        p_val = 1.0
    else:
        res = wilcoxon(arr_a, arr_b, alternative=alternative, zero_method="wilcox")
        p_val = float(res.pvalue)
    frac_pos = (
        float(np.mean(diffs > 0.0)) if alternative == "greater" else float(np.mean(diffs < 0.0))
    )
    return {
        "n_paired_blocks": n_blocks,
        "mean_a": float(np.mean(arr_a)),
        "mean_b": float(np.mean(arr_b)),
        "median_a": float(np.median(arr_a)),
        "median_b": float(np.median(arr_b)),
        "median_diff": float(np.median(diffs)),
        "frac_expected_direction": frac_pos,
        "p_value": p_val,
    }


def _safe_mw(a: np.ndarray, b: np.ndarray, *, alternative: str = "greater") -> tuple[float, float]:
    if len(a) == 0 or len(b) == 0:
        return float("nan"), 1.0
    res = mannwhitneyu(a, b, alternative=alternative)
    return float(res.statistic), float(res.pvalue)


def _safe_spearman(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    if len(x) < 3 or np.std(x) == 0.0 or np.std(y) == 0.0:
        return float("nan"), 1.0
    res = spearmanr(x, y)
    return float(res.statistic), float(res.pvalue)


def evaluate_spatial_visium(
    data: VisiumHDTrackedData,
    *,
    prereg_sha256: str,
) -> dict[str, Any]:
    """Run all pre-registered spatial compartment tests on a Visium HD section."""
    # --- 1. Native 8 um subcellular co-expression (S1b) ---
    s1pr1_8 = data.gene_counts_8um["S1PR1"]
    endo_8 = _sum_panel(data.gene_counts_8um, ENDO_GENES)
    tcell_8 = _sum_panel(data.gene_counts_8um, TCELL_GENES)
    epi_8 = _sum_panel(data.gene_counts_8um, EPI_GENES)
    fibro_8 = _sum_panel(data.gene_counts_8um, FIBRO_GENES)

    s1pr1_pos_8 = s1pr1_8 >= 1.0
    n_s1pr1_bins_8 = int(np.sum(s1pr1_pos_8))
    total_s1pr1_umi_8 = float(np.sum(s1pr1_8))
    n_s1pr1_and_endo = int(np.sum(s1pr1_pos_8 & (endo_8 >= 1.0)))
    n_s1pr1_and_tcell = int(np.sum(s1pr1_pos_8 & (tcell_8 >= 1.0)))
    n_s1pr1_and_epi = int(np.sum(s1pr1_pos_8 & (epi_8 >= 1.0)))
    n_s1pr1_and_fibro = int(np.sum(s1pr1_pos_8 & (fibro_8 >= 1.0)))

    n_endo_only = int(np.sum(s1pr1_pos_8 & (endo_8 >= 1.0) & (tcell_8 == 0.0)))
    n_tcell_only = int(np.sum(s1pr1_pos_8 & (tcell_8 >= 1.0) & (endo_8 == 0.0)))
    disc_total = n_endo_only + n_tcell_only
    s1b_p = (
        float(binomtest(n_endo_only, disc_total, p=0.5, alternative="greater").pvalue)
        if disc_total > 0
        else 1.0
    )
    frac_endo_8 = n_s1pr1_and_endo / n_s1pr1_bins_8 if n_s1pr1_bins_8 > 0 else 0.0
    frac_tcell_8 = n_s1pr1_and_tcell / n_s1pr1_bins_8 if n_s1pr1_bins_8 > 0 else 0.0
    s1b_ratio: float | None = frac_endo_8 / frac_tcell_8 if frac_tcell_8 > 0.0 else None
    s1b_pass = bool(
        ((s1b_ratio is None and frac_endo_8 > 0.0) or (s1b_ratio is not None and s1b_ratio >= 3.0))
        and (s1b_p < 1e-6)
    )

    # --- 2. Aggregate 4x4 -> 32 um x 32 um spatial macro-tiles ---
    tile_r_all = data.rows_8um // TILE_BIN_FACTOR
    tile_c_all = data.cols_8um // TILE_BIN_FACTOR
    # Encode (tile_r, tile_c) into unique int64 keys
    c_stride = int(tile_c_all.max()) + 1 if len(tile_c_all) else 1
    tile_keys = tile_r_all.astype(np.int64) * c_stride + tile_c_all.astype(np.int64)
    uniq_keys, inv = np.unique(tile_keys, return_inverse=True)
    n_tiles_raw = len(uniq_keys)
    tile_r_raw = (uniq_keys // c_stride).astype(np.int32)
    tile_c_raw = (uniq_keys % c_stride).astype(np.int32)

    tile_total_umi_raw = np.bincount(inv, weights=data.total_umi_8um, minlength=n_tiles_raw)
    qc_mask = tile_total_umi_raw >= MIN_TILE_UMI
    n_tiles_qc = int(np.sum(qc_mask))

    tile_r = tile_r_raw[qc_mask]
    tile_c = tile_c_raw[qc_mask]
    tile_total_umi = tile_total_umi_raw[qc_mask]

    tile_genes: dict[str, np.ndarray] = {}
    for g, vec8 in data.gene_counts_8um.items():
        agg = np.bincount(inv, weights=vec8, minlength=n_tiles_raw)
        tile_genes[g] = agg[qc_mask]

    # Panel sums & CP10K at 32 um tile resolution
    umi_epi = _sum_panel(tile_genes, EPI_GENES)
    umi_endo = _sum_panel(tile_genes, ENDO_GENES)
    umi_fibro = _sum_panel(tile_genes, FIBRO_GENES)
    umi_mel_diff = _sum_panel(tile_genes, MEL_DIFF_GENES)
    umi_lam332 = _sum_panel(tile_genes, LAM332_GENES)
    umi_chem = _sum_panel(tile_genes, CHEMOKINE_INTERFACE_GENES)
    umi_cxcl = tile_genes["CXCL9"] + tile_genes["CXCL10"]
    umi_s1pr1 = tile_genes["S1PR1"]

    cp10k_scale = 10_000.0 / np.maximum(tile_total_umi, 1.0)
    cp10k_s1pr1 = umi_s1pr1 * cp10k_scale
    cp10k_lam332 = umi_lam332 * cp10k_scale
    cp10k_mel_diff = umi_mel_diff * cp10k_scale
    cp10k_cxcl = umi_cxcl * cp10k_scale
    cp10k_pde4b = tile_genes["PDE4B"] * cp10k_scale

    # Locked 12-gene S_McSC_spatial (housekeeping-free log2(1 + CP10K))
    mcsc_mat = np.vstack([np.log2(1.0 + tile_genes[g] * cp10k_scale) for g in MCSC_CORE_GENES])
    s_mcsc_spatial = np.mean(mcsc_mat, axis=0)

    # Mutually exclusive tissue zone partition
    is_epi = (umi_epi >= 5.0) & (umi_epi > umi_fibro) & (umi_epi > umi_endo)
    is_vasc = (~is_epi) & (umi_endo >= 2.0)
    is_stroma = (~is_epi) & (~is_vasc) & (umi_fibro >= 5.0)
    is_other = (~is_epi) & (~is_vasc) & (~is_stroma)

    zone_masks = {
        "epidermis": is_epi,
        "dermal_vascular": is_vasc,
        "dermal_stroma": is_stroma,
        "other": is_other,
    }
    zone_counts = {z: int(np.sum(m)) for z, m in zone_masks.items()}

    # Physical Euclidean distance from each tile to nearest epidermis tile (in um)
    coords = np.column_stack([tile_r.astype(np.float64), tile_c.astype(np.float64)])
    if np.any(is_epi):
        epi_tree = cKDTree(coords[is_epi])
        dists_tiles, _ = epi_tree.query(coords, k=1)
        dist_um = np.asarray(dists_tiles, dtype=np.float64) * TILE_SIZE_UM
    else:
        dist_um = np.full(n_tiles_qc, float("nan"), dtype=np.float64)

    # Spatial macro-block IDs (256 um x 256 um = 8x8 tiles)
    blk_r = tile_r // BLOCK_TILE_FACTOR
    blk_c = tile_c // BLOCK_TILE_FACTOR
    blk_stride = int(blk_c.max()) + 1 if n_tiles_qc else 1
    block_ids = blk_r.astype(np.int64) * blk_stride + blk_c.astype(np.int64)

    # --- 3. S1a & S1c: Dermal vascular S1PR1 enrichment & depth gradient ---
    s1pr1_vasc = cp10k_s1pr1[is_vasc]
    s1pr1_epi = cp10k_s1pr1[is_epi]
    s1pr1_stroma = cp10k_s1pr1[is_stroma]
    mean_s1pr1_vasc = float(np.mean(s1pr1_vasc)) if len(s1pr1_vasc) else 0.0
    mean_s1pr1_epi = float(np.mean(s1pr1_epi)) if len(s1pr1_epi) else 0.0
    mean_s1pr1_stroma = float(np.mean(s1pr1_stroma)) if len(s1pr1_stroma) else 0.0
    s1a_ratio: float | None = mean_s1pr1_vasc / mean_s1pr1_epi if mean_s1pr1_epi > 0.0 else None
    s1a_mw_u, s1a_mw_p = _safe_mw(s1pr1_vasc, s1pr1_epi, alternative="greater")
    s1a_block = _paired_block_wilcoxon(
        block_ids, cp10k_s1pr1, is_vasc, is_epi, alternative="greater"
    )
    s1a_pass = bool(
        (
            (s1a_ratio is None and mean_s1pr1_vasc > 0.0)
            or (s1a_ratio is not None and s1a_ratio >= 3.0)
        )
        and (s1a_mw_p < 1e-6)
        and (s1a_block["p_value"] < 0.01)
    )

    total_s1pr1_qc = float(np.sum(umi_s1pr1))
    s1pr1_umi_by_zone = {z: float(np.sum(umi_s1pr1[m])) for z, m in zone_masks.items()}
    s1pr1_frac_by_zone = {
        z: (v / total_s1pr1_qc if total_s1pr1_qc > 0.0 else 0.0)
        for z, v in s1pr1_umi_by_zone.items()
    }
    s1pr1_pos_tile = umi_s1pr1 >= 1.0
    s1pr1_pos_dists = dist_um[s1pr1_pos_tile]
    med_s1pr1_dist_um = float(np.median(s1pr1_pos_dists)) if len(s1pr1_pos_dists) else float("nan")
    mean_s1pr1_dist_um = float(np.mean(s1pr1_pos_dists)) if len(s1pr1_pos_dists) else float("nan")
    s1c_pass = bool(
        (s1pr1_frac_by_zone["epidermis"] < 0.20)
        and (not math.isnan(med_s1pr1_dist_um))
        and (med_s1pr1_dist_um > TILE_SIZE_UM)
    )

    # Depth-binned profile (0, 32-64, 64-128, 128-256, 256-512, >512 um)
    depth_bins_spec: list[tuple[str, float, float]] = [
        ("Epidermis (0 um)", -0.1, 0.1),
        ("Papillary 1 (32-64 um)", 0.1, 64.1),
        ("Papillary 2 (64-128 um)", 64.1, 128.1),
        ("Upper Reticular (128-256 um)", 128.1, 256.1),
        ("Mid Reticular (256-512 um)", 256.1, 512.1),
        ("Deep Dermis (>512 um)", 512.1, 1e9),
    ]
    depth_profile: list[dict[str, Any]] = []
    for label, lo, hi in depth_bins_spec:
        dm = (dist_um > lo) & (dist_um <= hi)
        n_d = int(np.sum(dm))
        depth_profile.append(
            {
                "bin": label,
                "n_tiles": n_d,
                "mean_s1pr1_cp10k": float(np.mean(cp10k_s1pr1[dm])) if n_d else 0.0,
                "mean_endo_cp10k": float(np.mean((umi_endo * cp10k_scale)[dm])) if n_d else 0.0,
                "mean_s_mcsc_spatial": float(np.mean(s_mcsc_spatial[dm])) if n_d else 0.0,
                "mean_mel_diff_cp10k": float(np.mean(cp10k_mel_diff[dm])) if n_d else 0.0,
                "mean_lam332_cp10k": float(np.mean(cp10k_lam332[dm])) if n_d else 0.0,
                "frac_chemokine_pos": float(np.mean(umi_chem[dm] >= 1.0)) if n_d else 0.0,
            }
        )

    # --- 4. S2: Spatial S_McSC localization & pigment-depleted niche ---
    mcsc_epi = s_mcsc_spatial[is_epi]
    mcsc_stroma = s_mcsc_spatial[is_stroma]
    s2a_mw_u, s2a_mw_p = _safe_mw(mcsc_epi, mcsc_stroma, alternative="greater")
    s2a_block = _paired_block_wilcoxon(
        block_ids, s_mcsc_spatial, is_epi, is_stroma, alternative="greater"
    )
    s2a_pass = bool((s2a_mw_p < 1e-6) and (s2a_block["p_value"] < 0.01))

    epi_pigment_depleted = is_epi & (umi_mel_diff == 0.0)
    epi_pigment_retained = is_epi & (umi_mel_diff >= 2.0)
    s2b_mw_u, s2b_mw_p = _safe_mw(
        s_mcsc_spatial[epi_pigment_retained],
        s_mcsc_spatial[epi_pigment_depleted],
        alternative="greater",
    )
    mcsc_gene_detection_depleted = {
        g: {
            "frac_tiles_pos": (
                float(np.mean(tile_genes[g][epi_pigment_depleted] >= 1.0))
                if np.any(epi_pigment_depleted)
                else 0.0
            ),
            "mean_cp10k": (
                float(np.mean((tile_genes[g] * cp10k_scale)[epi_pigment_depleted]))
                if np.any(epi_pigment_depleted)
                else 0.0
            ),
        }
        for g in MCSC_CORE_GENES
    }
    mcsc_gene_detection_retained = {
        g: {
            "frac_tiles_pos": (
                float(np.mean(tile_genes[g][epi_pigment_retained] >= 1.0))
                if np.any(epi_pigment_retained)
                else 0.0
            ),
            "mean_cp10k": (
                float(np.mean((tile_genes[g] * cp10k_scale)[epi_pigment_retained]))
                if np.any(epi_pigment_retained)
                else 0.0
            ),
        }
        for g in MCSC_CORE_GENES
    }

    # --- 5. S3: Chemokine/TRM interface proximity to epidermis ---
    non_epi = ~is_epi
    chem_pos_dermal = non_epi & (umi_chem >= 1.0)
    chem_neg_dermal = non_epi & (umi_chem == 0.0)
    s3_mw_u, s3_mw_p = _safe_mw(
        dist_um[chem_pos_dermal], dist_um[chem_neg_dermal], alternative="less"
    )
    s3_block = _paired_block_wilcoxon(
        block_ids, dist_um, chem_pos_dermal, chem_neg_dermal, alternative="less"
    )
    s3_pass = bool((s3_mw_p < 0.01) and (s3_block["p_value"] < 0.05))

    # --- 6. S4: Laminin-332 basement-membrane axis ---
    lam_epi = cp10k_lam332[is_epi]
    lam_stroma = cp10k_lam332[is_stroma]
    s4_mw_u, s4_mw_p = _safe_mw(lam_epi, lam_stroma, alternative="greater")
    s4_block = _paired_block_wilcoxon(
        block_ids, cp10k_lam332, is_epi, is_stroma, alternative="greater"
    )

    # Tile-level and 256 um block-level correlations within epidermis
    epi_blocks = np.unique(block_ids[is_epi])
    blk_lam: list[float] = []
    blk_mel: list[float] = []
    blk_mcsc: list[float] = []
    blk_cxcl: list[float] = []
    blk_pde4b: list[float] = []
    for bid in epi_blocks:
        m = is_epi & (block_ids == bid)
        if int(np.sum(m)) >= 3:
            blk_lam.append(float(np.mean(cp10k_lam332[m])))
            blk_mel.append(float(np.mean(cp10k_mel_diff[m])))
            blk_mcsc.append(float(np.mean(s_mcsc_spatial[m])))
            blk_cxcl.append(float(np.mean(cp10k_cxcl[m])))
            blk_pde4b.append(float(np.mean(cp10k_pde4b[m])))

    lam_correlations: dict[str, dict[str, float | int]] = {}
    for name, tile_vec, blk_vec in (
        ("mel_diff_cp10k", cp10k_mel_diff[is_epi], np.asarray(blk_mel)),
        ("s_mcsc_spatial", s_mcsc_spatial[is_epi], np.asarray(blk_mcsc)),
        ("cxcl9_10_cp10k", cp10k_cxcl[is_epi], np.asarray(blk_cxcl)),
        ("pde4b_cp10k", cp10k_pde4b[is_epi], np.asarray(blk_pde4b)),
    ):
        trho, tp = _safe_spearman(cp10k_lam332[is_epi], tile_vec)
        brho, bp = _safe_spearman(np.asarray(blk_lam), blk_vec)
        lam_correlations[name] = {
            "tile_spearman_rho": trho,
            "tile_p": tp,
            "n_epi_blocks": len(blk_lam),
            "block_spearman_rho": brho,
            "block_p": bp,
        }

    # --- 7. Compact 64 um spatial grid for deterministic SVG histology map ---
    map_r_all = tile_r // MAP_TILE_FACTOR
    map_c_all = tile_c // MAP_TILE_FACTOR
    map_stride = int(map_c_all.max()) + 1 if n_tiles_qc else 1
    map_keys = map_r_all.astype(np.int64) * map_stride + map_c_all.astype(np.int64)
    uniq_m, inv_m = np.unique(map_keys, return_inverse=True)
    n_map = len(uniq_m)
    mr = (uniq_m // map_stride).astype(np.int32)
    mc = (uniq_m % map_stride).astype(np.int32)

    m_cnt = np.bincount(inv_m, minlength=n_map).astype(np.float64)
    m_epi = np.bincount(inv_m, weights=is_epi.astype(np.float64), minlength=n_map)
    m_vasc = np.bincount(inv_m, weights=is_vasc.astype(np.float64), minlength=n_map)
    m_stroma = np.bincount(inv_m, weights=is_stroma.astype(np.float64), minlength=n_map)
    m_s1pr1 = np.bincount(inv_m, weights=cp10k_s1pr1, minlength=n_map) / np.maximum(m_cnt, 1.0)
    m_mcsc = np.bincount(inv_m, weights=s_mcsc_spatial, minlength=n_map) / np.maximum(m_cnt, 1.0)
    m_mel = np.bincount(inv_m, weights=umi_mel_diff, minlength=n_map)
    m_lam = np.bincount(inv_m, weights=cp10k_lam332, minlength=n_map) / np.maximum(m_cnt, 1.0)

    # Compact list of [r, c, zone_code (0=epi,1=vasc,2=stroma,3=other), s1pr1, mcsc, mel_umi, lam332]
    spatial_map_64um: list[list[float | int]] = []
    for idx in range(n_map):
        if m_epi[idx] >= 1.0 and m_epi[idx] >= m_vasc[idx] and m_epi[idx] >= m_stroma[idx]:
            zcode = 0
        elif m_vasc[idx] >= 1.0:
            zcode = 1
        elif m_stroma[idx] >= 1.0:
            zcode = 2
        else:
            zcode = 3
        spatial_map_64um.append(
            [
                int(mr[idx]),
                int(mc[idx]),
                zcode,
                round(float(m_s1pr1[idx]), 2),
                round(float(m_mcsc[idx]), 3),
                round(float(m_mel[idx])),
                round(float(m_lam[idx]), 2),
            ]
        )

    # --- 8. Mechanical verdicts ---
    s1_all_pass = bool(s1a_pass and s1b_pass and s1c_pass)
    s1_verdict = (
        "SPATIAL_DERMAL_VASCULAR_S1PR1_PROVEN" if s1_all_pass else "SPATIAL_S1PR1_INCONCLUSIVE"
    )
    s2_verdict = "SPATIAL_MCSC_NICHE_CONFIRMED" if s2a_pass else "SPATIAL_MCSC_NOT_CONFIRMED"
    s3_verdict = (
        "SPATIAL_JUNCTIONAL_IMMUNE_CONFIRMED" if s3_pass else "SPATIAL_IMMUNE_DIFFUSE_OR_SPARSE"
    )

    return {
        "preregistration_id": "PREREG-SPATIAL-NICHE-2026-V1",
        "preregistration_sha256": prereg_sha256,
        "generated_at": datetime.now(UTC).isoformat(),
        "dataset": {
            "series": "GSE326094",
            "sample_id": data.sample_id,
            "platform": "10x Genomics Visium HD Human FFPE (8 um bins)",
            "n_bins_8um": data.n_bins,
            "total_umis_8um": float(np.sum(data.total_umi_8um)),
            "n_tiles_32um_raw": n_tiles_raw,
            "n_tiles_32um_qc": n_tiles_qc,
            "min_tile_umi": MIN_TILE_UMI,
            "zone_counts_32um": zone_counts,
            "probe_presence": data.probe_presence,
            "probe_missing": data.probe_missing,
        },
        "s1_spatial_s1pr1": {
            "s1a_zone_enrichment": {
                "mean_s1pr1_cp10k_dermal_vascular": mean_s1pr1_vasc,
                "mean_s1pr1_cp10k_epidermis": mean_s1pr1_epi,
                "mean_s1pr1_cp10k_dermal_stroma": mean_s1pr1_stroma,
                "fold_vasc_over_epi": s1a_ratio,
                "mw_u": s1a_mw_u,
                "mw_p_one_sided": s1a_mw_p,
                "block_256um_paired": s1a_block,
                "pass": s1a_pass,
            },
            "s1b_8um_subcellular_coexpression": {
                "total_s1pr1_umi_8um": total_s1pr1_umi_8,
                "n_s1pr1_pos_bins_8um": n_s1pr1_bins_8,
                "n_coexpr_endo": n_s1pr1_and_endo,
                "n_coexpr_tcell": n_s1pr1_and_tcell,
                "n_coexpr_epi": n_s1pr1_and_epi,
                "n_coexpr_fibro": n_s1pr1_and_fibro,
                "frac_coexpr_endo": frac_endo_8,
                "frac_coexpr_tcell": frac_tcell_8,
                "ratio_endo_over_tcell": s1b_ratio,
                "discordant_endo_only": n_endo_only,
                "discordant_tcell_only": n_tcell_only,
                "mcnemar_binom_p_one_sided": s1b_p,
                "pass": s1b_pass,
            },
            "s1c_epidermal_exclusion_and_depth": {
                "total_s1pr1_umi_qc_tiles": total_s1pr1_qc,
                "s1pr1_umi_by_zone": s1pr1_umi_by_zone,
                "s1pr1_frac_by_zone": s1pr1_frac_by_zone,
                "n_s1pr1_pos_tiles_32um": int(np.sum(s1pr1_pos_tile)),
                "median_dist_to_epidermis_um": med_s1pr1_dist_um,
                "mean_dist_to_epidermis_um": mean_s1pr1_dist_um,
                "pass": s1c_pass,
            },
            "depth_profile": depth_profile,
            "pass_all": s1_all_pass,
        },
        "s2_spatial_mcsc": {
            "s2a_epidermal_localization": {
                "mean_s_mcsc_epidermis": float(np.mean(mcsc_epi)) if len(mcsc_epi) else 0.0,
                "median_s_mcsc_epidermis": float(np.median(mcsc_epi)) if len(mcsc_epi) else 0.0,
                "mean_s_mcsc_dermal_stroma": float(np.mean(mcsc_stroma))
                if len(mcsc_stroma)
                else 0.0,
                "median_s_mcsc_dermal_stroma": (
                    float(np.median(mcsc_stroma)) if len(mcsc_stroma) else 0.0
                ),
                "mw_u": s2a_mw_u,
                "mw_p_one_sided": s2a_mw_p,
                "block_256um_paired": s2a_block,
                "pass": s2a_pass,
            },
            "s2b_pigment_depleted_vs_retained_epidermis": {
                "n_epidermis_depleted_tiles": int(np.sum(epi_pigment_depleted)),
                "n_epidermis_retained_tiles": int(np.sum(epi_pigment_retained)),
                "median_s_mcsc_depleted": (
                    float(np.median(s_mcsc_spatial[epi_pigment_depleted]))
                    if np.any(epi_pigment_depleted)
                    else float("nan")
                ),
                "median_s_mcsc_retained": (
                    float(np.median(s_mcsc_spatial[epi_pigment_retained]))
                    if np.any(epi_pigment_retained)
                    else float("nan")
                ),
                "mean_s_mcsc_depleted": (
                    float(np.mean(s_mcsc_spatial[epi_pigment_depleted]))
                    if np.any(epi_pigment_depleted)
                    else float("nan")
                ),
                "mean_s_mcsc_retained": (
                    float(np.mean(s_mcsc_spatial[epi_pigment_retained]))
                    if np.any(epi_pigment_retained)
                    else float("nan")
                ),
                "mw_u": s2b_mw_u,
                "mw_p_one_sided": s2b_mw_p,
                "per_gene_depleted": mcsc_gene_detection_depleted,
                "per_gene_retained": mcsc_gene_detection_retained,
            },
        },
        "s3_chemokine_interface": {
            "n_dermal_chemokine_pos_tiles": int(np.sum(chem_pos_dermal)),
            "n_dermal_chemokine_neg_tiles": int(np.sum(chem_neg_dermal)),
            "median_dist_chem_pos_um": (
                float(np.median(dist_um[chem_pos_dermal]))
                if np.any(chem_pos_dermal)
                else float("nan")
            ),
            "median_dist_chem_neg_um": (
                float(np.median(dist_um[chem_neg_dermal]))
                if np.any(chem_neg_dermal)
                else float("nan")
            ),
            "mean_dist_chem_pos_um": (
                float(np.mean(dist_um[chem_pos_dermal]))
                if np.any(chem_pos_dermal)
                else float("nan")
            ),
            "mean_dist_chem_neg_um": (
                float(np.mean(dist_um[chem_neg_dermal]))
                if np.any(chem_neg_dermal)
                else float("nan")
            ),
            "mw_u": s3_mw_u,
            "mw_p_one_sided": s3_mw_p,
            "block_256um_paired": s3_block,
            "pass": s3_pass,
        },
        "s4_laminin332_axis": {
            "mean_lam332_cp10k_epidermis": float(np.mean(lam_epi)) if len(lam_epi) else 0.0,
            "mean_lam332_cp10k_dermal_stroma": (
                float(np.mean(lam_stroma)) if len(lam_stroma) else 0.0
            ),
            "mw_u": s4_mw_u,
            "mw_p_one_sided": s4_mw_p,
            "block_256um_paired": s4_block,
            "epidermal_correlations": lam_correlations,
        },
        "decision": {
            "s1_spatial_s1pr1_verdict": s1_verdict,
            "s2_spatial_mcsc_verdict": s2_verdict,
            "s3_spatial_interface_verdict": s3_verdict,
        },
        "spatial_map_64um_schema": [
            "r64",
            "c64",
            "zone_code_0epi_1vasc_2stroma_3other",
            "s1pr1_cp10k",
            "s_mcsc_spatial",
            "mel_diff_umi",
            "lam332_cp10k",
        ],
        "spatial_map_64um": spatial_map_64um,
    }
