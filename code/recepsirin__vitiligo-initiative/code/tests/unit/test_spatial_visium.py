"""Unit tests for pre-registered Visium HD 8 um spatial compartment validation."""

from __future__ import annotations

import numpy as np
from scipy.sparse import csc_array

from vitiligo.models.follicular_score import MCSC_CORE_GENES, MEL_DIFF_GENES
from vitiligo.models.spatial_visium import (
    ENDO_GENES,
    EPI_GENES,
    FIBRO_GENES,
    LAM332_GENES,
    evaluate_spatial_visium,
    extract_tracked_visium_hd,
    parse_visium_hd_barcodes,
)


def test_parse_visium_hd_barcodes() -> None:
    rows, cols = parse_visium_hd_barcodes(["s_008um_00499_00098-1", "s_008um_00012_00345-1"])
    assert rows.tolist() == [499, 12]
    assert cols.tolist() == [98, 345]


def test_evaluate_spatial_visium_synthetic_layered_skin() -> None:
    """Synthetic layered skin tissue (epidermis -> vascular dermis -> deep stroma)."""
    genes = sorted(
        set(
            EPI_GENES
            + ENDO_GENES
            + FIBRO_GENES
            + LAM332_GENES
            + MCSC_CORE_GENES
            + MEL_DIFF_GENES
            + ("S1PR1", "CD3D", "CD8A", "CXCL9", "CXCL10", "PDE4B", "BG_GENE")
        )
    )
    gidx = {g: i for i, g in enumerate(genes)}

    # Build 12 spatial blocks horizontally (each block 32x32 8um bins = 256x256 um)
    # Within each block:
    #   tile row 0 (8um rows 0..3): epidermis (KRT14/5/10+, LAM332+, MCSC+)
    #   tile rows 2..3 (8um rows 8..15): dermal_vascular (PECAM1/CLDN5+, S1PR1+, CXCL9+)
    #   tile rows 5..7 (8um rows 20..31): dermal_stroma (COL1A1/DCN+, deep)
    barcodes: list[str] = []
    cols_data: list[np.ndarray] = []

    for blk in range(12):
        col_base = blk * 32
        for tc_off in range(4):
            c8 = col_base + tc_off * 4
            # Epidermis tile (tr=0 -> r8=0)
            barcodes.append(f"s_008um_{0:05d}_{c8:05d}-1")
            v = np.zeros(len(genes), dtype=np.float64)
            v[gidx["BG_GENE"]] = 150.0
            v[gidx["KRT14"]] = 25.0
            v[gidx["KRT5"]] = 20.0
            v[gidx["LAMA3"]] = 10.0
            v[gidx["LAMC2"]] = 8.0
            for mg in MCSC_CORE_GENES:
                v[gidx[mg]] = 3.0
            if tc_off < 2:
                v[gidx["TYR"]] = 4.0
                v[gidx["MLANA"]] = 4.0
            cols_data.append(v)

            # Dermal vascular tiles (tr=2, 3 -> r8=8, 12; depth = 64, 96 um)
            for tr in (2, 3):
                r8 = tr * 4
                barcodes.append(f"s_008um_{r8:05d}_{c8:05d}-1")
                v = np.zeros(len(genes), dtype=np.float64)
                v[gidx["BG_GENE"]] = 150.0
                v[gidx["PECAM1"]] = 6.0
                v[gidx["CLDN5"]] = 5.0
                v[gidx["S1PR1"]] = 4.0
                if tr == 2:
                    v[gidx["CXCL9"]] = 2.0
                cols_data.append(v)

            # Deep dermal stroma tiles (tr=6, 7 -> r8=24, 28; depth = 192, 224 um)
            for tr in (6, 7):
                r8 = tr * 4
                barcodes.append(f"s_008um_{r8:05d}_{c8:05d}-1")
                v = np.zeros(len(genes), dtype=np.float64)
                v[gidx["BG_GENE"]] = 150.0
                v[gidx["COL1A1"]] = 30.0
                v[gidx["DCN"]] = 15.0
                cols_data.append(v)

    mat = csc_array(np.column_stack(cols_data))
    tracked = extract_tracked_visium_hd(
        sample_id="SYN_SKIN",
        barcodes=barcodes,
        gene_symbols=genes,
        count_matrix=mat,
    )
    rep = evaluate_spatial_visium(tracked, prereg_sha256="deadbeef")

    assert rep["decision"]["s1_spatial_s1pr1_verdict"] == "SPATIAL_DERMAL_VASCULAR_S1PR1_PROVEN"
    assert rep["decision"]["s2_spatial_mcsc_verdict"] == "SPATIAL_MCSC_NICHE_CONFIRMED"
    assert rep["decision"]["s3_spatial_interface_verdict"] == "SPATIAL_JUNCTIONAL_IMMUNE_CONFIRMED"
    assert (
        rep["s1_spatial_s1pr1"]["s1c_epidermal_exclusion_and_depth"]["s1pr1_frac_by_zone"][
            "epidermis"
        ]
        == 0.0
    )
    assert (
        rep["s2_spatial_mcsc"]["s2b_pigment_depleted_vs_retained_epidermis"][
            "n_epidermis_depleted_tiles"
        ]
        == 24
    )
    assert (
        rep["s2_spatial_mcsc"]["s2b_pigment_depleted_vs_retained_epidermis"][
            "n_epidermis_retained_tiles"
        ]
        == 24
    )
