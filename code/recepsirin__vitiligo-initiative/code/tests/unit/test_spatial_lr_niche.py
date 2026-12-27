"""Unit tests for Seal #30 multi-modal spatial L-R & JAK1-escape niche interactome."""

from __future__ import annotations

import json
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
from scipy.sparse import csc_array

from vitiligo.models.biopsy_deconvolution import LINEAGE_MODULE_PANELS, SIX_LINEAGES
from vitiligo.models.spatial_lr_niche import (
    ALL_LR_GENES,
    DEFAULT_OUT_JSON,
    DEFAULT_OUT_MD,
    LR_PAIRS,
    canonical_symbol,
    classify_cells_blister_tcell_ambient_exempt,
    compute_spatial_neighbor_enrichment,
    geometric_lr_score,
    verify_prereg_seal,
)

ROOT = Path(__file__).resolve().parents[2]
FIG14_SVG = ROOT / "docs" / "figures" / "methods" / "fig14_spatial_lr_niche_interactome.svg"


def test_seal30_cryptographic_verification() -> None:
    seal = verify_prereg_seal()
    assert seal["verified"] is True
    assert seal["seal_number"] == 30
    assert seal["prereg_id"] == "PREREG-SPATIAL-LR-JAK1-ESCAPE-NICHE-2026-V1"


def test_locked_32_pair_atlas_and_alias_normalization() -> None:
    assert len(LR_PAIRS) == 32
    assert len({p.pair_id for p in LR_PAIRS}) == 32
    assert canonical_symbol("pvrl2") == "NECTIN2"
    assert canonical_symbol(" cxcl9 ") == "CXCL9"
    assert "NECTIN2" in ALL_LR_GENES
    assert "IL15RA" in ALL_LR_GENES
    assert sum(1 for p in LR_PAIRS if p.olink_assay is not None) == 14
    assert sum(1 for p in LR_PAIRS if p.is_vascular_control) == 2
    assert sum(1 for p in LR_PAIRS if p.is_adhesion_control) == 3
    assert geometric_lr_score(4.0, 9.0) == 6.0
    assert geometric_lr_score(-1.0, 9.0) == 0.0


def test_spatial_neighbor_enrichment_excludes_self_bin_and_detects_neighbors() -> None:
    # Build 100 bins on a 10x10 grid (8 um units); place L+ and R+ strictly adjacent in top-left 4x4
    coords = np.array([[r, c] for r in range(10) for c in range(10)], dtype=np.float64)
    zone = np.ones(100, dtype=bool)

    # Case 1: Homophilic CDH1->CDH1 where L == R on 12 isolated scattered bins (>= 4 apart)
    # Excluding d=0 self-bin must yield ZERO near neighbors -> OR == 0.0 (no self-inflation!)
    isolated = np.zeros(100, dtype=np.float64)
    for r in (0, 4, 8):
        for c in (0, 4, 8):
            isolated[r * 10 + c] = 1.0
    # Add a 10th bin still far (>3) at (0, 9)? Distance to (0,8) is 1, so put 10 bins on 20x20 grid instead
    coords_big = np.array([[r, c] for r in range(20) for c in range(20)], dtype=np.float64)
    zone_big = np.ones(400, dtype=bool)
    iso_big = np.zeros(400, dtype=np.float64)
    for r in (0, 5, 10, 15):
        for c in (0, 5, 10):
            iso_big[r * 20 + c] = 1.0  # 12 bins all >= 5 bins apart
    res_iso = compute_spatial_neighbor_enrichment(
        coords_big, iso_big, iso_big, zone_big, radius_bins=3.0
    )
    assert res_iso["observable"] is True
    assert res_iso["odds_ratio"] == 0.0

    # Case 2: Clustered 12 L+ bins adjacent to 12 R+ bins in top-left patch
    l_clu = np.zeros(100, dtype=np.float64)
    r_clu = np.zeros(100, dtype=np.float64)
    for r in range(4):
        for c in range(3):
            l_clu[r * 10 + c] = 2.0
            r_clu[r * 10 + c + 1] = 2.0
    res_clu = compute_spatial_neighbor_enrichment(coords, l_clu, r_clu, zone, radius_bins=3.0)
    assert res_clu["observable"] is True
    assert res_clu["odds_ratio"] is not None
    assert float(res_clu["odds_ratio"]) > 5.0
    assert float(res_clu["fisher_p_greater"]) < 0.01


def test_blister_tcell_ambient_exempt_rescues_real_tcells_and_rejects_1umi_noise() -> None:
    genes = [g for ln in SIX_LINEAGES for g in LINEAGE_MODULE_PANELS[ln]]
    g_idx = {g: i for i, g in enumerate(genes)}
    assign_rows = {g: [i] for g, i in g_idx.items()}

    # 3 synthetic cells (total UMI = 1000 each):
    # Cell 0: real T cell with 5 CD3D/CD8A UMIs + 4 ambient KRT10 UMIs -> rescued as T_Cell
    # Cell 1: pure keratinocyte with 50 KRT14 UMIs + 1 ambient CD3D UMI -> stays Keratinocyte
    # Cell 2: noisy droplet with 1 CD3D UMI + 1 KRT14 UMI -> unassigned (-1)
    dense = np.zeros((len(genes), 3), dtype=np.float64)
    dense[g_idx["CD3D"], 0] = 3.0
    dense[g_idx["CD8A"], 0] = 2.0
    dense[g_idx["KRT10"], 0] = 4.0

    dense[g_idx["KRT14"], 1] = 50.0
    dense[g_idx["CD3D"], 1] = 1.0

    dense[g_idx["CD3D"], 2] = 1.0
    dense[g_idx["KRT14"], 2] = 1.0

    mat = csc_array(dense)
    tot_umi = np.array([1000.0, 1000.0, 1000.0], dtype=np.float64)
    labels = classify_cells_blister_tcell_ambient_exempt(mat, assign_rows, tot_umi)
    assert labels[0] == SIX_LINEAGES.index("T_Cell")
    assert labels[1] == SIX_LINEAGES.index("Keratinocyte")
    assert labels[2] == -1


def test_committed_seal30_json_markdown_and_svg_parity() -> None:
    assert DEFAULT_OUT_JSON.is_file()
    assert DEFAULT_OUT_MD.is_file()
    assert FIG14_SVG.is_file()

    payload = json.loads(DEFAULT_OUT_JSON.read_text(encoding="utf-8"))
    assert payload["seal"]["verified"] is True
    assert payload["summary"]["n_lr_pairs"] == 32
    assert payload["summary"]["gates_total"] == 7
    assert payload["summary"]["gate_results"]["N5"] is True
    assert payload["summary"]["gate_results"]["N6"] is True
    assert payload["summary"]["gate_results"]["N7"] is True
    assert payload["arm5_clinical_whitespace"]["gate_n7"]["n_white_space_zero_trial_axes"] >= 2

    md = DEFAULT_OUT_MD.read_text(encoding="utf-8")
    assert "PREREG-SPATIAL-LR-JAK1-ESCAPE-NICHE-2026-V1" in md
    assert "fig14_spatial_lr_niche_interactome.svg" in md
    assert "Tang et al. 2026" in md

    root_el = ET.parse(FIG14_SVG).getroot()
    assert root_el.tag.endswith("svg")
