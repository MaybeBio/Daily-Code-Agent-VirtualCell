"""Unit tests for Pre-Registration #19 (GSE45226 melanocyte staging & GSE31641 phenols)."""

from __future__ import annotations

import gzip
from pathlib import Path

from vitiligo.models.follicular_score import MCSC_CORE_GENES, MEL_DIFF_GENES
from vitiligo.models.melanocyte_staging_phenol import (
    CHEM_MECHANISM_TARGETS,
    GSE45226_ESC_GSMS,
    GSE45226_MATURE_ALL_GSMS,
    GSE45226_PROG_GSMS,
    UPR_STRESS_8,
    evaluate_arm_c_gse31641,
    evaluate_arm_m_gse45226,
    load_series_matrix_log2,
    verify_prereg_seal,
)
from vitiligo.models.multi_context_human import IFN_JAK_MODULE


def test_preregistration_19_seal_verified() -> None:
    seal = verify_prereg_seal()
    assert seal["verified"] is True
    assert len(seal["sealed_sha256"]) == 64


def test_arm_m_gse45226_developmental_staging_confirm_pass(tmp_path: Path) -> None:
    gpl = tmp_path / "GPL10904.soft.gz"
    mat = tmp_path / "GSE45226_series_matrix.txt.gz"
    genes = list(
        dict.fromkeys(
            (*MCSC_CORE_GENES, *MEL_DIFF_GENES, "ACTB", "GAPDH", "RPLP0", "S1PR1", "PDE4B", "ITGA6")
        )
    )
    with gzip.open(gpl, "wt", encoding="utf-8") as fh:
        fh.write("!platform_table_begin\nID\tORF\tSPOT_ID\n")
        for g in genes:
            fh.write(f"{g}\t{g}\t\n")
        fh.write("!platform_table_end\n")

    gsms = (*GSE45226_ESC_GSMS, *GSE45226_PROG_GSMS, *GSE45226_MATURE_ALL_GSMS)
    with gzip.open(mat, "wt", encoding="utf-8") as fh:
        fh.write("!series_matrix_table_begin\n")
        fh.write('"ID_REF"\t' + "\t".join(f'"{g}"' for g in gsms) + "\n")
        for g in genes:
            vals: list[str] = []
            for gsm in gsms:
                if g in MCSC_CORE_GENES:
                    v = (
                        6.5
                        if gsm in GSE45226_ESC_GSMS
                        else (9.0 if gsm in GSE45226_PROG_GSMS else 9.2)
                    )
                elif g in MEL_DIFF_GENES:
                    v = (
                        6.5
                        if gsm in GSE45226_ESC_GSMS
                        else (8.0 if gsm in GSE45226_PROG_GSMS else 12.5)
                    )
                elif g in ("ACTB", "GAPDH", "RPLP0"):
                    v = 12.0
                else:
                    v = 6.5
                vals.append(f"{v:.2f}")
            fh.write(f'"{g}"\t' + "\t".join(vals) + "\n")
        fh.write("!series_matrix_table_end\n")

    res = evaluate_arm_m_gse45226(mat, gpl)
    assert res["detected_scale"] == "already_log2"
    assert res["m1a_progenitor_activation"]["pass"] is True
    assert res["m1b_terminal_pigment_specificity"]["pass"] is True
    assert res["m1c_s1pr1_negative_control"]["pass"] is True
    assert res["verdict"] == "MCSC_PROGENITOR_VS_MELDIFF_MATURE_CONFIRMED"


def test_arm_c_gse31641_linear_scale_alias_and_bifurcation(tmp_path: Path) -> None:
    gpl = tmp_path / "GPL570.annot.gz"
    mat = tmp_path / "GSE31641_series_matrix.txt.gz"
    all_genes = list(
        dict.fromkeys(
            (
                *UPR_STRESS_8,
                *MEL_DIFF_GENES,
                *MCSC_CORE_GENES,
                *IFN_JAK_MODULE,
                *CHEM_MECHANISM_TARGETS,
            )
        )
    )
    # Test legacy HGNC alias mapping IL8 -> CXCL8
    with gzip.open(gpl, "wt", encoding="utf-8") as fh:
        fh.write("!platform_table_begin\nID\tGene title\tGene symbol\n")
        for idx, g in enumerate(all_genes):
            sym = "IL8" if g == "CXCL8" else g
            fh.write(f"p_{idx}\tTitle\t{sym}///ALT\n")
        fh.write("!platform_table_end\n")

    gsms = [f"GSM{i}" for i in range(785853, 785860)]
    with gzip.open(mat, "wt", encoding="utf-8") as fh:
        fh.write("!series_matrix_table_begin\n")
        fh.write('"ID_REF"\t' + "\t".join(f'"{g}"' for g in gsms) + "\n")
        for idx, g in enumerate(all_genes):
            if g in UPR_STRESS_8 or g == "CXCL8":
                vals = [100.0, 400.0, 500.0, 500.0, 450.0, 600.0, 600.0]
            elif g == "PDE4B":
                vals = [100.0, 110.0, 115.0, 110.0, 150.0, 140.0, 145.0]
            else:
                vals = [100.0] * 7
            fh.write(f'"p_{idx}"\t' + "\t".join(str(v) for v in vals) + "\n")
        fh.write("!series_matrix_table_end\n")

    smap, scale, _ = load_series_matrix_log2(
        mat, {f"p_{i}": ("IL8" if g == "CXCL8" else g) for i, g in enumerate(all_genes)}
    )
    assert scale == "linear"
    assert "CXCL8" in smap["GSM785853"]

    res = evaluate_arm_c_gse31641(mat, gpl)
    assert res["detected_scale"] == "linear"
    assert res["c1_upr_stress_positive_control"]["pass"] is True
    assert res["c2_mechanistic_comparison_vs_ifng"]["c2a_pde4b_verdict"] == (
        "PDE4B_IFN_SPECIFIC_NOT_PHENOL_DRIVEN"
    )
    assert res["c2_mechanistic_comparison_vs_ifng"]["c2b_ifn_jak_verdict"] == (
        "PHENOL_UPR_INDEPENDENT_OF_IFN_JAK"
    )
    assert res["c2_mechanistic_comparison_vs_ifng"]["s1pr1_negative_control_pass"] is True
