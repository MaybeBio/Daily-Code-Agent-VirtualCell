"""Unit tests for Pre-Registration #20 (``vitiligo.models.lineage_blister_trm``)."""

from __future__ import annotations

import gzip
import math
from pathlib import Path

from vitiligo.models.follicular_score import MCSC_CORE_GENES, MEL_DIFF_GENES
from vitiligo.models.lineage_blister_trm import (
    GSE45223_SAMPLES,
    evaluate_gse45223_lineage,
    evaluate_gse169237_pmel_trm,
    evaluate_gse182301_blister_proteomics,
    verify_prereg_seal,
)
from vitiligo.models.trm_score import (
    CIRCULATING_EGRESS_GENES,
    HOUSEKEEPING_GENES,
    TRM_CORE_GENES,
)


def test_preregistration_20_seal_verifies() -> None:
    seal = verify_prereg_seal()
    assert seal["verified"] is True
    assert seal["sealed_sha256"] == seal["actual_sha256"]


def test_arm_l_synthetic_lineage_specificity(tmp_path: Path) -> None:
    genes = [*MCSC_CORE_GENES, *MEL_DIFF_GENES, "S1PR1", "PDE4B", "ITGA6"]
    gpl = tmp_path / "GPL10904.soft.gz"
    with gzip.open(gpl, "wt", encoding="utf-8") as fh:
        fh.write("!platform_table_begin\nID\tSymbol\n")
        for i, g in enumerate(genes):
            fh.write(f"ILMN_{i}\t{g}\n")
        fh.write("!platform_table_end\n")

    gsms = list(GSE45223_SAMPLES.keys())
    mat = tmp_path / "GSE45223_series_matrix.txt.gz"
    with gzip.open(mat, "wt", encoding="utf-8") as fh:
        fh.write("!series_matrix_table_begin\n")
        fh.write("ID_REF\t" + "\t".join(gsms) + "\n")
        for i, g in enumerate(genes):
            vals = []
            for gsm in gsms:
                _, cond, day = GSE45223_SAMPLES[gsm]
                base = 6.5
                if g in MCSC_CORE_GENES:
                    if cond == "BE":
                        base = 9.2 if day == 11 else 8.8
                    elif cond == "NC" and day >= 8:
                        base = 8.1
                    elif cond == "DSi":
                        base = 6.7
                elif g in MEL_DIFF_GENES:
                    base = 10.5 if cond == "BE" else (7.1 if cond == "NC" else 6.6)
                elif g == "S1PR1":
                    base = 6.55
                vals.append(f"{base:.3f}")
            fh.write(f"ILMN_{i}\t" + "\t".join(vals) + "\n")
        fh.write("!series_matrix_table_end\n")

    res = evaluate_gse45223_lineage(mat, gpl)
    assert res["n_samples"] == 36
    assert res["l1_mcsc_lineage_specificity"]["pass"] is True
    assert res["l1_mcsc_lineage_specificity"]["verdict"] == "MCSC_MELANOCYTE_LINEAGE_SPECIFIC"
    assert res["l2_meldiff_be_specificity"]["pass"] is True
    assert res["l3_s1pr1_negative_control"]["pass"] is True


def test_arm_p_synthetic_olink_ct_inversion_and_exclusions(tmp_path: Path) -> None:
    """Lower Fluidigm Ct in lesional blisters maps to higher -Ct protein abundance."""
    csv_gz = tmp_path / "olink.csv.gz"
    assays = ["CXCL9", "CXCL10", "CXCL11", "IFN-gamma", "IL15", "IL-15RA", "IL7", "CD8A"]
    sample_rows = [
        ("CL 190 L 031020 BF", 9.0),
        ("CL190 NL 031020 BF", 13.0),
        ("CL143 L BF", 9.5),
        ("CL143 NL BF", 13.5),
        ("CL143 NL Hem BF", 8.0),  # Excluded hemorrhagic NL
        ("CL179 L BF_1", 10.0),
        ("CL179 L BF_2", 10.2),
        ("CL179 NL BF_1", 13.5),
        ("CL179 NL BF_2", 13.7),
        ("CL067 L1 BF", 9.2),
        ("CL067 L2 BF", 9.4),
        ("CL067 NL BF", 13.1),
        ("VB067 L BF", 9.8),
        ("VB067 NL BF", 13.2),
        ("VB127 LL BF", 10.0),
        ("VB127 VL BF", 11.2),
        ("VB127 NL BF", 13.4),
        ("DM 154 L BF", 9.1),
        ("DM 154 NL BF", 12.9),
        ("DM 178 L 031020 BF", 9.4),
        ("DM178 NL 031020 BF", 12.8),
        ("DM 178 L 101719 BF", 9.6),
        ("DM178 NL 101719 BF", 12.6),
        ("DM158 L BF", 9.9),
        ("DM 158 NL BF", 13.0),
        ("DM 193 L 081720 BF", 10.1),
        ("DM193 NL 081720 BF", 13.3),
        ("DM145 L 011419 BF", 9.3),
        ("DM145 NL 011419 BF", 12.7),
        ("CB 035 BF", 14.5),
        ("CB 036 BF", 14.8),
        ("CB 049 020620 BF", 14.2),
        ("CONTROL_SAMPLE_US_CS_AS_2 1", 11.0),
    ]
    with gzip.open(csv_gz, "wt", encoding="utf-8") as fh:
        fh.write("Header,Olink\nCt data,\nPanel,Inflammation\n")
        fh.write("Assay," + ",".join(assays) + ",Plate ID\n")
        fh.write("Uniprot ID," + ",".join("P0000" for _ in assays) + ",\n")
        fh.write("OlinkID," + ",".join("OID0" for _ in assays) + ",\n\n")
        for sname, ct in sample_rows:
            fh.write(sname + "," + ",".join(f"{ct:.2f}" for _ in assays) + ",P1\n")

    res = evaluate_gse182301_blister_proteomics(csv_gz)
    p1 = res["p1_interface_dermatitis_paired"]
    assert res["n_excluded_olink_controls"] == 1
    assert p1["n_matched_pairs"] == 12
    assert p1["n_l_gt_nl"] == 12
    assert p1["pass"] is True
    assert p1["verdict"] == "BLISTER_IFN_PROTEIN_CONFIRMED"
    assert res["hemorrhagic_sensitivity"] is not None
    assert (
        res["p2_vb127_n1_vitiligo_vs_cle_descriptive"]["verdict"]
        == "VB127_N1_VITILIGO_BLISTER_DIRECTIONAL"
    )


def test_arm_t_synthetic_endothelium_free_double_dissociation(tmp_path: Path) -> None:
    """Inverts ln(x+1) to linear before computing unmodified sealed S_TRM."""
    expr_gz = tmp_path / "pmel.txt.gz"
    sample_cols = [
        *[f"Skin_Pmel_{i}" for i in range(1, 5)],
        *[f"Mem_LN_{i}" for i in range(1, 5)],
        *[f"Spleen_{i}" for i in range(1, 5)],
        *[f"Naive_{i}" for i in range(1, 5)],
        *[f"Lung_{i}" for i in range(1, 5)],
        *[f"Liver_{i}" for i in range(1, 5)],
        *[f"Pr_TIL_{i}" for i in range(1, 5)],
        *[f"TDLN_D12_{i}" for i in range(1, 5)],
    ]
    mouse_genes = [
        ("Cd8b1" if g == "CD8B" else g.capitalize())
        for g in (*TRM_CORE_GENES, *CIRCULATING_EGRESS_GENES, *HOUSEKEEPING_GENES)
    ]
    with gzip.open(expr_gz, "wt", encoding="utf-8") as fh:
        fh.write("\t" + "\t".join(sample_cols) + "\n")
        for mg in mouse_genes:
            up = "CD8B" if mg == "Cd8b1" else mg.upper()
            vals = []
            for idx, col in enumerate(sample_cols):
                jitter = (idx % 4) * 0.2
                if up in HOUSEKEEPING_GENES:
                    lin = 500.0 + jitter
                elif up in TRM_CORE_GENES:
                    if col.startswith("Skin"):
                        lin = 120.0 + jitter
                    elif col.startswith(("Lung", "Liver")):
                        lin = 30.0 + jitter
                    else:
                        lin = 5.0 + jitter
                else:  # CIRCULATING_EGRESS_GENES (Ccr7, Sell, S1pr1)
                    if col.startswith("Skin"):
                        lin = 0.5 + jitter * 0.1
                    elif col.startswith(("Lung", "Liver")):
                        lin = 10.0 + jitter
                    else:
                        lin = 80.0 + jitter
                vals.append(f"{math.log1p(lin):.6f}")
            fh.write(mg + "\t" + "\t".join(vals) + "\n")

    res = evaluate_gse169237_pmel_trm(expr_gz)
    t1 = res["t1_skin_vs_lymphoid_double_dissociation"]
    t2 = res["t2_skin_vs_visceral_specificity"]
    assert res["n_samples"] == 32
    assert t1["pass"] is True
    assert t1["verdict"] == "ENDOTHELIUM_FREE_STRM_DOUBLE_DISSOCIATION_PROVEN"
    assert t1["s_trm_auroc"] == 1.0
    assert t1["log_circ_down_auroc"] == 1.0
    assert t1["delta_s1pr1_skin_minus_lymphoid"] < -4.0
    assert t2["pass"] is True
    assert t2["verdict"] == "STRM_SKIN_SPECIFIC_OVER_VISCERAL"
