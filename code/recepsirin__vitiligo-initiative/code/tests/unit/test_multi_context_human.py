"""Unit tests for Pre-Registration #18 multi-context human validation."""

from __future__ import annotations

import gzip
import zipfile
from pathlib import Path

from vitiligo.models.multi_context_human import (
    evaluate_arm_a_gse229557,
    evaluate_arm_b_gse295344,
    evaluate_arm_c_gse188603,
    evaluate_arm_d_gse168325,
    morisita_horn,
    parse_gse229557_patient_csv,
    verify_prereg_seal,
)


def test_preregistration_18_seal_verified() -> None:
    seal = verify_prereg_seal()
    assert seal["verified"] is True
    assert len(seal["sealed_sha256"]) == 64


def test_morisita_horn_identity_and_orthogonal() -> None:
    assert abs(morisita_horn([0.5, 0.5], [0.5, 0.5]) - 1.0) < 1e-9
    assert morisita_horn([1.0, 0.0], [0.0, 1.0]) == 0.0
    assert morisita_horn([0.0, 0.0], [1.0, 0.0]) == 0.0


def test_arm_a_tcr_parser_and_evaluator_handles_quirky_headers(tmp_path: Path) -> None:
    for idx in range(1, 11):
        fpath = tmp_path / f"GSE229557_VIT-{idx}_Combined_Rearrangements.csv.gz"
        hdr = (
            "Rearrangement (Truncated)_IDI;Sum (Productive Frequency);Present In;"
            "Primary Melanoma 1; Primary Melanoma 2;Metastasis (Lymph Node);PBMCs;Vitiligo;;;\n"
        )
        rows = [
            f"CASS_PRIV_{idx}_1;0,55;2;0,10;0,05;0,05;0,001;0,50;;;\n",
            f"CASS_PRIV_{idx}_2;0,50;1;0;0;0;0;0,50;;;\n",
            f"CASS_BLOOD_{idx};0,999;1;0;0;0;0,999;0;;;\n",
        ]
        with gzip.open(fpath, "wt", encoding="utf-8") as fh:
            fh.write(hdr)
            fh.writelines(rows)

    parsed = parse_gse229557_patient_csv(
        tmp_path / "GSE229557_VIT-1_Combined_Rearrangements.csv.gz", "VIT-1"
    )
    assert parsed["n_primary_columns"] == 2
    assert parsed["n_tumor_columns"] == 3
    assert parsed["min_present_in"] == 1

    res = evaluate_arm_a_gse229557(tmp_path)
    assert res["export_audit"]["combined_export_shared_only"] is False
    assert res["a1_skin_vs_blood_compartmentalization"]["pass"] is True
    assert (
        res["a1_skin_vs_blood_compartmentalization"]["verdict"]
        == "TCR_SKIN_COMPARTMENTALIZATION_CONFIRMED"
    )
    assert res["a3_private_vs_public_repertoire"]["n_public_clones_ge2_patients"] == 0
    assert (
        res["a3_private_vs_public_repertoire"]["verdict"] == "TCR_REPERTOIRE_PREDOMINANTLY_PRIVATE"
    )


def _write_synthetic_deseq_xlsx(path: Path, rows: list[list[str | float]]) -> None:
    strings: list[str] = []
    str_idx: dict[str, int] = {}

    def _si(val: str) -> int:
        if val not in str_idx:
            str_idx[val] = len(strings)
            strings.append(val)
        return str_idx[val]

    col_letters = [chr(ord("A") + i) for i in range(26)]
    row_xmls: list[str] = []
    for r_i, row in enumerate(rows, start=1):
        cells: list[str] = []
        for c_i, val in enumerate(row):
            ref = f"{col_letters[c_i]}{r_i}"
            if isinstance(val, str):
                cells.append(f'<c r="{ref}" t="s"><v>{_si(val)}</v></c>')
            else:
                cells.append(f'<c r="{ref}"><v>{val}</v></c>')
        row_xmls.append(f'<row r="{r_i}">{"".join(cells)}</row>')

    ns = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
    ss_xml = (
        f'<?xml version="1.0" encoding="UTF-8"?>'
        f'<sst xmlns="{ns}">' + "".join(f"<si><t>{s}</t></si>" for s in strings) + "</sst>"
    )
    sheet_xml = (
        f'<?xml version="1.0" encoding="UTF-8"?>'
        f'<worksheet xmlns="{ns}"><sheetData>{"".join(row_xmls)}</sheetData></worksheet>'
    )
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr("xl/sharedStrings.xml", ss_xml)
        zf.writestr("xl/worksheets/sheet1.xml", sheet_xml)


def test_arm_b_neutrophil_deseq_xlsx_parser_and_gates(tmp_path: Path) -> None:
    xlsx = tmp_path / "deseq.xlsx"
    header: list[str | float] = [
        "id",
        "baseMean",
        "baseMean_C1_3",
        "baseMean_I1_3",
        "log2FoldChange",
        "pval",
        "padj",
        "Name",
    ]
    rows: list[list[str | float]] = [header]
    ifn_genes = [
        "STAT1",
        "IRF1",
        "CXCL9",
        "CXCL10",
        "GBP1",
        "GBP4",
        "GBP5",
        "ISG15",
        "MX1",
        "OAS1",
        "IFIT1",
        "IFIT3",
        "B2M",
        "HLA-A",
        "HLA-B",
        "TAP1",
    ]
    for g in ifn_genes:
        rows.append([g, 500.0, 50.0, 950.0, 4.2, 1e-6, 1e-4, g])
    rows.append(["CD274", 800.0, 100.0, 1500.0, 3.9, 1e-5, 0.001, "CD274"])
    rows.append(["PDE4B", 1200.0, 1800.0, 600.0, -1.5, 0.01, 0.04, "PDE4B"])
    rows.append(["S1PR1", 80.0, 120.0, 40.0, -1.58, 0.02, 0.08, "S1PR1"])
    _write_synthetic_deseq_xlsx(xlsx, rows)

    res = evaluate_arm_b_gse295344(xlsx)
    assert res["b1_ifn_pdl1_positive_control"]["pass"] is True
    assert res["b1_ifn_pdl1_positive_control"]["verdict"] == "NEUTROPHIL_IFN_PDL1_CONFIRMED"
    assert res["b2_mechanism_crosstalk"]["pde4b_induced"] is False
    assert res["b2_mechanism_crosstalk"]["s1pr1_negative_control_pass"] is True


def test_arm_c_hcq_fpkm_sums_duplicates_and_evaluates_modules(tmp_path: Path) -> None:
    fpkm = tmp_path / "fpkm.txt.gz"
    lines = [
        "gene_id gene_name FPKM.HCQ1 HCQ2 NG1 NG2\n",
        "E1 SQSTM1 200 200 100 100\n",
        "E2 SQSTM1 40 40 20 20\n",
        "E3 MAP1LC3B 30 30 15 15\n",
        "E4 DDIT3 30 30 15 15\n",
        "E5 HSPA5 30 30 15 15\n",
        "E6 ATF4 30 30 15 15\n",
        "E7 LAMP1 30 30 15 15\n",
        "E8 TYR 50 50 50 50\n",
        "E9 PDE4B 1 1 1 1\n",
    ]
    with gzip.open(fpkm, "wt", encoding="utf-8") as fh:
        fh.writelines(lines)

    res = evaluate_arm_c_gse188603(fpkm)
    assert res["c1_hcq_target_engagement"]["hcq_engagement_detected"] is True
    assert res["c2_vitiligo_melanocyte_modules"]["verdict"] == (
        "HCQ_BASAL_PIG3V_NEUTRAL_OR_UNDERPOWERED"
    )


def test_arm_d_n1_primeview_autodetects_log2_and_corroborates_mcsc(tmp_path: Path) -> None:
    gpl = tmp_path / "GPL15207.soft.gz"
    mat = tmp_path / "GSE168325_series_matrix.txt.gz"
    genes = [
        ("p1", "TYR", 7.0, 2.0),
        ("p2", "TYRP1", 8.0, 2.0),
        ("p3", "DCT", 7.5, 1.5),
        ("p4", "PMEL", 7.0, 3.0),
        ("p5", "MLANA", 6.5, 2.0),
        ("p6", "PAX3", 4.0, 3.0),
        ("p7", "MITF", 5.0, 3.5),
        ("p8", "KIT", 4.5, 2.5),
        ("p9", "SOX10", 4.5, 3.0),
        ("p10", "KCTD10", 5.0, 4.5),
        ("p11", "CTNNB1", 6.0, 5.5),
        ("p12", "EDNRB", 4.0, 2.5),
        ("p13", "SNAI2", 5.0, 5.1),
        ("p14", "LGR5", 3.5, 2.5),
        ("p15", "RHOA", 6.0, 6.2),
        ("p16", "SOX9", 6.0, 4.0),
        ("p17", "ACTB", 10.0, 10.0),
        ("p18", "GAPDH", 10.0, 10.0),
        ("p19", "RPLP0", 10.0, 10.0),
        ("p20", "S1PR1", 3.0, 3.0),
        ("p21", "CD8A", 2.0, 4.0),
    ]
    with gzip.open(gpl, "wt", encoding="utf-8") as fh:
        fh.write("!platform_table_begin\nID\tGene Symbol\n")
        for pid, sym, _, _ in genes:
            fh.write(f"{pid}\t{sym} /// {sym}_ALT\n")
        fh.write("!platform_table_end\n")
    with gzip.open(mat, "wt", encoding="utf-8") as fh:
        fh.write('!series_matrix_table_begin\n"ID_REF"\t"GSM5136288"\t"GSM5136289"\n')
        for pid, _, nl, ls in genes:
            fh.write(f'"{pid}"\t{nl}\t{ls}\n')
        fh.write("!series_matrix_table_end\n")

    res = evaluate_arm_d_gse168325(mat, gpl)
    assert res["detected_scale"] == "already_log2"
    assert res["d1_mature_melanocyte_control"]["pass"] is True
    assert res["d2_mcsc_directional_corroboration"]["pass"] is True
    assert res["verdict"] == "GSE168325_N1_MCSC_DIRECTIONAL_CONFIRMED"
