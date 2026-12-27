"""Unit tests for Pre-Registration #21 (Mitf-ISG, vitiligo niche, UVB, hairless vitiligo)."""

from __future__ import annotations

import gzip
import io
import math
import tarfile
import zipfile
from pathlib import Path

import pytest

from vitiligo.models.follicular_score import MCSC_CORE_GENES, MEL_DIFF_GENES
from vitiligo.models.mitf_niche_uvb_vitiligo import (
    GSE180647_SAMPLE_MAP,
    GSE302067_SAMPLE_MAP,
    ISG_INNATE_12,
    evaluate_gse102271_mitf_mcsc,
    evaluate_gse180647_skin_niche,
    evaluate_gse247532_uvb_dimorphism,
    evaluate_gse302067_hairless_vitiligo,
    load_gse102271_htseq_tar,
    load_gse180647_tpm_tsv,
    load_gse247532_star_tar,
    load_gse302067_xlsx,
    verify_prereg_seal,
)


def _write_minimal_xlsx(path: Path, headers: list[str], rows: list[list[str]]) -> None:
    """Create a valid minimal .xlsx workbook with sharedStrings + sheet1."""
    strings: list[str] = []
    str_index: dict[str, int] = {}

    def _intern(s: str) -> int:
        if s not in str_index:
            str_index[s] = len(strings)
            strings.append(s)
        return str_index[s]

    def _col_letter(idx: int) -> str:
        res = ""
        n = idx + 1
        while n > 0:
            n, rem = divmod(n - 1, 26)
            res = chr(65 + rem) + res
        return res

    sheet_rows = []
    all_rows = [headers, *rows]
    for r_idx, row in enumerate(all_rows, start=1):
        cells = []
        for c_idx, val in enumerate(row):
            ref = f"{_col_letter(c_idx)}{r_idx}"
            if r_idx == 1 or c_idx in (0, len(headers) - 1):
                sid = _intern(val)
                cells.append(f'<c r="{ref}" t="s"><v>{sid}</v></c>')
            else:
                cells.append(f'<c r="{ref}"><v>{val}</v></c>')
        sheet_rows.append(f'<row r="{r_idx}">{"".join(cells)}</row>')

    ns = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
    ss_xml = (
        f'<?xml version="1.0" encoding="UTF-8"?>'
        f'<sst xmlns="{ns}" count="{len(strings)}" uniqueCount="{len(strings)}">'
        + "".join(f"<si><t>{s}</t></si>" for s in strings)
        + "</sst>"
    )
    sheet_xml = (
        f'<?xml version="1.0" encoding="UTF-8"?>'
        f'<worksheet xmlns="{ns}"><sheetData>{"".join(sheet_rows)}</sheetData></worksheet>'
    )
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr("xl/sharedStrings.xml", ss_xml)
        zf.writestr("xl/worksheets/sheet1.xml", sheet_xml)


def test_prereg_21_seal_is_valid() -> None:
    info = verify_prereg_seal()
    assert info["verified"] is True
    assert info["prereg_id"] == "PREREG-MITF-NICHE-UVB-VITILIGO-2026-V1"
    assert len(info["sealed_sha256"]) == 64


def test_prereg_21_seal_detects_tampering(tmp_path: Path) -> None:
    doc = tmp_path / "prereg.md"
    seal = tmp_path / "prereg.sha256"
    doc.write_text("# Tampered\n\n## Amendments\n\nNone yet.\n", encoding="utf-8")
    seal.write_text("0" * 64 + "  prereg.md  2026-12-06T00:00:00Z\n", encoding="utf-8")
    with pytest.raises(ValueError, match="seal mismatch"):
        verify_prereg_seal(doc_path=doc, seal_path=seal)


def test_arm_m_htseq_parser_and_verdicts(tmp_path: Path) -> None:
    tar_path = tmp_path / "GSE102271_RAW.tar"
    genes = list(
        dict.fromkeys(
            [*ISG_INNATE_12, *MCSC_CORE_GENES, *MEL_DIFF_GENES, "PDE4B", "ITGA6", "S1PR1", "ACTB"]
        )
    )
    ens_to_sym = {f"ENSMUSG{i:011d}": g for i, g in enumerate(genes, start=1)}

    with tarfile.open(tar_path, "w") as tf:
        for idx, tag in enumerate(["wt1", "wt2", "wt3", "mitf1", "mitf2", "mitf3"], start=1):
            is_mitf = tag.startswith("mitf")
            lines = []
            for ens, sym in ens_to_sym.items():
                if sym in ISG_INNATE_12:
                    cnt = 500 + idx * 10 if is_mitf else 50 + idx
                elif sym == "MITF":
                    cnt = 100 if is_mitf else 300
                elif sym == "PDE4B":
                    cnt = 20
                elif sym == "S1PR1":
                    cnt = 0
                elif sym == "ACTB":
                    cnt = 50000
                else:
                    cnt = 100
                lines.append(f"{ens}\t{cnt}\n")
            # Include htseq footer lines that must be ignored in total mapped counts
            lines.append("no_feature\t9999999\n")
            lines.append("ambiguous\t500000\n")
            gz_bytes = gzip.compress("".join(lines).encode("utf-8"))
            info = tarfile.TarInfo(name=f"GSM000{idx}_{tag}_htseq-count.txt.gz")
            info.size = len(gz_bytes)
            tf.addfile(info, io.BytesIO(gz_bytes))

    samples = load_gse102271_htseq_tar(tar_path, ens_to_sym)
    assert len(samples) == 6
    # Verify no_feature was excluded from mapped total
    assert all(s["total_mapped_counts"] < 100_000 for s in samples.values())

    res = evaluate_gse102271_mitf_mcsc(samples)
    assert res["m1_isg_innate_12"]["verdict"] == "MITF_LOSS_DEREPRESSES_MCSC_ISGS"
    assert res["m1_isg_innate_12"]["n_genes_up"] == 12
    assert res["m1_isg_innate_12"]["auroc"] == 1.0
    assert res["m2_pde4b_verdict"] == "PDE4B_NOT_TRIGGERED_BY_MITF_LOSS_ALONE"
    assert res["m3_s1pr1"]["verdict"] == "S1PR1_MCSC_NEGATIVE_CONTROL_PASS"


def test_arm_d_skin_niche_division_of_labor(tmp_path: Path) -> None:
    tsv_path = tmp_path / "GSE180647.tsv.gz"
    cols = list(GSE180647_SAMPLE_MAP.keys())
    header = ["Ensembl ID", "Gene Name", "Chr", "Start", "End", "Strand", "Length", *cols]
    genes = [
        "CD8A",
        "CD8B1",
        "ITGAE",
        "CD69",
        "CXCR6",
        "IL2RB",
        "IL15RA",
        "GZMB",
        "PRF1",
        "CXCL9",
        "CXCL10",
        "CCR7",
        "SELL",
        "S1PR1",
        "ACTB",
        "GAPDH",
        "RPLP0",
        "IL1B",
        "CXCL16",
        "IL15",
        "IL7R",
        "PDE4B",
    ]
    rows = ["\t".join(header)]
    for i, g in enumerate(genes, start=1):
        vals = []
        for col in cols:
            subset = GSE180647_SAMPLE_MAP[col][1]
            if subset == "CD8+":
                if g in ("CD8A", "CD8B1", "ITGAE", "CD69", "CXCR6", "IL2RB", "GZMB", "PRF1"):
                    v = 400.0 + i
                elif g in ("CCR7", "SELL", "S1PR1"):
                    v = 1.0
                elif g in ("ACTB", "GAPDH", "RPLP0"):
                    v = 200.0
                elif g in ("IL1B", "CXCL16"):
                    v = 0.5
                else:
                    v = 10.0
            else:
                if g in ("IL1B", "CXCL16"):
                    v = 500.0 + (50.0 if subset == "CD11c+CD11b+" else 0.0)
                elif g in ("CCR7", "SELL", "S1PR1"):
                    v = 80.0
                elif g in ("ACTB", "GAPDH", "RPLP0"):
                    v = 200.0
                else:
                    v = 1.0
            vals.append(str(v))
        rows.append("\t".join([f"ENSMUSG{i:011d}", g, "1", "1", "100", "+", "100", *vals]))

    tsv_path.write_bytes(gzip.compress(("\n".join(rows) + "\n").encode("utf-8")))
    samples = load_gse180647_tpm_tsv(tsv_path)
    res = evaluate_gse180647_skin_niche(samples)
    assert res["d1_cd8_strm"]["verdict"] == "SKIN_CD8_TRM_COMPARTMENT_CONFIRMED"
    assert res["d1_cd8_strm"]["s_trm_cd8_vs_cd11c"]["auroc"] == 1.0
    assert res["d2_myeloid_niche"]["verdict"] == "MYELOID_NICHE_IL1B_CXCL16_PROVEN"
    assert res["d2_myeloid_niche"]["il1b_cd11c_vs_cd8"]["auroc"] == 1.0
    assert res["d2_myeloid_niche"]["cxcl16_cd11c_vs_cd8"]["auroc"] == 1.0


def test_arm_u_star_reverse_stranded_and_uvb_verdicts(tmp_path: Path) -> None:
    tar_path = tmp_path / "GSE247532_RAW.tar"
    genes = list(
        dict.fromkeys(
            [
                *MCSC_CORE_GENES,
                *MEL_DIFF_GENES,
                "STAT1",
                "S1PR1",
                "ACTB",
                "GAPDH",
                "RPLP0",
                "CD8A",
                "CD8B1",
                "ITGAE",
                "CD69",
                "CXCR6",
                "IL2RB",
                "IL15RA",
                "GZMB",
                "PRF1",
                "CXCL9",
                "CXCL10",
                "CCR7",
                "SELL",
            ]
        )
    )
    ens_to_sym = {f"ENSMUSG{i:011d}": g for i, g in enumerate(genes, start=1)}

    specs = [
        *(f"GSM10{i}_F_UV_{i}" for i in range(1, 5)),
        *(f"GSM11{i}_F_ctrl_{i}" for i in range(1, 5)),
        *(f"GSM12{i}_M_UV_{i}" for i in range(1, 5)),
        *(f"GSM13{i}_M_ctrl_{i}" for i in range(1, 5)),
    ]
    with tarfile.open(tar_path, "w") as tf:
        for idx, stem in enumerate(specs, start=1):
            is_uv = "_UV_" in stem
            lines = ["N_unmapped\t1000\t1000\t1000\n", "N_noFeature\t500\t5000\t500\n"]
            for ens, sym in ens_to_sym.items():
                if sym in MEL_DIFF_GENES:
                    rev = 200 + idx * 2 if is_uv else 20 + idx
                elif sym == "S1PR1":
                    rev = 50
                elif sym == "ACTB":
                    rev = 50000
                else:
                    rev = 100
                # sense column intentionally low to verify column 4 is chosen
                lines.append(f"{ens}.2\t{rev}\t1\t{rev}\n")
            gz_bytes = gzip.compress("".join(lines).encode("utf-8"))
            info = tarfile.TarInfo(name=f"{stem}_ReadsPerGene.out.tab.gz")
            info.size = len(gz_bytes)
            tf.addfile(info, io.BytesIO(gz_bytes))

    samples = load_gse247532_star_tar(tar_path, ens_to_sym)
    assert len(samples) == 16
    assert all(s["reverse_strand_fraction"] > 0.95 for s in samples.values())
    res = evaluate_gse247532_uvb_dimorphism(samples)
    assert res["u1_modules"]["verdict"] == "UVB_MOBILIZES_MCSC_OR_MELDIFF"
    assert res["u3_s1pr1"]["verdict"] == "S1PR1_UVB_WHOLE_SKIN_CONSTANT"


def test_arm_v_xlsx_parser_and_hairless_vitiligo_verdicts(tmp_path: Path) -> None:
    xlsx_path = tmp_path / "GSE302067.xlsx"
    tpm_cols = list(GSE302067_SAMPLE_MAP.keys())
    headers = ["Gene ID", "PR4188_01_a.TPM", *tpm_cols, "Gene Name"]
    genes = [
        "TYR",
        "TYRP1",
        "PMEL",
        "MLANA",
        "STAT1",
        "IRF1",
        "CXCL9",
        "CXCL10",
        "CXCL11",
        "GBP2B",
        "GBP2",
        "IDO1",
        "TAP1",
        "B2M",
        "PSMB8",
        "PSMB9",
        "WARS",
        "SOCS1",
        "CD274",
        "JAK2",
        "DCT",
        "MITF",
        "S1PR1",
        "ACTB",
        "GAPDH",
        "RPLP0",
        "CD8A",
        "CD8B1",
        "ITGAE",
        "CD69",
        "CXCR6",
        "IL2RB",
        "IL15RA",
        "GZMB",
        "PRF1",
        "CCR7",
        "SELL",
    ]
    rows: list[list[str]] = []
    for i, g in enumerate(genes, start=1):
        vals = ["999"]  # distractor non-GEO PR4188_01_a.TPM column
        for col in tpm_cols:
            grp = GSE302067_SAMPLE_MAP[col][1]
            if g in MEL_DIFF_GENES:
                v = 1.0 + i * 0.01 if grp == "Vitiligo" else 120.0 + i * 0.1
            elif g in (
                "STAT1",
                "IRF1",
                "CXCL9",
                "CXCL10",
                "CXCL11",
                "GBP2B",
                "GBP2",
                "IDO1",
                "TAP1",
                "B2M",
                "PSMB8",
                "PSMB9",
                "WARS",
                "SOCS1",
                "CD274",
                "JAK2",
            ):
                v = 80.0 + i * 0.1 if grp == "Vitiligo" else 5.0 + i * 0.01
            elif g == "S1PR1":
                v = 10.0
            else:
                v = 20.0
            vals.append(f"{v:.3f}")
        rows.append([f"ENSMUSG{i:011d}.1", *vals, g])

    _write_minimal_xlsx(xlsx_path, headers, rows)
    samples = load_gse302067_xlsx(xlsx_path)
    assert len(samples) == 7
    res = evaluate_gse302067_hairless_vitiligo(samples)
    assert res["v1_conservation"]["verdict"] == "HAIRLESS_VITILIGO_CONSERVATION_CONFIRMED"
    assert res["v1_conservation"]["MEL_DIFF"]["delta_mean"] <= -1.0
    assert res["v1_conservation"]["IFN_JAK_MODULE"]["delta_mean"] >= 0.5
    assert res["v2_s1pr1"]["verdict"] == "S1PR1_HAIRLESS_WHOLE_SKIN_CONSTANT"
    assert math.isclose(res["v2_s1pr1"]["delta_log2"], 0.0, abs_tol=1e-4)
