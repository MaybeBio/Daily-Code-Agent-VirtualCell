"""Unit tests for Pre-Registration #23 (sc Pmel T_RM, Dct-/- tolerance, UVB scRNA-seq, canine vitiligo)."""

from __future__ import annotations

import gzip
import io
import tarfile
import zipfile
from pathlib import Path

import pytest

from vitiligo.models.pmel_sctrm_tolerance_uvb_canine import (
    ARM_P_AUDIT_GENES,
    ARM_S_PREFIXES,
    evaluate_gse154024_canine,
    evaluate_gse171161_pmel_sc,
    evaluate_gse171221_tolerance,
    evaluate_gse247694_uvb_sc,
    load_gse154024_canine_xlsx,
    load_gse171161_pmel_sc,
    load_gse171221_bulk,
    load_gse247694_uvb_sc_tar,
    verify_prereg_seal,
)


def _write_canine_xlsx(path: Path, headers: list[str], rows: list[list[str]]) -> None:
    strings: list[str] = []
    idx_map: dict[str, int] = {}

    def _intern(s: str) -> int:
        if s not in idx_map:
            idx_map[s] = len(strings)
            strings.append(s)
        return idx_map[s]

    def _col(i: int) -> str:
        out = ""
        n = i + 1
        while n > 0:
            n, rem = divmod(n - 1, 26)
            out = chr(65 + rem) + out
        return out

    srows = []
    for r_idx, row in enumerate([headers, *rows], start=1):
        cells = []
        for c_idx, val in enumerate(row):
            ref = f"{_col(c_idx)}{r_idx}"
            if r_idx == 1 or c_idx < 3:
                cells.append(f'<c r="{ref}" t="s"><v>{_intern(val)}</v></c>')
            else:
                cells.append(f'<c r="{ref}"><v>{val}</v></c>')
        srows.append(f'<row r="{r_idx}">{"".join(cells)}</row>')

    ns = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
    ss = (
        f'<?xml version="1.0" encoding="UTF-8"?><sst xmlns="{ns}">'
        + "".join(f"<si><t>{s}</t></si>" for s in strings)
        + "</sst>"
    )
    sh = f'<?xml version="1.0" encoding="UTF-8"?><worksheet xmlns="{ns}"><sheetData>{"".join(srows)}</sheetData></worksheet>'
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr("xl/sharedStrings.xml", ss)
        zf.writestr("xl/worksheets/sheet1.xml", sh)


def test_prereg_23_seal_is_valid() -> None:
    info = verify_prereg_seal()
    assert info["verified"] is True
    assert info["prereg_id"] == "PREREG-PMEL-SCTRM-TOLERANCE-UVB-CANINE-2026-V1"


def test_prereg_23_seal_detects_tampering(tmp_path: Path) -> None:
    doc = tmp_path / "p.md"
    seal = tmp_path / "p.sha256"
    doc.write_text("# Bad\n\n## Amendments\n\nNone yet.\n", encoding="utf-8")
    seal.write_text("0" * 64 + "  p.md  2026-12-06T00:00:00Z\n", encoding="utf-8")
    with pytest.raises(ValueError, match="seal mismatch"):
        verify_prereg_seal(doc_path=doc, seal_path=seal)


def test_arm_p_pmel_sc_parser_and_verdict(tmp_path: Path) -> None:
    gz = tmp_path / "GSE171161.txt.gz"
    cell_ids = [
        *(f"skin2_C{i}" for i in range(25)),
        *(f"D45.ln2_C{i}" for i in range(25)),
        *(f"lung_C{i}" for i in range(25)),
        *(f"liver_C{i}" for i in range(25)),
    ]
    genes = [*ARM_P_AUDIT_GENES, *(f"G{i}" for i in range(210))]
    lines = ["\t".join(cell_ids)]
    for g in genes:
        vals = []
        for cid in cell_ids:
            is_skin = cid.startswith("skin2_")
            is_ln = cid.startswith("D45.ln2_")
            if g in ("CD69", "ITGAE", "CXCR6", "GZMB", "IL2RB", "CD8A", "CD8B1"):
                v = 30 if is_skin else (4 if not is_ln else 1)
            elif g in ("S1PR1", "CCR7", "SELL"):
                v = 0 if is_skin else (25 if is_ln else 8)
            elif g in ("ACTB", "GAPDH", "RPLP0"):
                v = 40
            else:
                v = 2
            vals.append(str(v))
        lines.append("\t".join([g, *vals]))
    gz.write_bytes(gzip.compress(("\n".join(lines) + "\n").encode("utf-8")))

    organs = load_gse171161_pmel_sc(gz)
    res = evaluate_gse171161_pmel_sc(organs)
    assert res["p1_skin_strm_s1pr1"]["verdict"] == "SC_PMEL_SKIN_STRM_AND_S1PR1_CONFIRMED"


def test_arm_t_splenic_tolerance_verdict(tmp_path: Path) -> None:
    gz = tmp_path / "GSE171221.txt.gz"
    genes = [
        "S1PR1",
        "CCR7",
        "SELL",
        "CD69",
        "ITGAE",
        "CXCR6",
        "IL2RB",
        "IL7R",
        "CD8A",
        "CD8B1",
        "ACTB",
        "GAPDH",
        "RPLP0",
    ]
    ens_map = {f"ENSMUSG{i:011d}": g for i, g in enumerate(genes, start=1)}
    lines = ["ensembl_id\tKO1\tKO2\tKO3\tWT1\tWT2\tWT3"]
    for ens, sym in ens_map.items():
        if sym in ("S1PR1", "CCR7", "SELL"):
            vals = [800, 820, 810, 790, 805, 815]
        elif sym in ("ACTB", "GAPDH", "RPLP0"):
            vals = [20000] * 6
        else:
            vals = [100, 105, 110, 102, 108, 112]
        lines.append("\t".join([ens, *(str(v) for v in vals)]))
    gz.write_bytes(gzip.compress(("\n".join(lines) + "\n").encode("utf-8")))

    samples = load_gse171221_bulk(gz, ens_map)
    res = evaluate_gse171221_tolerance(samples)
    assert res["t1_tolerance_vs_strm"]["verdict"] == "SPLENIC_TOLERANCE_DISTINCT_FROM_SKIN_TRM"


def test_arm_s_uvb_sc_myeloid_il1b(tmp_path: Path) -> None:
    tar_path = tmp_path / "GSE247694.tar"
    base = [
        "ITGAM",
        "ITGAX",
        "CD68",
        "LYZ2",
        "CD207",
        "CD3D",
        "CD3E",
        "CD3G",
        "IL1B",
        "CXCL16",
        "CXCL9",
        "CXCL10",
        "IL15",
        "IL15RA",
        "IL7",
        "IL7R",
        "IL2RB",
        "IL2RG",
        "PDE4B",
        "S1PR1",
        "CCR7",
        "SELL",
        "CD69",
        "ITGAE",
        "CXCR6",
        "CD8A",
        "CD8B1",
        "GZMB",
        "PRF1",
        "ACTB",
        "GAPDH",
        "RPLP0",
    ]
    features = [*base, *(f"G{i}" for i in range(210))]
    n_cells = 40

    def _add(tf: tarfile.TarFile, name: str, txt: str) -> None:
        raw = gzip.compress(txt.encode("utf-8"))
        info = tarfile.TarInfo(name=name)
        info.size = len(raw)
        tf.addfile(info, io.BytesIO(raw))

    with tarfile.open(tar_path, "w") as tf:
        for cond, pref in ARM_S_PREFIXES.items():
            _add(tf, f"{pref}_barcodes.tsv.gz", "\n".join(f"C{i}-1" for i in range(n_cells)) + "\n")
            _add(
                tf,
                f"{pref}_features.tsv.gz",
                "\n".join(f"E{i}\t{g}\tGene Expression" for i, g in enumerate(features)) + "\n",
            )
            entries = []
            for c in range(n_cells):
                is_mye = c < 20
                for g_idx, g in enumerate(features, start=1):
                    if (is_mye and g in ("CD68", "LYZ2", "ITGAM")) or (
                        not is_mye and g in ("CD3D", "CD3E", "CD8A")
                    ):
                        cnt = 20
                    elif g == "IL1B":
                        cnt = (40 if cond != "WTctrl" else 5) if is_mye else 0
                    elif g in ("ACTB", "GAPDH", "RPLP0"):
                        cnt = 30
                    elif g.startswith("G"):
                        cnt = 2
                    else:
                        cnt = 0
                    if cnt > 0:
                        entries.append(f"{g_idx} {c + 1} {cnt}")
            mtx = (
                f"%%MatrixMarket matrix coordinate integer general\n{len(features)} {n_cells} {len(entries)}\n"
                + "\n".join(entries)
                + "\n"
            )
            _add(tf, f"{pref}_matrix.mtx.gz", mtx)

    conds = load_gse247694_uvb_sc_tar(tar_path)
    res = evaluate_gse247694_uvb_sc(conds)
    assert res["s1_myeloid_il1b"]["verdict"] == "SC_UVB_MYELOID_IL1B_COMPARTMENT_CONFIRMED"


def test_arm_c_canine_nanostring_verdict(tmp_path: Path) -> None:
    xlsx = tmp_path / "GSE154024.xlsx"
    headers = [
        "ID_REF",
        "Probe Name",
        "Class Name",
        "Skin_biopsy_VKH_case1",
        "Skin_biopsy_VKH_case2",
        "Skin_biopsy_Vitiligo_case1",
        "Skin_biopsy_Healthy_Leg_Margin1",
        "Skin_biopsy_Healthy_Leg_Margin2",
        "Skin_biopsy_Healthy_Leg_Margin3",
        "Skin_biopsy_Healthy_Leg_Margin4",
        "Skin_biopsy_Healthy_Leg_Margin5",
    ]
    rows = [
        ["XM_1", "CXCL10", "Endogenous", "600", "550", "450", "20", "25", "18", "22", "19"],
        ["XM_2", "CXCL11", "Endogenous", "500", "480", "400", "15", "18", "12", "14", "16"],
        ["XM_3", "ISG15", "Endogenous", "700", "650", "550", "40", "45", "38", "42", "39"],
        ["XM_4", "USP18", "Endogenous", "300", "280", "260", "25", "22", "20", "24", "23"],
        ["XM_5", "TYR", "Endogenous", "10", "12", "15", "300", "320", "290", "310", "305"],
        [
            "XM_6",
            "KRT14",
            "Endogenous",
            "2000",
            "2000",
            "2000",
            "2000",
            "2000",
            "2000",
            "2000",
            "2000",
        ],
        [
            "HK_1",
            "B2M",
            "Housekeeping",
            "1000",
            "1000",
            "1000",
            "1000",
            "1000",
            "1000",
            "1000",
            "1000",
        ],
    ]
    _write_canine_xlsx(xlsx, headers, rows)
    samples = load_gse154024_canine_xlsx(xlsx)
    res = evaluate_gse154024_canine(samples)
    assert res["c1_ifn_conservation"]["verdict"] == "CANINE_AUTOIMMUNE_IFN_CONSERVATION_CONFIRMED"
