"""Unit tests for pre-registered peripheral blood / PBMC biomarker validation."""

from __future__ import annotations

import io
import tarfile
from pathlib import Path

import numpy as np
from scipy.io import mmwrite
from scipy.sparse import csc_array

from vitiligo.cellgemma.benchmark import IFN_JAK_MODULE
from vitiligo.cellgemma.immunome_atlas import TREG_IDENTITY_GENES
from vitiligo.models.blood_activity import (
    evaluate_blood_replication,
    load_gse231794_reference_donors,
    score_blood_modules,
    summarize_pbmc_matrix,
)


def test_scale_agnostic_module_scoring() -> None:
    # Linear-scale FPKM/CP10K -> log2 ratio
    lin_expr = {"ACTB": 1000.0, "GAPDH": 1000.0, "RPLP0": 1000.0}
    for g in IFN_JAK_MODULE:
        lin_expr[g] = 100.0
    for g in TREG_IDENTITY_GENES:
        lin_expr[g] = 10.0
    sc_lin = score_blood_modules(lin_expr, sample_id="S1", group="NSV")
    assert sc_lin.scale_mode == "linear_log2_ratio"
    assert sc_lin.s_ifn_jak > sc_lin.s_treg > 0.0

    # Log2 microarray scale -> mean difference
    log_expr = {"ACTB": 12.0, "GAPDH": 12.0, "RPLP0": 12.0}
    for g in IFN_JAK_MODULE:
        log_expr[g] = 10.0
    for g in TREG_IDENTITY_GENES:
        log_expr[g] = 6.0
    sc_log = score_blood_modules(log_expr, sample_id="S2", group="HC")
    assert sc_log.scale_mode == "log2_diff"
    assert np.isclose(sc_log.s_ifn_jak, -2.0)
    assert np.isclose(sc_log.s_treg, -6.0)


def test_summarize_pbmc_matrix_filters_atac_peaks_and_classifies_lineages() -> None:
    genes = [
        "CD3D",
        "CD8A",
        "CD4",
        "FOXP3",
        "NKG7",
        "KLRD1",
        "LYZ",
        "MS4A1",
        "STAT1",
        "IRF1",
        "ACTB",
        "GAPDH",
        "RPLP0",
        *[f"BG_{i}" for i in range(105)],
        "CHR1:100-500",  # synthetic ATAC peak row
    ]
    gidx = {g: i for i, g in enumerate(genes)}
    gex_mask = np.ones(len(genes), dtype=bool)
    gex_mask[-1] = False

    n_cells = 30
    dense = np.zeros((len(genes), n_cells), dtype=np.float64)
    dense[13:118, :] = 2.0  # 105 bg genes -> >=210 UMI and >=105 genes
    dense[gidx["ACTB"], :] = 20.0
    dense[gidx["GAPDH"], :] = 20.0
    dense[gidx["RPLP0"], :] = 20.0
    dense[gidx["STAT1"], :] = 5.0
    dense[gidx["IRF1"], :] = 5.0
    dense[-1, :] = 999.0  # huge ATAC peak count that must be ignored

    # 10 CD8, 10 CD4, 5 Treg, 5 B cells
    dense[gidx["CD3D"], :25] = 4.0
    dense[gidx["CD8A"], :10] = 4.0
    dense[gidx["CD4"], 10:20] = 4.0
    dense[gidx["FOXP3"], 20:25] = 4.0
    dense[gidx["MS4A1"], 25:30] = 4.0

    summary = summarize_pbmc_matrix(
        series="GSE282793",
        donor_id="VIT_SYN",
        group="NSV",
        gene_symbols=genes,
        count_matrix=csc_array(dense),
        gex_row_mask=gex_mask,
    )
    assert summary.n_cells_qc == 30
    assert summary.lineage_counts["cd8"] == 10
    assert summary.lineage_counts["cd4"] == 10
    assert summary.lineage_counts["treg"] == 5
    assert summary.lineage_counts["bcell"] == 5
    assert np.isclose(summary.lineage_shares["cd4"], 10 / 30)


def test_evaluate_blood_replication_mechanical_verdicts() -> None:
    def _mk(sid: str, grp: str, pair: str | None, ifn: float, treg: float) -> object:
        e = {"ACTB": 12.0, "GAPDH": 12.0, "RPLP0": 12.0}
        for g in IFN_JAK_MODULE:
            e[g] = ifn
        for g in TREG_IDENTITY_GENES:
            e[g] = treg
        return score_blood_modules(e, sample_id=sid, group=grp, pair_id=pair, force_log2_mode=True)

    pairs = [
        (
            _mk(f"VP{i}", "NSV", f"p{i}", 10.0 + i * 0.2, 5.0 - i * 0.1),
            _mk(f"NP{i}", "HC", f"p{i}", 7.0 + i * 0.1, 8.0 + i * 0.1),
        )
        for i in range(5)
    ]
    g20 = [_mk(f"V{i}", "NSV", None, 11.0 + i * 0.3, 4.5 + i * 0.1) for i in range(3)] + [
        _mk(f"C{i}", "HC", None, 7.5 + i * 0.2, 8.5 + i * 0.2) for i in range(3)
    ]

    from vitiligo.models.blood_activity import SingleCellDonorSummary

    def _sc(series: str, did: str, grp: str, cd4_s: float) -> SingleCellDonorSummary:
        return SingleCellDonorSummary(
            series=series,
            donor_id=did,
            group=grp,
            n_cells_raw=100,
            n_cells_qc=100,
            n_classified_6lineage=100,
            lineage_counts={
                "cd8": 20,
                "cd4": int(cd4_s * 100),
                "treg": 3,
                "nk": 10,
                "mono_dc": 20,
                "bcell": 10,
            },
            lineage_shares={
                "cd8": 0.20,
                "cd4": cd4_s,
                "treg": 0.03,
                "nk": 0.10,
                "mono_dc": 0.20,
                "bcell": 0.10,
            },
            all_pbmc_s_ifn_jak=0.5,
            all_pbmc_s_treg=0.2,
            cd8_s_ifn_jak=0.6,
            cd8_s_cd8_cyto=0.4,
            treg_s_treg=0.3,
        )

    g28 = [_sc("GSE282793", f"VIT{i}", "NSV", 0.24 + i * 0.005) for i in range(6)]
    g23 = [_sc("GSE231794", f"PV{i}", "PV", 0.26 + i * 0.01) for i in range(5)] + [
        _sc("GSE231794", f"HC{i}", "HC", 0.42 + i * 0.01) for i in range(3)
    ]

    rep = evaluate_blood_replication(
        gse186928_pairs=pairs,  # type: ignore[arg-type]
        gse205751_samples=g20,  # type: ignore[arg-type]
        gse282793_donors=g28,
        gse231794_donors=g23,
        prereg_sha256="abcdef",
    )
    assert rep["decision"]["outcome1_blood_verdict"] == "BLOOD_IFN_JAK_REPLICATED"
    assert rep["decision"]["treg_depletion_verdict"] == "BLOOD_TREG_DEPLETION_REPLICATED"
    assert rep["decision"]["sc_lineage_verdict"] == "SC_CD4_DEPLETION_CONSISTENT"


def test_load_gse231794_nested_uncompressed_tar_gz(tmp_path: Path) -> None:
    """Verify nested .tar.gz archives with plain genes.tsv and matrix.mtx parse cleanly."""
    genes = [
        "CD3D",
        "CD8A",
        "CD4",
        "FOXP3",
        "ACTB",
        "GAPDH",
        "RPLP0",
        "STAT1",
        *[f"BG_{i}" for i in range(105)],
    ]
    dense = np.zeros((len(genes), 4), dtype=np.float64)
    dense[8:, :] = 3.0  # >=315 UMIs and >=105 genes
    dense[0, :] = 2.0  # CD3D
    dense[1, :2] = 2.0  # CD8A
    dense[2, 2:] = 2.0  # CD4
    dense[4:7, :] = 10.0  # HK

    mtx_buf = io.BytesIO()
    mmwrite(mtx_buf, csc_array(dense))
    mtx_bytes = mtx_buf.getvalue()
    genes_bytes = "\n".join(f"ENSG{i:04d}\t{g}" for i, g in enumerate(genes)).encode("utf-8")

    inner_buf = io.BytesIO()
    with tarfile.open(fileobj=inner_buf, mode="w:gz") as inner:
        for fname, payload in (("./genes.tsv", genes_bytes), ("./matrix.mtx", mtx_bytes)):
            ti = tarfile.TarInfo(name=fname)
            ti.size = len(payload)
            inner.addfile(ti, io.BytesIO(payload))
    inner_bytes = inner_buf.getvalue()

    outer_path = tmp_path / "GSE231794_RAW.tar"
    with tarfile.open(outer_path, "w") as outer:
        ti = tarfile.TarInfo(name="GSM7300463_PV1_matrix.tar.gz")
        ti.size = len(inner_bytes)
        outer.addfile(ti, io.BytesIO(inner_bytes))

    donors = load_gse231794_reference_donors(outer_path)
    assert len(donors) == 1
    assert donors[0].donor_id == "PV1"
    assert donors[0].group == "PV"
    assert donors[0].n_cells_qc == 4
    assert donors[0].lineage_counts["cd8"] == 2
    assert donors[0].lineage_counts["cd4"] == 2
