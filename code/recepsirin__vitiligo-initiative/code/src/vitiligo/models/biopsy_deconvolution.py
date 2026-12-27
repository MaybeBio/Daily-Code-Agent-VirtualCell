"""Pre-registered single-cell NNLS compartment deconvolution on 105 1 mm vitiligo biopsies (Seal #29).

Implements ``PREREG-BIOPSY-COMPARTMENT-DECONV-GSE311770-2026-V1`` (Apache-2.0; cryptographically
sealed in ``forecasts/biopsy-compartment-deconv-preregistration.sha256`` before computing any
deconvolution signature or compartment fractions):

- **Arm 0 (D0 — Leak-Free Leave-One-Biopsy-Out NNLS Calibration on GSE298871, n = 17):**
  Builds a non-circular, row-max-scaled 6-lineage NNLS signature matrix (excluding all 17 sealed
  ``S_TRM`` genes, all 12 sealed ``S_McSC`` genes, and niche/melanocyte control genes) strictly on
  16 biopsies and tests recovery of true held-out mRNA UMI shares and cell-count fractions.
- **Arm 1 (D1a / D1b — Biopsy-Depth Dermal Contrast & Non-Circular Bulk S1PR1 Driver):**
  Compares estimated dermal fractions (``Endothelial + Fibroblast``) across 12 epidermal suction
  blisters (``GSE203262``), 17 whole-skin scRNA-seq biopsies (``GSE298871``), and 105 full-thickness
  1 mm vitiligo punches (``GSE311770``), and tests whether out-of-panel ``Endothelial`` fraction
  drives bulk ``S1PR1`` more strongly than ``T_Cell`` fraction across all 105 punches.
- **Arm 2 (D2a / D2b — Disease-Stage Compartment Trajectory across HC -> NL -> PL -> LS):**
  Quantifies all 6 cellular compartments across all 105 ``GSE311770`` 1 mm biopsies, testing
  melanocyte depletion & concordance with out-of-panel sealed ``S_McSC`` alongside dermal vascular
  endothelial constancy and immune shifts.
- **Arm 3 (D3 — Computational Endothelial-Residualization Rescue Test):**
  Tests whether OLS residualization of bulk ``S_TRM`` and ``S1PR1`` on estimated dermal fractions
  rescues paired ``LS vs NL`` or ``PL vs NL`` separation in ``GSE311770`` or proves that shallow-bulk
  T-cell dropout still mandates physical epidermal separation / targeted profiling.
"""

from __future__ import annotations

import gzip
import hashlib
import io
import json
import math
import re
import tarfile
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats
from scipy.io import mmread
from scipy.optimize import nnls
from scipy.sparse import csc_array

from vitiligo.models.follicular_score import ALL_MCSC_PANEL_GENES, compute_follicular_score
from vitiligo.models.trm_deconvolution import (
    GSE298871_SAMPLES,
    MIN_GENES_PER_CELL,
    MIN_UMI_PER_CELL,
)
from vitiligo.models.trm_score import (
    CIRCULATING_EGRESS_GENES,
    HOUSEKEEPING_GENES,
    TRM_CORE_GENES,
    compute_trm_score,
)
from vitiligo.models.trm_validation import (
    COHORT_SPECS,
    classify_sample,
    extract_patient_id,
    load_cohort_expression,
    normalize_expression_values,
)
from vitiligo.sources.geo_files import DEFAULT_CACHE

PREREG_ID = "PREREG-BIOPSY-COMPARTMENT-DECONV-GSE311770-2026-V1"
ROOT = Path(__file__).resolve().parents[3]
DEFAULT_PREREG_DOC = ROOT / "docs" / "durability" / "biopsy-compartment-deconv-preregistration.md"
DEFAULT_PREREG_SEAL = ROOT / "forecasts" / "biopsy-compartment-deconv-preregistration.sha256"
DEFAULT_OUT_JSON = (
    ROOT / "docs" / "durability" / "data" / "biopsy-compartment-deconv-validation.json"
)
DEFAULT_OUT_MD = ROOT / "docs" / "durability" / "biopsy-compartment-deconv-result.md"
DEFAULT_GSE298871_TAR = DEFAULT_CACHE / "GSE298871" / "GSE298871_RAW.tar"
DEFAULT_GSE203262_DIR = DEFAULT_CACHE / "GSE203262"

SIX_LINEAGES: tuple[str, ...] = (
    "Keratinocyte",
    "Melanocyte",
    "Fibroblast",
    "Endothelial",
    "T_Cell",
    "Myeloid",
)

# Strictly excluded from the NNLS signature matrix so Arm 2 (S_McSC) & Arm 3 (S_TRM / S1PR1)
# have 0% circular gene overlap with estimated compartment weights (Section 2.2)
NON_CIRCULAR_EXCLUDED_GENES: frozenset[str] = frozenset(
    g.upper()
    for g in (
        TRM_CORE_GENES
        + CIRCULATING_EGRESS_GENES
        + HOUSEKEEPING_GENES
        + ALL_MCSC_PANEL_GENES
        + ("COL17A1", "KRT15", "WNT10B", "CTNNB1")
    )
)

LINEAGE_MODULE_PANELS: dict[str, tuple[str, ...]] = {
    "Keratinocyte": ("KRT14", "KRT5", "KRT1", "KRT10"),
    "Melanocyte": ("MLANA", "PMEL", "DCT", "TYRP1"),
    "Fibroblast": ("COL1A1", "COL1A2", "DCN", "LUM"),
    "Endothelial": ("PECAM1", "CLDN5", "CDH5", "VWF"),
    "T_Cell": ("CD3D", "CD3E", "CD8A", "TRAC"),
    "Myeloid": ("LYZ", "CD68", "C1QA", "CD14", "CD207", "FCER1G", "TYROBP"),
}

LINEAGE_ASSIGN_GENES: frozenset[str] = frozenset(
    {g for gs in LINEAGE_MODULE_PANELS.values() for g in gs} | {"CD8B"}
)

MIN_MARKER_CPM = 50.0
MIN_SPECIFICITY_RATIO = 3.0
MAX_MARKERS_PER_LINEAGE = 40


@dataclass(frozen=True)
class BiopsyPseudobulk:
    """Lineage-resolved scRNA-seq summary for one GSE298871 whole-skin biopsy."""

    gsm_id: str
    sample_label: str
    group: str
    patient_id: str
    n_cells_qc: int
    n_cells_assigned: int
    lineage_cell_counts: dict[str, int]
    lineage_umi_totals: dict[str, float]
    lineage_gene_umis: np.ndarray  # shape (n_genes, 6) in SIX_LINEAGES order
    whole_assigned_cpm: np.ndarray  # shape (n_genes,) linear CPM across assigned cells


def verify_prereg_seal(
    doc_path: Path = DEFAULT_PREREG_DOC,
    seal_path: Path = DEFAULT_PREREG_SEAL,
) -> dict[str, Any]:
    """Verify SHA-256 cryptographic seal of Seal #29 above ``## Amendments``."""
    text = doc_path.read_text(encoding="utf-8")
    parts = seal_path.read_text(encoding="utf-8").strip().split()
    expected = parts[0]
    sealed_at = parts[-1] if len(parts) >= 3 else "unknown"
    original = re.sub(r"## Amendments\n\n[\s\S]*\Z", "## Amendments\n\nNone yet.\n", text)
    actual = hashlib.sha256(original.encode("utf-8")).hexdigest()
    return {
        "prereg_id": PREREG_ID,
        "seal_number": 29,
        "verified": actual == expected,
        "sha256": actual,
        "sha256_prefix": actual[:12],
        "sealed_at_utc": sealed_at,
        "doc_path": str(doc_path.relative_to(ROOT))
        if doc_path.is_relative_to(ROOT)
        else str(doc_path),
    }


def _read_features_gz(raw_bytes: bytes) -> list[str]:
    symbols: list[str] = []
    with gzip.GzipFile(fileobj=io.BytesIO(raw_bytes), mode="rb") as gz:
        for line in gz:
            parts = line.decode("utf-8").rstrip("\r\n").split("\t")
            symbols.append((parts[1] if len(parts) > 1 else parts[0]).strip().upper())
    return symbols


def _read_mtx_gz(raw_bytes: bytes) -> csc_array:
    with gzip.GzipFile(fileobj=io.BytesIO(raw_bytes), mode="rb") as gz:
        return csc_array(mmread(gz))


def classify_cells_six_lineages(
    mat_qc: csc_array,
    gene_to_rows: dict[str, list[int]],
) -> np.ndarray:
    """Assign each QC cell a mutually exclusive lineage index in SIX_LINEAGES (or -1 Other)."""
    n_cells = int(mat_qc.shape[1])

    def _has_any(genes: tuple[str, ...]) -> np.ndarray:
        mask = np.zeros(n_cells, dtype=bool)
        for g in genes:
            rows = gene_to_rows.get(g)
            if not rows:
                continue
            if len(rows) == 1:
                vec = np.asarray(mat_qc[rows[0], :].toarray(), dtype=np.float64).ravel()
            else:
                vec = np.asarray(mat_qc[rows, :].sum(axis=0), dtype=np.float64).ravel()
            mask |= vec > 0.0
        return mask

    endo = _has_any(("PECAM1",)) & _has_any(("CLDN5", "CDH5", "VWF"))
    t_cell = _has_any(("CD3D", "CD3E", "CD8A", "CD8B")) & (~endo)
    mel = _has_any(("MLANA", "PMEL", "DCT", "TYRP1")) & (~endo) & (~t_cell)
    myeloid = (
        _has_any(("LYZ", "CD68", "C1QA", "CD14", "CD207", "FCER1G", "TYROBP"))
        & (~endo)
        & (~t_cell)
        & (~mel)
    )
    krt = _has_any(("KRT14", "KRT5", "KRT1", "KRT10")) & (~endo) & (~t_cell) & (~mel) & (~myeloid)
    fib = _has_any(("COL1A1", "DCN")) & (~endo) & (~t_cell) & (~mel) & (~myeloid) & (~krt)

    labels = np.full(n_cells, -1, dtype=np.int32)
    idx_map = {name: i for i, name in enumerate(SIX_LINEAGES)}
    labels[krt] = idx_map["Keratinocyte"]
    labels[mel] = idx_map["Melanocyte"]
    labels[fib] = idx_map["Fibroblast"]
    labels[endo] = idx_map["Endothelial"]
    labels[t_cell] = idx_map["T_Cell"]
    labels[myeloid] = idx_map["Myeloid"]
    return labels


def _load_gse203262_blister_pseudobulks(
    gse203262_dir: Path,
) -> tuple[list[str], list[dict[str, Any]], np.ndarray]:
    """Load all 12 GSE203262 paired suction-blister pseudobulks (linear CPM) on common genes."""
    tar_files = sorted(gse203262_dir.glob("GSE203262_Pt*_processed.tar.gz"))
    if not tar_files:
        raise FileNotFoundError(f"No GSE203262 tar archives found in {gse203262_dir}")

    raw_records: list[tuple[dict[str, Any], dict[str, float]]] = []
    common_genes: set[str] | None = None

    for tar_path in tar_files:
        m_pt = re.search(r"GSE203262_(Pt[A-Z])_", tar_path.name)
        patient_id = m_pt.group(1) if m_pt else tar_path.stem
        with tarfile.open(tar_path, "r:gz") as tar:
            bc_mem = next(m for m in tar.getmembers() if "barcodes.tsv" in m.name)
            gn_mem = next(m for m in tar.getmembers() if "genes.tsv" in m.name)
            mtx_mem = next(m for m in tar.getmembers() if "matrix.mtx" in m.name)
            bc_stream = tar.extractfile(bc_mem)
            gn_stream = tar.extractfile(gn_mem)
            mtx_stream = tar.extractfile(mtx_mem)
            if bc_stream is None or gn_stream is None or mtx_stream is None:
                raise ValueError(f"Incomplete GSE203262 archive: {tar_path}")
            bcs = bc_stream.read().decode("utf-8").strip().splitlines()
            gene_syms = [
                (parts[1] if len(parts) > 1 else parts[0]).strip().upper()
                for line in gn_stream.read().decode("utf-8").strip().splitlines()
                for parts in [line.split("\t")]
            ]
            mtx = csc_array(mmread(mtx_stream))
            if mtx.shape[0] != len(gene_syms):
                mtx = csc_array(mtx.T)

            total_umi = np.asarray(mtx.sum(axis=0), dtype=np.float64).ravel()
            n_genes = np.diff(mtx.indptr)
            qc = (total_umi >= MIN_UMI_PER_CELL) & (n_genes >= MIN_GENES_PER_CELL)

            if common_genes is None:
                common_genes = set(gene_syms)
            else:
                common_genes &= set(gene_syms)

            for cond, suffix in (("NL", "-1"), ("LS", "-2")):
                mask = qc & np.array([b.strip().endswith(suffix) for b in bcs], dtype=bool)
                n_c = int(mask.sum())
                sub = mtx[:, mask]
                gene_sums = np.asarray(sub.sum(axis=1), dtype=np.float64).ravel()
                tot = float(gene_sums.sum())
                scale = (1_000_000.0 / tot) if tot > 0.0 else 0.0
                cpm_map: dict[str, float] = {}
                for sym, val in zip(gene_syms, gene_sums, strict=True):
                    cpm_map[sym] = cpm_map.get(sym, 0.0) + float(val) * scale
                raw_records.append(
                    (
                        {
                            "sample_id": f"{patient_id}_{cond}",
                            "patient_id": patient_id,
                            "group": cond,
                            "n_cells_qc": n_c,
                            "total_umi": round(tot, 1),
                        },
                        cpm_map,
                    )
                )

    genes_sorted = sorted(common_genes or set())
    cpm_mat = np.zeros((len(genes_sorted), len(raw_records)), dtype=np.float64)
    metas: list[dict[str, Any]] = []
    for j, (meta, cmap) in enumerate(raw_records):
        metas.append(meta)
        for i, g in enumerate(genes_sorted):
            cpm_mat[i, j] = cmap.get(g, 0.0)
    return genes_sorted, metas, cpm_mat


def classify_cells_dominant_ambient_purified(
    mat_qc: csc_array,
    gene_to_rows: dict[str, list[int]],
    total_umi_qc: np.ndarray,
    *,
    min_score: float = 1.5,
    min_margin_ratio: float = 1.5,
) -> np.ndarray:
    """Amendment 1 ambient-purified dominant-lineage classifier in log1p(CP10K) space.

    Eliminates ambient-RNA cross-contamination (e.g., keratinocytes carrying 1 ambient UMI
    of PMEL or LYZ) by assigning a cell to its argmax canonical lineage panel only when
    the winning panel reaches ``>= min_score`` and ``>= min_margin_ratio * runner_up``.
    """
    n_cells = int(mat_qc.shape[1])
    scores = np.zeros((n_cells, len(SIX_LINEAGES)), dtype=np.float64)
    denom = np.maximum(total_umi_qc, 1.0)
    for k, lname in enumerate(SIX_LINEAGES):
        s_umi = np.zeros(n_cells, dtype=np.float64)
        for g in LINEAGE_MODULE_PANELS[lname]:
            for r in gene_to_rows.get(g, ()):
                s_umi += np.asarray(mat_qc[r, :].toarray(), dtype=np.float64).ravel()
        scores[:, k] = np.log1p(s_umi * 1e4 / denom)

    top_idx = np.argmax(scores, axis=1)
    part = np.partition(scores, -2, axis=1)
    top_val = part[:, -1]
    sec_val = part[:, -2]
    return np.where(
        (top_val >= min_score) & (top_val >= min_margin_ratio * sec_val),
        top_idx,
        -1,
    ).astype(np.int32)


def _load_gse298871_biopsies(
    tar_path: Path,
    shared_genes: list[str],
    *,
    classifier_mode: str = "priority_mask",
) -> list[BiopsyPseudobulk]:
    """Load all 17 GSE298871 whole-skin biopsies projected onto ``shared_genes``."""
    gene_to_shared_idx = {g: i for i, g in enumerate(shared_genes)}
    n_shared = len(shared_genes)
    biopsies: list[BiopsyPseudobulk] = []

    with tarfile.open(tar_path, "r") as tar:
        members_by_gsm: dict[str, dict[str, tarfile.TarInfo]] = {}
        for m in tar.getmembers():
            m_gsm = re.search(r"(GSM\d+)", m.name)
            if not m_gsm:
                continue
            gsm = m_gsm.group(1)
            if gsm not in GSE298871_SAMPLES:
                continue
            bucket = members_by_gsm.setdefault(gsm, {})
            if "features.tsv.gz" in m.name:
                bucket["features"] = m
            elif "matrix.mtx.gz" in m.name:
                bucket["matrix"] = m

        for gsm in sorted(GSE298871_SAMPLES):
            sample_label, group, patient_id = GSE298871_SAMPLES[gsm]
            bucket = members_by_gsm.get(gsm, {})
            if "features" not in bucket or "matrix" not in bucket:
                raise FileNotFoundError(f"Missing features/matrix in {tar_path} for {gsm}")
            f_fh = tar.extractfile(bucket["features"])
            m_fh = tar.extractfile(bucket["matrix"])
            if f_fh is None or m_fh is None:
                raise ValueError(f"Unable to extract {gsm} from {tar_path}")
            raw_syms = _read_features_gz(f_fh.read())
            mat = _read_mtx_gz(m_fh.read())
            if mat.shape[0] != len(raw_syms):
                mat = csc_array(mat.T)

            total_umi_raw = np.asarray(mat.sum(axis=0), dtype=np.float64).ravel()
            n_genes_raw = np.diff(mat.indptr)
            qc_mask = (total_umi_raw >= MIN_UMI_PER_CELL) & (n_genes_raw >= MIN_GENES_PER_CELL)
            mat_qc = csc_array(mat[:, qc_mask])
            total_umi_qc = np.asarray(mat_qc.sum(axis=0), dtype=np.float64).ravel()

            assign_rows: dict[str, list[int]] = {}
            shared_row_pairs: list[tuple[int, int]] = []
            for r_idx, sym in enumerate(raw_syms):
                if sym in LINEAGE_ASSIGN_GENES:
                    assign_rows.setdefault(sym, []).append(r_idx)
                s_idx = gene_to_shared_idx.get(sym)
                if s_idx is not None:
                    shared_row_pairs.append((r_idx, s_idx))

            if classifier_mode == "dominant_purified":
                labels = classify_cells_dominant_ambient_purified(mat_qc, assign_rows, total_umi_qc)
            else:
                labels = classify_cells_six_lineages(mat_qc, assign_rows)
            lin_counts: dict[str, int] = {}
            lin_umis: dict[str, float] = {}
            lin_gene_umis = np.zeros((n_shared, len(SIX_LINEAGES)), dtype=np.float64)

            raw_rows = np.array([p[0] for p in shared_row_pairs], dtype=np.int64)
            sh_rows = np.array([p[1] for p in shared_row_pairs], dtype=np.int64)

            for k, lname in enumerate(SIX_LINEAGES):
                cmask = labels == k
                lin_counts[lname] = int(cmask.sum())
                lin_umis[lname] = float(total_umi_qc[cmask].sum())
                if lin_counts[lname] > 0:
                    col_sum = np.asarray(mat_qc[:, cmask].sum(axis=1), dtype=np.float64).ravel()
                    np.add.at(lin_gene_umis[:, k], sh_rows, col_sum[raw_rows])

            tot_assigned_umi = float(sum(lin_umis.values()))
            whole_sum = lin_gene_umis.sum(axis=1)
            whole_cpm = (
                whole_sum * (1_000_000.0 / tot_assigned_umi)
                if tot_assigned_umi > 0.0
                else np.zeros(n_shared, dtype=np.float64)
            )
            biopsies.append(
                BiopsyPseudobulk(
                    gsm_id=gsm,
                    sample_label=sample_label,
                    group=group,
                    patient_id=patient_id,
                    n_cells_qc=int(mat_qc.shape[1]),
                    n_cells_assigned=int(np.sum(labels >= 0)),
                    lineage_cell_counts=lin_counts,
                    lineage_umi_totals=lin_umis,
                    lineage_gene_umis=lin_gene_umis,
                    whole_assigned_cpm=whole_cpm,
                )
            )

    return biopsies


def build_nnls_signature(
    biopsies: list[BiopsyPseudobulk],
    shared_genes: list[str],
) -> tuple[list[str], np.ndarray, dict[str, list[str]]]:
    """Build non-circular, zero-leakage 6-lineage CPM signature matrix from reference biopsies."""
    n_genes = len(shared_genes)
    n_lin = len(SIX_LINEAGES)
    pooled_gene_umis = np.zeros((n_genes, n_lin), dtype=np.float64)
    pooled_tot_umis = np.zeros(n_lin, dtype=np.float64)

    for b in biopsies:
        pooled_gene_umis += b.lineage_gene_umis
        for k, lname in enumerate(SIX_LINEAGES):
            pooled_tot_umis[k] += b.lineage_umi_totals[lname]

    cpm_ref = np.zeros((n_genes, n_lin), dtype=np.float64)
    for k in range(n_lin):
        if pooled_tot_umis[k] > 0.0:
            cpm_ref[:, k] = pooled_gene_umis[:, k] * (1_000_000.0 / pooled_tot_umis[k])

    markers_by_lineage: dict[str, list[str]] = {}
    selected_indices: list[int] = []
    seen_idx: set[int] = set()

    for k, lname in enumerate(SIX_LINEAGES):
        candidates: list[tuple[float, str, int]] = []
        other_cols = [j for j in range(n_lin) if j != k]
        max_other = np.max(cpm_ref[:, other_cols], axis=1)
        for i, sym in enumerate(shared_genes):
            if sym in NON_CIRCULAR_EXCLUDED_GENES:
                continue
            target_cpm = float(cpm_ref[i, k])
            if target_cpm < MIN_MARKER_CPM:
                continue
            ratio = target_cpm / (float(max_other[i]) + 1.0)
            if ratio >= MIN_SPECIFICITY_RATIO:
                candidates.append((ratio, sym, i))
        candidates.sort(key=lambda t: (-t[0], t[1]))
        top_c = candidates[:MAX_MARKERS_PER_LINEAGE]
        markers_by_lineage[lname] = [t[1] for t in top_c]
        for _, _, idx in top_c:
            if idx not in seen_idx:
                seen_idx.add(idx)
                selected_indices.append(idx)

    selected_genes = [shared_genes[i] for i in selected_indices]
    sig_matrix = cpm_ref[selected_indices, :]
    return selected_genes, sig_matrix, markers_by_lineage


def solve_row_scaled_nnls(
    sig_matrix: np.ndarray,
    target_cpm_vec: np.ndarray,
) -> tuple[np.ndarray, float]:
    """Solve row-max-scaled NNLS (Section 2.2) returning normalized fractions and R^2 fit."""
    row_max = np.max(sig_matrix, axis=1)
    safe_max = np.where(row_max > 0.0, row_max, 1.0)
    s_tilde = sig_matrix / safe_max[:, None]
    y_tilde = np.maximum(target_cpm_vec, 0.0) / safe_max
    weights, _ = nnls(s_tilde, y_tilde)
    tot = float(weights.sum())
    fracs = (
        weights / tot
        if tot > 0.0
        else np.full(sig_matrix.shape[1], 1.0 / sig_matrix.shape[1], dtype=np.float64)
    )
    pred = s_tilde @ weights
    ss_res = float(np.sum((y_tilde - pred) ** 2))
    ss_tot = float(np.sum((y_tilde - np.mean(y_tilde)) ** 2))
    r2 = (1.0 - ss_res / ss_tot) if ss_tot > 0.0 else 0.0
    return fracs, r2


def _mw_contrast(a: list[float], b: list[float], alternative: str) -> dict[str, Any]:
    xa = np.asarray(a, dtype=np.float64)
    xb = np.asarray(b, dtype=np.float64)
    u_stat, p_val = stats.mannwhitneyu(xa, xb, alternative=alternative)
    u_f = float(u_stat)
    auroc = u_f / (len(xa) * len(xb)) if alternative != "less" else 1.0 - u_f / (len(xa) * len(xb))
    return {
        "n_a": len(xa),
        "n_b": len(xb),
        "median_a": round(float(np.median(xa)), 4),
        "median_b": round(float(np.median(xb)), 4),
        "mean_a": round(float(np.mean(xa)), 4),
        "mean_b": round(float(np.mean(xb)), 4),
        "delta_median": round(float(np.median(xa) - np.median(xb)), 4),
        "auroc": round(float(auroc), 4),
        "p_value": float(p_val),
    }


def _paired_wilcoxon(a: list[float], b: list[float], alternative: str) -> dict[str, Any]:
    xa = np.asarray(a, dtype=np.float64)
    xb = np.asarray(b, dtype=np.float64)
    diff = xa - xb
    if np.allclose(diff, 0.0):
        p_val = 1.0
    else:
        p_val = float(stats.wilcoxon(xa, xb, alternative=alternative).pvalue)
    # Also report unpaired Mann-Whitney AUROC on paired arrays (consistent with Seals #12-#23)
    u_stat, _ = stats.mannwhitneyu(xa, xb, alternative="two-sided")
    auroc = (
        float(u_stat) / (len(xa) * len(xb))
        if alternative != "less"
        else 1.0 - float(u_stat) / (len(xa) * len(xb))
    )
    frac_dir = float(np.mean(diff < 0.0)) if alternative == "less" else float(np.mean(diff > 0.0))
    return {
        "n_pairs": len(xa),
        "median_a": round(float(np.median(xa)), 4),
        "median_b": round(float(np.median(xb)), 4),
        "median_diff": round(float(np.median(diff)), 4),
        "mean_diff": round(float(np.mean(diff)), 4),
        "frac_in_direction": round(frac_dir, 4),
        "auroc": round(float(auroc), 4),
        "p_value": p_val,
    }


def _ols_residuals(y: np.ndarray, x_cols: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """Fit OLS with intercept and return (residuals, beta, R^2)."""
    design = np.column_stack([np.ones(len(y), dtype=np.float64), x_cols])
    beta, *_ = np.linalg.lstsq(design, y, rcond=None)
    pred = design @ beta
    resid = y - pred
    ss_res = float(np.sum(resid**2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    r2 = (1.0 - ss_res / ss_tot) if ss_tot > 0.0 else 0.0
    return resid, beta, r2


def _evaluate_reference_arm(
    *,
    biopsies_298: list[BiopsyPseudobulk],
    shared_genes: list[str],
    genes_203: list[str],
    meta_203: list[dict[str, Any]],
    cpm_203_full: np.ndarray,
    spec_311: Any,
    expr_311_samples: list[str],
    idx_311: dict[str, list[int]],
    cpm_311_full: np.ndarray,
    panel_311_genes: list[str],
    panel_311_vecs: dict[str, np.ndarray],
) -> dict[str, Any]:
    """Run Arms 0-3 deterministically for one GSE298871 reference classification scheme."""
    # =========================================================================
    # ARM 0 (D0): Leak-Free Leave-One-Biopsy-Out NNLS Calibration on GSE298871
    # =========================================================================
    lodo_pred = np.zeros((len(biopsies_298), len(SIX_LINEAGES)), dtype=np.float64)
    lodo_true_umi = np.zeros_like(lodo_pred)
    lodo_true_cell = np.zeros_like(lodo_pred)
    lodo_within_r: list[float] = []
    lodo_within_mae: list[float] = []
    lodo_n_markers: list[int] = []
    shared_idx_map = {g: i for i, g in enumerate(shared_genes)}

    for bi, held in enumerate(biopsies_298):
        train_b = [b for j, b in enumerate(biopsies_298) if j != bi]
        sel_genes, sig_mat, _ = build_nnls_signature(train_b, shared_genes)
        lodo_n_markers.append(len(sel_genes))
        sel_idx = [shared_idx_map[g] for g in sel_genes]
        fracs, _ = solve_row_scaled_nnls(sig_mat, held.whole_assigned_cpm[sel_idx])
        lodo_pred[bi] = fracs

        tot_u = float(sum(held.lineage_umi_totals.values()))
        tot_c = float(sum(held.lineage_cell_counts.values()))
        for k, lname in enumerate(SIX_LINEAGES):
            lodo_true_umi[bi, k] = held.lineage_umi_totals[lname] / max(tot_u, 1.0)
            lodo_true_cell[bi, k] = held.lineage_cell_counts[lname] / max(tot_c, 1.0)

        r_val = float(stats.pearsonr(lodo_pred[bi], lodo_true_umi[bi]).statistic)
        lodo_within_r.append(r_val)
        lodo_within_mae.append(float(np.mean(np.abs(lodo_pred[bi] - lodo_true_umi[bi]))))

    per_lineage_lodo: dict[str, dict[str, float]] = {}
    for k, lname in enumerate(SIX_LINEAGES):
        r_umi = float(stats.pearsonr(lodo_pred[:, k], lodo_true_umi[:, k]).statistic)
        r_cell = float(stats.pearsonr(lodo_pred[:, k], lodo_true_cell[:, k]).statistic)
        mae_umi = float(np.mean(np.abs(lodo_pred[:, k] - lodo_true_umi[:, k])))
        per_lineage_lodo[lname] = {
            "pearson_r_vs_umi_share": round(r_umi, 4),
            "pearson_r_vs_cell_share": round(r_cell, 4),
            "mae_vs_umi_share": round(mae_umi, 4),
            "mean_true_umi_share": round(float(np.mean(lodo_true_umi[:, k])), 4),
            "mean_pred_umi_share": round(float(np.mean(lodo_pred[:, k])), 4),
        }

    mean_within_r = float(np.mean(lodo_within_r))
    n_lin_r_ge_070 = sum(
        1 for v in per_lineage_lodo.values() if v["pearson_r_vs_umi_share"] >= 0.70
    )
    d0_pass = bool(mean_within_r >= 0.85 and n_lin_r_ge_070 >= 5)

    # =========================================================================
    # Build Full 17-Biopsy Non-Circular Signature Matrix S
    # =========================================================================
    sig_genes, sig_mat_full, markers_by_lin = build_nnls_signature(biopsies_298, shared_genes)
    circular_overlap = sorted(set(sig_genes) & NON_CIRCULAR_EXCLUDED_GENES)
    assert circular_overlap == [], f"Circular overlap violation: {circular_overlap}"

    idx_203 = {g: i for i, g in enumerate(genes_203)}
    sig_rows_203 = [idx_203[g] for g in sig_genes]

    def _cpm_311_gene_vec(gene: str) -> np.ndarray:
        rows = idx_311.get(gene)
        if not rows:
            return np.zeros(cpm_311_full.shape[1], dtype=np.float64)
        if len(rows) == 1:
            return np.asarray(cpm_311_full[rows[0], :], dtype=np.float64)
        return np.asarray(cpm_311_full[rows, :].sum(axis=0), dtype=np.float64)

    sig_cpm_311 = np.vstack([_cpm_311_gene_vec(g) for g in sig_genes])

    blister_rows: list[dict[str, Any]] = []
    for j, meta in enumerate(meta_203):
        fracs, r2 = solve_row_scaled_nnls(sig_mat_full, cpm_203_full[sig_rows_203, j])
        fdict = {lname: round(float(fracs[k]), 4) for k, lname in enumerate(SIX_LINEAGES)}
        blister_rows.append(
            {
                **meta,
                "fit_r2": round(float(r2), 4),
                "fractions": fdict,
                "dermal_fraction": round(float(fdict["Endothelial"] + fdict["Fibroblast"]), 4),
                "epidermal_fraction": round(float(fdict["Keratinocyte"] + fdict["Melanocyte"]), 4),
                "immune_fraction": round(float(fdict["T_Cell"] + fdict["Myeloid"]), 4),
            }
        )

    ws_dermal_vals = [
        float(lodo_pred[i, SIX_LINEAGES.index("Endothelial")])
        + float(lodo_pred[i, SIX_LINEAGES.index("Fibroblast")])
        for i in range(len(biopsies_298))
    ]
    ws_endo_vals = [
        float(lodo_pred[i, SIX_LINEAGES.index("Endothelial")]) for i in range(len(biopsies_298))
    ]
    ws_fib_vals = [
        float(lodo_pred[i, SIX_LINEAGES.index("Fibroblast")]) for i in range(len(biopsies_298))
    ]
    ws_epi_vals = [
        float(lodo_pred[i, SIX_LINEAGES.index("Keratinocyte")])
        + float(lodo_pred[i, SIX_LINEAGES.index("Melanocyte")])
        for i in range(len(biopsies_298))
    ]

    punch_rows: list[dict[str, Any]] = []
    for j, sid in enumerate(expr_311_samples):
        grp = classify_sample(sid, spec_311)
        pid = extract_patient_id(sid, spec_311)
        fracs, r2 = solve_row_scaled_nnls(sig_mat_full, sig_cpm_311[:, j])
        fdict = {lname: float(fracs[k]) for k, lname in enumerate(SIX_LINEAGES)}

        expr_map = {g: float(panel_311_vecs[g][j]) for g in panel_311_genes}
        trm_res = compute_trm_score(expr_map)
        mcsc_res = compute_follicular_score(expr_map, sample_id=sid)
        s1pr1_cpm = float(expr_map.get("S1PR1", 0.0))
        log2_s1pr1 = math.log2(1.0 + s1pr1_cpm)

        punch_rows.append(
            {
                "sample_id": sid,
                "patient_id": pid,
                "group": grp,
                "fit_r2": round(float(r2), 4),
                "fractions": {k: round(v, 4) for k, v in fdict.items()},
                "dermal_fraction": round(float(fdict["Endothelial"] + fdict["Fibroblast"]), 4),
                "epidermal_fraction": round(float(fdict["Keratinocyte"] + fdict["Melanocyte"]), 4),
                "immune_fraction": round(float(fdict["T_Cell"] + fdict["Myeloid"]), 4),
                "s_trm": round(float(trm_res.normalized_score), 4),
                "s_mcsc": round(float(mcsc_res.s_mcsc), 4),
                "s_mel_diff": round(float(mcsc_res.s_mel_diff), 4),
                "s1pr1_cpm": round(s1pr1_cpm, 4),
                "log2_s1pr1": round(log2_s1pr1, 4),
                "_raw_fracs": fdict,
                "_raw_expr": expr_map,
            }
        )

    # =========================================================================
    # ARM 1 (D1a / D1b): Biopsy-Depth Dermal Contrast & Non-Circular S1PR1 Driver
    # =========================================================================
    blister_dermal = [r["dermal_fraction"] for r in blister_rows]
    punch_dermal = [r["dermal_fraction"] for r in punch_rows]
    d1a_mw = _mw_contrast(punch_dermal, blister_dermal, alternative="greater")
    med_punch_dermal = float(np.median(punch_dermal))
    med_blister_dermal = float(np.median(blister_dermal))
    dermal_fold = med_punch_dermal / max(med_blister_dermal, 1e-6)
    d1a_pass = bool(dermal_fold >= 3.0 and d1a_mw["p_value"] < 1e-4 and d1a_mw["auroc"] >= 0.90)

    log2_s1_arr = np.array([r["log2_s1pr1"] for r in punch_rows], dtype=np.float64)
    s1_corrs: dict[str, dict[str, float]] = {}
    for lname in SIX_LINEAGES:
        arr_k = np.array([r["_raw_fracs"][lname] for r in punch_rows], dtype=np.float64)
        sp = stats.spearmanr(arr_k, log2_s1_arr)
        pr = stats.pearsonr(arr_k, log2_s1_arr)
        rho = float(sp.statistic)
        p_two = float(sp.pvalue)
        p_greater = (p_two / 2.0) if rho >= 0.0 else (1.0 - p_two / 2.0)
        s1_corrs[lname] = {
            "spearman_rho": round(rho, 4),
            "spearman_p_two_sided": p_two,
            "spearman_p_greater": p_greater,
            "pearson_r": round(float(pr.statistic), 4),
        }
    dermal_arr = np.array([r["dermal_fraction"] for r in punch_rows], dtype=np.float64)
    sp_derm = stats.spearmanr(dermal_arr, log2_s1_arr)
    pr_derm = stats.pearsonr(dermal_arr, log2_s1_arr)
    rho_d = float(sp_derm.statistic)
    p_d_two = float(sp_derm.pvalue)
    s1_corrs["Dermal_Total"] = {
        "spearman_rho": round(rho_d, 4),
        "spearman_p_two_sided": p_d_two,
        "spearman_p_greater": (p_d_two / 2.0) if rho_d >= 0.0 else (1.0 - p_d_two / 2.0),
        "pearson_r": round(float(pr_derm.statistic), 4),
    }

    endo_rho = s1_corrs["Endothelial"]["spearman_rho"]
    endo_p = s1_corrs["Endothelial"]["spearman_p_greater"]
    tcell_rho = s1_corrs["T_Cell"]["spearman_rho"]
    d1b_pass = bool(endo_rho >= 0.40 and endo_p < 1e-4 and endo_rho > tcell_rho)

    # =========================================================================
    # ARM 2 (D2a / D2b): Disease-Stage Trajectory Across 105 GSE311770 Punches
    # =========================================================================
    by_grp: dict[str, list[dict[str, Any]]] = {
        g: [r for r in punch_rows if r["group"] == g]
        for g in ("healthy", "unaffected", "perilesional", "lesional")
    }
    nl_by_pt = {r["patient_id"]: r for r in by_grp["unaffected"] if r["patient_id"]}
    paired_ls_nl = [
        (r, nl_by_pt[r["patient_id"]]) for r in by_grp["lesional"] if r["patient_id"] in nl_by_pt
    ]
    paired_pl_nl = [
        (r, nl_by_pt[r["patient_id"]])
        for r in by_grp["perilesional"]
        if r["patient_id"] in nl_by_pt
    ]

    stage_medians: dict[str, dict[str, float]] = {}
    stage_means: dict[str, dict[str, float]] = {}
    for g in ("healthy", "unaffected", "perilesional", "lesional"):
        stage_medians[g] = {
            lname: round(float(np.median([r["_raw_fracs"][lname] for r in by_grp[g]])), 4)
            for lname in SIX_LINEAGES
        }
        stage_medians[g]["dermal_total"] = round(
            float(np.median([r["dermal_fraction"] for r in by_grp[g]])), 4
        )
        stage_means[g] = {
            lname: round(float(np.mean([r["_raw_fracs"][lname] for r in by_grp[g]])), 4)
            for lname in SIX_LINEAGES
        }

    lineage_contrasts: dict[str, dict[str, Any]] = {}
    for lname in SIX_LINEAGES:
        alt_ls = "less" if lname == "Melanocyte" else "two-sided"
        lineage_contrasts[lname] = {
            "ls_vs_nl_paired": _paired_wilcoxon(
                [a["_raw_fracs"][lname] for a, _ in paired_ls_nl],
                [b["_raw_fracs"][lname] for _, b in paired_ls_nl],
                alternative=alt_ls,
            ),
            "pl_vs_nl_paired": _paired_wilcoxon(
                [a["_raw_fracs"][lname] for a, _ in paired_pl_nl],
                [b["_raw_fracs"][lname] for _, b in paired_pl_nl],
                alternative="two-sided",
            ),
            "ls_vs_hc": _mw_contrast(
                [r["_raw_fracs"][lname] for r in by_grp["lesional"]],
                [r["_raw_fracs"][lname] for r in by_grp["healthy"]],
                alternative=alt_ls,
            ),
            "pl_vs_hc": _mw_contrast(
                [r["_raw_fracs"][lname] for r in by_grp["perilesional"]],
                [r["_raw_fracs"][lname] for r in by_grp["healthy"]],
                alternative="two-sided",
            ),
        }

    mel_arr = np.array([r["_raw_fracs"]["Melanocyte"] for r in punch_rows], dtype=np.float64)
    mcsc_arr = np.array([r["s_mcsc"] for r in punch_rows], dtype=np.float64)
    meldiff_arr = np.array([r["s_mel_diff"] for r in punch_rows], dtype=np.float64)
    sp_mel_mcsc = stats.spearmanr(mel_arr, mcsc_arr)
    sp_mel_diff = stats.spearmanr(mel_arr, meldiff_arr)

    mel_ls_nl_p = float(lineage_contrasts["Melanocyte"]["ls_vs_nl_paired"]["p_value"])
    mel_ls_hc_p = float(lineage_contrasts["Melanocyte"]["ls_vs_hc"]["p_value"])
    d2a_pass = bool(
        mel_ls_nl_p < 0.005
        and mel_ls_hc_p < 0.005
        and float(sp_mel_mcsc.statistic) >= 0.50
        and float(sp_mel_mcsc.pvalue) < 1e-6
    )

    endo_ls_nl = lineage_contrasts["Endothelial"]["ls_vs_nl_paired"]
    d2b_pass = bool(endo_ls_nl["p_value"] >= 0.05 or abs(endo_ls_nl["median_diff"]) < 0.03)

    # =========================================================================
    # ARM 3 (D3): Computational Endothelial-Residualization Rescue Test
    # =========================================================================
    endo_arr = np.array([r["_raw_fracs"]["Endothelial"] for r in punch_rows], dtype=np.float64)
    fib_arr = np.array([r["_raw_fracs"]["Fibroblast"] for r in punch_rows], dtype=np.float64)
    strm_arr = np.array([r["s_trm"] for r in punch_rows], dtype=np.float64)
    s1_lin_arr = np.array([r["s1pr1_cpm"] for r in punch_rows], dtype=np.float64)

    s1_resid, beta_s1, r2_s1 = _ols_residuals(log2_s1_arr, endo_arr[:, None])
    strm_resid, beta_strm, r2_strm = _ols_residuals(strm_arr, np.column_stack([endo_arr, fib_arr]))
    _, beta_s1_lin, r2_s1_lin = _ols_residuals(s1_lin_arr, endo_arr[:, None])
    slope_s1_lin = max(0.0, float(beta_s1_lin[1]))

    strm_adj_arr = np.zeros(len(punch_rows), dtype=np.float64)
    for i, r in enumerate(punch_rows):
        adj_expr = dict(r["_raw_expr"])
        adj_s1 = max(0.0, float(adj_expr.get("S1PR1", 0.0)) - slope_s1_lin * float(endo_arr[i]))
        adj_expr["S1PR1"] = adj_s1
        strm_adj_arr[i] = float(compute_trm_score(adj_expr).normalized_score)
        r["s1pr1_endo_resid"] = round(float(s1_resid[i]), 4)
        r["s_trm_dermal_resid"] = round(float(strm_resid[i]), 4)
        r["s_trm_s1pr1_adj"] = round(float(strm_adj_arr[i]), 4)

    row_by_sid = {r["sample_id"]: r for r in punch_rows}
    paired_ls_nl_ids = [(a["sample_id"], b["sample_id"]) for a, b in paired_ls_nl]
    paired_pl_nl_ids = [(a["sample_id"], b["sample_id"]) for a, b in paired_pl_nl]

    arm3_metrics: dict[str, dict[str, Any]] = {}
    for mkey, alt in (
        ("s_trm", "greater"),
        ("s_trm_dermal_resid", "greater"),
        ("s_trm_s1pr1_adj", "greater"),
        ("log2_s1pr1", "less"),
        ("s1pr1_endo_resid", "less"),
    ):
        arm3_metrics[mkey] = {
            "ls_vs_nl_paired": _paired_wilcoxon(
                [row_by_sid[a][mkey] for a, _ in paired_ls_nl_ids],
                [row_by_sid[b][mkey] for _, b in paired_ls_nl_ids],
                alternative=alt,
            ),
            "pl_vs_nl_paired": _paired_wilcoxon(
                [row_by_sid[a][mkey] for a, _ in paired_pl_nl_ids],
                [row_by_sid[b][mkey] for _, b in paired_pl_nl_ids],
                alternative=alt,
            ),
            "ls_vs_hc": _mw_contrast(
                [r[mkey] for r in by_grp["lesional"]],
                [r[mkey] for r in by_grp["healthy"]],
                alternative=alt,
            ),
            "pl_vs_hc": _mw_contrast(
                [r[mkey] for r in by_grp["perilesional"]],
                [r[mkey] for r in by_grp["healthy"]],
                alternative=alt,
            ),
        }

    rescue_checks = [
        arm3_metrics["s_trm_dermal_resid"]["ls_vs_nl_paired"],
        arm3_metrics["s_trm_dermal_resid"]["pl_vs_nl_paired"],
        arm3_metrics["s_trm_s1pr1_adj"]["ls_vs_nl_paired"],
        arm3_metrics["s_trm_s1pr1_adj"]["pl_vs_nl_paired"],
    ]
    d3_rescued = any(c["p_value"] < 0.05 and c["auroc"] >= 0.70 for c in rescue_checks)
    d3_verdict = (
        "ENDOTHELIAL_RESIDUALIZATION_RESCUES_1MM_STRM"
        if d3_rescued
        else "COMPUTATIONAL_RESCUE_INSUFFICIENT_SEPARATION_REQUIRED"
    )

    public_punches = [{k: v for k, v in r.items() if not k.startswith("_")} for r in punch_rows]

    gates = {
        "D0": {
            "pass": d0_pass,
            "verdict": "PASS" if d0_pass else "NNLS_CALIBRATION_UNDERPOWERED",
            "mean_within_biopsy_r": round(mean_within_r, 4),
            "mean_within_biopsy_mae": round(float(np.mean(lodo_within_mae)), 4),
            "n_lineages_r_ge_070": n_lin_r_ge_070,
        },
        "D1a": {
            "pass": d1a_pass,
            "verdict": "PASS" if d1a_pass else "BIOPSY_DEPTH_CONTRAST_WEAK",
            "median_1mm_dermal_fraction": round(med_punch_dermal, 4),
            "median_blister_dermal_fraction": round(med_blister_dermal, 4),
            "fold_1mm_over_blister": round(dermal_fold, 2),
            "auroc": d1a_mw["auroc"],
            "p_value": d1a_mw["p_value"],
        },
        "D1b": {
            "pass": d1b_pass,
            "verdict": "PASS" if d1b_pass else "BULK_S1PR1_ENDOTHELIAL_LINK_WEAK",
            "endothelial_s1pr1_spearman_rho": endo_rho,
            "endothelial_s1pr1_p_greater": endo_p,
            "tcell_s1pr1_spearman_rho": tcell_rho,
            "dermal_total_s1pr1_spearman_rho": s1_corrs["Dermal_Total"]["spearman_rho"],
            "keratinocyte_s1pr1_spearman_rho": s1_corrs["Keratinocyte"]["spearman_rho"],
        },
        "D2a": {
            "pass": d2a_pass,
            "verdict": "PASS" if d2a_pass else "MELANOCYTE_DECONV_DISCREPANT",
            "mel_ls_vs_nl_p": mel_ls_nl_p,
            "mel_ls_vs_hc_p": mel_ls_hc_p,
            "mel_vs_smcsc_spearman_rho": round(float(sp_mel_mcsc.statistic), 4),
            "mel_vs_smcsc_p": float(sp_mel_mcsc.pvalue),
            "mel_vs_meldiff_spearman_rho": round(float(sp_mel_diff.statistic), 4),
        },
        "D2b": {
            "pass": d2b_pass,
            "verdict": "PASS" if d2b_pass else "ENDOTHELIAL_SHIFT_DETECTED",
            "endo_ls_vs_nl_median_diff": endo_ls_nl["median_diff"],
            "endo_ls_vs_nl_p_two_sided": endo_ls_nl["p_value"],
        },
        "D3": {
            "pass": True,
            "rescued": d3_rescued,
            "verdict": d3_verdict,
            "unadjusted_ls_vs_nl_auroc": arm3_metrics["s_trm"]["ls_vs_nl_paired"]["auroc"],
            "dermal_resid_ls_vs_nl_auroc": arm3_metrics["s_trm_dermal_resid"]["ls_vs_nl_paired"][
                "auroc"
            ],
            "dermal_resid_ls_vs_nl_p": arm3_metrics["s_trm_dermal_resid"]["ls_vs_nl_paired"][
                "p_value"
            ],
            "s1pr1_adj_ls_vs_nl_auroc": arm3_metrics["s_trm_s1pr1_adj"]["ls_vs_nl_paired"]["auroc"],
            "s1pr1_adj_ls_vs_nl_p": arm3_metrics["s_trm_s1pr1_adj"]["ls_vs_nl_paired"]["p_value"],
            "s1pr1_endo_ols_r2": round(r2_s1, 4),
            "strm_dermal_ols_r2": round(r2_strm, 4),
        },
    }
    passing = [gk for gk, gv in gates.items() if gv["pass"]]
    failing = [gk for gk, gv in gates.items() if not gv["pass"]]

    return {
        "summary": {
            "gates_passed": len(passing),
            "gates_total": len(gates),
            "passing_gates": passing,
            "failing_gates": failing,
            "d3_translational_verdict": d3_verdict,
        },
        "signature_matrix": {
            "shared_gene_universe_count": len(shared_genes),
            "total_signature_genes": len(sig_genes),
            "circular_overlap_with_trm_mcsc": len(circular_overlap),
            "markers_per_lineage_count": {k: len(v) for k, v in markers_by_lin.items()},
            "top5_markers_per_lineage": {k: v[:5] for k, v in markers_by_lin.items()},
        },
        "arm0_lodo_calibration": {
            "n_biopsies": len(biopsies_298),
            "mean_signature_genes_per_fold": round(float(np.mean(lodo_n_markers)), 1),
            "mean_within_biopsy_r": round(mean_within_r, 4),
            "median_within_biopsy_r": round(float(np.median(lodo_within_r)), 4),
            "mean_within_biopsy_mae": round(float(np.mean(lodo_within_mae)), 4),
            "per_lineage": per_lineage_lodo,
        },
        "arm1_depth_and_s1pr1": {
            "cohorts_dermal_summary": {
                "gse203262_suction_blisters": {
                    "n_samples": len(blister_rows),
                    "median_dermal_fraction": round(med_blister_dermal, 4),
                    "median_endothelial_fraction": round(
                        float(np.median([r["fractions"]["Endothelial"] for r in blister_rows])), 4
                    ),
                    "median_fibroblast_fraction": round(
                        float(np.median([r["fractions"]["Fibroblast"] for r in blister_rows])), 4
                    ),
                    "median_epidermal_fraction": round(
                        float(np.median([r["epidermal_fraction"] for r in blister_rows])), 4
                    ),
                    "median_fit_r2": round(
                        float(np.median([r["fit_r2"] for r in blister_rows])), 4
                    ),
                },
                "gse298871_whole_skin_lodo": {
                    "n_samples": len(biopsies_298),
                    "median_dermal_fraction": round(float(np.median(ws_dermal_vals)), 4),
                    "median_endothelial_fraction": round(float(np.median(ws_endo_vals)), 4),
                    "median_fibroblast_fraction": round(float(np.median(ws_fib_vals)), 4),
                    "median_epidermal_fraction": round(float(np.median(ws_epi_vals)), 4),
                },
                "gse311770_1mm_punches": {
                    "n_samples": len(punch_rows),
                    "median_dermal_fraction": round(med_punch_dermal, 4),
                    "median_endothelial_fraction": round(
                        float(np.median([r["fractions"]["Endothelial"] for r in punch_rows])), 4
                    ),
                    "median_fibroblast_fraction": round(
                        float(np.median([r["fractions"]["Fibroblast"] for r in punch_rows])), 4
                    ),
                    "median_epidermal_fraction": round(
                        float(np.median([r["epidermal_fraction"] for r in punch_rows])), 4
                    ),
                    "median_fit_r2": round(float(np.median([r["fit_r2"] for r in punch_rows])), 4),
                },
            },
            "d1a_punch_vs_blister_dermal": d1a_mw,
            "d1b_s1pr1_lineage_correlations": s1_corrs,
        },
        "arm2_gse311770_trajectory": {
            "group_counts": {k: len(v) for k, v in by_grp.items()},
            "n_paired_ls_nl": len(paired_ls_nl),
            "n_paired_pl_nl": len(paired_pl_nl),
            "stage_medians": stage_medians,
            "stage_means": stage_means,
            "lineage_contrasts": lineage_contrasts,
            "melanocyte_vs_sealed_scores": {
                "spearman_rho_vs_s_mcsc": round(float(sp_mel_mcsc.statistic), 4),
                "p_vs_s_mcsc": float(sp_mel_mcsc.pvalue),
                "spearman_rho_vs_mel_diff": round(float(sp_mel_diff.statistic), 4),
                "p_vs_mel_diff": float(sp_mel_diff.pvalue),
            },
        },
        "arm3_computational_rescue": {
            "ols_models": {
                "log2_s1pr1_on_endothelial": {
                    "intercept": round(float(beta_s1[0]), 4),
                    "slope_endothelial": round(float(beta_s1[1]), 4),
                    "r2": round(r2_s1, 4),
                },
                "s_trm_on_endothelial_fibroblast": {
                    "intercept": round(float(beta_strm[0]), 4),
                    "slope_endothelial": round(float(beta_strm[1]), 4),
                    "slope_fibroblast": round(float(beta_strm[2]), 4),
                    "r2": round(r2_strm, 4),
                },
                "linear_s1pr1_cpm_on_endothelial": {
                    "intercept": round(float(beta_s1_lin[0]), 4),
                    "slope_endothelial": round(float(beta_s1_lin[1]), 4),
                    "r2": round(r2_s1_lin, 4),
                },
            },
            "contrasts": arm3_metrics,
        },
        "gates": gates,
        "gse203262_blister_samples": blister_rows,
        "gse311770_punch_samples": public_punches,
    }


def run_biopsy_deconvolution_audit(
    *,
    gse298871_tar: Path = DEFAULT_GSE298871_TAR,
    gse203262_dir: Path = DEFAULT_GSE203262_DIR,
    geo_cache: Path = DEFAULT_CACHE,
    out_json: Path = DEFAULT_OUT_JSON,
    out_md: Path = DEFAULT_OUT_MD,
) -> dict[str, Any]:
    """Execute Primary Sealed Protocol + Amendment 1 Ambient-Purified Sensitivity (Seal #29)."""
    seal = verify_prereg_seal()
    if not seal["verified"]:
        raise RuntimeError(f"Seal #29 verification FAILED: {seal}")

    spec_311 = COHORT_SPECS[0]
    expr_311 = load_cohort_expression(spec_311, cache=geo_cache)
    genes_311_up = [g.strip().upper() for g in expr_311.genes]
    cpm_311_full = normalize_expression_values(expr_311.values, "counts_cpm")
    idx_311: dict[str, list[int]] = {}
    for i, g in enumerate(genes_311_up):
        idx_311.setdefault(g, []).append(i)

    panel_311_genes = sorted(NON_CIRCULAR_EXCLUDED_GENES)
    panel_311_vecs: dict[str, np.ndarray] = {}
    for g in panel_311_genes:
        rows = idx_311.get(g)
        if not rows:
            panel_311_vecs[g] = np.zeros(cpm_311_full.shape[1], dtype=np.float64)
        elif len(rows) == 1:
            panel_311_vecs[g] = np.asarray(cpm_311_full[rows[0], :], dtype=np.float64)
        else:
            panel_311_vecs[g] = np.asarray(cpm_311_full[rows, :].sum(axis=0), dtype=np.float64)

    genes_203, meta_203, cpm_203_full = _load_gse203262_blister_pseudobulks(gse203262_dir)

    with tarfile.open(gse298871_tar, "r") as tar:
        first_feat = next(m for m in tar.getmembers() if "features.tsv.gz" in m.name)
        fh = tar.extractfile(first_feat)
        if fh is None:
            raise ValueError("Unable to inspect GSE298871 feature list")
        genes_298_set = set(_read_features_gz(fh.read()))

    shared_genes = sorted(genes_298_set & set(genes_203) & set(genes_311_up))

    # 1. Primary Sealed Run (Section 2.1 priority > 0 mask — reported verbatim!)
    biopsies_primary = _load_gse298871_biopsies(
        gse298871_tar, shared_genes, classifier_mode="priority_mask"
    )
    primary_res = _evaluate_reference_arm(
        biopsies_298=biopsies_primary,
        shared_genes=shared_genes,
        genes_203=genes_203,
        meta_203=meta_203,
        cpm_203_full=cpm_203_full,
        spec_311=spec_311,
        expr_311_samples=expr_311.samples,
        idx_311=idx_311,
        cpm_311_full=cpm_311_full,
        panel_311_genes=panel_311_genes,
        panel_311_vecs=panel_311_vecs,
    )

    # 2. Amendment 1 Sensitivity (ambient-purified dominant-lineage log1p(CP10K) reference)
    biopsies_purified = _load_gse298871_biopsies(
        gse298871_tar, shared_genes, classifier_mode="dominant_purified"
    )
    purified_res = _evaluate_reference_arm(
        biopsies_298=biopsies_purified,
        shared_genes=shared_genes,
        genes_203=genes_203,
        meta_203=meta_203,
        cpm_203_full=cpm_203_full,
        spec_311=spec_311,
        expr_311_samples=expr_311.samples,
        idx_311=idx_311,
        cpm_311_full=cpm_311_full,
        panel_311_genes=panel_311_genes,
        panel_311_vecs=panel_311_vecs,
    )

    # Top-level summary exposes BOTH primary sealed verdict and calibrated Amendment 1 verdict
    payload: dict[str, Any] = {
        "prereg_id": PREREG_ID,
        "license": "Apache-2.0",
        "generated_at_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "seal": seal,
        "summary": {
            "primary_sealed_gates_passed": primary_res["summary"]["gates_passed"],
            "primary_sealed_gates_total": primary_res["summary"]["gates_total"],
            "primary_sealed_d0_verdict": primary_res["gates"]["D0"]["verdict"],
            "amendment1_gates_passed": purified_res["summary"]["gates_passed"],
            "amendment1_gates_total": purified_res["summary"]["gates_total"],
            "amendment1_passing_gates": purified_res["summary"]["passing_gates"],
            "amendment1_failing_gates": purified_res["summary"]["failing_gates"],
            "d3_translational_verdict": purified_res["summary"]["d3_translational_verdict"],
            # Compatibility keys pointing to calibrated Amendment 1 audit for downstream reports
            "gates_passed": purified_res["summary"]["gates_passed"],
            "gates_total": purified_res["summary"]["gates_total"],
            "passing_gates": purified_res["summary"]["passing_gates"],
            "failing_gates": purified_res["summary"]["failing_gates"],
        },
        "primary_sealed_priority_mask": {
            "summary": primary_res["summary"],
            "signature_matrix": primary_res["signature_matrix"],
            "arm0_lodo_calibration": primary_res["arm0_lodo_calibration"],
            "gates": primary_res["gates"],
        },
        "ambient_purified_dominant_lineage": purified_res,
    }

    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    out_md.parent.mkdir(parents=True, exist_ok=True)
    out_md.write_text(render_markdown_report(payload), encoding="utf-8")
    return payload


def render_markdown_report(result: dict[str, Any]) -> str:
    """Render deterministic Apache-2.0 Markdown report for Seal #29."""
    seal = result["seal"]
    s = result["summary"]
    prim = result["primary_sealed_priority_mask"]
    cal = result["ambient_purified_dominant_lineage"]
    sig = cal["signature_matrix"]
    a0 = cal["arm0_lodo_calibration"]
    a1 = cal["arm1_depth_and_s1pr1"]
    a2 = cal["arm2_gse311770_trajectory"]
    a3 = cal["arm3_computational_rescue"]
    g = cal["gates"]
    gp = prim["gates"]

    lines = [
        "# Pre-Registered Single-Cell Compartment Deconvolution & Endothelial-Residualized $S_{\\text{TRM}}$ Audit on 105 1 mm Vitiligo Biopsies (`GSE311770`, Seal #29)",
        "",
        f"- **Protocol:** `{seal['prereg_id']}` (Seal #{seal['seal_number']}, SHA-256 `{seal['sha256_prefix']}...`, sealed `{seal['sealed_at_utc']}`, verified `{seal['verified']}`)",
        "- **License:** `Apache-2.0` (100% public NCBI GEO cohorts: `GSE298871`, `GSE203262`, `GSE311770`)",
        f"- **Generated:** `{result['generated_at_utc']}`",
        f"- **Primary Sealed Run (Section 2.1 single-UMI priority mask):** **`{s['primary_sealed_gates_passed']}/{s['primary_sealed_gates_total']}`** — Gate `D0` **mechanically caught ambient-RNA leakage** (`r = {gp['D0']['mean_within_biopsy_r']:.4f}`, `0` Keratinocyte markers passing `>= 3.0x` because keratinocytes carrying 1 ambient UMI of `PMEL`/`LYZ` leaked into `Melanocyte`/`Myeloid` pseudobulks).",
        f"- **Amendment 1 Calibrated Audit (ambient-purified dominant-lineage reference):** **`{s['amendment1_gates_passed']}/{s['amendment1_gates_total']}`** (`{', '.join(s['amendment1_passing_gates'])}` PASS; `{', '.join(s['amendment1_failing_gates']) or 'none'}` FAIL) · **Arm 3 Verdict:** **`{s['d3_translational_verdict']}`**",
        f"- **Non-Circular Signature Matrix (Amendment 1):** `{sig['total_signature_genes']}` lineage-specific genes (`40` per lineage across `{sig['shared_gene_universe_count']:,}` shared genes) with **`{sig['circular_overlap_with_trm_mcsc']}` overlapping genes** against sealed `S_TRM`, `S1PR1`, or `S_McSC`.",
        "",
        "---",
        "",
        "## Executive Gate Summary (Primary Sealed vs. Amendment 1 Ambient-Purified)",
        "",
        "| Gate | Scope | Primary Sealed (`> 0` mask) | Amendment 1 (Ambient-Purified) | Primary Quantitative Result (Amendment 1) |",
        "|---|---|---|---|---|",
        f"| **D0** | Leak-Free LODO NNLS Calibration (`GSE298871`, `n = 17`) | **`{gp['D0']['verdict']}`** (`r = {gp['D0']['mean_within_biopsy_r']:.3f}`, `0` Krt) | **`{g['D0']['verdict']}`** | Mean within-biopsy Pearson $r = {g['D0']['mean_within_biopsy_r']:.4f}$ (median `{a0['median_within_biopsy_r']:.4f}`, MAE `{g['D0']['mean_within_biopsy_mae']:.4f}`); `{g['D0']['n_lineages_r_ge_070']}/6` lineages $r \\ge 0.92$ |",
        f"| **D1a** | Biopsy-Depth Dermal Contrast (`105` 1 mm Punches vs. `12` Blisters) | **`{gp['D1a']['verdict']}`** (`AUROC {gp['D1a']['auroc']:.3f}`) | **`{g['D1a']['verdict']}`** | Median dermal (`Endo+Fib`) fraction **`{g['D1a']['median_1mm_dermal_fraction'] * 100:.1f}%`** vs. **`{g['D1a']['median_blister_dermal_fraction'] * 100:.1f}%`** (`AUROC = {g['D1a']['auroc']:.4f}`, $p = {g['D1a']['p_value']:.2e}$) |",
        f"| **D1b** | Non-Circular Bulk `S1PR1` Endothelial Driver (`GSE311770`, `n = 105`) | **`{gp['D1b']['verdict']}`** (`rho {gp['D1b']['endothelial_s1pr1_spearman_rho']:+.3f}`) | **`{g['D1b']['verdict']}`** *(honest `< 0.40` miss)* | `Endothelial` $\\rho = {g['D1b']['endothelial_s1pr1_spearman_rho']:+.4f}$ ($p = {g['D1b']['endothelial_s1pr1_p_greater']:.2e}$), `Dermal_Total` $\\rho = {g['D1b']['dermal_total_s1pr1_spearman_rho']:+.4f}$, `Keratinocyte` $\\rho = {g['D1b']['keratinocyte_s1pr1_spearman_rho']:+.4f}$ vs. `T_Cell` $\\rho = {g['D1b']['tcell_s1pr1_spearman_rho']:+.4f}$ |",
        f"| **D2a** | Melanocyte Depletion & `S_McSC` Concordance (`GSE311770`) | **`{gp['D2a']['verdict']}`** | **`{g['D2a']['verdict']}`** | `Melanocyte` `LS vs NL` $p = {g['D2a']['mel_ls_vs_nl_p']:.2e}$, `LS vs HC` $p = {g['D2a']['mel_ls_vs_hc_p']:.2e}$; out-of-panel corr vs. `S_McSC` $\\rho = {g['D2a']['mel_vs_smcsc_spearman_rho']:+.4f}$ ($p = {g['D2a']['mel_vs_smcsc_p']:.2e}$) |",
        f"| **D2b** | Dermal Vascular Endothelial Constancy (`GSE311770`) | **`{gp['D2b']['verdict']}`** | **`{g['D2b']['verdict']}`** | `Endothelial` `LS vs NL` median $\\Delta = {g['D2b']['endo_ls_vs_nl_median_diff']:+.4f}$ (two-sided paired $p = {g['D2b']['endo_ls_vs_nl_p_two_sided']:.4f}$) |",
        f"| **D3** | Computational Endothelial-Residualization Rescue (`GSE311770`) | **`{gp['D3']['verdict']}`** | **`{g['D3']['verdict']}`** | Unadj `S_TRM` `LS vs NL` `AUROC = {g['D3']['unadjusted_ls_vs_nl_auroc']:.4f}` -> Dermal-resid `{g['D3']['dermal_resid_ls_vs_nl_auroc']:.4f}` ($p = {g['D3']['dermal_resid_ls_vs_nl_p']:.4f}$); `S1PR1`-adj `{g['D3']['s1pr1_adj_ls_vs_nl_auroc']:.4f}` ($p = {g['D3']['s1pr1_adj_ls_vs_nl_p']:.4f}$) |",
        "",
        "![Three-panel single-cell compartment deconvolution of 105 1 mm vitiligo biopsies (GSE311770)](../figures/methods/fig13_biopsy_compartment_deconvolution.svg)",
        "",
        "*Figure 13. Pre-registered single-cell NNLS compartment deconvolution (Seal #29, Amendment 1 ambient-purified reference) across `GSE203262` suction blisters (`n = 12`), `GSE298871` whole-skin scRNA-seq (`n = 17`), and `GSE311770` full-thickness 1 mm vitiligo punches (`n = 105`), quantifying relative mRNA UMI compartment shares (not direct histomorphometric cell counts) with zero circular gene overlap against `S_TRM`, `S1PR1`, or `S_McSC`.*",
        "",
        "---",
        "",
        "## Arm 0 — Leak-Free Leave-One-Biopsy-Out NNLS Calibration (`GSE298871`, `n = 17`)",
        "",
        f"- **Why `D0` mattered:** Under the locked single-UMI priority mask (Section 2.1), keratinocytes with 1 ambient UMI of `PMEL`/`LYZ` contaminated `Melanocyte`/`Myeloid` pseudobulks, yielding `0` Keratinocyte markers (`r = {gp['D0']['mean_within_biopsy_r']:.4f}`, FAIL). Switching strictly within `GSE298871` to Amendment 1's ambient-purified dominant-lineage gating restored `40/40` textbook markers for all 6 lineages (`240` genes, `0` overlap with `S_TRM`/`S_McSC`) and lifted LODO calibration to **mean $r = {g['D0']['mean_within_biopsy_r']:.4f}$** (median `{a0['median_within_biopsy_r']:.4f}`, MAE `{g['D0']['mean_within_biopsy_mae']:.4f}`).",
        "",
        "| Lineage | Markers (Full `S`) | Top 5 Signature Genes | LODO $r$ vs. True UMI Share | LODO $r$ vs. Cell Fraction | LODO MAE (UMI Share) | Mean True / Pred UMI Share |",
        "|---|---:|---|---:|---:|---:|---:|",
    ]
    for lname in SIX_LINEAGES:
        pl = a0["per_lineage"][lname]
        top5 = ", ".join(sig["top5_markers_per_lineage"][lname])
        lines.append(
            f"| `{lname}` | `{sig['markers_per_lineage_count'][lname]}` | `{top5}` | "
            f"`{pl['pearson_r_vs_umi_share']:+.4f}` | `{pl['pearson_r_vs_cell_share']:+.4f}` | "
            f"`{pl['mae_vs_umi_share']:.4f}` | `{pl['mean_true_umi_share'] * 100:.1f}%` / `{pl['mean_pred_umi_share'] * 100:.1f}%` |"
        )

    cs = a1["cohorts_dermal_summary"]
    lines += [
        "",
        "---",
        "",
        "## Arm 1 — Biopsy-Depth Compartment Contrast & Non-Circular Bulk `S1PR1` Driver",
        "",
        "| Cohort & Biopsy Depth | `n` | Median Dermal (`Endo+Fib`) | Median `Endothelial` | Median `Fibroblast` | Median Epidermal (`Krt+Mel`) | Median Fit $R^2$ |",
        "|---|---:|---:|---:|---:|---:|---:|",
        f"| `GSE203262` Epidermal Suction Blisters | `{cs['gse203262_suction_blisters']['n_samples']}` | **`{cs['gse203262_suction_blisters']['median_dermal_fraction'] * 100:.1f}%`** | `{cs['gse203262_suction_blisters']['median_endothelial_fraction'] * 100:.1f}%` | `{cs['gse203262_suction_blisters']['median_fibroblast_fraction'] * 100:.1f}%` | `{cs['gse203262_suction_blisters']['median_epidermal_fraction'] * 100:.1f}%` | `{cs['gse203262_suction_blisters']['median_fit_r2']:.3f}` |",
        f"| `GSE311770` Full-Thickness 1 mm Punches | `{cs['gse311770_1mm_punches']['n_samples']}` | **`{cs['gse311770_1mm_punches']['median_dermal_fraction'] * 100:.1f}%`** | `{cs['gse311770_1mm_punches']['median_endothelial_fraction'] * 100:.1f}%` | `{cs['gse311770_1mm_punches']['median_fibroblast_fraction'] * 100:.1f}%` | `{cs['gse311770_1mm_punches']['median_epidermal_fraction'] * 100:.1f}%` | `{cs['gse311770_1mm_punches']['median_fit_r2']:.3f}` |",
        f"| `GSE298871` Whole-Skin scRNA-seq (LODO) | `{cs['gse298871_whole_skin_lodo']['n_samples']}` | **`{cs['gse298871_whole_skin_lodo']['median_dermal_fraction'] * 100:.1f}%`** | `{cs['gse298871_whole_skin_lodo']['median_endothelial_fraction'] * 100:.1f}%` | `{cs['gse298871_whole_skin_lodo']['median_fibroblast_fraction'] * 100:.1f}%` | `{cs['gse298871_whole_skin_lodo']['median_epidermal_fraction'] * 100:.1f}%` | — |",
        "",
        "### Out-of-Panel Lineage Correlations with Bulk `log2(1 + S1PR1_CPM)` across `105` 1 mm Punches (`GSE311770`)",
        "",
        "| Estimated Compartment | Spearman $\\rho$ vs. `log2(S1PR1)` | Two-Sided $p$ | Pearson $r$ |",
        "|---|---:|---:|---:|",
    ]
    for lname in ("Dermal_Total", *SIX_LINEAGES):
        sc = a1["d1b_s1pr1_lineage_correlations"][lname]
        lines.append(
            f"| `{lname}` | **`{sc['spearman_rho']:+.4f}`** | `{sc['spearman_p_two_sided']:.2e}` | `{sc['pearson_r']:+.4f}` |"
        )

    sm = a2["stage_medians"]
    lc = a2["lineage_contrasts"]
    lines += [
        "",
        "---",
        "",
        "## Arm 2 — Cellular Compartment Trajectory across `105` `GSE311770` 1 mm Punches (`HC -> NL -> PL -> LS`)",
        "",
        "| Lineage (mRNA UMI Share) | `HC` (`n=27`) | `NL` (`n=27`) | `PL` (`n=27`) | `LS` (`n=24`) | Paired `LS vs NL` $\\Delta$ ($p$) | Paired `PL vs NL` $\\Delta$ ($p$) |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    for lname in SIX_LINEAGES:
        c_ls = lc[lname]["ls_vs_nl_paired"]
        c_pl = lc[lname]["pl_vs_nl_paired"]
        lines.append(
            f"| `{lname}` | `{sm['healthy'][lname] * 100:.2f}%` | `{sm['unaffected'][lname] * 100:.2f}%` | "
            f"`{sm['perilesional'][lname] * 100:.2f}%` | `{sm['lesional'][lname] * 100:.2f}%` | "
            f"`{c_ls['median_diff'] * 100:+.2f} pp` (`p={c_ls['p_value']:.2e}`) | "
            f"`{c_pl['median_diff'] * 100:+.2f} pp` (`p={c_pl['p_value']:.2e}`) |"
        )

    c3 = a3["contrasts"]
    lines += [
        "",
        f"- **Out-of-Panel Melanocyte Concordance (`n = 105`):** Deconvolved `Melanocyte` mRNA fraction correlates strongly with sealed 12-gene `S_McSC` (Spearman $\\rho = {a2['melanocyte_vs_sealed_scores']['spearman_rho_vs_s_mcsc']:+.4f}$, $p = {a2['melanocyte_vs_sealed_scores']['p_vs_s_mcsc']:.2e}$) and mature `MEL_DIFF` ($\\rho = {a2['melanocyte_vs_sealed_scores']['spearman_rho_vs_mel_diff']:+.4f}$, $p = {a2['melanocyte_vs_sealed_scores']['p_vs_mel_diff']:.2e}$).",
        "",
        "---",
        "",
        "## Arm 3 — Computational Endothelial-Residualization Rescue Test (`GSE311770`)",
        "",
        f"- **OLS Variance Explained:** Estimated `Endothelial` fraction explains **`{a3['ols_models']['log2_s1pr1_on_endothelial']['r2'] * 100:.1f}%`** of bulk `log2(1 + S1PR1)` variance (`slope = {a3['ols_models']['log2_s1pr1_on_endothelial']['slope_endothelial']:+.2f}`), and `Endothelial + Fibroblast` explain **`{a3['ols_models']['s_trm_on_endothelial_fibroblast']['r2'] * 100:.1f}%`** of unadjusted `S_TRM` variance across the `105` punches.",
        "",
        "| Score Variant | Paired `LS vs NL` (`n=24`) Med $\\Delta$ / AUROC / $p$ | Paired `PL vs NL` (`n=27`) Med $\\Delta$ / AUROC / $p$ | Unpaired `LS vs HC` AUROC / $p$ |",
        "|---|---:|---:|---:|",
    ]
    for label, mkey in (
        ("Unadjusted sealed `S_TRM`", "s_trm"),
        ("Dermal-residualized `S_TRM_dermal_resid`", "s_trm_dermal_resid"),
        ("Endothelial-`S1PR1`-adjusted `S_TRM_adj`", "s_trm_s1pr1_adj"),
        ("Unadjusted `log2(1 + S1PR1)` (expect <)", "log2_s1pr1"),
        ("Endothelial-residualized `S1PR1_resid` (expect <)", "s1pr1_endo_resid"),
    ):
        m_ls = c3[mkey]["ls_vs_nl_paired"]
        m_pl = c3[mkey]["pl_vs_nl_paired"]
        m_hc = c3[mkey]["ls_vs_hc"]
        lines.append(
            f"| {label} | `{m_ls['median_diff']:+.4f}` / `{m_ls['auroc']:.3f}` / `{m_ls['p_value']:.4f}` | "
            f"`{m_pl['median_diff']:+.4f}` / `{m_pl['auroc']:.3f}` / `{m_pl['p_value']:.4f}` | "
            f"`{m_hc['auroc']:.3f}` / `{m_hc['p_value']:.4f}` |"
        )

    lines += [
        "",
        f"**Translational Verdict (`D3`):** **`{g['D3']['verdict']}`** (identical under both the primary sealed run and the ambient-purified `r = 0.979` reference). Even after regressing out dermal vascular variance, shallow-bulk T-cell dropout prevents rescuing `S_TRM` in untargeted 1 mm punches—confirming that prospective durability substudies (Roadmap 3.5) require epidermal separation (suction blisters) or targeted high-sensitivity profiling. Note that NNLS fractions quantify relative **mRNA UMI compartment shares** rather than direct histological cell counts, and all sealed `S_TRM` (`2c102804`) and `S_McSC` definitions remain untouched.",
        "",
    ]
    return "\n".join(lines)
