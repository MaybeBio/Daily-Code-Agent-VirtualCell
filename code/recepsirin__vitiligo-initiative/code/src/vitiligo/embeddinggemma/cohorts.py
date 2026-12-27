"""Deterministic multi-cohort single-cell samplers & canonical log1p matrices for Seal #28.

Loads and stratifies four cached vitiligo single-cell cohorts under fixed seed ``20261217``:
1. ``GSE298871`` — Human whole-skin vitiligo biopsies (17 biopsies: 6 LS, 5 NL, 6 HC),
   stratified across all 6 canonical skin lineages (Endothelial, T_Cell, Melanocyte,
   Myeloid, Keratinocyte, Fibroblast).
2. ``GSE203262`` — Human paired suction-blister vitiligo skin (6 patients: LS vs. NL).
3. ``GSE231794`` — Human unstimulated vitiligo PBMCs (8 donors: 5 PV vs. 3 HC; biological
   negative control).
4. ``GSE171161`` — Mouse OOD melanoma-associated vitiligo ``Pmel`` ``CD8+`` T cells across
   4 organs (``Skin``, ``LN``, ``Lung``, ``Liver``; Amendment 1 exact organ labels).

All cells are serialized with Google DeepMind's exact Section 5 ``canonical_genes.tsv``
(18,080 HGNC protein-coding genes) + ``norm10k`` + ``log1p`` + 16-bin histogram format,
and paired with a matching sparse ``log1p(CP10K)`` matrix over the exact same 18,080 genes
for zero-leakage ``PCA-50`` baseline comparison.
"""

from __future__ import annotations

import gzip
import io
import tarfile
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.io import mmread
from scipy.sparse import csc_array, csr_array

from vitiligo.embeddinggemma.encoder import serialize_single_cell_profile
from vitiligo.kinome.singlecell_spatial_coresidency import (
    DEFAULT_GSE203262_DIR,
    DEFAULT_GSE298871_TAR,
    LINEAGES,
    _extract_gene_vectors,
    _load_gse203262_samples,
    _load_gse298871_samples,
    classify_cells_mutually_exclusive,
)
from vitiligo.models.pmel_sctrm_tolerance_uvb_canine import ARM_P_ORGAN_MAP
from vitiligo.models.trm_deconvolution import MIN_GENES_PER_CELL, MIN_UMI_PER_CELL

DEFAULT_GSE231794_TAR = Path("data/geo/GSE231794/GSE231794_RAW.tar")
DEFAULT_GSE171161_GZ = Path("data/geo/GSE171161/GSE171161_Pmel_Memory_counts.txt.gz")

SIX_SKIN_LINEAGES: tuple[str, ...] = (
    "Endothelial",
    "T_Cell",
    "Melanocyte",
    "Myeloid",
    "Keratinocyte",
    "Fibroblast",
)

LINEAGE_TRACKED_GENES: set[str] = {
    "PECAM1",
    "CLDN5",
    "CDH5",
    "VWF",
    "CD3D",
    "CD3E",
    "CD8A",
    "CD8B",
    "MLANA",
    "PMEL",
    "DCT",
    "TYRP1",
    "LYZ",
    "CD68",
    "C1QA",
    "CD14",
    "CD207",
    "FCER1G",
    "TYROBP",
    "KRT14",
    "KRT5",
    "KRT1",
    "KRT10",
    "COL1A1",
    "DCN",
    "S1PR1",
}


@dataclass(frozen=True)
class SampledCell:
    """One deterministically sampled QC single cell with metadata and serialized text."""

    cohort: str
    sample_id: str
    patient_id: str
    disease_group: str
    lineage: str
    organ: str
    s1pr1_umi: float
    n_canonical_genes: int
    serialized_text: str


@dataclass
class CohortBundle:
    """Sampled single cells paired with exact canonical-gene ``log1p(CP10K)`` sparse features."""

    cells: list[SampledCell]
    canonical_genes: list[str]
    x_log1p: csr_array


def _balanced_sample_across_buckets(
    buckets: dict[str, list[int]],
    target_total: int,
    rng: np.random.Generator,
) -> dict[str, list[int]]:
    """Sample up to ``target_total`` indices evenly across donor/sample buckets."""
    active = {k: list(v) for k, v in buckets.items() if v}
    if not active:
        return {}
    selected: dict[str, list[int]] = {k: [] for k in active}
    remaining: dict[str, list[int]] = {}
    for k in sorted(active):
        idxs = np.array(active[k], dtype=np.int64)
        rng.shuffle(idxs)
        remaining[k] = idxs.tolist()

    total_picked = 0
    while total_picked < target_total:
        non_empty = [k for k in sorted(remaining) if remaining[k]]
        if not non_empty:
            break
        for k in non_empty:
            if total_picked >= target_total:
                break
            selected[k].append(remaining[k].pop())
            total_picked += 1
    return {k: sorted(v) for k, v in selected.items() if v}


def _extract_cell_pairs_and_row(
    mat_qc: csc_array,
    col_idx: int,
    gene_symbols: list[str],
    canonical_upper_map: Mapping[str, str],
    canon_to_col: Mapping[str, int],
) -> tuple[str, int, list[int], list[float]]:
    """Serialize one CSC column and compute its exact canonical ``log1p(CP10K)`` sparse row."""
    s0 = int(mat_qc.indptr[col_idx])
    s1 = int(mat_qc.indptr[col_idx + 1])
    rows = mat_qc.indices[s0:s1]
    vals = mat_qc.data[s0:s1]

    agg: dict[str, float] = {}
    for r, v in zip(rows, vals, strict=True):
        fv = float(v)
        if fv <= 0.0:
            continue
        canon = canonical_upper_map.get(gene_symbols[int(r)])
        if canon is None:
            continue
        agg[canon] = agg.get(canon, 0.0) + fv

    serialized, n_expr = serialize_single_cell_profile(agg, canonical_upper_map)
    if n_expr == 0:
        return serialized, 0, [], []
    tot = sum(agg.values())
    scale = 10_000.0 / tot
    col_indices: list[int] = []
    log_vals: list[float] = []
    for sym, cnt in agg.items():
        col_indices.append(canon_to_col[sym])
        log_vals.append(float(np.log1p(cnt * scale)))
    return serialized, n_expr, col_indices, log_vals


def _sample_gse298871(
    tar_path: Path,
    canonical_upper_map: Mapping[str, str],
    canon_to_col: Mapping[str, int],
    *,
    max_per_lineage: int,
    rng: np.random.Generator,
) -> tuple[list[SampledCell], list[list[int]], list[list[float]]]:
    samples = _load_gse298871_samples(tar_path)
    qc_samples: list[tuple[str, str, str, list[str], csc_array, np.ndarray, np.ndarray]] = []
    lineage_buckets: dict[str, dict[str, list[int]]] = {lin: {} for lin in SIX_SKIN_LINEAGES}

    for sample_id, group, patient, syms, mat in samples:
        total_umi = np.asarray(mat.sum(axis=0), dtype=np.float64).ravel()
        det_genes = np.diff(mat.indptr)
        qc = (total_umi >= MIN_UMI_PER_CELL) & (det_genes >= MIN_GENES_PER_CELL)
        mat_qc = csc_array(mat[:, qc])
        n_qc = int(mat_qc.shape[1])
        if n_qc == 0:
            continue
        counts = _extract_gene_vectors(mat_qc, syms, LINEAGE_TRACKED_GENES)
        labels = classify_cells_mutually_exclusive(counts, n_qc)
        s1pr1 = counts["S1PR1"]
        qc_samples.append((sample_id, group, patient, syms, mat_qc, labels, s1pr1))
        for lin in SIX_SKIN_LINEAGES:
            li = LINEAGES.index(lin)
            cols = np.where(labels == li)[0].tolist()
            if cols:
                lineage_buckets[lin][sample_id] = cols

    picks_by_sample: dict[str, list[tuple[int, str]]] = {}
    for lin in SIX_SKIN_LINEAGES:
        chosen = _balanced_sample_across_buckets(lineage_buckets[lin], max_per_lineage, rng)
        for sample_id, cols in chosen.items():
            for c in cols:
                picks_by_sample.setdefault(sample_id, []).append((c, lin))

    cells: list[SampledCell] = []
    row_cols: list[list[int]] = []
    row_vals: list[list[float]] = []
    for sample_id, group, patient, syms, mat_qc, _labels, s1pr1 in qc_samples:
        for col_idx, lin in sorted(picks_by_sample.get(sample_id, [])):
            text, n_expr, c_idx, l_val = _extract_cell_pairs_and_row(
                mat_qc, col_idx, syms, canonical_upper_map, canon_to_col
            )
            cells.append(
                SampledCell(
                    cohort="GSE298871",
                    sample_id=sample_id,
                    patient_id=patient,
                    disease_group=group,
                    lineage=lin,
                    organ="Whole_Skin",
                    s1pr1_umi=float(s1pr1[col_idx]),
                    n_canonical_genes=n_expr,
                    serialized_text=text,
                )
            )
            row_cols.append(c_idx)
            row_vals.append(l_val)
    return cells, row_cols, row_vals


def _sample_gse203262(
    gse_dir: Path,
    canonical_upper_map: Mapping[str, str],
    canon_to_col: Mapping[str, int],
    *,
    per_condition_per_patient: int,
    rng: np.random.Generator,
) -> tuple[list[SampledCell], list[list[int]], list[list[float]]]:
    samples = _load_gse203262_samples(gse_dir)
    cells: list[SampledCell] = []
    row_cols: list[list[int]] = []
    row_vals: list[list[float]] = []

    for sample_id, group, patient, syms, mat in samples:
        total_umi = np.asarray(mat.sum(axis=0), dtype=np.float64).ravel()
        det_genes = np.diff(mat.indptr)
        qc = (total_umi >= MIN_UMI_PER_CELL) & (det_genes >= MIN_GENES_PER_CELL)
        mat_qc = csc_array(mat[:, qc])
        n_qc = int(mat_qc.shape[1])
        if n_qc == 0:
            continue
        counts = _extract_gene_vectors(mat_qc, syms, LINEAGE_TRACKED_GENES)
        labels = classify_cells_mutually_exclusive(counts, n_qc)
        s1pr1 = counts["S1PR1"]

        take = min(per_condition_per_patient, n_qc)
        chosen = np.sort(rng.choice(n_qc, size=take, replace=False))
        for col_idx in chosen.tolist():
            text, n_expr, c_idx, l_val = _extract_cell_pairs_and_row(
                mat_qc, col_idx, syms, canonical_upper_map, canon_to_col
            )
            cells.append(
                SampledCell(
                    cohort="GSE203262",
                    sample_id=sample_id,
                    patient_id=patient,
                    disease_group=group,
                    lineage=LINEAGES[int(labels[col_idx])],
                    organ="Suction_Blister",
                    s1pr1_umi=float(s1pr1[col_idx]),
                    n_canonical_genes=n_expr,
                    serialized_text=text,
                )
            )
            row_cols.append(c_idx)
            row_vals.append(l_val)
    return cells, row_cols, row_vals


def _sample_gse231794(
    tar_path: Path,
    canonical_upper_map: Mapping[str, str],
    canon_to_col: Mapping[str, int],
    *,
    per_donor: int,
    rng: np.random.Generator,
) -> tuple[list[SampledCell], list[list[int]], list[list[float]]]:
    cells: list[SampledCell] = []
    row_cols: list[list[int]] = []
    row_vals: list[list[float]] = []

    with tarfile.open(tar_path, "r") as outer:
        members = sorted(
            (m for m in outer.getmembers() if m.isfile() and m.name.endswith("_matrix.tar.gz")),
            key=lambda m: m.name,
        )
        for member in members:
            parts = Path(member.name).name.split("_")
            donor = parts[1]  # PV1..PV5, HC1..HC3
            group = "PV" if donor.upper().startswith("PV") else "HC"
            fh = outer.extractfile(member)
            if fh is None:
                continue
            raw_bytes = fh.read()
            syms: list[str] = []
            mat_bytes: bytes | None = None
            with tarfile.open(fileobj=io.BytesIO(raw_bytes), mode="r:gz") as inner:
                for im in inner.getmembers():
                    if not im.isfile():
                        continue
                    bn = Path(im.name).name.lower()
                    if bn in ("genes.tsv", "features.tsv"):
                        ifh = inner.extractfile(im)
                        if ifh is not None:
                            syms = [
                                (cols[1] if len(cols) >= 2 else cols[0]).strip().upper()
                                for ln in ifh.read().decode("utf-8").splitlines()
                                if (cols := ln.rstrip("\r\n").split("\t"))
                            ]
                    elif bn == "matrix.mtx":
                        ifh = inner.extractfile(im)
                        if ifh is not None:
                            mat_bytes = ifh.read()
            if not syms or mat_bytes is None:
                continue
            mat = csc_array(mmread(io.BytesIO(mat_bytes), spmatrix=False), dtype=np.float64)
            if mat.shape[0] != len(syms):
                mat = csc_array(mat.T)
            total_umi = np.asarray(mat.sum(axis=0), dtype=np.float64).ravel()
            det_genes = np.diff(mat.indptr)
            qc = (total_umi >= MIN_UMI_PER_CELL) & (det_genes >= MIN_GENES_PER_CELL)
            mat_qc = csc_array(mat[:, qc])
            n_qc = int(mat_qc.shape[1])
            if n_qc == 0:
                continue
            take = min(per_donor, n_qc)
            chosen = np.sort(rng.choice(n_qc, size=take, replace=False))
            for col_idx in chosen.tolist():
                text, n_expr, c_idx, l_val = _extract_cell_pairs_and_row(
                    mat_qc, col_idx, syms, canonical_upper_map, canon_to_col
                )
                cells.append(
                    SampledCell(
                        cohort="GSE231794",
                        sample_id=donor,
                        patient_id=donor,
                        disease_group=group,
                        lineage="PBMC",
                        organ="Blood",
                        s1pr1_umi=0.0,
                        n_canonical_genes=n_expr,
                        serialized_text=text,
                    )
                )
                row_cols.append(c_idx)
                row_vals.append(l_val)
    return cells, row_cols, row_vals


def _sample_gse171161(
    counts_gz: Path,
    canonical_upper_map: Mapping[str, str],
    canon_to_col: Mapping[str, int],
    *,
    per_organ: int,
    rng: np.random.Generator,
) -> tuple[list[SampledCell], list[list[int]], list[list[float]]]:
    """Two-pass exact streamer for mouse OOD GSE171161 (Skin, LN, Lung, Liver)."""
    with gzip.open(counts_gz, "rt", encoding="utf-8", errors="replace") as gz:
        header = gz.readline().rstrip("\n").split("\t")
        first = gz.readline().rstrip("\n").split("\t")
        cell_ids = header if len(first) == len(header) + 1 else header[1:]
        n_cells = len(cell_ids)
        total_umi = np.zeros(n_cells, dtype=np.float64)
        n_genes = np.zeros(n_cells, dtype=np.int32)
        mt_umi = np.zeros(n_cells, dtype=np.float64)

        def _qc_row(parts: list[str]) -> None:
            if len(parts) < n_cells + 1:
                return
            sym = parts[0].strip().upper()
            vals = np.fromiter(
                (int(x) for x in parts[1 : n_cells + 1]), dtype=np.int32, count=n_cells
            )
            total_umi[:] += vals
            n_genes[:] += vals > 0
            if sym.startswith("MT-"):
                mt_umi[:] += vals

        _qc_row(first)
        for ln in gz:
            _qc_row(ln.rstrip("\n").split("\t"))

    pct_mt = np.divide(mt_umi * 100.0, np.maximum(total_umi, 1.0))
    qc = (n_genes >= 200) & (total_umi >= 500.0) & (pct_mt <= 20.0)

    organ_cols: dict[str, list[int]] = {v: [] for v in ARM_P_ORGAN_MAP.values()}
    for idx, cid in enumerate(cell_ids):
        org = ARM_P_ORGAN_MAP.get(cid.split("_", 1)[0])
        if org is not None and qc[idx]:
            organ_cols[org].append(idx)

    picked: list[tuple[int, str, str]] = []
    for org in ("Skin", "LN", "Lung", "Liver"):
        avail = organ_cols[org]
        take = min(per_organ, len(avail))
        chosen = np.sort(rng.choice(avail, size=take, replace=False))
        for col in chosen.tolist():
            picked.append((int(col), org, cell_ids[int(col)]))

    picked_cols = [p[0] for p in picked]
    n_pick = len(picked_cols)
    cell_gene_maps: list[dict[str, float]] = [{} for _ in range(n_pick)]

    with gzip.open(counts_gz, "rt", encoding="utf-8", errors="replace") as gz:
        _ = gz.readline()
        for ln in gz:
            parts = ln.rstrip("\n").split("\t")
            if len(parts) < n_cells + 1:
                continue
            canon = canonical_upper_map.get(parts[0].strip().upper())
            if canon is None:
                continue
            for local_i, col in enumerate(picked_cols):
                v = int(parts[col + 1])
                if v > 0:
                    cell_gene_maps[local_i][canon] = cell_gene_maps[local_i].get(
                        canon, 0.0
                    ) + float(v)

    cells: list[SampledCell] = []
    row_cols: list[list[int]] = []
    row_vals: list[list[float]] = []
    for local_i, (_col, org, cid) in enumerate(picked):
        agg = cell_gene_maps[local_i]
        serialized, n_expr = serialize_single_cell_profile(agg, canonical_upper_map)
        tot = sum(agg.values())
        scale = 10_000.0 / max(tot, 1.0)
        c_idx = [canon_to_col[g] for g in agg]
        l_val = [float(np.log1p(v * scale)) for v in agg.values()]
        cells.append(
            SampledCell(
                cohort="GSE171161",
                sample_id=org,
                patient_id=cid,
                disease_group="MAV_Pmel",
                lineage="CD8_Pmel",
                organ=org,
                s1pr1_umi=float(agg.get("S1PR1", 0.0)),
                n_canonical_genes=n_expr,
                serialized_text=serialized,
            )
        )
        row_cols.append(c_idx)
        row_vals.append(l_val)
    return cells, row_cols, row_vals


def load_stratified_singlecell_cohorts(
    canonical_upper_map: Mapping[str, str],
    *,
    seed: int = 20261217,
    gse298871_tar: Path = DEFAULT_GSE298871_TAR,
    gse203262_dir: Path = DEFAULT_GSE203262_DIR,
    gse231794_tar: Path = DEFAULT_GSE231794_TAR,
    gse171161_gz: Path = DEFAULT_GSE171161_GZ,
    gse298871_max_per_lineage: int = 300,
    gse203262_per_cond_per_pt: int = 100,
    gse231794_per_donor: int = 100,
    gse171161_per_organ: int = 200,
) -> CohortBundle:
    """Deterministically sample all four cohorts and construct paired canonical ``log1p`` features."""
    rng = np.random.default_rng(seed)
    canonical_genes = sorted(set(canonical_upper_map.values()))
    canon_to_col = {g: i for i, g in enumerate(canonical_genes)}

    all_cells: list[SampledCell] = []
    all_cols: list[list[int]] = []
    all_vals: list[list[float]] = []

    for cells, cols, vals in (
        _sample_gse298871(
            gse298871_tar,
            canonical_upper_map,
            canon_to_col,
            max_per_lineage=gse298871_max_per_lineage,
            rng=rng,
        ),
        _sample_gse203262(
            gse203262_dir,
            canonical_upper_map,
            canon_to_col,
            per_condition_per_patient=gse203262_per_cond_per_pt,
            rng=rng,
        ),
        _sample_gse231794(
            gse231794_tar,
            canonical_upper_map,
            canon_to_col,
            per_donor=gse231794_per_donor,
            rng=rng,
        ),
        _sample_gse171161(
            gse171161_gz,
            canonical_upper_map,
            canon_to_col,
            per_organ=gse171161_per_organ,
            rng=rng,
        ),
    ):
        all_cells.extend(cells)
        all_cols.extend(cols)
        all_vals.extend(vals)

    indptr = [0]
    flat_indices: list[int] = []
    flat_data: list[float] = []
    for c_idx, l_val in zip(all_cols, all_vals, strict=True):
        flat_indices.extend(c_idx)
        flat_data.extend(l_val)
        indptr.append(len(flat_indices))

    x_log1p = csr_array(
        (
            np.asarray(flat_data, dtype=np.float32),
            np.asarray(flat_indices, dtype=np.int32),
            np.asarray(indptr, dtype=np.int64),
        ),
        shape=(len(all_cells), len(canonical_genes)),
    )
    return CohortBundle(cells=all_cells, canonical_genes=canonical_genes, x_log1p=x_log1p)
