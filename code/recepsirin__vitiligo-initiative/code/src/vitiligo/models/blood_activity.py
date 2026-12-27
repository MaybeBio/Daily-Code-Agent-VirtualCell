"""Pre-registered peripheral blood / PBMC biomarker replication (Outcome 1.2).

Implements ``PREREG-BLOOD-ACTIVITY-2026-V1`` (sealed in
``forecasts/blood-biomarker-preregistration.sha256`` prior to inspecting
``GSE186928``, ``GSE205751``, or ``GSE282793``):

- B1: Replicated peripheral ``IFN_JAK_MODULE`` elevation across untouched
  case-control blood cohorts ``GSE186928`` (5 matched NSV vs HC PBMC RNA-seq pairs)
  and ``GSE205751`` (3 NSV vs 3 HC purified peripheral T-cell microarrays).
- B2: Replicated peripheral ``TREG_IDENTITY_GENES`` transcriptional depletion
  across ``GSE186928`` and ``GSE205751``.
- B3: Independent single-cell PBMC 6-lineage composition replication on 11 untouched
  2025 NSV patient Multiome GEX profiles (``GSE282793``) compared against the
  ``GSE231794`` PV/HC reference computed under identical QC and lineage masks.
"""

from __future__ import annotations

import gzip
import io
import math
import tarfile
from dataclasses import asdict, dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats
from scipy.io import mmread
from scipy.sparse import csc_array

from vitiligo.cellgemma.baselines import (
    DEFAULT_GSE231794_TAR,
    IMMUNOME_LINEAGES,
    _compute_pbmc_lineage_masks,
)
from vitiligo.cellgemma.benchmark import IFN_JAK_MODULE
from vitiligo.cellgemma.immunome_atlas import TREG_IDENTITY_GENES
from vitiligo.models.trm_score import HOUSEKEEPING_GENES, TRM_CORE_GENES

DEFAULT_GSE186928_DIR = Path("data/geo/GSE186928")
DEFAULT_GSE205751_FILE = Path("data/geo/GSE205751/GSE205751_complete_data.txt.gz")
DEFAULT_GSE282793_TAR = Path("data/geo/GSE282793/GSE282793_RAW.tar")

LINEAGE_MARKER_GENES: tuple[str, ...] = (
    "CD3D",
    "CD3E",
    "CD8A",
    "CD8B",
    "FOXP3",
    "IL2RA",
    "CTLA4",
    "CD4",
    "IL7R",
    "NKG7",
    "GNLY",
    "KLRD1",
    "NCAM1",
    "FCGR3A",
    "LYZ",
    "S100A8",
    "CD14",
    "FCER1A",
    "MS4A1",
    "CD79A",
)

ALL_BLOOD_TRACKED_GENES: tuple[str, ...] = tuple(
    dict.fromkeys(
        IFN_JAK_MODULE
        + TREG_IDENTITY_GENES
        + TRM_CORE_GENES
        + HOUSEKEEPING_GENES
        + LINEAGE_MARKER_GENES
    )
)

MIN_UMI_PER_CELL = 200
MIN_GENES_PER_CELL = 100


@dataclass(frozen=True)
class BloodModuleScores:
    sample_id: str
    group: str  # "NSV" | "HC"
    pair_id: str | None
    scale_mode: str  # "linear_log2_ratio" | "log2_diff"
    s_ifn_jak: float
    s_treg: float
    s_cd8_cyto: float
    detected_ifn_jak: int
    detected_treg: int
    detected_cd8_cyto: int


@dataclass(frozen=True)
class SingleCellDonorSummary:
    series: str
    donor_id: str
    group: str  # "NSV" | "PV" | "HC"
    n_cells_raw: int
    n_cells_qc: int
    n_classified_6lineage: int
    lineage_counts: dict[str, int]
    lineage_shares: dict[str, float]
    all_pbmc_s_ifn_jak: float
    all_pbmc_s_treg: float
    cd8_s_ifn_jak: float
    cd8_s_cd8_cyto: float
    treg_s_treg: float


def score_blood_modules(
    expr: dict[str, float],
    *,
    sample_id: str,
    group: str,
    pair_id: str | None = None,
    force_log2_mode: bool | None = None,
) -> BloodModuleScores:
    """Compute locked S_IFN_JAK, S_TREG, and S_CD8_CYTO using scale-agnostic rule."""
    up = {k.upper(): float(v) for k, v in expr.items() if not math.isnan(float(v))}
    pos_vals = [v for k, v in up.items() if k in ALL_BLOOD_TRACKED_GENES and v > 0.0]
    if force_log2_mode is None:
        is_log2 = (float(np.median(pos_vals)) <= 30.0) if pos_vals else False
    else:
        is_log2 = force_log2_mode

    def _module_score(genes: tuple[str, ...]) -> tuple[float, int]:
        vals = [up[g] for g in genes if g in up]
        hk = [up[h] for h in HOUSEKEEPING_GENES if h in up]
        if not vals:
            return float("nan"), 0
        if is_log2:
            m_val = float(np.mean(vals))
            hk_val = float(np.mean(hk)) if hk else 0.0
            return float(m_val - hk_val), len(vals)
        m_log = float(np.mean(np.log2(1.0 + np.maximum(np.asarray(vals, dtype=float), 0.0))))
        hk_log = (
            float(np.mean(np.log2(1.0 + np.maximum(np.asarray(hk, dtype=float), 0.0))))
            if hk
            else 1.0
        )
        return float(m_log / max(hk_log, 1e-6)), len(vals)

    s_ifn, d_ifn = _module_score(IFN_JAK_MODULE)
    s_treg, d_treg = _module_score(TREG_IDENTITY_GENES)
    s_cd8, d_cd8 = _module_score(TRM_CORE_GENES)
    return BloodModuleScores(
        sample_id=sample_id,
        group=group,
        pair_id=pair_id,
        scale_mode="log2_diff" if is_log2 else "linear_log2_ratio",
        s_ifn_jak=s_ifn,
        s_treg=s_treg,
        s_cd8_cyto=s_cd8,
        detected_ifn_jak=d_ifn,
        detected_treg=d_treg,
        detected_cd8_cyto=d_cd8,
    )


def load_gse186928_pairs(
    gse_dir: Path = DEFAULT_GSE186928_DIR,
) -> list[tuple[BloodModuleScores, BloodModuleScores]]:
    """Load the 5 matched (NSV, HC) PBMC RNA-seq pairs from GSE186928."""
    pairs: list[tuple[BloodModuleScores, BloodModuleScores]] = []
    files = sorted(gse_dir.glob("GSE186928_Gene_differential_expression_*.all.gene.txt.gz"))
    if not files:
        raise FileNotFoundError(f"No GSE186928 gene expression files in {gse_dir}")

    for idx, fpath in enumerate(files, start=1):
        pair_id = f"pair_{idx}"
        ctrl_acc: dict[str, list[float]] = {}
        case_acc: dict[str, list[float]] = {}
        ctrl_col_name = f"NP_{idx}"
        case_col_name = f"VP_{idx}"
        with gzip.open(fpath, "rt", encoding="utf-8", errors="replace") as fh:
            header = fh.readline().rstrip("\r\n").split("\t")
            if len(header) >= 6:
                ctrl_col_name = header[4].strip()
                case_col_name = header[5].strip()
            for line in fh:
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) < 6:
                    continue
                gene = parts[0].strip().upper()
                if gene not in ALL_BLOOD_TRACKED_GENES:
                    continue
                try:
                    c_val = float(parts[4])
                    v_val = float(parts[5])
                except ValueError:
                    continue
                ctrl_acc.setdefault(gene, []).append(c_val)
                case_acc.setdefault(gene, []).append(v_val)
        ctrl_expr = {g: float(np.mean(vs)) for g, vs in ctrl_acc.items()}
        case_expr = {g: float(np.mean(vs)) for g, vs in case_acc.items()}
        # Detect scale across combined pair values for consistency
        pos = [v for v in (*ctrl_expr.values(), *case_expr.values()) if v > 0.0]
        is_log2 = (float(np.median(pos)) <= 30.0) if pos else False
        sc_case = score_blood_modules(
            case_expr,
            sample_id=case_col_name,
            group="NSV",
            pair_id=pair_id,
            force_log2_mode=is_log2,
        )
        sc_ctrl = score_blood_modules(
            ctrl_expr,
            sample_id=ctrl_col_name,
            group="HC",
            pair_id=pair_id,
            force_log2_mode=is_log2,
        )
        pairs.append((sc_case, sc_ctrl))
    return pairs


def load_gse205751_tcells(
    fpath: Path = DEFAULT_GSE205751_FILE,
) -> list[BloodModuleScores]:
    """Load the 3 NSV vs 3 HC purified peripheral T-cell normalized intensities."""
    if not fpath.is_file():
        raise FileNotFoundError(f"Missing GSE205751 file: {fpath}")

    per_sample: dict[str, dict[str, list[float]]] = {}
    sample_meta: list[tuple[int, str, str]] = []  # (col_idx, sample_id, group)

    with gzip.open(fpath, "rt", encoding="utf-8", errors="replace") as fh:
        _line1 = fh.readline()  # group header ("Raw Intensity ... Normalized Intensity ...")
        header = fh.readline().rstrip("\r\n").split("\t")
        # Columns 7..12 are Normalized Intensity: control_2,3,4 and Vitiligo_4,6,7
        # Locate exact GeneName column and the second occurrence of control_2..Vitiligo_7
        gene_col = header.index("GeneName")
        seen: dict[str, int] = {}
        for col_idx, name in enumerate(header):
            clean = name.strip()
            low = clean.lower()
            if low.startswith("control_") or low.startswith("vitiligo_"):
                seen[clean] = seen.get(clean, 0) + 1
                if seen[clean] == 2:  # 2nd block = Normalized Intensity
                    grp = "HC" if low.startswith("control_") else "NSV"
                    sample_meta.append((col_idx, clean, grp))
                    per_sample[clean] = {}

        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) <= gene_col:
                continue
            gene = parts[gene_col].strip().upper()
            if gene not in ALL_BLOOD_TRACKED_GENES:
                continue
            for col_idx, sid, _grp in sample_meta:
                if col_idx >= len(parts):
                    continue
                try:
                    val = float(parts[col_idx])
                except ValueError:
                    continue
                if not math.isnan(val):
                    per_sample[sid].setdefault(gene, []).append(val)

    all_pos = [
        v for sdict in per_sample.values() for vals in sdict.values() for v in vals if v > 0.0
    ]
    is_log2 = (float(np.median(all_pos)) <= 30.0) if all_pos else True

    out: list[BloodModuleScores] = []
    for _col_idx, sid, grp in sample_meta:
        expr = {g: float(np.mean(vs)) for g, vs in per_sample[sid].items()}
        out.append(
            score_blood_modules(
                expr,
                sample_id=sid,
                group=grp,
                pair_id=None,
                force_log2_mode=is_log2,
            )
        )
    return out


def _read_10x_features_gex(
    raw_bytes: bytes, *, compressed: bool = True
) -> tuple[list[str], np.ndarray]:
    """Parse 10x features/genes TSV (gzipped or plain) and return (symbols, gex_row_mask).

    Handles both standard 3' scRNA-seq and 10x Multiome (GEX + ATAC Peaks)
    feature tables cleanly by keeping only ``Gene Expression`` rows when a
    feature-type column is present.
    """
    symbols: list[str] = []
    is_gex: list[bool] = []
    stream: Any = (
        gzip.GzipFile(fileobj=io.BytesIO(raw_bytes), mode="rb")
        if compressed
        else io.BytesIO(raw_bytes)
    )
    with stream as fh:
        for line in fh:
            parts = line.decode("utf-8", errors="replace").rstrip("\r\n").split("\t")
            sym = (parts[1] if len(parts) >= 2 else parts[0]).strip().upper()
            ftype = parts[2].strip().lower() if len(parts) >= 3 else "gene expression"
            symbols.append(sym)
            is_gex.append("peak" not in ftype and "atac" not in ftype)
    return symbols, np.asarray(is_gex, dtype=bool)


def summarize_pbmc_matrix(
    *,
    series: str,
    donor_id: str,
    group: str,
    gene_symbols: list[str],
    count_matrix: csc_array,
    gex_row_mask: np.ndarray | None = None,
) -> SingleCellDonorSummary:
    """Apply locked QC, 6-lineage classification, and module scoring to one PBMC matrix."""
    if gex_row_mask is not None and not bool(np.all(gex_row_mask)):
        gex_indices = np.flatnonzero(gex_row_mask)
        mat_gex = csc_array(count_matrix[gex_indices, :])
        symbols_gex = [gene_symbols[int(i)] for i in gex_indices]
    else:
        mat_gex = count_matrix
        symbols_gex = gene_symbols

    n_cells_raw = int(mat_gex.shape[1])
    total_umi_raw = np.asarray(mat_gex.sum(axis=0), dtype=np.float64).ravel()
    detected_genes_raw = np.diff(mat_gex.indptr)
    qc_mask = (total_umi_raw >= MIN_UMI_PER_CELL) & (detected_genes_raw >= MIN_GENES_PER_CELL)

    mat_qc = csc_array(mat_gex[:, qc_mask])
    n_cells_qc = int(mat_qc.shape[1])
    total_umi_qc = np.asarray(mat_qc.sum(axis=0), dtype=np.float64).ravel()

    # Build first-row map for _compute_pbmc_lineage_masks and tracked-row lists
    g2i: dict[str, int] = {}
    tracked_rows: dict[str, list[int]] = {}
    for idx, sym in enumerate(symbols_gex):
        if sym in ALL_BLOOD_TRACKED_GENES:
            tracked_rows.setdefault(sym, []).append(idx)
            if sym not in g2i:
                g2i[sym] = idx

    masks = _compute_pbmc_lineage_masks(mat_qc, g2i)
    counts = {lin: int(masks[lin].sum()) for lin in IMMUNOME_LINEAGES}
    n_classified = sum(counts.values())
    shares = {
        lin: (counts[lin] / n_classified if n_classified > 0 else 0.0) for lin in IMMUNOME_LINEAGES
    }

    # Pre-extract tracked gene rows as dense float vectors over QC cells
    tracked_vecs: dict[str, np.ndarray] = {}
    for g, rlist in tracked_rows.items():
        if len(rlist) == 1:
            tracked_vecs[g] = np.asarray(mat_qc[rlist[0], :].toarray(), dtype=np.float64).ravel()
        else:
            tracked_vecs[g] = np.asarray(mat_qc[rlist, :].sum(axis=0), dtype=np.float64).ravel()

    def _pseudobulk_scores(cell_mask: np.ndarray) -> BloodModuleScores:
        if int(cell_mask.sum()) == 0:
            return BloodModuleScores(
                sample_id=donor_id,
                group=group,
                pair_id=None,
                scale_mode="linear_log2_ratio",
                s_ifn_jak=float("nan"),
                s_treg=float("nan"),
                s_cd8_cyto=float("nan"),
                detected_ifn_jak=0,
                detected_treg=0,
                detected_cd8_cyto=0,
            )
        comp_umi = float(total_umi_qc[cell_mask].sum())
        scale = 1e4 / max(comp_umi, 1.0)
        expr = {g: float(vec[cell_mask].sum()) * scale for g, vec in tracked_vecs.items()}
        return score_blood_modules(
            expr,
            sample_id=donor_id,
            group=group,
            force_log2_mode=False,
        )

    all_sc = _pseudobulk_scores(np.ones(n_cells_qc, dtype=bool))
    cd8_sc = _pseudobulk_scores(masks["cd8"])
    treg_sc = _pseudobulk_scores(masks["treg"])

    return SingleCellDonorSummary(
        series=series,
        donor_id=donor_id,
        group=group,
        n_cells_raw=n_cells_raw,
        n_cells_qc=n_cells_qc,
        n_classified_6lineage=n_classified,
        lineage_counts=counts,
        lineage_shares=shares,
        all_pbmc_s_ifn_jak=all_sc.s_ifn_jak,
        all_pbmc_s_treg=all_sc.s_treg,
        cd8_s_ifn_jak=cd8_sc.s_ifn_jak,
        cd8_s_cd8_cyto=cd8_sc.s_cd8_cyto,
        treg_s_treg=treg_sc.s_treg,
    )


def _stream_10x_tar_series(
    tar_path: Path,
    *,
    series: str,
    donor_resolver: Any,
) -> list[SingleCellDonorSummary]:
    """Stream 10x matrices from a GEO RAW.tar one donor at a time to cap memory."""
    donor_members: dict[str, dict[str, tarfile.TarInfo]] = {}
    donor_groups: dict[str, str] = {}

    with tarfile.open(tar_path, "r") as tf:
        for member in tf.getmembers():
            if not member.isfile():
                continue
            name = Path(member.name).name
            resolved = donor_resolver(name)
            if resolved is None:
                continue
            donor_id, grp = resolved
            if name.endswith(("_features.tsv.gz", "_genes.tsv.gz")):
                kind = "features"
            elif name.endswith("_matrix.mtx.gz"):
                kind = "matrix"
            else:
                continue
            donor_members.setdefault(donor_id, {})[kind] = member
            donor_groups[donor_id] = grp

        summaries: list[SingleCellDonorSummary] = []
        for donor_id in sorted(donor_members):
            m = donor_members[donor_id]
            if "features" not in m or "matrix" not in m:
                continue
            f_fh = tf.extractfile(m["features"])
            x_fh = tf.extractfile(m["matrix"])
            if f_fh is None or x_fh is None:
                continue
            symbols, gex_mask = _read_10x_features_gex(f_fh.read())
            with gzip.GzipFile(fileobj=io.BytesIO(x_fh.read()), mode="rb") as gz:
                mat = csc_array(mmread(gz, spmatrix=False), dtype=np.float64)
            summaries.append(
                summarize_pbmc_matrix(
                    series=series,
                    donor_id=donor_id,
                    group=donor_groups[donor_id],
                    gene_symbols=symbols,
                    count_matrix=mat,
                    gex_row_mask=gex_mask,
                )
            )
    return summaries


def load_gse282793_donors(
    tar_path: Path = DEFAULT_GSE282793_TAR,
) -> list[SingleCellDonorSummary]:
    """Stream all 11 independent NSV patient PBMC Multiome GEX profiles from GSE282793."""

    def _resolve(name: str) -> tuple[str, str] | None:
        parts = name.split("_")
        if len(parts) >= 3 and parts[0].startswith("GSM") and parts[1].startswith("VIT"):
            return f"{parts[0]}_{parts[1]}", "NSV"
        return None

    return _stream_10x_tar_series(tar_path, series="GSE282793", donor_resolver=_resolve)


def load_gse231794_reference_donors(
    tar_path: Path = DEFAULT_GSE231794_TAR,
) -> list[SingleCellDonorSummary]:
    """Stream all 8 GSE231794 reference PBMC donors (PV1-PV5, HC1-HC3) under identical QC."""
    summaries: list[SingleCellDonorSummary] = []
    with tarfile.open(tar_path, "r") as outer:
        for member in sorted(outer.getmembers(), key=lambda m: m.name):
            if not member.isfile() or not member.name.endswith(".tar.gz"):
                continue
            up = Path(member.name).name.upper()
            donor_id: str | None = None
            grp: str | None = None
            for g_lbl, prefix in (("PV", "PV"), ("HC", "HC")):
                for idx in range(1, 6):
                    if f"_{prefix}{idx}_" in up:
                        donor_id = f"{prefix}{idx}"
                        grp = g_lbl
                        break
                if donor_id:
                    break
            if donor_id is None or grp is None:
                continue
            inner_fh = outer.extractfile(member)
            if inner_fh is None:
                continue
            feat_bytes: bytes | None = None
            feat_gz = False
            mtx_bytes: bytes | None = None
            mtx_gz = False
            with tarfile.open(fileobj=io.BytesIO(inner_fh.read()), mode="r:gz") as inner:
                for im in inner.getmembers():
                    if not im.isfile():
                        continue
                    iname = Path(im.name).name.lower()
                    if iname.endswith(
                        ("features.tsv.gz", "genes.tsv.gz", "features.tsv", "genes.tsv")
                    ):
                        fh = inner.extractfile(im)
                        if fh is not None:
                            feat_bytes = fh.read()
                            feat_gz = iname.endswith(".gz")
                    elif iname.endswith(("matrix.mtx.gz", "matrix.mtx")):
                        fh = inner.extractfile(im)
                        if fh is not None:
                            mtx_bytes = fh.read()
                            mtx_gz = iname.endswith(".gz")
            if feat_bytes is None or mtx_bytes is None:
                continue
            symbols, gex_mask = _read_10x_features_gex(feat_bytes, compressed=feat_gz)
            mtx_stream: Any = (
                gzip.GzipFile(fileobj=io.BytesIO(mtx_bytes), mode="rb")
                if mtx_gz
                else io.BytesIO(mtx_bytes)
            )
            with mtx_stream as ms:
                mat = csc_array(mmread(ms, spmatrix=False), dtype=np.float64)
            summaries.append(
                summarize_pbmc_matrix(
                    series="GSE231794",
                    donor_id=donor_id,
                    group=grp,
                    gene_symbols=symbols,
                    count_matrix=mat,
                    gex_row_mask=gex_mask,
                )
            )
    return summaries


def _hedges_g(a: np.ndarray, b: np.ndarray) -> float:
    na, nb = len(a), len(b)
    if na < 2 or nb < 2:
        return float("nan")
    va = float(np.var(a, ddof=1))
    vb = float(np.var(b, ddof=1))
    pooled = math.sqrt(((na - 1) * va + (nb - 1) * vb) / (na + nb - 2))
    if pooled <= 0.0:
        return 0.0
    d = (float(np.mean(a)) - float(np.mean(b))) / pooled
    return float(d * (1.0 - 3.0 / (4.0 * (na + nb) - 9.0)))


def _stouffer_one_sided(p_values: list[float]) -> tuple[float, float]:
    zs = [float(stats.norm.isf(min(max(p, 1e-15), 1.0 - 1e-15))) for p in p_values]
    z_comb = float(sum(zs) / math.sqrt(len(zs))) if zs else 0.0
    p_comb = float(stats.norm.sf(z_comb))
    return z_comb, p_comb


def evaluate_blood_replication(
    *,
    gse186928_pairs: list[tuple[BloodModuleScores, BloodModuleScores]],
    gse205751_samples: list[BloodModuleScores],
    gse282793_donors: list[SingleCellDonorSummary],
    gse231794_donors: list[SingleCellDonorSummary],
    prereg_sha256: str,
) -> dict[str, Any]:
    """Run all pre-registered B1, B2, and B3 statistical tests and mechanical verdicts."""
    g20_case = [s for s in gse205751_samples if s.group == "NSV"]
    g20_ctrl = [s for s in gse205751_samples if s.group == "HC"]

    def _eval_case_control_module(field: str, alternative: str) -> dict[str, Any]:
        # GSE186928 paired Wilcoxon
        c18 = np.asarray([getattr(a, field) for a, _ in gse186928_pairs], dtype=float)
        h18 = np.asarray([getattr(b, field) for _, b in gse186928_pairs], dtype=float)
        diff18 = c18 - h18
        if np.all(diff18 == 0.0):
            p18 = 1.0
        else:
            p18 = float(
                stats.wilcoxon(diff18, alternative=alternative, zero_method="wilcox").pvalue
            )
        med18 = float(np.median(diff18))
        dir18 = (med18 > 0.0) if alternative == "greater" else (med18 < 0.0)

        # GSE205751 unpaired exact Mann-Whitney
        c20 = np.asarray([getattr(s, field) for s in g20_case], dtype=float)
        h20 = np.asarray([getattr(s, field) for s in g20_ctrl], dtype=float)
        u20, p20 = stats.mannwhitneyu(c20, h20, alternative=alternative, method="exact")
        u20_f = float(u20)
        auroc20 = (
            u20_f / (len(c20) * len(h20))
            if alternative == "greater"
            else 1.0 - u20_f / (len(c20) * len(h20))
        )
        g20 = _hedges_g(c20, h20)
        dir20 = (g20 > 0.0) if alternative == "greater" else (g20 < 0.0)

        st_z, st_p = _stouffer_one_sided([p18, float(p20)])
        passed = bool(dir18 and dir20 and st_p < 0.05)
        return {
            "field": field,
            "alternative": alternative,
            "gse186928_paired": {
                "n_pairs": len(gse186928_pairs),
                "case_median": float(np.median(c18)),
                "control_median": float(np.median(h18)),
                "median_diff": med18,
                "frac_expected_dir": float(
                    np.mean(diff18 > 0.0) if alternative == "greater" else np.mean(diff18 < 0.0)
                ),
                "p_value": p18,
                "direction_matches": dir18,
            },
            "gse205751_tcells": {
                "n_case": len(c20),
                "n_control": len(h20),
                "case_median": float(np.median(c20)),
                "control_median": float(np.median(h20)),
                "hedges_g": g20,
                "auroc": float(auroc20),
                "p_value": float(p20),
                "direction_matches": dir20,
            },
            "stouffer_z": st_z,
            "stouffer_p_one_sided": st_p,
            "both_cohorts_expected_direction": bool(dir18 and dir20),
            "pass": passed,
        }

    b1 = _eval_case_control_module("s_ifn_jak", "greater")
    b2 = _eval_case_control_module("s_treg", "less")
    cd8_diag = _eval_case_control_module("s_cd8_cyto", "greater")

    # B3: Independent single-cell PBMC lineage replication (GSE282793 vs GSE231794 reference)
    ref_pv = [d for d in gse231794_donors if d.group == "PV"]
    ref_hc = [d for d in gse231794_donors if d.group == "HC"]

    def _lineage_check(lin: str, alternative: str) -> dict[str, Any]:
        nsv_vals = np.asarray([d.lineage_shares[lin] for d in gse282793_donors], dtype=float)
        pv_vals = np.asarray([d.lineage_shares[lin] for d in ref_pv], dtype=float)
        hc_vals = np.asarray([d.lineage_shares[lin] for d in ref_hc], dtype=float)
        u_hc, p_hc = stats.mannwhitneyu(nsv_vals, hc_vals, alternative=alternative, method="exact")
        med_nsv = float(np.median(nsv_vals))
        med_pv = float(np.median(pv_vals))
        med_hc = float(np.median(hc_vals))
        closer_to_pv = abs(med_nsv - med_pv) < abs(med_nsv - med_hc)
        return {
            "lineage": lin,
            "gse282793_nsv_median": med_nsv,
            "gse282793_nsv_mean": float(np.mean(nsv_vals)),
            "gse282793_nsv_sd": float(np.std(nsv_vals, ddof=1)) if len(nsv_vals) > 1 else 0.0,
            "gse282793_nsv_range": [float(np.min(nsv_vals)), float(np.max(nsv_vals))],
            "gse231794_pv_median": med_pv,
            "gse231794_hc_median": med_hc,
            "closer_to_pv_than_hc": bool(closer_to_pv),
            "mw_vs_hc_u": float(u_hc),
            "mw_vs_hc_p_one_sided": float(p_hc),
            "pass_gate": bool(float(p_hc) < 0.05 and closer_to_pv),
        }

    b3_cd4 = _lineage_check("cd4", "less")
    b3_treg = _lineage_check("treg", "less")
    b3_cd8 = _lineage_check("cd8", "greater")

    # B3b: Inter-donor heterogeneity across 11 GSE282793 NSV patients
    cd8_ifn_vals = np.asarray(
        [d.cd8_s_ifn_jak for d in gse282793_donors if not math.isnan(d.cd8_s_ifn_jak)],
        dtype=float,
    )
    cd8_cyto_vals = np.asarray(
        [d.cd8_s_cd8_cyto for d in gse282793_donors if not math.isnan(d.cd8_s_cd8_cyto)],
        dtype=float,
    )

    def _dist_stats(arr: np.ndarray) -> dict[str, float]:
        m = float(np.mean(arr))
        sd = float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0
        return {
            "mean": m,
            "median": float(np.median(arr)),
            "sd": sd,
            "cv": (sd / abs(m)) if abs(m) > 1e-9 else float("nan"),
            "min": float(np.min(arr)),
            "max": float(np.max(arr)),
        }

    b3a_pass = bool(b3_cd4["pass_gate"])
    outcome1_verdict = (
        "BLOOD_IFN_JAK_REPLICATED" if b1["pass"] else "KEEP_BLOOD_EXPLORATORY_IN_OUTCOME1"
    )
    treg_verdict = (
        "BLOOD_TREG_DEPLETION_REPLICATED" if b2["pass"] else "BLOOD_TREG_DEPLETION_NOT_REPLICATED"
    )
    sc_verdict = (
        "SC_CD4_DEPLETION_CONSISTENT"
        if b3a_pass
        else "SC_CD4_DEPLETION_INCONSISTENT_OR_BATCH_CONFOUNDED"
    )

    return {
        "preregistration_id": "PREREG-BLOOD-ACTIVITY-2026-V1",
        "preregistration_sha256": prereg_sha256,
        "generated_at": datetime.now(UTC).isoformat(),
        "cohorts": {
            "gse186928_pairs": len(gse186928_pairs),
            "gse205751_samples": len(gse205751_samples),
            "gse282793_nsv_donors": len(gse282793_donors),
            "gse282793_total_qc_cells": sum(d.n_cells_qc for d in gse282793_donors),
            "gse231794_ref_donors": len(gse231794_donors),
            "gse231794_total_qc_cells": sum(d.n_cells_qc for d in gse231794_donors),
        },
        "b1_peripheral_ifn_jak": b1,
        "b2_peripheral_treg_depletion": b2,
        "secondary_peripheral_cd8_cyto": cd8_diag,
        "b3_singlecell_pbmc_replication": {
            "cd4_share": b3_cd4,
            "treg_share": b3_treg,
            "cd8_share": b3_cd8,
            "b3b_gse282793_heterogeneity": {
                "cd8_s_ifn_jak": _dist_stats(cd8_ifn_vals),
                "cd8_s_cd8_cyto": _dist_stats(cd8_cyto_vals),
            },
            "caveat": "Cross-study comparison between 10x Multiome (GSE282793) and 10x 3' scRNA-seq (GSE231794) carries chemistry/nuclear-vs-whole-cell batch differences.",
        },
        "decision": {
            "b1_ifn_jak_pass": b1["pass"],
            "b2_treg_depletion_pass": b2["pass"],
            "b3a_sc_cd4_depletion_pass": b3a_pass,
            "outcome1_blood_verdict": outcome1_verdict,
            "treg_depletion_verdict": treg_verdict,
            "sc_lineage_verdict": sc_verdict,
        },
        "gse186928_records": [
            {"pair_id": a.pair_id, "case": asdict(a), "control": asdict(b)}
            for a, b in gse186928_pairs
        ],
        "gse205751_records": [asdict(s) for s in gse205751_samples],
        "gse282793_donors": [asdict(d) for d in gse282793_donors],
        "gse231794_ref_donors": [asdict(d) for d in gse231794_donors],
    }
