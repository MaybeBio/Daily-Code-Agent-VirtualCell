"""Pre-registered multi-modal spatially-constrained L-R & JAK1-escape niche audit (Seal #30).

Implements ``PREREG-SPATIAL-LR-JAK1-ESCAPE-NICHE-2026-V1`` (Apache-2.0; cryptographically
sealed in ``forecasts/spatial-lr-niche-preregistration.sha256`` before computing any
ligand-receptor interaction intensity, spatial enrichment, Olink protein contrast,
perturbation reversal, or clinical trial white-space overlay):

- **Arm 1 (N1 / N2 — Donor-Level Ambient-Purified scRNA-seq L-R Architecture):**
  Evaluates 32 canonical human vitiligo L-R pairs across 5 functional modules in
  ``GSE203262`` (n = 12 paired epidermal suction blisters) and ``GSE298871`` (n = 17
  whole-skin biopsies) using Seal #29's ambient-purified dominant-lineage gating with
  zero cell-level pseudoreplication.
- **Arm 2 (N3 — Intact 8 um Visium HD Physical Adjacency Proof on GSE326094):**
  Quantifies neighbor-only (``0 < d <= 24 um``) zone-stratified co-localization,
  autocorrelation-safe ``256 um`` spatial block correlation, and exact epidermal depth
  (``um``) across ``117,559`` 8 um tissue bins.
- **Arm 3 (N4 — Human Suction-Blister Olink Secreted Protein Validation on GSE182301):**
  Cross-validates 14 matched secreted L-R ligands (+ soluble ``IL-15RA``) at the protein
  level across 12 matched non-hemorrhagic ``L vs NL`` interface-dermatitis suction-blister
  pairs plus ``VB127`` human vitiligo (n = 1 exploratory).
- **Arm 4 (N5 / N6 — Causal JAK1-Escape & Melanocyte Direct Perturbation):**
  Classifies IFN-gamma induction and single-timepoint ``JAK1 si3033`` reversal across
  28 ex vivo human skin explants (``GSE234070``, carrying the Tang et al. 2026 kinetics
  caveat) and cell-autonomous receptor/adhesion shifts in primary human melanocytes
  (``GSE129921``, n = 4 paired donors).
- **Arm 5 (N7 — Active-Border Clinical Trajectory & Clinical Trial White-Space):**
  Maps paired ``PL vs NL`` and ``LS vs NL`` trajectories across 105 clinical 1 mm punches
  (``GSE311770``) and overlays vitiligo GWAS loci + curated pharmacological clinical-trial
  coverage from ``data/vitiligo.db`` to classify all 32 L-R circuits into actionable
  translational quadrants.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import math
import re
import sqlite3
import statistics
import tarfile
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats
from scipy.io import mmread
from scipy.sparse import csc_array
from scipy.spatial import cKDTree

from vitiligo.models.biopsy_deconvolution import (
    LINEAGE_ASSIGN_GENES,
    LINEAGE_MODULE_PANELS,
    SIX_LINEAGES,
    classify_cells_dominant_ambient_purified,
)
from vitiligo.models.human_perturbation import (
    DEFAULT_GSE129921_TPM,
    DEFAULT_GSE234070_TAR,
    GSE234070_SAMPLES,
)
from vitiligo.models.lineage_blister_trm import (
    GSE182301_SAMPLE_META,
    parse_olink_ct_csv,
)
from vitiligo.models.spatial_visium import (
    BIN_SIZE_UM,
    BLOCK_TILE_FACTOR,
    DEFAULT_GSE326094_TAR,
    ENDO_GENES,
    EPI_GENES,
    FIBRO_GENES,
    MIN_TILE_UMI,
    TILE_BIN_FACTOR,
    parse_visium_hd_barcodes,
)
from vitiligo.models.trm_deconvolution import (
    GSE298871_SAMPLES,
    MIN_GENES_PER_CELL,
    MIN_UMI_PER_CELL,
)
from vitiligo.models.trm_validation import (
    COHORT_SPECS,
    classify_sample,
    extract_patient_id,
    load_cohort_expression,
    normalize_expression_values,
)
from vitiligo.sources.geo_files import DEFAULT_CACHE

PREREG_ID = "PREREG-SPATIAL-LR-JAK1-ESCAPE-NICHE-2026-V1"
ROOT = Path(__file__).resolve().parents[3]
DEFAULT_PREREG_DOC = ROOT / "docs" / "durability" / "spatial-lr-niche-preregistration.md"
DEFAULT_PREREG_SEAL = ROOT / "forecasts" / "spatial-lr-niche-preregistration.sha256"
DEFAULT_OUT_JSON = ROOT / "docs" / "durability" / "data" / "spatial-lr-niche-validation.json"
DEFAULT_OUT_MD = ROOT / "docs" / "durability" / "spatial-lr-niche-result.md"
DEFAULT_GSE298871_TAR = DEFAULT_CACHE / "GSE298871" / "GSE298871_RAW.tar"
DEFAULT_GSE203262_DIR = DEFAULT_CACHE / "GSE203262"
DEFAULT_GSE182301_CSV = (
    DEFAULT_CACHE / "GSE182301" / "GSE182301_20201382_Richmond_Ct_Blister_Fluid.csv.gz"
)
DEFAULT_VITILIGO_DB = ROOT / "data" / "vitiligo.db"

EPIDERMAL_LINEAGES: tuple[str, ...] = ("Keratinocyte", "Melanocyte", "T_Cell", "Myeloid")
GENE_ALIASES: dict[str, str] = {"PVRL2": "NECTIN2"}

SPATIAL_NEIGHBOR_RADIUS_BINS = 3.0  # 3 * 8 um = 24 um
SPATIAL_BLOCK_BINS = TILE_BIN_FACTOR * BLOCK_TILE_FACTOR  # 32 bins = 256 um
SPATIAL_MIN_BLOCK_UMI = 1000.0
SPATIAL_MIN_NONZERO_BINS = 10


@dataclass(frozen=True)
class LRPairSpec:
    """Locked canonical ligand-receptor signaling axis."""

    index: int
    module: str
    ligand: str
    receptor: str
    sender: str
    receiver: str
    olink_assay: str | None = None
    is_vascular_control: bool = False
    is_adhesion_control: bool = False
    is_clinical_neg_control: bool = False

    @property
    def pair_id(self) -> str:
        return f"{self.ligand}->{self.receptor}"


LR_PAIRS: tuple[LRPairSpec, ...] = (
    # Module A: Chemokine Recruitment & Epidermal TRM Retention (6)
    LRPairSpec(1, "A_Chemokine", "CXCL9", "CXCR3", "Keratinocyte", "T_Cell", "CXCL9"),
    LRPairSpec(2, "A_Chemokine", "CXCL10", "CXCR3", "Keratinocyte", "T_Cell", "CXCL10"),
    LRPairSpec(3, "A_Chemokine", "CXCL11", "CXCR3", "Keratinocyte", "T_Cell", "CXCL11"),
    LRPairSpec(4, "A_Chemokine", "CXCL16", "CXCR6", "Myeloid", "T_Cell", None),
    LRPairSpec(5, "A_Chemokine", "CCL5", "CCR5", "T_Cell", "T_Cell", None),
    LRPairSpec(6, "A_Chemokine", "CXCL12", "CXCR4", "Fibroblast", "T_Cell", None),
    # Module B: Cytokine Survival, Innate Amplification & Clinical Neg Ctrl (8)
    LRPairSpec(7, "B_Cytokine_Escape", "IL15", "IL2RB", "Keratinocyte", "T_Cell", "IL15"),
    LRPairSpec(8, "B_Cytokine_Escape", "IL7", "IL7R", "Keratinocyte", "T_Cell", "IL7"),
    LRPairSpec(9, "B_Cytokine_Escape", "IFNG", "IFNGR1", "T_Cell", "Keratinocyte", "IFN-gamma"),
    LRPairSpec(10, "B_Cytokine_Escape", "IL1B", "IL1R1", "Myeloid", "Keratinocyte", None),
    LRPairSpec(
        11, "B_Cytokine_Escape", "IL1A", "IL1R1", "Keratinocyte", "Keratinocyte", "IL-1 alpha"
    ),
    LRPairSpec(12, "B_Cytokine_Escape", "MIF", "CD74", "Keratinocyte", "Myeloid", None),
    LRPairSpec(13, "B_Cytokine_Escape", "CSF1", "CSF1R", "Fibroblast", "Myeloid", "CSF-1"),
    LRPairSpec(
        14,
        "B_Cytokine_Escape",
        "TNF",
        "TNFRSF1A",
        "Myeloid",
        "Keratinocyte",
        "TNF",
        is_clinical_neg_control=True,
    ),
    # Module C: Inhibitory Checkpoints & Uninvolved-Skin Restraint (6)
    LRPairSpec(15, "C_Checkpoint", "CD274", "PDCD1", "Myeloid", "T_Cell", "PD-L1"),
    LRPairSpec(16, "C_Checkpoint", "PDCD1LG2", "PDCD1", "Myeloid", "T_Cell", None),
    LRPairSpec(17, "C_Checkpoint", "LGALS9", "HAVCR2", "Keratinocyte", "T_Cell", None),
    LRPairSpec(18, "C_Checkpoint", "NECTIN2", "TIGIT", "Keratinocyte", "T_Cell", None),
    LRPairSpec(19, "C_Checkpoint", "CD86", "CTLA4", "Myeloid", "T_Cell", None),
    LRPairSpec(20, "C_Checkpoint", "TGFB1", "TGFBR1", "T_Cell", "Keratinocyte", "LAP TGF-beta-1"),
    # Module D: Melanocyte / McSC Trophic Niche & Wnt Antagonism (6)
    LRPairSpec(21, "D_Trophic_Niche", "KITLG", "KIT", "Keratinocyte", "Melanocyte", "SCF"),
    LRPairSpec(22, "D_Trophic_Niche", "EDN1", "EDNRB", "Keratinocyte", "Melanocyte", None),
    LRPairSpec(23, "D_Trophic_Niche", "EDN3", "EDNRB", "Fibroblast", "Melanocyte", None),
    LRPairSpec(24, "D_Trophic_Niche", "HGF", "MET", "Fibroblast", "Melanocyte", "HGF"),
    LRPairSpec(25, "D_Trophic_Niche", "WNT5A", "FZD1", "Fibroblast", "Melanocyte", None),
    LRPairSpec(26, "D_Trophic_Niche", "DKK1", "LRP6", "Fibroblast", "Melanocyte", None),
    # Module E: Epidermal Adhesion & Dermal Vascular Spatial Negative Controls (6)
    LRPairSpec(
        27,
        "E_Adhesion_Vascular",
        "LAMC2",
        "ITGA6",
        "Keratinocyte",
        "Melanocyte",
        None,
        is_adhesion_control=True,
    ),
    LRPairSpec(
        28,
        "E_Adhesion_Vascular",
        "LAMA3",
        "ITGB4",
        "Keratinocyte",
        "Melanocyte",
        None,
        is_adhesion_control=True,
    ),
    LRPairSpec(
        29,
        "E_Adhesion_Vascular",
        "CDH1",
        "CDH1",
        "Keratinocyte",
        "Melanocyte",
        None,
        is_adhesion_control=True,
    ),
    LRPairSpec(30, "E_Adhesion_Vascular", "COL4A1", "DDR1", "Fibroblast", "Melanocyte", None),
    LRPairSpec(
        31,
        "E_Adhesion_Vascular",
        "VEGFA",
        "KDR",
        "Keratinocyte",
        "Endothelial",
        "VEGFA",
        is_vascular_control=True,
    ),
    LRPairSpec(
        32,
        "E_Adhesion_Vascular",
        "DLL4",
        "NOTCH1",
        "Endothelial",
        "Endothelial",
        None,
        is_vascular_control=True,
    ),
)

ALL_LR_GENES: tuple[str, ...] = tuple(
    sorted({g for p in LR_PAIRS for g in (p.ligand, p.receptor)} | {"IL15RA"})
)

# Direct biologic / drug synonyms in interventional vitiligo trials for curated target cross-check
DIRECT_CLINICAL_BIOLOGIC_TERMS: dict[str, tuple[str, ...]] = {
    "IL15": ("amg 714", "amg714", "ordekimab", "ibi3013", "teb-15", "caly-002"),
    "IL2RB": ("auremolimab", "inb-619", "bnz-1"),
    "IL7R": ("lusvertikimab", "ose-127", "gsk2618960"),
    "IFNG": ("emapalumab", "fontolizumab"),
    "CXCL10": ("eldelumab", "mdx-1100", "ni-0801"),
    "IL1B": ("canakinumab", "gevokizumab"),
    "IL1R1": ("anakinra", "rilonacept"),
    "TNF": ("etanercept", "infliximab", "adalimumab", "certolizumab", "golimumab"),
    "PDCD1": ("nivolumab", "pembrolizumab", "cemiplimab", "rosnilimab", "peresolimab"),
    "CD274": ("atezolizumab", "durvalumab", "avelumab"),
    "CTLA4": ("abatacept", "ipilimumab", "tremelimumab"),
    "KIT": ("imatinib", "barzolvolimab", "cdx-0159"),
    "VEGFA": ("bevacizumab", "ranibizumab", "aflibercept"),
}


def canonical_symbol(raw: str) -> str:
    """Normalize gene symbol uppercase and map legacy HGNC aliases (PVRL2 -> NECTIN2)."""
    up = raw.strip().upper()
    return GENE_ALIASES.get(up, up)


def verify_prereg_seal(
    doc_path: Path = DEFAULT_PREREG_DOC,
    seal_path: Path = DEFAULT_PREREG_SEAL,
) -> dict[str, Any]:
    """Verify SHA-256 cryptographic seal of Seal #30 above ``## Amendments``."""
    text = doc_path.read_text(encoding="utf-8")
    parts = seal_path.read_text(encoding="utf-8").strip().split()
    expected = parts[0] if parts else ""
    sealed_at = parts[-1] if len(parts) >= 3 else "unknown"
    original = re.sub(r"## Amendments\n\n[\s\S]*\Z", "## Amendments\n\nNone yet.\n", text)
    actual = hashlib.sha256(original.encode("utf-8")).hexdigest()
    return {
        "prereg_id": PREREG_ID,
        "seal_number": 30,
        "verified": actual == expected,
        "sha256": actual,
        "sha256_prefix": actual[:12],
        "sealed_at_utc": sealed_at,
        "doc_path": str(doc_path.relative_to(ROOT))
        if doc_path.is_relative_to(ROOT)
        else str(doc_path),
    }


def geometric_lr_score(ligand_log2: float, receptor_log2: float) -> float:
    """Geometric mean L-R interaction score ``sqrt(max(0, L) * max(0, R))``."""
    return math.sqrt(max(ligand_log2, 0.0) * max(receptor_log2, 0.0))


def _safe_wilcoxon(diffs: list[float], *, alternative: str = "greater") -> float:
    nz = [d for d in diffs if abs(d) > 1e-12]
    if not nz:
        return 1.0
    res = stats.wilcoxon(nz, alternative=alternative, zero_method="wilcox")
    return float(res.pvalue)


def _safe_mw(
    a: list[float], b: list[float], *, alternative: str = "two-sided"
) -> tuple[float, float]:
    if not a or not b:
        return math.nan, 1.0
    res = stats.mannwhitneyu(a, b, alternative=alternative)
    auroc = float(res.statistic) / (len(a) * len(b))
    return auroc, float(res.pvalue)


def _round_or_none(val: float | None, digits: int = 4) -> float | None:
    if val is None or math.isnan(val) or math.isinf(val):
        return None
    return round(float(val), digits)


@dataclass(frozen=True)
class LineageSampleProfile:
    """Donor-level ambient-purified lineage pseudobulk in log2(1 + CP10K) space."""

    cohort: str
    sample_id: str
    patient_id: str
    group: str
    n_cells_qc: int
    lineage_cell_counts: dict[str, int]
    lineage_log2_cp10k: dict[str, dict[str, float]]  # lineage -> gene -> log2(1+CP10K)


def classify_cells_blister_tcell_ambient_exempt(
    mat_qc: csc_array,
    assign_rows: dict[str, list[int]],
    total_umi_qc: np.ndarray,
    *,
    min_score: float = 1.5,
    min_margin_ratio: float = 1.5,
) -> np.ndarray:
    """Amendment 1 blister sensitivity classifier protecting T cells from ambient KRT RNA."""
    labels = classify_cells_dominant_ambient_purified(
        mat_qc, assign_rows, total_umi_qc, min_score=min_score, min_margin_ratio=min_margin_ratio
    )
    n_cells = int(mat_qc.shape[1])
    denom = np.maximum(total_umi_qc, 1.0)
    scores = np.zeros((n_cells, len(SIX_LINEAGES)), dtype=np.float64)
    t_umi = np.zeros(n_cells, dtype=np.float64)
    for k, lname in enumerate(SIX_LINEAGES):
        s_umi = np.zeros(n_cells, dtype=np.float64)
        for g in LINEAGE_MODULE_PANELS[lname]:
            for r in assign_rows.get(g, ()):
                s_umi += np.asarray(mat_qc[r, :].toarray(), dtype=np.float64).ravel()
        if lname == "T_Cell":
            t_umi = s_umi
        scores[:, k] = np.log1p(s_umi * (10_000.0 / denom))

    t_idx = SIX_LINEAGES.index("T_Cell")
    krt_idx = SIX_LINEAGES.index("Keratinocyte")
    non_krt_other = [i for i in range(len(SIX_LINEAGES)) if i not in (t_idx, krt_idx)]
    max_other = np.max(scores[:, non_krt_other], axis=1)
    rescued_t = (
        (labels < 0)
        & (t_umi >= 2.0)
        & (scores[:, t_idx] >= min_score)
        & (scores[:, t_idx] >= min_margin_ratio * max_other)
    )
    out = labels.copy()
    out[rescued_t] = t_idx
    return out


def _extract_lineage_profiles_from_mtx(
    *,
    cohort: str,
    sample_id: str,
    patient_id: str,
    group: str,
    gene_syms: list[str],
    mat_qc: csc_array,
    tracked_genes: frozenset[str],
    tcell_ambient_exempt: bool = False,
) -> LineageSampleProfile:
    """Assign cells with ambient-purified dominant-lineage gating and compute log2(1+CP10K)."""
    total_umi_qc = np.asarray(mat_qc.sum(axis=0), dtype=np.float64).ravel()
    assign_rows: dict[str, list[int]] = {}
    tracked_rows: dict[str, list[int]] = {}
    for r_idx, raw_sym in enumerate(gene_syms):
        sym = canonical_symbol(raw_sym)
        if sym in LINEAGE_ASSIGN_GENES:
            assign_rows.setdefault(sym, []).append(r_idx)
        if sym in tracked_genes:
            tracked_rows.setdefault(sym, []).append(r_idx)

    if tcell_ambient_exempt:
        labels = classify_cells_blister_tcell_ambient_exempt(mat_qc, assign_rows, total_umi_qc)
    else:
        labels = classify_cells_dominant_ambient_purified(mat_qc, assign_rows, total_umi_qc)
    lin_counts: dict[str, int] = {}
    lin_expr: dict[str, dict[str, float]] = {}

    for k, lname in enumerate(SIX_LINEAGES):
        cmask = labels == k
        n_c = int(cmask.sum())
        lin_counts[lname] = n_c
        if n_c == 0:
            lin_expr[lname] = dict.fromkeys(tracked_genes, 0.0)
            continue
        sub = mat_qc[:, cmask]
        tot_umi = float(total_umi_qc[cmask].sum())
        scale = (10_000.0 / tot_umi) if tot_umi > 0.0 else 0.0
        col_sum = np.asarray(sub.sum(axis=1), dtype=np.float64).ravel()
        expr_map: dict[str, float] = {}
        for g in tracked_genes:
            rows = tracked_rows.get(g)
            if not rows:
                expr_map[g] = 0.0
            else:
                cp10k = float(sum(col_sum[r] for r in rows)) * scale
                expr_map[g] = math.log2(1.0 + max(cp10k, 0.0))
        lin_expr[lname] = expr_map

    return LineageSampleProfile(
        cohort=cohort,
        sample_id=sample_id,
        patient_id=patient_id,
        group=group,
        n_cells_qc=int(mat_qc.shape[1]),
        lineage_cell_counts=lin_counts,
        lineage_log2_cp10k=lin_expr,
    )


def _load_gse203262_lineage_profiles(
    gse203262_dir: Path,
    tracked_genes: frozenset[str],
    *,
    tcell_ambient_exempt: bool = False,
) -> tuple[list[LineageSampleProfile], dict[str, dict[str, float]]]:
    """Load 12 paired GSE203262 suction-blister samples into lineage + whole-blister profiles."""
    tar_files = sorted(gse203262_dir.glob("GSE203262_Pt*_processed.tar.gz"))
    if not tar_files:
        raise FileNotFoundError(f"No GSE203262 archives found in {gse203262_dir}")
    profiles: list[LineageSampleProfile] = []
    whole_blister_expr: dict[str, dict[str, float]] = {}
    for tar_path in tar_files:
        m_pt = re.search(r"GSE203262_(Pt[A-Z])_", tar_path.name)
        patient_id = m_pt.group(1) if m_pt else tar_path.stem
        with tarfile.open(tar_path, "r:gz") as tar:
            bc_mem = next(m for m in tar.getmembers() if "barcodes.tsv" in m.name)
            gn_mem = next(m for m in tar.getmembers() if "genes.tsv" in m.name)
            mtx_mem = next(m for m in tar.getmembers() if "matrix.mtx" in m.name)
            bc_s = tar.extractfile(bc_mem)
            gn_s = tar.extractfile(gn_mem)
            mtx_s = tar.extractfile(mtx_mem)
            if bc_s is None or gn_s is None or mtx_s is None:
                raise ValueError(f"Incomplete GSE203262 archive: {tar_path}")
            bcs = bc_s.read().decode("utf-8").strip().splitlines()
            gene_syms = [
                (parts[1] if len(parts) > 1 else parts[0]).strip().upper()
                for line in gn_s.read().decode("utf-8").strip().splitlines()
                for parts in [line.split("\t")]
            ]
            mtx = csc_array(mmread(mtx_s))
            if mtx.shape[0] != len(gene_syms):
                mtx = csc_array(mtx.T)

            total_umi = np.asarray(mtx.sum(axis=0), dtype=np.float64).ravel()
            n_genes = np.diff(mtx.indptr)
            qc = (total_umi >= MIN_UMI_PER_CELL) & (n_genes >= MIN_GENES_PER_CELL)
            tracked_rows: dict[str, list[int]] = {}
            for r_i, rs in enumerate(gene_syms):
                cs = canonical_symbol(rs)
                if cs in tracked_genes:
                    tracked_rows.setdefault(cs, []).append(r_i)

            for cond, suffix in (("NL", "-1"), ("LS", "-2")):
                mask = qc & np.array([b.strip().endswith(suffix) for b in bcs], dtype=bool)
                sub_qc = csc_array(mtx[:, mask])
                sid = f"{patient_id}_{cond}"
                profiles.append(
                    _extract_lineage_profiles_from_mtx(
                        cohort="GSE203262",
                        sample_id=sid,
                        patient_id=patient_id,
                        group=cond,
                        gene_syms=gene_syms,
                        mat_qc=sub_qc,
                        tracked_genes=tracked_genes,
                        tcell_ambient_exempt=tcell_ambient_exempt,
                    )
                )
                tot_b = float(sub_qc.sum())
                scale_b = (1_000_000.0 / tot_b) if tot_b > 0.0 else 0.0
                col_sum_b = np.asarray(sub_qc.sum(axis=1), dtype=np.float64).ravel()
                whole_blister_expr[sid] = {
                    g: math.log2(
                        1.0
                        + max(
                            float(sum(col_sum_b[r] for r in tracked_rows.get(g, ()))) * scale_b, 0.0
                        )
                    )
                    for g in tracked_genes
                }
    return profiles, whole_blister_expr


def _load_gse298871_lineage_profiles(
    tar_path: Path,
    tracked_genes: frozenset[str],
) -> list[LineageSampleProfile]:
    """Load 17 GSE298871 whole-skin biopsies into donor-level lineage profiles."""
    if not tar_path.is_file():
        raise FileNotFoundError(f"Missing GSE298871 archive: {tar_path}")
    profiles: list[LineageSampleProfile] = []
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
            bucket = members_by_gsm[gsm]
            f_fh = tar.extractfile(bucket["features"])
            m_fh = tar.extractfile(bucket["matrix"])
            if f_fh is None or m_fh is None:
                raise ValueError(f"Missing stream for {gsm}")
            with gzip.GzipFile(fileobj=io.BytesIO(f_fh.read()), mode="rb") as gz:
                gene_syms = [
                    (parts[1] if len(parts) > 1 else parts[0]).strip().upper()
                    for line in gz.read().decode("utf-8").strip().splitlines()
                    for parts in [line.split("\t")]
                ]
            with gzip.GzipFile(fileobj=io.BytesIO(m_fh.read()), mode="rb") as gz:
                mat = csc_array(mmread(gz))
            if mat.shape[0] != len(gene_syms):
                mat = csc_array(mat.T)

            total_umi = np.asarray(mat.sum(axis=0), dtype=np.float64).ravel()
            n_genes = np.diff(mat.indptr)
            qc = (total_umi >= MIN_UMI_PER_CELL) & (n_genes >= MIN_GENES_PER_CELL)
            mat_qc = csc_array(mat[:, qc])
            profiles.append(
                _extract_lineage_profiles_from_mtx(
                    cohort="GSE298871",
                    sample_id=f"{gsm}_{sample_label}",
                    patient_id=patient_id,
                    group=group,
                    gene_syms=gene_syms,
                    mat_qc=mat_qc,
                    tracked_genes=tracked_genes,
                )
            )
    return profiles


def evaluate_scrna_lr_arm(
    gse203262_dir: Path = DEFAULT_GSE203262_DIR,
    gse298871_tar: Path = DEFAULT_GSE298871_TAR,
) -> dict[str, Any]:
    """Arm 1 (N1 / N2): Donor-level scRNA-seq L-R concordance & paired LS vs NL activation."""
    tracked = frozenset(ALL_LR_GENES)
    blisters, whole_blister_expr = _load_gse203262_lineage_profiles(
        gse203262_dir, tracked, tcell_ambient_exempt=False
    )
    blisters_am1, _ = _load_gse203262_lineage_profiles(
        gse203262_dir, tracked, tcell_ambient_exempt=True
    )
    whole_skin = _load_gse298871_lineage_profiles(gse298871_tar, tracked)

    blister_by_pt: dict[str, dict[str, LineageSampleProfile]] = {}
    for p in blisters:
        blister_by_pt.setdefault(p.patient_id, {})[p.group] = p
    ws_by_pt: dict[str, dict[str, LineageSampleProfile]] = {}
    for p in whole_skin:
        ws_by_pt.setdefault(p.patient_id, {})[p.group] = p

    blister_paired_pts = sorted(pt for pt, d in blister_by_pt.items() if "LS" in d and "NL" in d)
    ws_paired_pts = sorted(pt for pt, d in ws_by_pt.items() if "LS" in d and "NL" in d)

    per_pair: dict[str, dict[str, Any]] = {}
    epi_blister_means: list[float] = []
    epi_ws_means: list[float] = []
    epi_pair_ids: list[str] = []

    for spec in LR_PAIRS:
        # Compute primary (sender -> receiver) scores across all samples
        bl_scores = [
            geometric_lr_score(
                s.lineage_log2_cp10k[spec.sender][spec.ligand],
                s.lineage_log2_cp10k[spec.receiver][spec.receptor],
            )
            for s in blisters
        ]
        ws_scores = [
            geometric_lr_score(
                s.lineage_log2_cp10k[spec.sender][spec.ligand],
                s.lineage_log2_cp10k[spec.receiver][spec.receptor],
            )
            for s in whole_skin
        ]

        # Find empirically dominant (sender -> receiver) in GSE298871 whole skin (6x6)
        best_ws_edge = (spec.sender, spec.receiver)
        best_ws_val = -1.0
        for c1 in SIX_LINEAGES:
            for c2 in SIX_LINEAGES:
                val = statistics.fmean(
                    geometric_lr_score(
                        s.lineage_log2_cp10k[c1][spec.ligand],
                        s.lineage_log2_cp10k[c2][spec.receptor],
                    )
                    for s in whole_skin
                )
                if val > best_ws_val:
                    best_ws_val = val
                    best_ws_edge = (c1, c2)

        # Paired LS vs NL on GSE203262 (n = 6)
        bl_nl = [
            geometric_lr_score(
                blister_by_pt[pt]["NL"].lineage_log2_cp10k[spec.sender][spec.ligand],
                blister_by_pt[pt]["NL"].lineage_log2_cp10k[spec.receiver][spec.receptor],
            )
            for pt in blister_paired_pts
        ]
        bl_ls = [
            geometric_lr_score(
                blister_by_pt[pt]["LS"].lineage_log2_cp10k[spec.sender][spec.ligand],
                blister_by_pt[pt]["LS"].lineage_log2_cp10k[spec.receiver][spec.receptor],
            )
            for pt in blister_paired_pts
        ]
        bl_diffs = [a - b for a, b in zip(bl_ls, bl_nl, strict=True)]
        bl_med_delta = float(np.median(bl_diffs))
        bl_p_gt = _safe_wilcoxon(bl_diffs, alternative="greater")
        bl_p_two = _safe_wilcoxon(bl_diffs, alternative="two-sided")

        # Paired LS vs NL (n = 5) & LS vs HC (6 vs 6) on GSE298871
        ws_nl = [
            geometric_lr_score(
                ws_by_pt[pt]["NL"].lineage_log2_cp10k[spec.sender][spec.ligand],
                ws_by_pt[pt]["NL"].lineage_log2_cp10k[spec.receiver][spec.receptor],
            )
            for pt in ws_paired_pts
        ]
        ws_ls = [
            geometric_lr_score(
                ws_by_pt[pt]["LS"].lineage_log2_cp10k[spec.sender][spec.ligand],
                ws_by_pt[pt]["LS"].lineage_log2_cp10k[spec.receiver][spec.receptor],
            )
            for pt in ws_paired_pts
        ]
        ws_diffs = [a - b for a, b in zip(ws_ls, ws_nl, strict=True)]
        ws_med_delta = float(np.median(ws_diffs))
        ws_p_two = _safe_wilcoxon(ws_diffs, alternative="two-sided")

        ws_hc_vals = [
            geometric_lr_score(
                s.lineage_log2_cp10k[spec.sender][spec.ligand],
                s.lineage_log2_cp10k[spec.receiver][spec.receptor],
            )
            for s in whole_skin
            if s.group == "HC"
        ]
        ws_ls_all_vals = [
            geometric_lr_score(
                s.lineage_log2_cp10k[spec.sender][spec.ligand],
                s.lineage_log2_cp10k[spec.receiver][spec.receptor],
            )
            for s in whole_skin
            if s.group == "LS"
        ]
        ws_ls_hc_auroc, ws_ls_hc_p = _safe_mw(ws_ls_all_vals, ws_hc_vals, alternative="two-sided")

        bl_mean = float(np.mean(bl_scores))
        ws_mean = float(np.mean(ws_scores))

        # Epidermal-present non-vascular subset for Gate N1 correlation
        if (
            not spec.is_vascular_control
            and spec.sender in EPIDERMAL_LINEAGES
            and spec.receiver in EPIDERMAL_LINEAGES
        ):
            epi_blister_means.append(bl_mean)
            epi_ws_means.append(ws_mean)
            epi_pair_ids.append(spec.pair_id)

        per_pair[spec.pair_id] = {
            "index": spec.index,
            "module": spec.module,
            "ligand": spec.ligand,
            "receptor": spec.receptor,
            "expected_edge": f"{spec.sender}->{spec.receiver}",
            "dominant_ws_edge": f"{best_ws_edge[0]}->{best_ws_edge[1]}",
            "dominant_ws_mean": round(best_ws_val, 4),
            "blister_mean": round(bl_mean, 4),
            "ws_mean": round(ws_mean, 4),
            "ws_to_blister_ratio": round(ws_mean / max(bl_mean, 1e-6), 3),
            "blister_nl_mean": round(float(np.mean(bl_nl)), 4),
            "blister_ls_mean": round(float(np.mean(bl_ls)), 4),
            "blister_ls_minus_nl_median": round(bl_med_delta, 4),
            "blister_n_pos": sum(1 for d in bl_diffs if d > 0.0),
            "blister_p_ls_gt_nl": bl_p_gt,
            "blister_p_two_sided": bl_p_two,
            "ws_ls_minus_nl_median": round(ws_med_delta, 4),
            "ws_p_two_sided": ws_p_two,
            "ws_hc_mean": round(float(np.mean(ws_hc_vals)), 4),
            "ws_ls_mean": round(float(np.mean(ws_ls_all_vals)), 4),
            "ws_ls_vs_hc_auroc": _round_or_none(ws_ls_hc_auroc),
            "ws_ls_vs_hc_p": ws_ls_hc_p,
        }

    # Gate N1: Cross-cohort correlation + >= 5x dermal vascular separation
    n1_rho, n1_p = stats.spearmanr(epi_blister_means, epi_ws_means)
    vegfa_ratio = float(per_pair["VEGFA->KDR"]["ws_to_blister_ratio"])
    dll4_ratio = float(per_pair["DLL4->NOTCH1"]["ws_to_blister_ratio"])
    n1_pass = bool(
        float(n1_rho) >= 0.60 and float(n1_p) < 1e-3 and vegfa_ratio >= 5.0 and dll4_ratio >= 5.0
    )

    # Gate N2: Paired GSE203262 LS vs NL canonical IFN-chemokine/survival activation
    n2_targets = ("CXCL9->CXCR3", "CXCL10->CXCR3", "IL15->IL2RB", "CXCL16->CXCR6")
    n2_pos_count = sum(
        1 for pid in n2_targets if float(per_pair[pid]["blister_ls_minus_nl_median"]) > 0.0
    )
    comp_diffs: list[float] = []
    for pt in blister_paired_pts:
        nl_comp = statistics.fmean(
            geometric_lr_score(
                blister_by_pt[pt]["NL"].lineage_log2_cp10k[spec.sender][spec.ligand],
                blister_by_pt[pt]["NL"].lineage_log2_cp10k[spec.receiver][spec.receptor],
            )
            for spec in LR_PAIRS
            if spec.pair_id in n2_targets
        )
        ls_comp = statistics.fmean(
            geometric_lr_score(
                blister_by_pt[pt]["LS"].lineage_log2_cp10k[spec.sender][spec.ligand],
                blister_by_pt[pt]["LS"].lineage_log2_cp10k[spec.receiver][spec.receptor],
            )
            for spec in LR_PAIRS
            if spec.pair_id in n2_targets
        )
        comp_diffs.append(ls_comp - nl_comp)
    n2_comp_p = _safe_wilcoxon(comp_diffs, alternative="greater")
    n2_pass = bool(n2_pos_count >= 3 and n2_comp_p < 0.05)

    # Amendment 1 Sensitivity Arm 1B: Blister T-cell keratinocyte-ambient exemption + whole-blister L-R
    am1_by_pt: dict[str, dict[str, LineageSampleProfile]] = {}
    for p in blisters_am1:
        am1_by_pt.setdefault(p.patient_id, {})[p.group] = p
    am1_t_total = sum(p.lineage_cell_counts["T_Cell"] for p in blisters_am1)
    am1_pair_deltas: dict[str, dict[str, Any]] = {}
    for pid in n2_targets:
        sp = next(s for s in LR_PAIRS if s.pair_id == pid)
        d_lin = [
            geometric_lr_score(
                am1_by_pt[pt]["LS"].lineage_log2_cp10k[sp.sender][sp.ligand],
                am1_by_pt[pt]["LS"].lineage_log2_cp10k[sp.receiver][sp.receptor],
            )
            - geometric_lr_score(
                am1_by_pt[pt]["NL"].lineage_log2_cp10k[sp.sender][sp.ligand],
                am1_by_pt[pt]["NL"].lineage_log2_cp10k[sp.receiver][sp.receptor],
            )
            for pt in blister_paired_pts
        ]
        d_wb = [
            geometric_lr_score(
                whole_blister_expr[f"{pt}_LS"][sp.ligand],
                whole_blister_expr[f"{pt}_LS"][sp.receptor],
            )
            - geometric_lr_score(
                whole_blister_expr[f"{pt}_NL"][sp.ligand],
                whole_blister_expr[f"{pt}_NL"][sp.receptor],
            )
            for pt in blister_paired_pts
        ]
        am1_pair_deltas[pid] = {
            "tcell_exempt_median_delta": round(float(np.median(d_lin)), 4),
            "tcell_exempt_n_pos": sum(1 for x in d_lin if x > 0.0),
            "tcell_exempt_p_greater": _safe_wilcoxon(d_lin, alternative="greater"),
            "whole_blister_median_delta": round(float(np.median(d_wb)), 4),
            "whole_blister_n_pos": sum(1 for x in d_wb if x > 0.0),
            "whole_blister_p_greater": _safe_wilcoxon(d_wb, alternative="greater"),
        }
    am1_comp_lin = [
        statistics.fmean(
            geometric_lr_score(
                am1_by_pt[pt]["LS"].lineage_log2_cp10k[sp.sender][sp.ligand],
                am1_by_pt[pt]["LS"].lineage_log2_cp10k[sp.receiver][sp.receptor],
            )
            - geometric_lr_score(
                am1_by_pt[pt]["NL"].lineage_log2_cp10k[sp.sender][sp.ligand],
                am1_by_pt[pt]["NL"].lineage_log2_cp10k[sp.receiver][sp.receptor],
            )
            for sp in LR_PAIRS
            if sp.pair_id in n2_targets
        )
        for pt in blister_paired_pts
    ]
    am1_comp_wb = [
        statistics.fmean(
            geometric_lr_score(
                whole_blister_expr[f"{pt}_LS"][sp.ligand],
                whole_blister_expr[f"{pt}_LS"][sp.receptor],
            )
            - geometric_lr_score(
                whole_blister_expr[f"{pt}_NL"][sp.ligand],
                whole_blister_expr[f"{pt}_NL"][sp.receptor],
            )
            for sp in LR_PAIRS
            if sp.pair_id in n2_targets
        )
        for pt in blister_paired_pts
    ]
    am1_n2_lin_pos = sum(
        1 for v in am1_pair_deltas.values() if v["tcell_exempt_median_delta"] > 0.0
    )
    am1_n2_lin_p = _safe_wilcoxon(am1_comp_lin, alternative="greater")
    am1_n2_wb_pos = sum(
        1 for v in am1_pair_deltas.values() if v["whole_blister_median_delta"] > 0.0
    )
    am1_n2_wb_p = _safe_wilcoxon(am1_comp_wb, alternative="greater")

    # Cohort cell-count summaries
    bl_cell_totals = {ln: sum(p.lineage_cell_counts[ln] for p in blisters) for ln in SIX_LINEAGES}
    ws_cell_totals = {ln: sum(p.lineage_cell_counts[ln] for p in whole_skin) for ln in SIX_LINEAGES}

    return {
        "cohorts": {
            "GSE203262": {
                "n_samples": len(blisters),
                "n_paired_donors": len(blister_paired_pts),
                "n_cells_qc": sum(p.n_cells_qc for p in blisters),
                "lineage_cells": bl_cell_totals,
            },
            "GSE298871": {
                "n_samples": len(whole_skin),
                "n_paired_donors": len(ws_paired_pts),
                "n_cells_qc": sum(p.n_cells_qc for p in whole_skin),
                "lineage_cells": ws_cell_totals,
            },
        },
        "gate_n1": {
            "n_epidermal_pairs": len(epi_pair_ids),
            "spearman_rho": round(float(n1_rho), 4),
            "spearman_p": float(n1_p),
            "vegfa_kdr_ws_to_blister_ratio": vegfa_ratio,
            "dll4_notch1_ws_to_blister_ratio": dll4_ratio,
            "pass": n1_pass,
            "verdict": "PASS" if n1_pass else "SCRNA_CONCORDANCE_OR_DEPTH_WEAK",
        },
        "gate_n2": {
            "canonical_pairs": list(n2_targets),
            "n_positive_median": n2_pos_count,
            "composite_ls_minus_nl_median": round(float(np.median(comp_diffs)), 4),
            "composite_n_pos_donors": sum(1 for d in comp_diffs if d > 0.0),
            "composite_wilcoxon_p_greater": n2_comp_p,
            "pass": n2_pass,
            "verdict": "PASS" if n2_pass else "EPIDERMAL_LR_ACTIVATION_NULL",
        },
        "amendment1_blister_sensitivity": {
            "primary_t_cells": bl_cell_totals["T_Cell"],
            "rescued_t_cells": am1_t_total,
            "tcell_exempt_n_pos_pairs": am1_n2_lin_pos,
            "tcell_exempt_composite_median": round(float(np.median(am1_comp_lin)), 4),
            "tcell_exempt_composite_n_pos_donors": sum(1 for x in am1_comp_lin if x > 0.0),
            "tcell_exempt_composite_p": am1_n2_lin_p,
            "tcell_exempt_pass": bool(am1_n2_lin_pos >= 3 and am1_n2_lin_p < 0.05),
            "whole_blister_n_pos_pairs": am1_n2_wb_pos,
            "whole_blister_composite_median": round(float(np.median(am1_comp_wb)), 4),
            "whole_blister_composite_n_pos_donors": sum(1 for x in am1_comp_wb if x > 0.0),
            "whole_blister_composite_p": am1_n2_wb_p,
            "whole_blister_pass": bool(am1_n2_wb_pos >= 3 and am1_n2_wb_p < 0.05),
            "per_pair": am1_pair_deltas,
        },
        "per_pair": per_pair,
    }


def compute_spatial_neighbor_enrichment(
    coords_bins: np.ndarray,
    ligand_counts: np.ndarray,
    receptor_counts: np.ndarray,
    zone_mask: np.ndarray,
    *,
    radius_bins: float = SPATIAL_NEIGHBOR_RADIUS_BINS,
) -> dict[str, Any]:
    """Neighbor-only (``0 < d <= radius_bins``) zone-stratified 2x2 enrichment for L -> R."""
    l_idx = np.flatnonzero(ligand_counts > 0.0)
    r_pos_zone = (receptor_counts > 0.0) & zone_mask
    z_idx = np.flatnonzero(zone_mask)
    n_zone = int(z_idx.size)
    n_r_zone = int(r_pos_zone.sum())
    n_l_all = int(l_idx.size)
    n_r_all = int((receptor_counts > 0.0).sum())

    if n_l_all < SPATIAL_MIN_NONZERO_BINS or n_r_all < SPATIAL_MIN_NONZERO_BINS or n_zone == 0:
        return {
            "n_l_bins": n_l_all,
            "n_r_bins": n_r_all,
            "n_zone_bins": n_zone,
            "n_r_zone_bins": n_r_zone,
            "observable": False,
            "near_r_rate": None,
            "far_r_rate": None,
            "odds_ratio": None,
            "fisher_p_greater": 1.0,
        }

    # Find all zone bins within 0 < d <= radius_bins of any L+ bin
    tree_l = cKDTree(coords_bins[l_idx])
    zone_coords = coords_bins[z_idx]
    dists, _ = tree_l.query(zone_coords, k=2, distance_upper_bound=radius_bins + 1e-6)
    # Exclude self-bin (d == 0) so homophilic and heterophilic pairs both test neighbor contact
    d0 = dists[:, 0]
    d1 = dists[:, 1]
    has_neighbor = ((d0 > 1e-9) & (d0 <= radius_bins + 1e-6)) | (
        (d0 <= 1e-9) & (d1 > 1e-9) & (d1 <= radius_bins + 1e-6)
    )

    r_in_z = receptor_counts[z_idx] > 0.0
    a = int(np.sum(has_neighbor & r_in_z))
    b = int(np.sum(has_neighbor & (~r_in_z)))
    c = int(np.sum((~has_neighbor) & r_in_z))
    d = int(np.sum((~has_neighbor) & (~r_in_z)))

    near_tot = a + b
    far_tot = c + d
    if near_tot == 0 or far_tot == 0 or (a + c) == 0:
        return {
            "n_l_bins": n_l_all,
            "n_r_bins": n_r_all,
            "n_zone_bins": n_zone,
            "n_r_zone_bins": n_r_zone,
            "observable": False,
            "near_r_rate": None,
            "far_r_rate": None,
            "odds_ratio": None,
            "fisher_p_greater": 1.0,
        }

    odds_ratio, p_gt = stats.fisher_exact([[a, b], [c, d]], alternative="greater")
    # Haldane-Anscombe stabilized OR if infinite due to zero cell
    or_val = float(odds_ratio)
    if math.isinf(or_val):
        or_val = ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))
    return {
        "n_l_bins": n_l_all,
        "n_r_bins": n_r_all,
        "n_zone_bins": n_zone,
        "n_r_zone_bins": n_r_zone,
        "observable": True,
        "contingency": [a, b, c, d],
        "near_r_rate": round(a / near_tot, 6),
        "far_r_rate": round(c / far_tot, 6),
        "odds_ratio": round(or_val, 4),
        "fisher_p_greater": float(p_gt),
    }


def evaluate_visium_spatial_arm(
    tar_path: Path = DEFAULT_GSE326094_TAR,
) -> dict[str, Any]:
    """Arm 2 (N3): Intact 8 um Visium HD physical adjacency & depth proof on GSE326094."""
    if not tar_path.is_file():
        raise FileNotFoundError(f"Missing GSE326094 archive: {tar_path}")

    tracked_set = frozenset(tuple(ALL_LR_GENES) + EPI_GENES + ENDO_GENES + FIBRO_GENES)

    with tarfile.open(tar_path, "r") as outer:
        inner_mem = next(m for m in outer.getmembers() if m.name.endswith(".tar.gz"))
        inner_stream = outer.extractfile(inner_mem)
        if inner_stream is None:
            raise ValueError("Failed extracting inner tar from GSE326094")
        inner_bytes = inner_stream.read()

    with tarfile.open(fileobj=io.BytesIO(inner_bytes), mode="r:gz") as inner:
        bc_mem = next(m for m in inner.getmembers() if "barcodes.tsv" in m.name)
        ft_mem = next(m for m in inner.getmembers() if "features.tsv" in m.name)
        mx_mem = next(m for m in inner.getmembers() if "matrix.mtx" in m.name)
        bc_raw = inner.extractfile(bc_mem)
        ft_raw = inner.extractfile(ft_mem)
        mx_raw = inner.extractfile(mx_mem)
        if bc_raw is None or ft_raw is None or mx_raw is None:
            raise ValueError("Incomplete Visium HD matrix bundle in GSE326094")
        barcodes = gzip.decompress(bc_raw.read()).decode("utf-8").strip().splitlines()
        gene_syms = [
            (parts[1] if len(parts) > 1 else parts[0]).strip().upper()
            for line in gzip.decompress(ft_raw.read()).decode("utf-8").strip().splitlines()
            for parts in [line.split("\t")]
        ]
        with gzip.GzipFile(fileobj=io.BytesIO(mx_raw.read()), mode="rb") as gz:
            mat = csc_array(mmread(gz))

    rows_8, cols_8 = parse_visium_hd_barcodes(barcodes)
    n_bins = int(mat.shape[1])
    total_umi = np.asarray(mat.sum(axis=0), dtype=np.float64).ravel()

    gene_rows: dict[str, list[int]] = {}
    for idx, raw_s in enumerate(gene_syms):
        sym = canonical_symbol(raw_s)
        if sym in tracked_set:
            gene_rows.setdefault(sym, []).append(idx)

    gene_counts: dict[str, np.ndarray] = {}
    for g in sorted(tracked_set):
        rlist = gene_rows.get(g, [])
        if not rlist:
            gene_counts[g] = np.zeros(n_bins, dtype=np.float64)
        elif len(rlist) == 1:
            gene_counts[g] = np.asarray(mat[rlist[0], :].toarray(), dtype=np.float64).ravel()
        else:
            gene_counts[g] = np.asarray(mat[rlist, :].sum(axis=0), dtype=np.float64).ravel()

    # Exact Seal #16 32 um macro-tile anatomical zone partition projected onto 8 um bins
    epi_umi_8 = sum((gene_counts[g] for g in EPI_GENES), np.zeros(n_bins, dtype=np.float64))
    endo_umi_8 = sum((gene_counts[g] for g in ENDO_GENES), np.zeros(n_bins, dtype=np.float64))
    fib_umi_8 = sum((gene_counts[g] for g in FIBRO_GENES), np.zeros(n_bins, dtype=np.float64))

    tile_r = rows_8 // TILE_BIN_FACTOR
    tile_c = cols_8 // TILE_BIN_FACTOR
    c_stride = int(tile_c.max()) + 1 if tile_c.size else 1
    tile_keys = tile_r.astype(np.int64) * c_stride + tile_c.astype(np.int64)
    uniq_tiles, inv_tiles = np.unique(tile_keys, return_inverse=True)
    n_tiles_raw = int(uniq_tiles.size)
    t_tot = np.bincount(inv_tiles, weights=total_umi, minlength=n_tiles_raw)
    t_epi = np.bincount(inv_tiles, weights=epi_umi_8, minlength=n_tiles_raw)
    t_endo = np.bincount(inv_tiles, weights=endo_umi_8, minlength=n_tiles_raw)
    t_fib = np.bincount(inv_tiles, weights=fib_umi_8, minlength=n_tiles_raw)

    tile_qc = t_tot >= MIN_TILE_UMI
    tile_is_epi = tile_qc & (t_epi >= 5.0) & (t_epi > t_fib) & (t_epi > t_endo)
    tile_is_vasc = tile_qc & (~tile_is_epi) & (t_endo >= 2.0)
    tile_is_stroma = tile_qc & (~tile_is_epi) & (~tile_is_vasc) & (t_fib >= 5.0)

    tissue_mask = total_umi > 0.0
    epi_mask = tissue_mask & tile_is_epi[inv_tiles]
    endo_mask = tissue_mask & tile_is_vasc[inv_tiles]
    fib_mask = tissue_mask & tile_is_stroma[inv_tiles]

    coords = np.column_stack((rows_8.astype(np.float64), cols_8.astype(np.float64)))
    epi_tree = cKDTree(coords[epi_mask])
    epi_dist_bins, _ = epi_tree.query(coords, k=1)
    epi_dist_um = epi_dist_bins * BIN_SIZE_UM

    # Pre-aggregate autocorrelation-safe 256 um blocks (32 x 32 bins, >= 1,000 UMI)
    br = rows_8 // SPATIAL_BLOCK_BINS
    bc = cols_8 // SPATIAL_BLOCK_BINS
    block_keys = br.astype(np.int64) * 100_000 + bc.astype(np.int64)
    uniq_blocks, inv_blocks = np.unique(block_keys, return_inverse=True)
    n_blocks_raw = int(uniq_blocks.size)
    block_umi = np.bincount(inv_blocks, weights=total_umi, minlength=n_blocks_raw)
    valid_blocks = block_umi >= SPATIAL_MIN_BLOCK_UMI
    valid_block_umi = block_umi[valid_blocks]

    block_log2_cpm: dict[str, np.ndarray] = {}
    for g in ALL_LR_GENES:
        b_cnt = np.bincount(inv_blocks, weights=gene_counts[g], minlength=n_blocks_raw)[
            valid_blocks
        ]
        cpm = b_cnt * (1_000_000.0 / valid_block_umi)
        block_log2_cpm[g] = np.log2(1.0 + cpm)

    per_pair: dict[str, dict[str, Any]] = {}
    for spec in LR_PAIRS:
        l_arr = gene_counts[spec.ligand]
        r_arr = gene_counts[spec.receptor]
        l_pos = l_arr > 0.0
        r_pos = r_arr > 0.0
        l_depths = epi_dist_um[l_pos]
        r_depths = epi_dist_um[r_pos]

        # Receiver primary zone mask: epidermal for Keratinocyte/Melanocyte, dermal_vascular for Endothelial, all tissue for immune
        if spec.receiver in ("Keratinocyte", "Melanocyte"):
            rec_zone_name = "epidermis"
            rec_zone_mask = epi_mask
        elif spec.receiver == "Endothelial":
            rec_zone_name = "dermal_vascular"
            rec_zone_mask = endo_mask
        else:
            rec_zone_name = "all_tissue"
            rec_zone_mask = tissue_mask

        zone_res = compute_spatial_neighbor_enrichment(coords, l_arr, r_arr, rec_zone_mask)
        tissue_res = compute_spatial_neighbor_enrichment(coords, l_arr, r_arr, tissue_mask)

        bl_l = block_log2_cpm[spec.ligand]
        bl_r = block_log2_cpm[spec.receptor]
        if float(np.std(bl_l)) > 0.0 and float(np.std(bl_r)) > 0.0:
            blk_rho, blk_p = stats.spearmanr(bl_l, bl_r)
        else:
            blk_rho, blk_p = math.nan, 1.0

        observable = bool(
            int(l_pos.sum()) >= SPATIAL_MIN_NONZERO_BINS
            and int(r_pos.sum()) >= SPATIAL_MIN_NONZERO_BINS
        )
        per_pair[spec.pair_id] = {
            "index": spec.index,
            "module": spec.module,
            "ligand": spec.ligand,
            "receptor": spec.receptor,
            "n_l_bins": int(l_pos.sum()),
            "n_r_bins": int(r_pos.sum()),
            "observable": observable,
            "status": "OBSERVABLE" if observable else "SPATIAL_SPARSE_UNPOWERED",
            "ligand_median_depth_um": _round_or_none(
                float(np.median(l_depths)) if l_depths.size else None, 2
            ),
            "receptor_median_depth_um": _round_or_none(
                float(np.median(r_depths)) if r_depths.size else None, 2
            ),
            "primary_zone": rec_zone_name,
            "zone_neighbor_24um_or": zone_res["odds_ratio"],
            "zone_neighbor_24um_p": zone_res["fisher_p_greater"],
            "tissue_neighbor_24um_or": tissue_res["odds_ratio"],
            "tissue_neighbor_24um_p": tissue_res["fisher_p_greater"],
            "block_256um_spearman_rho": _round_or_none(float(blk_rho), 4),
            "block_256um_spearman_p": float(blk_p),
        }

    # Evaluate Gate N3
    adhesion_ids = ("LAMC2->ITGA6", "LAMA3->ITGB4", "CDH1->CDH1")
    adhesion_pass_count = 0
    adhesion_depths: list[float] = []
    for pid in adhesion_ids:
        row = per_pair[pid]
        d_l = row["ligand_median_depth_um"]
        d_r = row["receptor_median_depth_um"]
        or_z = row["zone_neighbor_24um_or"]
        rho_b = row["block_256um_spearman_rho"]
        p_b = row["block_256um_spearman_p"]
        if (
            d_l is not None
            and d_r is not None
            and d_l < 40.0
            and d_r < 40.0
            and or_z is not None
            and or_z > 1.25
            and rho_b is not None
            and rho_b > 0.25
            and p_b < 0.01
        ):
            adhesion_pass_count += 1
        adhesion_depths.extend(epi_dist_um[gene_counts[pid.split("->")[1]] > 0.0].tolist())

    kdr_depths = epi_dist_um[gene_counts["KDR"] > 0.0]
    dll4_depths = epi_dist_um[gene_counts["DLL4"] > 0.0]
    vasc_depths = np.concatenate((kdr_depths, dll4_depths))
    _, depth_sep_p = stats.mannwhitneyu(vasc_depths, adhesion_depths, alternative="greater")

    kdr_med = float(np.median(kdr_depths)) if kdr_depths.size else math.nan
    dll4_med = float(np.median(dll4_depths)) if dll4_depths.size else math.nan
    n3_pass = bool(
        adhesion_pass_count == 3
        and kdr_med > 80.0
        and dll4_med > 80.0
        and float(depth_sep_p) < 1e-6
    )

    return {
        "cohort": "GSE326094",
        "n_bins_total": n_bins,
        "n_bins_tissue": int(tissue_mask.sum()),
        "n_bins_epidermis": int(epi_mask.sum()),
        "n_bins_dermal_vascular": int(endo_mask.sum()),
        "n_bins_dermal_stroma": int(fib_mask.sum()),
        "n_blocks_256um_valid": int(valid_blocks.sum()),
        "gate_n3": {
            "adhesion_controls_passed": adhesion_pass_count,
            "adhesion_controls_total": 3,
            "kdr_median_depth_um": round(kdr_med, 2),
            "dll4_median_depth_um": round(dll4_med, 2),
            "vascular_vs_adhesion_depth_p": float(depth_sep_p),
            "pass": n3_pass,
            "verdict": "PASS" if n3_pass else "SPATIAL_LR_CO_LOCALIZATION_FAIL",
        },
        "per_pair": per_pair,
    }


def evaluate_olink_protein_arm(
    csv_gz_path: Path = DEFAULT_GSE182301_CSV,
) -> dict[str, Any]:
    """Arm 3 (N4): Human suction-blister Olink secreted protein validation (GSE182301)."""
    _assays, sample_data = parse_olink_ct_csv(csv_gz_path)

    # Group matched non-hemorrhagic CLE + DM L vs NL pairs exactly as in Seal #20
    by_pair: dict[str, dict[str, list[dict[str, float]]]] = {}
    vb127_vl: dict[str, float] | None = None
    vb127_nl: dict[str, float] | None = None

    for sample_name, meta in GSE182301_SAMPLE_META.items():
        if sample_name not in sample_data:
            continue
        pair_key, disease, loc, is_hem = meta
        if is_hem:
            continue
        vals = sample_data[sample_name]
        if sample_name == "VB127 VL BF":
            vb127_vl = vals
        elif sample_name == "VB127 NL BF":
            vb127_nl = vals
        if disease in ("CLE", "DM") and loc in ("L", "NL"):
            by_pair.setdefault(pair_key, {"L": [], "NL": []})[loc].append(vals)
        elif sample_name == "VB127 LL BF":
            by_pair.setdefault("VB127_CLE", {"L": [], "NL": []})["L"].append(vals)
        elif sample_name == "VB127 NL BF":
            by_pair.setdefault("VB127_CLE", {"L": [], "NL": []})["NL"].append(vals)

    valid_pairs = sorted(k for k, d in by_pair.items() if d["L"] and d["NL"])

    # All 14 matched ligands + soluble IL-15RA
    assay_targets: list[tuple[str, str]] = [
        (spec.ligand, spec.olink_assay) for spec in LR_PAIRS if spec.olink_assay is not None
    ] + [("IL15RA", "IL-15RA")]

    per_protein: dict[str, dict[str, Any]] = {}
    for gene, assay in assay_targets:
        diffs: list[float] = []
        for pk in valid_pairs:
            l_vals = [d[assay] for d in by_pair[pk]["L"] if assay in d]
            nl_vals = [d[assay] for d in by_pair[pk]["NL"] if assay in d]
            if l_vals and nl_vals:
                diffs.append(statistics.fmean(l_vals) - statistics.fmean(nl_vals))
        med_d = float(np.median(diffs)) if diffs else math.nan
        mean_d = float(np.mean(diffs)) if diffs else math.nan
        p_gt = _safe_wilcoxon(diffs, alternative="greater")
        p_two = _safe_wilcoxon(diffs, alternative="two-sided")
        vb_delta: float | None = None
        if vb127_vl and vb127_nl and assay in vb127_vl and assay in vb127_nl:
            vb_delta = round(vb127_vl[assay] - vb127_nl[assay], 4)

        per_protein[gene] = {
            "olink_assay": assay,
            "n_pairs": len(diffs),
            "median_log2_l_minus_nl": _round_or_none(med_d, 4),
            "mean_log2_l_minus_nl": _round_or_none(mean_d, 4),
            "n_pos_pairs": sum(1 for d in diffs if d > 0.0),
            "wilcoxon_p_greater": p_gt,
            "wilcoxon_p_two_sided": p_two,
            "vb127_vitiligo_n1_exploratory_delta": vb_delta,
        }

    ifn_core = ("CXCL9", "CXCL10", "CXCL11", "IFNG", "CD274")
    n_pos_ifn = sum(
        1
        for g in ifn_core
        if per_protein[g]["median_log2_l_minus_nl"] is not None
        and float(per_protein[g]["median_log2_l_minus_nl"]) > 0.0
    )
    cxcl9_p = float(per_protein["CXCL9"]["wilcoxon_p_greater"])
    cxcl10_p = float(per_protein["CXCL10"]["wilcoxon_p_greater"])
    n4_pass = bool(n_pos_ifn >= 4 and cxcl9_p < 0.05 and cxcl10_p < 0.05)

    return {
        "cohort": "GSE182301",
        "n_matched_pairs": len(valid_pairs),
        "n_matched_ligands_plus_il15ra": len(per_protein),
        "gate_n4": {
            "ifn_core_ligands": list(ifn_core),
            "n_positive_median": n_pos_ifn,
            "cxcl9_wilcoxon_p": cxcl9_p,
            "cxcl10_wilcoxon_p": cxcl10_p,
            "pass": n4_pass,
            "verdict": "PASS" if n4_pass else "OLINK_PROTEIN_CONFIRMATION_FAIL",
        },
        "per_protein": per_protein,
    }


def evaluate_perturbation_arm(
    gse234070_tar: Path = DEFAULT_GSE234070_TAR,
    gse129921_tpm: Path = DEFAULT_GSE129921_TPM,
) -> dict[str, Any]:
    """Arm 4 (N5 / N6): Causal GSE234070 JAK1-siRNA explants & GSE129921 human melanocytes."""
    tracked = frozenset(ALL_LR_GENES)

    # 1. Load GSE234070 explants (28 samples, RSEM isoform TPM summed to gene level)
    explant_arms: dict[str, list[dict[str, float]]] = {}
    with tarfile.open(gse234070_tar, "r") as tf:
        for member in sorted(tf.getmembers(), key=lambda m: m.name):
            if not member.isfile() or not member.name.endswith(".isoforms.results.gz"):
                continue
            gsm = Path(member.name).name.split("_", 1)[0].upper()
            meta = GSE234070_SAMPLES.get(gsm)
            if meta is None:
                continue
            arm, _tx, _rep = meta
            fh = tf.extractfile(member)
            if fh is None:
                continue
            totals: dict[str, float] = dict.fromkeys(tracked, 0.0)
            with gzip.GzipFile(fileobj=io.BytesIO(fh.read()), mode="rb") as gz:
                reader = csv.DictReader(
                    io.TextIOWrapper(gz, encoding="utf-8", errors="replace"),
                    delimiter="\t",
                )
                for row in reader:
                    sym = canonical_symbol(row.get("gene_id") or "")
                    if sym not in totals:
                        continue
                    try:
                        tpm = float(row.get("TPM") or 0.0)
                    except ValueError:
                        continue
                    if not math.isnan(tpm) and tpm > 0.0:
                        totals[sym] += tpm
            explant_arms.setdefault(arm, []).append(totals)

    explant_per_gene: dict[str, dict[str, Any]] = {}
    for g in ALL_LR_GENES:
        unstim = [math.log2(1.0 + d[g]) for d in explant_arms["siNTC_Unstimulated"]]
        stim_ntc = [math.log2(1.0 + d[g]) for d in explant_arms["siNTC_Stimulated"]]
        stim_jak = [math.log2(1.0 + d[g]) for d in explant_arms["si3033_Stimulated"]]
        unstim_jak = [math.log2(1.0 + d[g]) for d in explant_arms["si3033_Unstimulated"]]

        m_un = float(np.mean(unstim))
        m_st = float(np.mean(stim_ntc))
        m_jk = float(np.mean(stim_jak))
        m_uj = float(np.mean(unstim_jak))

        ifng_lfc = m_st - m_un
        delta_si3033 = m_jk - m_st
        _, p_ifng = _safe_mw(stim_ntc, unstim, alternative="two-sided")
        _, p_jak = _safe_mw(stim_jak, stim_ntc, alternative="two-sided")
        rev_pct: float | None = None
        if ifng_lfc >= 0.5:
            rev_pct = round(100.0 * (m_st - m_jk) / ifng_lfc, 2)
        supp_pct_linear = (
            round(100.0 * (1.0 - (2.0**m_jk - 1.0) / max(2.0**m_st - 1.0, 1e-6)), 2)
            if m_st > 0.05
            else 0.0
        )

        explant_per_gene[g] = {
            "siNTC_unstim_log2": round(m_un, 4),
            "siNTC_stim_log2": round(m_st, 4),
            "si3033_stim_log2": round(m_jk, 4),
            "si3033_unstim_log2": round(m_uj, 4),
            "ifng_log2fc": round(ifng_lfc, 4),
            "ifng_mw_p": p_ifng,
            "si3033_minus_siNTC_stim_log2": round(delta_si3033, 4),
            "si3033_mw_p": p_jak,
            "jak1_reversal_pct": rev_pct,
            "linear_suppression_pct": supp_pct_linear,
        }

    # Evaluate Gate N5
    ifn_sens_genes = ("CXCL9", "CXCL10", "CXCL11", "CD274")
    n5a_induced = sum(1 for g in ifn_sens_genes if explant_per_gene[g]["ifng_log2fc"] >= 1.5)
    n5a_reversed = sum(
        1
        for g in ifn_sens_genes
        if explant_per_gene[g]["jak1_reversal_pct"] is not None
        and float(explant_per_gene[g]["jak1_reversal_pct"]) > 10.0
    )
    escape_genes = ("IL1B", "IL7", "MIF", "DKK1")
    n5b_unreversed = sum(
        1 for g in escape_genes if float(explant_per_gene[g]["linear_suppression_pct"]) < 10.0
    )
    n5_pass = bool(n5a_induced == 4 and n5a_reversed >= 3 and n5b_unreversed >= 3)

    # 2. Load GSE129921 primary human melanocytes (12 samples, 4 paired donors)
    with gzip.open(gse129921_tpm, "rt", encoding="utf-8", errors="replace") as fh_mel:
        csv_reader = csv.reader(fh_mel)
        header = next(csv_reader)
        col_names = [c.strip() for c in header[1:]]
        per_col: dict[str, dict[str, float]] = {c: dict.fromkeys(tracked, 0.0) for c in col_names}
        for mel_row in csv_reader:
            if not mel_row:
                continue
            sym = canonical_symbol(mel_row[0])
            if sym not in tracked:
                continue
            for idx, col in enumerate(col_names, start=1):
                if idx >= len(mel_row):
                    continue
                try:
                    val = float(mel_row[idx])
                except ValueError:
                    continue
                if not math.isnan(val) and val > 0.0:
                    per_col[col][sym] += val

    mel_by_donor: dict[str, dict[str, dict[str, float]]] = {}
    for col in col_names:
        parts = col.split("_")
        donor = "_".join(parts[:2]) if len(parts) >= 3 else col
        arm = parts[-1] if len(parts) >= 3 else "unknown"
        mel_by_donor.setdefault(donor, {})[arm] = per_col[col]

    donors = sorted(d for d, arms in mel_by_donor.items() if "IFNg" in arms and "PBS" in arms)
    mel_per_gene: dict[str, dict[str, Any]] = {}
    for g in ALL_LR_GENES:
        pbs_v = [math.log2(1.0 + mel_by_donor[d]["PBS"][g]) for d in donors]
        ifn_v = [math.log2(1.0 + mel_by_donor[d]["IFNg"][g]) for d in donors]
        dmso_diffs = [
            math.log2(1.0 + mel_by_donor[d]["DMSO"][g]) - math.log2(1.0 + mel_by_donor[d]["PBS"][g])
            for d in donors
            if "DMSO" in mel_by_donor[d]
        ]
        diffs = [a - b for a, b in zip(ifn_v, pbs_v, strict=True)]
        t_p = float(stats.ttest_rel(ifn_v, pbs_v).pvalue) if float(np.std(diffs)) > 1e-12 else 1.0
        mel_per_gene[g] = {
            "pbs_mean_log2": round(float(np.mean(pbs_v)), 4),
            "ifng_mean_log2": round(float(np.mean(ifn_v)), 4),
            "ifng_minus_pbs_log2fc": round(float(np.mean(diffs)), 4),
            "n_donors_up": sum(1 for d in diffs if d > 0.0),
            "n_donors_down": sum(1 for d in diffs if d < 0.0),
            "paired_t_p": t_p,
            "dmso_minus_pbs_log2fc": round(float(np.mean(dmso_diffs)), 4) if dmso_diffs else None,
        }

    # Evaluate Gate N6
    cd274_mel = mel_per_gene["CD274"]
    trophic_mel_targets = ("KIT", "EDNRB", "CDH1", "DDR1")
    n6_suppressed = sum(
        1
        for g in trophic_mel_targets
        if mel_per_gene[g]["ifng_minus_pbs_log2fc"] < 0.0
        and mel_per_gene[g]["n_donors_down"] == len(donors)
    )
    n6_pass = bool(
        cd274_mel["ifng_minus_pbs_log2fc"] >= 2.0
        and cd274_mel["n_donors_up"] == len(donors)
        and n6_suppressed >= 2
    )

    return {
        "single_timepoint_caveat": (
            "GSE234070 evaluates single-timepoint ex vivo IFN-gamma + JAK1 siRNA (si3033); "
            "axes classified as JAK1-escaping require kinetic/dose-response confirmation "
            "(cf. Tang et al. 2026, Nature Communications, 10.1038/s41467-026-68993-1)."
        ),
        "gse234070_n_samples": sum(len(v) for v in explant_arms.values()),
        "gse129921_n_donors": len(donors),
        "gate_n5": {
            "ifn_sensitive_genes": list(ifn_sens_genes),
            "n_induced_ge_1_5": n5a_induced,
            "n_reversed_gt_10pct": n5a_reversed,
            "escape_genes": list(escape_genes),
            "n_escape_lt_10pct_supp": n5b_unreversed,
            "pass": n5_pass,
            "verdict": "PASS" if n5_pass else "JAK1_ESCAPE_DISSOCIATION_WEAK",
        },
        "gate_n6": {
            "cd274_log2fc": cd274_mel["ifng_minus_pbs_log2fc"],
            "cd274_donors_up": cd274_mel["n_donors_up"],
            "trophic_adhesion_targets": list(trophic_mel_targets),
            "n_suppressed_all_4_donors": n6_suppressed,
            "pass": n6_pass,
            "verdict": "PASS" if n6_pass else "MELANOCYTE_DIRECT_PERTURB_WEAK",
        },
        "gse234070_per_gene": explant_per_gene,
        "gse129921_per_gene": mel_per_gene,
    }


def _query_db_gwas_and_trials(
    db_path: Path,
) -> tuple[dict[str, list[dict[str, Any]]], dict[str, dict[str, Any]]]:
    """Deterministically query vitiligo GWAS loci & curated direct-target clinical trials."""
    gwas_by_gene: dict[str, list[dict[str, Any]]] = {g: [] for g in ALL_LR_GENES}
    trials_by_gene: dict[str, dict[str, Any]] = {
        g: {
            "curated_drugs": [],
            "n_kg_trials": 0,
            "direct_biologic_trials": [],
            "total_unique_trials": 0,
        }
        for g in ALL_LR_GENES
    }
    if not db_path.is_file():
        return gwas_by_gene, trials_by_gene

    conn = sqlite3.connect(str(db_path))
    try:
        # 1. GWAS associations
        gene_set = set(ALL_LR_GENES)
        for mapped, reported, pval, trait, study in conn.execute(
            "SELECT mapped_gene, reported_genes, p_value, trait, study_accession "
            "FROM genetic_associations"
        ):
            tokens = re.split(r"[,;\s\-/]+", f"{mapped or ''} {reported or ''}")
            matched = {canonical_symbol(t) for t in tokens if canonical_symbol(t) in gene_set}
            for g in matched:
                gwas_by_gene[g].append(
                    {
                        "p_value": float(pval) if pval is not None else None,
                        "trait": trait,
                        "study_accession": study,
                    }
                )

        # 2. Curated pharmacological DRUG -> TARGET -> TRIAL edges (zero text-mining noise)
        placeholders = ",".join("?" for _ in ALL_LR_GENES)
        kg_rows = conn.execute(
            f"""
            SELECT DISTINCT upper(t.name) AS target_sym,
                            d.name AS drug_name,
                            tr.key AS trial_key
            FROM graph_edges e1
            JOIN graph_entities d ON d.id = e1.subject_id AND d.kind = 'DRUG'
            JOIN graph_entities t ON t.id = e1.object_id AND t.kind = 'TARGET'
            JOIN graph_edges e2 ON e2.subject_id = d.id AND e2.predicate = 'TESTED_IN'
            JOIN graph_entities tr ON tr.id = e2.object_id AND tr.kind = 'TRIAL'
            WHERE e1.predicate IN ('INHIBITS', 'ACTIVATES', 'TARGETS')
              AND e1.extraction_method IN ('chembl_mechanism', 'drugcentral_bioactivity', 'structured')
              AND upper(t.name) IN ({placeholders})
            """,
            tuple(ALL_LR_GENES),
        ).fetchall()

        kg_drugs: dict[str, set[str]] = {g: set() for g in ALL_LR_GENES}
        kg_trial_ids: dict[str, set[str]] = {g: set() for g in ALL_LR_GENES}
        for target_sym, drug_name, trial_key in kg_rows:
            g = canonical_symbol(target_sym)
            if g in kg_drugs:
                kg_drugs[g].add(str(drug_name))
                kg_trial_ids[g].add(str(trial_key).upper())

        # 3. Direct biologic / monoclonal antibody scan in interventional vitiligo trials
        int_trials = conn.execute(
            """
            SELECT source_id, lower(coalesce(brief_title, '') || ' ' || coalesce(interventions, ''))
            FROM trials
            WHERE lower(coalesce(conditions, '') || ' ' || coalesce(brief_title, '')) LIKE '%vitiligo%'
              AND (study_type IS NULL OR lower(study_type) LIKE '%interventional%')
            """
        ).fetchall()

        bio_trials: dict[str, set[str]] = {g: set() for g in ALL_LR_GENES}
        for tid, blob in int_trials:
            for g, terms in DIRECT_CLINICAL_BIOLOGIC_TERMS.items():
                if any(term in blob for term in terms):
                    bio_trials[g].add(str(tid).upper())

        for g in ALL_LR_GENES:
            merged_trials = kg_trial_ids[g] | bio_trials[g]
            trials_by_gene[g] = {
                "curated_drugs": sorted(kg_drugs[g]),
                "n_kg_trials": len(kg_trial_ids[g]),
                "direct_biologic_trials": sorted(bio_trials[g]),
                "total_unique_trials": len(merged_trials),
            }
    finally:
        conn.close()

    return gwas_by_gene, trials_by_gene


def evaluate_clinical_trajectory_and_whitespace_arm(
    scrna_arm: dict[str, Any],
    spatial_arm: dict[str, Any],
    olink_arm: dict[str, Any],
    perturb_arm: dict[str, Any],
    *,
    db_path: Path = DEFAULT_VITILIGO_DB,
) -> dict[str, Any]:
    """Arm 5 (N7): GSE311770 HC->NL->PL->LS active-border trajectory & trial white-space map."""
    spec_311 = next(s for s in COHORT_SPECS if s.series == "GSE311770")
    expr_311 = load_cohort_expression(spec_311, cache=DEFAULT_CACHE)
    cpm_311 = normalize_expression_values(expr_311.values, "counts_cpm")
    idx_311: dict[str, list[int]] = {}
    for row_i, raw_g in enumerate(expr_311.genes):
        idx_311.setdefault(canonical_symbol(raw_g), []).append(row_i)

    grp_map = {"healthy": "HC", "unaffected": "NL", "perilesional": "PL", "lesional": "LS"}
    by_group: dict[str, list[dict[str, float]]] = {"HC": [], "NL": [], "PL": [], "LS": []}
    by_patient: dict[str, dict[str, dict[str, float]]] = {}
    for col_j, sid in enumerate(expr_311.samples):
        raw_grp = classify_sample(sid, spec_311)
        grp = grp_map.get(raw_grp)
        if grp is None:
            continue
        gmap: dict[str, float] = {}
        for g in ALL_LR_GENES:
            rows = idx_311.get(g)
            cpm_val = float(sum(cpm_311[r, col_j] for r in rows)) if rows else 0.0
            gmap[g] = math.log2(1.0 + max(cpm_val, 0.0))
        by_group[grp].append(gmap)
        pid = extract_patient_id(sid, spec_311)
        if pid:
            by_patient.setdefault(pid, {})[grp] = gmap

    pl_nl_pts = sorted(pt for pt, d in by_patient.items() if "PL" in d and "NL" in d)
    ls_nl_pts = sorted(pt for pt, d in by_patient.items() if "LS" in d and "NL" in d)

    gwas_by_gene, trials_by_gene = _query_db_gwas_and_trials(db_path)

    per_pair: dict[str, dict[str, Any]] = {}
    quadrant_counts: dict[str, int] = {}

    for spec in LR_PAIRS:
        pid = spec.pair_id

        def _pair_val(gmap: dict[str, float], s: LRPairSpec = spec) -> float:
            return 0.5 * (gmap[s.ligand] + gmap[s.receptor])

        hc_vals = [_pair_val(m) for m in by_group["HC"]]
        nl_vals = [_pair_val(m) for m in by_group["NL"]]
        pl_vals = [_pair_val(m) for m in by_group["PL"]]
        ls_vals = [_pair_val(m) for m in by_group["LS"]]

        pl_nl_diffs = [
            _pair_val(by_patient[pt]["PL"]) - _pair_val(by_patient[pt]["NL"]) for pt in pl_nl_pts
        ]
        ls_nl_diffs = [
            _pair_val(by_patient[pt]["LS"]) - _pair_val(by_patient[pt]["NL"]) for pt in ls_nl_pts
        ]
        l_ls_nl_diffs = [
            by_patient[pt]["LS"][spec.ligand] - by_patient[pt]["NL"][spec.ligand]
            for pt in ls_nl_pts
        ]
        r_ls_nl_diffs = [
            by_patient[pt]["LS"][spec.receptor] - by_patient[pt]["NL"][spec.receptor]
            for pt in ls_nl_pts
        ]

        pl_nl_p = _safe_wilcoxon(pl_nl_diffs, alternative="two-sided")
        ls_nl_p = _safe_wilcoxon(ls_nl_diffs, alternative="two-sided")
        ls_hc_auroc, ls_hc_p = _safe_mw(ls_vals, hc_vals, alternative="two-sided")

        # Synthesize cross-modality signals for deterministic quadrant classification
        sc_row = scrna_arm["per_pair"][pid]
        sp_row = spatial_arm["per_pair"][pid]
        ex_l = perturb_arm["gse234070_per_gene"][spec.ligand]
        ex_r = perturb_arm["gse234070_per_gene"][spec.receptor]
        mel_r = perturb_arm["gse129921_per_gene"][spec.receptor]
        ol_row = olink_arm["per_protein"].get(spec.ligand)

        pair_gwas = gwas_by_gene[spec.ligand] + gwas_by_gene[spec.receptor]
        pair_trials_n = int(
            trials_by_gene[spec.ligand]["total_unique_trials"]
            + trials_by_gene[spec.receptor]["total_unique_trials"]
        )
        pair_drugs = sorted(
            set(trials_by_gene[spec.ligand]["curated_drugs"])
            | set(trials_by_gene[spec.receptor]["curated_drugs"])
        )
        pair_bio_trials = sorted(
            set(trials_by_gene[spec.ligand]["direct_biologic_trials"])
            | set(trials_by_gene[spec.receptor]["direct_biologic_trials"])
        )

        # Evidence support flags
        spatially_enriched = bool(
            sp_row["observable"]
            and (
                (sp_row["zone_neighbor_24um_or"] or 0.0) > 1.2
                or (sp_row["block_256um_spearman_rho"] or 0.0) > 0.2
            )
        )
        scrna_active = bool(float(sc_row["ws_mean"]) >= 0.5 or float(sc_row["blister_mean"]) >= 0.5)
        jak1_sensitive = bool(
            (ex_l["jak1_reversal_pct"] is not None and float(ex_l["jak1_reversal_pct"]) > 10.0)
            or (ex_r["jak1_reversal_pct"] is not None and float(ex_r["jak1_reversal_pct"]) > 10.0)
        )
        trophic_or_adhesion_loss = bool(
            spec.module in ("D_Trophic_Niche", "E_Adhesion_Vascular")
            and not spec.is_vascular_control
            and (
                float(np.median(ls_nl_diffs)) < 0.0
                or float(np.median(r_ls_nl_diffs)) < -0.1
                or float(mel_r["ifng_minus_pbs_log2fc"]) < -0.25
                or float(sc_row["blister_ls_minus_nl_median"]) < 0.0
            )
        )

        if spec.is_vascular_control or spec.is_clinical_neg_control:
            quadrant = "DERMAL_CONFOUNDED_OR_INACTIVE"
        elif spec.module == "C_Checkpoint":
            quadrant = "CHECKPOINT_RESTRAINT_AXIS"
        elif spec.module in ("D_Trophic_Niche", "E_Adhesion_Vascular"):
            if (
                trophic_or_adhesion_loss
                and pair_trials_n == 0
                and (scrna_active or spatially_enriched)
            ):
                quadrant = "TROPHIC_ADHESION_DEFICIT_WHITE_SPACE"
            elif pair_trials_n > 0:
                quadrant = "VALIDATED_CLINICAL_CORE"
            elif scrna_active or spatially_enriched:
                quadrant = "REMODELING_OR_ANTAGONIST_AXIS"
            else:
                quadrant = "DERMAL_CONFOUNDED_OR_INACTIVE"
        else:
            # Module A / B inflammatory axes
            if pair_trials_n > 0:
                quadrant = "VALIDATED_CLINICAL_CORE"
            elif jak1_sensitive:
                quadrant = "VALIDATED_JAK1_SENSITIVE_AXIS"
            elif scrna_active or spatially_enriched:
                quadrant = "JAK1_ESCAPE_WHITE_SPACE"
            else:
                quadrant = "DERMAL_CONFOUNDED_OR_INACTIVE"

        quadrant_counts[quadrant] = quadrant_counts.get(quadrant, 0) + 1

        per_pair[pid] = {
            "index": spec.index,
            "module": spec.module,
            "ligand": spec.ligand,
            "receptor": spec.receptor,
            "hc_mean_log2": round(float(np.mean(hc_vals)), 4),
            "nl_mean_log2": round(float(np.mean(nl_vals)), 4),
            "pl_mean_log2": round(float(np.mean(pl_vals)), 4),
            "ls_mean_log2": round(float(np.mean(ls_vals)), 4),
            "pl_minus_nl_median": round(float(np.median(pl_nl_diffs)), 4),
            "pl_vs_nl_p": pl_nl_p,
            "ls_minus_nl_median": round(float(np.median(ls_nl_diffs)), 4),
            "ls_vs_nl_p": ls_nl_p,
            "ligand_ls_minus_nl_median": round(float(np.median(l_ls_nl_diffs)), 4),
            "receptor_ls_minus_nl_median": round(float(np.median(r_ls_nl_diffs)), 4),
            "ls_vs_hc_auroc": _round_or_none(ls_hc_auroc),
            "ls_vs_hc_p": ls_hc_p,
            "gwas_hit_count": len(pair_gwas),
            "gwas_min_p": min(
                (g["p_value"] for g in pair_gwas if g["p_value"] is not None), default=None
            ),
            "curated_vitiligo_trials": pair_trials_n,
            "curated_drugs": pair_drugs,
            "direct_biologic_trials": pair_bio_trials,
            "olink_delta_l_minus_nl": ol_row["median_log2_l_minus_nl"] if ol_row else None,
            "spatially_enriched": spatially_enriched,
            "scrna_active": scrna_active,
            "jak1_sensitive_single_timepoint": jak1_sensitive,
            "quadrant": quadrant,
        }

    white_space_pairs = [
        pid
        for pid, row in per_pair.items()
        if row["quadrant"] in ("JAK1_ESCAPE_WHITE_SPACE", "TROPHIC_ADHESION_DEFICIT_WHITE_SPACE")
        and row["curated_vitiligo_trials"] == 0
    ]
    n7_pass = len(white_space_pairs) >= 2

    return {
        "cohort": "GSE311770",
        "n_samples": sum(len(v) for v in by_group.values()),
        "group_counts": {k: len(v) for k, v in by_group.items()},
        "n_pl_nl_pairs": len(pl_nl_pts),
        "n_ls_nl_pairs": len(ls_nl_pts),
        "quadrant_counts": quadrant_counts,
        "white_space_pairs": white_space_pairs,
        "gate_n7": {
            "n_white_space_zero_trial_axes": len(white_space_pairs),
            "jak1_escape_white_space": [
                pid for pid, r in per_pair.items() if r["quadrant"] == "JAK1_ESCAPE_WHITE_SPACE"
            ],
            "trophic_adhesion_white_space": [
                pid
                for pid, r in per_pair.items()
                if r["quadrant"] == "TROPHIC_ADHESION_DEFICIT_WHITE_SPACE"
            ],
            "pass": n7_pass,
            "verdict": "PASS" if n7_pass else "NO_ACTIONABLE_LR_WHITE_SPACE",
        },
        "per_pair": per_pair,
    }


def render_markdown_report(payload: dict[str, Any]) -> str:
    """Render concise, publication-grade Markdown audit report for Seal #30."""
    seal = payload["seal"]
    s1 = payload["arm1_scrna_lr"]
    s2 = payload["arm2_visium_spatial"]
    s3 = payload["arm3_olink_protein"]
    s4 = payload["arm4_perturbation"]
    s5 = payload["arm5_clinical_whitespace"]
    summary = payload["summary"]

    lines: list[str] = [
        "# Pre-Registered Multi-Modal Spatially-Constrained Cell-Cell Communication & `JAK1`-Escape Niche Interactome (Seal #30)",
        "",
        f"- **Protocol:** `{seal['prereg_id']}` (Seal #30, SHA-256 `{seal['sha256_prefix']}...`, sealed `{seal['sealed_at_utc']}`, verified `{seal['verified']}`)",
        "- **License:** `Apache-2.0` (100% public NCBI GEO cohorts `GSE203262`, `GSE298871`, `GSE326094`, `GSE182301`, `GSE234070`, `GSE129921`, `GSE311770` + local `vitiligo.db`; zero `CC BY-NC` or `HAI-DEF` dependencies)",
        f"- **Generated:** `{payload['generated_at_utc']}`",
        f"- **Overall Gate Tally:** **`{summary['gates_passed']}/{summary['gates_total']}` PASS** (`{', '.join(summary['passed_gates'])}` PASS"
        + (f"; `{', '.join(summary['failed_gates'])}` FAIL)" if summary["failed_gates"] else ")"),
        "- **Explicit Single-Timepoint Caveat:** `GSE234070` evaluates single-timepoint *ex vivo* `IFN-\u03b3 + JAK1 siRNA (si3033)` human explants; `JAK1`-escape classifications warrant kinetic/dose-response confirmation (cf. Tang et al. 2026, *Nature Communications*, `10.1038/s41467-026-68993-1`).",
        "",
        "---",
        "",
        "## Executive Gate Summary (`N1\u2013N7`)",
        "",
        "| Gate | Modality & Cohort | Verdict | Primary Quantitative Result |",
        "|---|---|---|---|",
        f"| **N1** | scRNA Cross-Cohort & Depth (`GSE203262` vs `GSE298871`) | **`{s1['gate_n1']['verdict']}`** | Epidermal L\u2013R concordance Spearman $\\rho = {s1['gate_n1']['spearman_rho']:+.4f}$ ($p = {s1['gate_n1']['spearman_p']:.2e}$, `n={s1['gate_n1']['n_epidermal_pairs']}`); dermal controls `VEGFA->KDR` `{s1['gate_n1']['vegfa_kdr_ws_to_blister_ratio']}x`, `DLL4->NOTCH1` `{s1['gate_n1']['dll4_notch1_ws_to_blister_ratio']}x` |",
        f"| **N2** | Paired Epidermal `LS vs NL` (`GSE203262`, `n=6` pairs) | **`{s1['gate_n2']['verdict']}`** | Primary `dominant_purified` retained only `{s1['amendment1_blister_sensitivity']['primary_t_cells']}` T cells (`0/4`, $p = {s1['gate_n2']['composite_wilcoxon_p_greater']:.4f}$); Amendment 1 T-cell rescue (`{s1['amendment1_blister_sensitivity']['rescued_t_cells']}` T cells): `{s1['amendment1_blister_sensitivity']['tcell_exempt_n_pos_pairs']}/4` ($p = {s1['amendment1_blister_sensitivity']['tcell_exempt_composite_p']:.4f}$), whole-blister: `{s1['amendment1_blister_sensitivity']['whole_blister_n_pos_pairs']}/4` ($p = {s1['amendment1_blister_sensitivity']['whole_blister_composite_p']:.4f}$) |",
        f"| **N3** | Intact `8 µm` Visium HD Spatial (`GSE326094`, `117,559` bins) | **`{s2['gate_n3']['verdict']}`** | Adhesion controls `{s2['gate_n3']['adhesion_controls_passed']}/3` PASS (`<40 µm`, neighbor `OR>1.25`, `256 µm` $\\rho>0.25$); vascular controls `KDR` `{s2['gate_n3']['kdr_median_depth_um']} µm` & `DLL4` `{s2['gate_n3']['dll4_median_depth_um']} µm` ($p = {s2['gate_n3']['vascular_vs_adhesion_depth_p']:.2e}$) |",
        f"| **N4** | Blister Olink Proteomics (`GSE182301`, `n=12` pairs) | **`{s3['gate_n4']['verdict']}`** | IFN/checkpoint proteins `{s3['gate_n4']['n_positive_median']}/5` median `L > NL`; `CXCL9` $p = {s3['gate_n4']['cxcl9_wilcoxon_p']:.4f}$, `CXCL10` $p = {s3['gate_n4']['cxcl10_wilcoxon_p']:.4f}$ |",
        f"| **N5** | Causal `JAK1`-Escape Dissociation (`GSE234070`, `n=28`) | **`{s4['gate_n5']['verdict']}`** | IFN core `{s4['gate_n5']['n_induced_ge_1_5']}/4` induced `>=1.5` & `{s4['gate_n5']['n_reversed_gt_10pct']}/4` `>10%` reversed vs. innate/stromal `{s4['gate_n5']['n_escape_lt_10pct_supp']}/4` `<10%` suppressed |",
        f"| **N6** | Primary Melanocyte Perturbation (`GSE129921`, `n=4` donors) | **`{s4['gate_n6']['verdict']}`** | `CD274` (`PD-L1`) `{s4['gate_n6']['cd274_log2fc']:+.2f}` log2FC (`{s4['gate_n6']['cd274_donors_up']}/4` donors); trophic/adhesion receptors `{s4['gate_n6']['n_suppressed_all_4_donors']}/4` suppressed in `4/4` donors |",
        f"| **N7** | `GSE311770` Trajectory + `vitiligo.db` White-Space | **`{s5['gate_n7']['verdict']}`** | **`{s5['gate_n7']['n_white_space_zero_trial_axes']}`** supported zero-trial axes (`{len(s5['gate_n7']['jak1_escape_white_space'])}` `JAK1`-escape + `{len(s5['gate_n7']['trophic_adhesion_white_space'])}` trophic/adhesion deficit) |",
        "",
        "![Four-panel multi-modal spatially-constrained cell-cell communication and JAK1-escape niche interactome](../figures/methods/fig14_spatial_lr_niche_interactome.svg)",
        "",
        "*Figure 14. Pre-registered 32-pair human vitiligo cell-cell communication and `JAK1`-escape niche interactome (Seal #30) integrating donor-level ambient-purified scRNA-seq (`GSE203262`, `GSE298871`), intact `8 µm` Visium HD physical adjacency (`GSE326094`), Olink blister proteomics (`GSE182301`), causal human perturbations (`GSE234070`, `GSE129921`), `105` clinical 1 mm punches (`GSE311770`), and curated `vitiligo.db` clinical-trial coverage.*",
        "",
        "---",
        "",
        "## Complete 32-Pair Multi-Modal Niche Interactome & Translational White-Space Ledger",
        "",
        "| # | Pair (`L->R`) | Module | Dominant `GSE298871` Edge | `GSE203262` `LS-NL` | `GSE326094` `<=24 µm` OR / `256 µm` $\\rho$ / Depth | `GSE234070` `IFNg` / `si3033` Rev | `GSE311770` `LS-NL` | Trials | Quadrant |",
        "|---:|---|---|---|---:|---|---|---:|---:|---|",
    ]

    for spec in LR_PAIRS:
        pid = spec.pair_id
        r1 = s1["per_pair"][pid]
        r2 = s2["per_pair"][pid]
        r4l = s4["gse234070_per_gene"][spec.ligand]
        r5 = s5["per_pair"][pid]

        if r2["observable"]:
            or_s = (
                f"{r2['zone_neighbor_24um_or']:.2f}"
                if r2["zone_neighbor_24um_or"] is not None
                else "—"
            )
            rho_s = (
                f"{r2['block_256um_spearman_rho']:+.2f}"
                if r2["block_256um_spearman_rho"] is not None
                else "—"
            )
            dep_s = (
                f"{r2['receptor_median_depth_um']:.0f}µm"
                if r2["receptor_median_depth_um"] is not None
                else "—"
            )
            sp_txt = f"`{or_s}` / `{rho_s}` / `{dep_s}`"
        else:
            sp_txt = f"sparse (`L={r2['n_l_bins']},R={r2['n_r_bins']}`)"

        rev_txt = (
            f"`{r4l['jak1_reversal_pct']:+.0f}%`"
            if r4l["jak1_reversal_pct"] is not None
            else f"`{r4l['linear_suppression_pct']:+.0f}%` lin"
        )
        lines.append(
            f"| {spec.index} | `{pid}` | `{spec.module}` | `{r1['dominant_ws_edge']}` | `{r1['blister_ls_minus_nl_median']:+.3f}` | {sp_txt} | `{r4l['ifng_log2fc']:+.2f}` / {rev_txt} | `{r5['ls_minus_nl_median']:+.3f}` | `{r5['curated_vitiligo_trials']}` | `{r5['quadrant']}` |"
        )

    lines.extend(
        [
            "",
            "---",
            "",
            "## Arm 3 — Human Suction-Blister Olink Secreted Protein Confirmation (`GSE182301`, `n = 12` Pairs)",
            "",
            "| Gene | Olink Assay | Paired `L - NL` Med (`log2`) | `L > NL` Pairs | Wilcoxon $p$ (`L > NL`) | `VB127` Vitiligo (`n=1` Expl.) |",
            "|---|---|---:|---:|---:|---:|",
        ]
    )
    for g, row in s3["per_protein"].items():
        vb_s = (
            f"`{row['vb127_vitiligo_n1_exploratory_delta']:+.2f}`"
            if row["vb127_vitiligo_n1_exploratory_delta"] is not None
            else "—"
        )
        lines.append(
            f"| `{g}` | `{row['olink_assay']}` | `{row['median_log2_l_minus_nl']:+.3f}` | `{row['n_pos_pairs']}/{row['n_pairs']}` | `{row['wilcoxon_p_greater']:.4f}` | {vb_s} |"
        )

    lines.extend(
        [
            "",
            "---",
            "",
            "## Arm 4 — Cell-Autonomous Melanocyte Receptor & Checkpoint Perturbation (`GSE129921`, `n = 4` Donors)",
            "",
            "| Receptor / Checkpoint | `PBS` Mean (`log2`) | `IFNg` Mean (`log2`) | `IFNg - PBS` `log2FC` | Donors Dir | Paired $t$ $p$ | `DMSO` Drift |",
            "|---|---:|---:|---:|---:|---:|---:|",
        ]
    )
    for g in (
        "CD274",
        "KIT",
        "EDNRB",
        "MET",
        "FZD1",
        "LRP6",
        "ITGA6",
        "ITGB4",
        "CDH1",
        "DDR1",
        "IFNGR1",
        "IL1R1",
        "TGFBR1",
    ):
        row = s4["gse129921_per_gene"][g]
        direction = (
            f"{row['n_donors_up']}/4 up"
            if row["ifng_minus_pbs_log2fc"] >= 0
            else f"{row['n_donors_down']}/4 down"
        )
        dmso_s = (
            f"`{row['dmso_minus_pbs_log2fc']:+.3f}`"
            if row["dmso_minus_pbs_log2fc"] is not None
            else "—"
        )
        lines.append(
            f"| `{g}` | `{row['pbs_mean_log2']:.2f}` | `{row['ifng_mean_log2']:.2f}` | `{row['ifng_minus_pbs_log2fc']:+.3f}` | `{direction}` | `{row['paired_t_p']:.4f}` | {dmso_s} |"
        )

    lines.extend(
        [
            "",
            "---",
            "",
            "## Actionable Translational Summary (White-Space Circuits)",
            "",
            f"- **`JAK1`-Escape White-Space Axes (`0` curated vitiligo trials):** {', '.join(f'`{p}`' for p in s5['gate_n7']['jak1_escape_white_space']) or 'None'}",
            f"- **Melanocyte Trophic / Adhesion Deficit White-Space Axes (`0` curated vitiligo trials):** {', '.join(f'`{p}`' for p in s5['gate_n7']['trophic_adhesion_white_space']) or 'None'}",
            "- **Interpretation:** Every white-space circuit above represents a computational/multi-omics hypothesis grounded in public human skin single-cell, spatial, and perturbation data (`Apache-2.0`), requiring controlled preclinical kinetic and functional confirmation before clinical translation.",
            "",
        ]
    )
    return "\n".join(lines)


def run_spatial_lr_niche_validation(
    *,
    prereg_doc: Path = DEFAULT_PREREG_DOC,
    prereg_seal: Path = DEFAULT_PREREG_SEAL,
    gse203262_dir: Path = DEFAULT_GSE203262_DIR,
    gse298871_tar: Path = DEFAULT_GSE298871_TAR,
    gse326094_tar: Path = DEFAULT_GSE326094_TAR,
    gse182301_csv: Path = DEFAULT_GSE182301_CSV,
    gse234070_tar: Path = DEFAULT_GSE234070_TAR,
    gse129921_tpm: Path = DEFAULT_GSE129921_TPM,
    db_path: Path = DEFAULT_VITILIGO_DB,
    output_json: Path | None = DEFAULT_OUT_JSON,
    output_md: Path | None = DEFAULT_OUT_MD,
) -> dict[str, Any]:
    """Execute complete pre-registered Seal #30 spatial L-R & JAK1-escape niche audit."""
    seal = verify_prereg_seal(prereg_doc, prereg_seal)
    if not seal["verified"]:
        raise RuntimeError(f"Seal #30 verification failed: {seal}")

    arm1 = evaluate_scrna_lr_arm(gse203262_dir, gse298871_tar)
    arm2 = evaluate_visium_spatial_arm(gse326094_tar)
    arm3 = evaluate_olink_protein_arm(gse182301_csv)
    arm4 = evaluate_perturbation_arm(gse234070_tar, gse129921_tpm)
    arm5 = evaluate_clinical_trajectory_and_whitespace_arm(arm1, arm2, arm3, arm4, db_path=db_path)

    gate_map = {
        "N1": bool(arm1["gate_n1"]["pass"]),
        "N2": bool(arm1["gate_n2"]["pass"]),
        "N3": bool(arm2["gate_n3"]["pass"]),
        "N4": bool(arm3["gate_n4"]["pass"]),
        "N5": bool(arm4["gate_n5"]["pass"]),
        "N6": bool(arm4["gate_n6"]["pass"]),
        "N7": bool(arm5["gate_n7"]["pass"]),
    }
    passed = [k for k, v in gate_map.items() if v]
    failed = [k for k, v in gate_map.items() if not v]

    payload: dict[str, Any] = {
        "protocol_id": PREREG_ID,
        "seal_number": 30,
        "license": "Apache-2.0",
        "generated_at_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "seal": seal,
        "summary": {
            "gates_passed": len(passed),
            "gates_total": len(gate_map),
            "passed_gates": passed,
            "failed_gates": failed,
            "gate_results": gate_map,
            "n_lr_pairs": len(LR_PAIRS),
            "n_unique_genes": len(ALL_LR_GENES),
            "quadrant_counts": arm5["quadrant_counts"],
            "n_white_space_zero_trial_axes": arm5["gate_n7"]["n_white_space_zero_trial_axes"],
        },
        "arm1_scrna_lr": arm1,
        "arm2_visium_spatial": arm2,
        "arm3_olink_protein": arm3,
        "arm4_perturbation": arm4,
        "arm5_clinical_whitespace": arm5,
    }

    if output_json is not None:
        output_json.parent.mkdir(parents=True, exist_ok=True)
        output_json.write_text(
            json.dumps(payload, indent=2, sort_keys=False) + "\n", encoding="utf-8"
        )
    if output_md is not None:
        output_md.parent.mkdir(parents=True, exist_ok=True)
        output_md.write_text(render_markdown_report(payload), encoding="utf-8")

    return payload
