"""Empirically powered ex-vivo wet-lab validation design (``VAL-NICHE-2026-V1``).

Pure-Apache-2.0 preclinical assay-design and small-sample statistical power
engine grounded directly in three public primary human skin perturbation cohorts
plus Seals #31 and #32:

1. ``GSE234070`` — Ex vivo human skin explants (``n = 28``, ``+/- IFN-gamma`` x
   ``JAK1`` siRNA ``si3033`` vs. ``siNTC`` / ``PBS`` / ``Naive``).
2. ``GSE129921`` — Primary human melanocyte paired donor cultures (``4`` donors:
   ``IFNg`` vs. ``PBS`` + ``DMSO`` vehicle solvent control).
3. ``GSE272551`` — 3D pigmented human skin equivalents (MatTek ``MEL-300-B``,
   ``Low-GF`` vs. ``High-GF`` plates, topical PDE4i Crisaborole / PF-07038124 vs.
   ``DMSO``).
4. Seal #31 (``human-genetics-druggability-validation.json``) & Seal #32
   (``topical-potency-selectivity-validation.json``) — qualified clean
   ``JAK1``-escape leads, ``ChEMBL 37`` biochemical ``IC50`` anchors,
   ``Potts-Guy`` permeation classes, and blocked ``KIT``-collision positive
   toxicity controls (``PAZOPANIB``, ``SUNITINIB``, ``PEXIDARTINIB``).

All statistical power and minimum-detectable-effect (MDE) calculations use the
exact non-central Student ``t`` distribution (``scipy.stats.nct``) rather than
asymptotic normal approximations, which materially under-estimate required
sample sizes at small human donor counts (``N = 3..12``).

Causal ladder ceiling: strictly ``< perturbation_in_vitro`` (preclinical
laboratory assay design only; never clinical dosing or medical advice).
"""

from __future__ import annotations

import csv
import gzip
import io
import json
import math
import tarfile
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np
from scipy.special import nctdtr
from scipy.stats import t as student_t

from vitiligo.cellgemma.baselines import (
    DEFAULT_GSE272551_DIR,
    DEFAULT_HGNC_PATH,
    load_hgnc_ensembl_map,
)
from vitiligo.cellgemma.benchmark import IFN_JAK_MODULE
from vitiligo.models.follicular_score import MCSC_CORE_GENES, MEL_DIFF_GENES
from vitiligo.models.human_perturbation import (
    DEFAULT_GSE129921_TPM,
    DEFAULT_GSE234070_TAR,
    GSE234070_SAMPLES,
)

DEFAULT_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_SEAL31_JSON = Path("docs/durability/data/human-genetics-druggability-validation.json")
DEFAULT_SEAL32_JSON = Path("docs/durability/data/topical-potency-selectivity-validation.json")
DEFAULT_OUTPUT_JSON = Path("docs/durability/data/val-niche-wetlab-power.json")
DEFAULT_OUTPUT_MD = Path("docs/durability/val-niche-wetlab-protocol.md")

PROTOCOL_ID = "VAL-NICHE-2026-V1"
TROPHIC_RECEPTOR_GENES: tuple[str, ...] = ("KIT", "MET", "EDNRB", "FZD1", "CDH1")
MEL_DIFF_PANEL: tuple[str, ...] = tuple(MEL_DIFF_GENES)
MCSC_CORE_PANEL: tuple[str, ...] = tuple(MCSC_CORE_GENES)
IFN_JAK_PANEL: tuple[str, ...] = tuple(IFN_JAK_MODULE)
ESCAPE_TARGET_GENES: tuple[str, ...] = (
    "CXCR4",
    "CXCL12",
    "CCR5",
    "CCL5",
    "CSF1R",
    "CSF1",
    "MIF",
    "CD74",
    "IFNG",
    "IFNGR1",
    "IL2RG",
    "JAK1",
)
TRACKED_GENES: frozenset[str] = frozenset(
    TROPHIC_RECEPTOR_GENES
    + MEL_DIFF_PANEL
    + MCSC_CORE_PANEL
    + IFN_JAK_PANEL
    + ESCAPE_TARGET_GENES
    + ("PDE4B",)
)

# Verified GSE272551 72h column indices from GEO GSM8404496..GSM8404519
GSE272551_DMSO_LO = (0, 1, 2)
GSE272551_DMSO_HI = (12, 13, 14)
GSE272551_CRISA_LO = (4, 5, 6)
GSE272551_CRISA_HI = (16, 17, 18)
GSE272551_PF_LO = (8, 9, 10)
GSE272551_PF_HI = (20, 21, 22)

# Pre-specified clinically meaningful ex-vivo effect sizes (log2 scale)
EFFECT_50PCT_DROP_LOG2 = 1.0  # 50% reduction (2^-1.0 = 0.50)
EFFECT_35PCT_DROP_LOG2 = -math.log2(0.65)  # 35% reduction (~0.6215 log2)
EFFECT_30PCT_TOX_LOG2 = -math.log2(0.70)  # 30% melanocyte trophic/pigment loss (~0.5146 log2)
DEFAULT_DONOR_GRID: tuple[int, ...] = (3, 4, 5, 6, 8, 10, 12, 16)


@dataclass(frozen=True)
class EndpointVarianceSpec:
    """Empirical log2 variance summary for one human skin readout endpoint."""

    cohort: str
    system_label: str
    endpoint_id: str
    endpoint_label: str
    n_genes: int
    design: str  # "paired" or "two_sample"
    n_observed: int
    empirical_delta_log2: float | None
    sd_log2: float
    vehicle_drift_log2: float | None
    vehicle_sd_log2: float | None
    notes: str


def _log2_1p(val: float) -> float:
    return math.log2(1.0 + max(float(val), 0.0))


def exact_t_power(
    effect_log2: float,
    sd_log2: float,
    n_per_arm: int,
    *,
    design: str = "paired",
    alpha: float = 0.05,
    two_sided: bool = True,
) -> float:
    """Exact power for paired or two-sample equal-variance Student t test via nct."""
    if sd_log2 <= 0.0:
        return 1.0 if abs(effect_log2) > 0.0 else alpha
    if design == "paired":
        if n_per_arm < 2:
            return 0.0
        df = n_per_arm - 1
        se = sd_log2 / math.sqrt(n_per_arm)
    elif design == "two_sample":
        if n_per_arm < 2:
            return 0.0
        df = 2 * n_per_arm - 2
        se = sd_log2 * math.sqrt(2.0 / n_per_arm)
    else:
        raise ValueError(f"Unsupported design: {design!r}")

    ncp = abs(effect_log2) / se
    # For extreme signal-to-noise ratios (ncp >> t_crit), exact power is 1.0 to machine precision
    if two_sided:
        t_crit = float(student_t.ppf(1.0 - alpha / 2.0, df))
        if ncp > t_crit + 15.0 and ncp > 35.0:
            return 1.0
        hi_cdf = float(nctdtr(df, ncp, t_crit))
        lo_cdf = float(nctdtr(df, ncp, -t_crit))
        upper = (1.0 - hi_cdf) if math.isfinite(hi_cdf) else (1.0 if ncp > t_crit else 0.0)
        lower = lo_cdf if math.isfinite(lo_cdf) else 0.0
        return float(min(max(upper + lower, 0.0), 1.0))
    t_crit = float(student_t.ppf(1.0 - alpha, df))
    if ncp > t_crit + 15.0 and ncp > 35.0:
        return 1.0
    hi_cdf = float(nctdtr(df, ncp, t_crit))
    upper = (1.0 - hi_cdf) if math.isfinite(hi_cdf) else (1.0 if ncp > t_crit else 0.0)
    return float(min(max(upper, 0.0), 1.0))


def min_sample_size_for_power(
    effect_log2: float,
    sd_log2: float,
    *,
    target_power: float = 0.80,
    design: str = "paired",
    alpha: float = 0.05,
    two_sided: bool = True,
    max_n: int = 80,
) -> int | None:
    """Return smallest integer N (donors or explants/arm) reaching target_power."""
    for n in range(2, max_n + 1):
        if (
            exact_t_power(
                effect_log2,
                sd_log2,
                n,
                design=design,
                alpha=alpha,
                two_sided=two_sided,
            )
            >= target_power
        ):
            return n
    return None


def minimum_detectable_log2_effect(
    sd_log2: float,
    n_per_arm: int,
    *,
    target_power: float = 0.80,
    design: str = "paired",
    alpha: float = 0.05,
    two_sided: bool = True,
) -> float:
    """Invert exact_t_power via bisection to obtain log2 MDE at fixed N."""
    if n_per_arm < 2 or sd_log2 <= 0.0:
        return 0.0
    lo = 0.0
    hi = max(sd_log2 * 0.5, 0.1)
    while (
        exact_t_power(
            hi,
            sd_log2,
            n_per_arm,
            design=design,
            alpha=alpha,
            two_sided=two_sided,
        )
        < target_power
        and hi < 50.0
    ):
        hi *= 2.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        pw = exact_t_power(
            mid,
            sd_log2,
            n_per_arm,
            design=design,
            alpha=alpha,
            two_sided=two_sided,
        )
        if pw >= target_power:
            hi = mid
        else:
            lo = mid
    return hi


def log2_drop_to_linear_pct(delta_log2: float) -> float:
    """Convert a log2 reduction magnitude (e.g. 1.0) to linear % decrease (50.0%)."""
    return float((1.0 - math.pow(2.0, -abs(delta_log2))) * 100.0)


def _pooled_sd(a: list[float], b: list[float]) -> float:
    if len(a) < 2 or len(b) < 2:
        vals = a + b
        return float(np.std(vals, ddof=1)) if len(vals) >= 2 else 0.0
    va = float(np.var(a, ddof=1))
    vb = float(np.var(b, ddof=1))
    df = (len(a) - 1) + (len(b) - 1)
    return math.sqrt(((len(a) - 1) * va + (len(b) - 1) * vb) / df)


def load_gse234070_full_panel(
    tar_path: Path = DEFAULT_GSE234070_TAR,
    genes: frozenset[str] = TRACKED_GENES,
) -> dict[str, dict[str, float]]:
    """Load gene-level summed RSEM TPMs for tracked genes across GSE234070."""
    by_gsm: dict[str, dict[str, float]] = {}
    with tarfile.open(tar_path, "r") as tf:
        for member in tf.getmembers():
            if not member.name.endswith(".gz"):
                continue
            gsm = Path(member.name).name.split("_")[0]
            if gsm not in GSE234070_SAMPLES:
                continue
            extracted = tf.extractfile(member)
            if extracted is None:
                continue
            raw = gzip.decompress(extracted.read()).decode("utf-8", errors="replace")
            reader = csv.reader(io.StringIO(raw), delimiter="\t")
            header = next(reader, None)
            if not header:
                continue
            gene_col = header.index("gene_id") if "gene_id" in header else 1
            tpm_col = header.index("TPM") if "TPM" in header else 5
            acc: dict[str, float] = {}
            for row in reader:
                if len(row) <= max(gene_col, tpm_col):
                    continue
                g = row[gene_col].strip()
                if g in genes:
                    acc[g] = acc.get(g, 0.0) + float(row[tpm_col])
            by_gsm[gsm] = acc
    return by_gsm


def load_gse129921_full_panel(
    csv_gz_path: Path = DEFAULT_GSE129921_TPM,
    genes: frozenset[str] = TRACKED_GENES,
) -> dict[str, dict[str, float]]:
    """Load sample-level TPMs for tracked genes from GSE129921 melanocyte table."""
    by_sample: dict[str, dict[str, float]] = {}
    with gzip.open(csv_gz_path, "rt", encoding="utf-8") as fh:
        reader = csv.reader(fh)
        header = [c.strip().strip('"') for c in next(reader)]
        sample_cols = header[1:]
        for sc in sample_cols:
            by_sample[sc] = {}
        for row in reader:
            if not row:
                continue
            g = row[0].strip().strip('"')
            if g not in genes:
                continue
            for sc, val in zip(sample_cols, row[1:], strict=False):
                by_sample[sc][g] = float(val)
    return by_sample


def load_gse272551_full_panel(
    gse272551_dir: Path = DEFAULT_GSE272551_DIR,
    hgnc_path: Path = DEFAULT_HGNC_PATH,
    genes: frozenset[str] = TRACKED_GENES,
) -> dict[str, np.ndarray]:
    """Load normalized 3D skin counts mapped to HGNC symbols for tracked genes."""
    matrix_path = gse272551_dir / "GSE272551_Normalized_count_matrix_all_samples.csv.gz"
    ens_to_sym = load_hgnc_ensembl_map(hgnc_path)
    sym_to_row: dict[str, np.ndarray] = {}
    with gzip.open(matrix_path, "rt", encoding="utf-8") as fh:
        reader = csv.reader(fh)
        next(reader)
        for row in reader:
            if not row:
                continue
            ens = row[0].split(".")[0].strip()
            sym = ens_to_sym.get(ens)
            if sym not in genes:
                continue
            arr = np.asarray([float(x) for x in row[1:]], dtype=np.float64)
            if sym not in sym_to_row or float(arr.mean()) > float(sym_to_row[sym].mean()):
                sym_to_row[sym] = arr
    return sym_to_row


def _panel_score(tpm_map: dict[str, float], panel: tuple[str, ...]) -> float:
    return float(np.mean([_log2_1p(tpm_map.get(g, 0.0)) for g in panel]))


def compute_empirical_assay_variances(
    *,
    gse234070_by_gsm: dict[str, dict[str, float]],
    gse129921_by_sample: dict[str, dict[str, float]],
    gse272551_by_gene: dict[str, np.ndarray],
) -> list[EndpointVarianceSpec]:
    """Extract empirical endpoint variance specs across all 3 human skin systems."""
    specs: list[EndpointVarianceSpec] = []

    # 1. GSE234070: Ex vivo human skin explants (siNTC_Stim vs si3033_Stim & Unstim)
    arm_gsms: dict[str, list[str]] = {}
    for gsm, (arm, _trt, _rep) in GSE234070_SAMPLES.items():
        if gsm in gse234070_by_gsm:
            arm_gsms.setdefault(arm, []).append(gsm)

    def _explant_arm_vals(arm: str, panel: tuple[str, ...]) -> list[float]:
        return [_panel_score(gse234070_by_gsm[g], panel) for g in sorted(arm_gsms.get(arm, []))]

    explant_endpoints: list[tuple[str, str, tuple[str, ...], str]] = [
        (
            "explant_ifn_jak_16g",
            "Explant IFN/JAK 16-gene PD module",
            IFN_JAK_PANEL,
            "Primary pharmacodynamic endpoint (16-gene composite cuts SD ~2.8x vs single-gene CXCL9).",
        ),
        (
            "explant_cxcl9_single",
            "Explant single-gene CXCL9",
            ("CXCL9",),
            "High-variance single chemokine readout illustrating why composite PD panels reduce donor N.",
        ),
        (
            "explant_cxcl10_single",
            "Explant single-gene CXCL10",
            ("CXCL10",),
            "Secondary single chemokine qPCR readout under IFN-gamma stimulation.",
        ),
        (
            "explant_trophic_5g",
            "Explant melanocyte trophic 5-receptor panel (KIT/MET/EDNRB/FZD1/CDH1)",
            TROPHIC_RECEPTOR_GENES,
            "Preservation endpoint guarding melanocyte trophic receptors during escape-axis inhibition.",
        ),
        (
            "explant_mel_diff_5g",
            "Explant melanocyte differentiation 5-gene panel (TYR/DCT/PMEL/MLANA/MITF)",
            MEL_DIFF_PANEL,
            "Pigment lineage stability readout in full-thickness ex vivo human skin.",
        ),
    ]
    for eid, label, panel, note in explant_endpoints:
        stim_ntc = _explant_arm_vals("siNTC_Stimulated", panel)
        stim_jak1 = _explant_arm_vals("si3033_Stimulated", panel)
        unstim_ntc = _explant_arm_vals("siNTC_Unstimulated", panel)
        unstim_pbs = _explant_arm_vals("PBS_Unstimulated", panel)
        sd_stim = _pooled_sd(stim_ntc, stim_jak1)
        delta_jak1 = (
            float(np.mean(stim_jak1) - np.mean(stim_ntc)) if stim_ntc and stim_jak1 else None
        )
        veh_drift = (
            float(np.mean(unstim_ntc) - np.mean(unstim_pbs)) if unstim_ntc and unstim_pbs else None
        )
        veh_sd = _pooled_sd(unstim_ntc, unstim_pbs) if unstim_ntc and unstim_pbs else None
        specs.append(
            EndpointVarianceSpec(
                cohort="GSE234070",
                system_label="Ex vivo human skin explants (IFN-gamma +/- JAK1 siRNA)",
                endpoint_id=eid,
                endpoint_label=label,
                n_genes=len(panel),
                design="two_sample",
                n_observed=min(len(stim_ntc), len(stim_jak1)),
                empirical_delta_log2=round(delta_jak1, 4) if delta_jak1 is not None else None,
                sd_log2=round(sd_stim, 4),
                vehicle_drift_log2=round(veh_drift, 4) if veh_drift is not None else None,
                vehicle_sd_log2=round(veh_sd, 4) if veh_sd is not None else None,
                notes=note,
            )
        )

    # 2. GSE129921: Primary human melanocytes (4 paired donors: IFNg vs PBS + DMSO control)
    donors_ifn = sorted(
        {
            s.rsplit("_", 1)[0]
            for s in gse129921_by_sample
            if s.endswith("_IFNg") and f"{s.rsplit('_', 1)[0]}_PBS" in gse129921_by_sample
        }
    )
    donors_dmso = sorted(
        {
            s.rsplit("_", 1)[0]
            for s in gse129921_by_sample
            if s.endswith("_DMSO") and f"{s.rsplit('_', 1)[0]}_PBS" in gse129921_by_sample
        }
    )
    mel_endpoints: list[tuple[str, str, tuple[str, ...], str]] = [
        (
            "mel_trophic_5g",
            "Primary melanocyte trophic 5-receptor panel (KIT/MET/EDNRB/FZD1/CDH1)",
            TROPHIC_RECEPTOR_GENES,
            "Primary Stage-1 paired-donor safety counter-screen; cuts SD 2.6x vs single-gene KIT.",
        ),
        (
            "mel_diff_5g",
            "Primary melanocyte pigment 5-gene panel (TYR/DCT/PMEL/MLANA/MITF)",
            MEL_DIFF_PANEL,
            "Primary Stage-1 melanin/differentiation preservation counter-screen.",
        ),
        (
            "mel_kit_single",
            "Primary melanocyte single-gene KIT",
            ("KIT",),
            "Mechanistic positive-control anchor for pazopanib/imatinib KIT depigmentation toxicity.",
        ),
        (
            "mel_ifn_jak_16g",
            "Primary melanocyte IFN/JAK 16-gene response",
            IFN_JAK_PANEL,
            "Cell-autonomous melanocyte IFN-gamma pathway activation positive control.",
        ),
    ]
    for eid, label, panel, note in mel_endpoints:
        diffs_ifn = [
            _panel_score(gse129921_by_sample[f"{d}_IFNg"], panel)
            - _panel_score(gse129921_by_sample[f"{d}_PBS"], panel)
            for d in donors_ifn
        ]
        diffs_dmso = [
            _panel_score(gse129921_by_sample[f"{d}_DMSO"], panel)
            - _panel_score(gse129921_by_sample[f"{d}_PBS"], panel)
            for d in donors_dmso
        ]
        sd_ifn = float(np.std(diffs_ifn, ddof=1)) if len(diffs_ifn) >= 2 else 0.0
        sd_dmso = float(np.std(diffs_dmso, ddof=1)) if len(diffs_dmso) >= 2 else None
        specs.append(
            EndpointVarianceSpec(
                cohort="GSE129921",
                system_label="Primary human melanocytes (paired donors, IFN-gamma vs PBS + DMSO)",
                endpoint_id=eid,
                endpoint_label=label,
                n_genes=len(panel),
                design="paired",
                n_observed=len(diffs_ifn),
                empirical_delta_log2=round(float(np.mean(diffs_ifn)), 4) if diffs_ifn else None,
                sd_log2=round(sd_ifn, 4),
                vehicle_drift_log2=round(float(np.mean(diffs_dmso)), 4) if diffs_dmso else None,
                vehicle_sd_log2=round(sd_dmso, 4) if sd_dmso is not None else None,
                notes=note,
            )
        )

    # 3. GSE272551: 3D pigmented human skin equivalents (MEL-300-B, plate-blocked vs unblocked)
    def _skin3d_col_score(col_idx: int, panel: tuple[str, ...]) -> float:
        vals = [
            _log2_1p(float(gse272551_by_gene[g][col_idx]))
            for g in panel
            if g in gse272551_by_gene and col_idx < gse272551_by_gene[g].size
        ]
        return float(np.mean(vals)) if vals else 0.0

    skin3d_endpoints: list[tuple[str, str, tuple[str, ...], str]] = [
        (
            "skin3d_mel_diff_5g",
            "3D pigmented skin (MEL-300-B) MEL_DIFF 5-gene panel",
            MEL_DIFF_PANEL,
            "Plate-blocked topical vehicle & pigment safety readout in 3D human pigmented epidermis.",
        ),
        (
            "skin3d_trophic_5g",
            "3D pigmented skin (MEL-300-B) trophic 5-receptor panel",
            TROPHIC_RECEPTOR_GENES,
            "3D epidermal melanocyte trophic stability under topical small-molecule exposure.",
        ),
        (
            "skin3d_ifn_jak_16g",
            "3D pigmented skin (MEL-300-B) IFN/JAK 16-gene baseline",
            IFN_JAK_PANEL,
            "Unstimulated topical barrier/immune drift check across Low-GF & High-GF plates.",
        ),
    ]
    for eid, label, panel, note in skin3d_endpoints:
        dmso_lo = [_skin3d_col_score(i, panel) for i in GSE272551_DMSO_LO]
        dmso_hi = [_skin3d_col_score(i, panel) for i in GSE272551_DMSO_HI]
        crisa_lo = [_skin3d_col_score(i, panel) for i in GSE272551_CRISA_LO]
        crisa_hi = [_skin3d_col_score(i, panel) for i in GSE272551_CRISA_HI]
        # Plate-centered (within-plate) residuals vs unblocked pooled SD
        within_sd = math.sqrt(
            (
                np.var(dmso_lo, ddof=1)
                + np.var(dmso_hi, ddof=1)
                + np.var(crisa_lo, ddof=1)
                + np.var(crisa_hi, ddof=1)
            )
            / 4.0
        )
        unblocked_sd = _pooled_sd(dmso_lo + dmso_hi, crisa_lo + crisa_hi)
        delta_crisa = float(np.mean(crisa_lo + crisa_hi) - np.mean(dmso_lo + dmso_hi))
        plate_shift = float(np.mean(dmso_hi) - np.mean(dmso_lo))
        specs.append(
            EndpointVarianceSpec(
                cohort="GSE272551",
                system_label="3D pigmented human skin (MEL-300-B, plate-blocked topical)",
                endpoint_id=eid,
                endpoint_label=label,
                n_genes=len(panel),
                design="two_sample",
                n_observed=len(dmso_lo) + len(dmso_hi),
                empirical_delta_log2=round(delta_crisa, 4),
                sd_log2=round(within_sd, 4),
                vehicle_drift_log2=round(plate_shift, 4),
                vehicle_sd_log2=round(unblocked_sd, 4),
                notes=(
                    f"{note} Within-plate SD={within_sd:.3f} vs unblocked cross-plate "
                    f"SD={unblocked_sd:.3f} (plate shift={plate_shift:+.3f} log2)."
                ),
            )
        )

    return specs


def build_power_table(
    spec: EndpointVarianceSpec,
    *,
    donor_grid: tuple[int, ...] = DEFAULT_DONOR_GRID,
) -> dict[str, Any]:
    """Compute exact nct power curves and minimum donor counts for one endpoint."""
    # Evaluate both the observed design and (for explants) matched split-skin paired design
    # assuming conservative within-donor correlation r = 0.50 -> sd_diff = sd * sqrt(2*(1-r)) = sd.
    paired_sd = spec.sd_log2
    curves: dict[str, list[dict[str, Any]]] = {}
    for eff_name, eff_log2 in (
        ("drop_50pct_log2_1_00", EFFECT_50PCT_DROP_LOG2),
        ("drop_35pct_log2_0_62", EFFECT_35PCT_DROP_LOG2),
        ("tox_30pct_log2_0_51", EFFECT_30PCT_TOX_LOG2),
    ):
        pts: list[dict[str, Any]] = []
        for n in donor_grid:
            pw_05 = exact_t_power(eff_log2, spec.sd_log2, n, design=spec.design, alpha=0.05)
            pw_01 = exact_t_power(eff_log2, spec.sd_log2, n, design=spec.design, alpha=0.01)
            pw_paired_05 = exact_t_power(eff_log2, paired_sd, n, design="paired", alpha=0.05)
            pw_paired_01 = exact_t_power(eff_log2, paired_sd, n, design="paired", alpha=0.01)
            pts.append(
                {
                    "n": n,
                    "power_alpha_05": round(pw_05, 4),
                    "power_alpha_01_bonf5": round(pw_01, 4),
                    "power_paired_alpha_05": round(pw_paired_05, 4),
                    "power_paired_alpha_01_bonf5": round(pw_paired_01, 4),
                }
            )
        curves[eff_name] = pts

    mde_n6_05 = minimum_detectable_log2_effect(
        spec.sd_log2, 6, target_power=0.80, design=spec.design, alpha=0.05
    )
    mde_n6_paired_05 = minimum_detectable_log2_effect(
        paired_sd, 6, target_power=0.80, design="paired", alpha=0.05
    )
    mde_n8_05 = minimum_detectable_log2_effect(
        spec.sd_log2, 8, target_power=0.80, design=spec.design, alpha=0.05
    )

    return {
        "cohort": spec.cohort,
        "system_label": spec.system_label,
        "endpoint_id": spec.endpoint_id,
        "endpoint_label": spec.endpoint_label,
        "n_genes": spec.n_genes,
        "observed_design": spec.design,
        "n_observed": spec.n_observed,
        "empirical_delta_log2": spec.empirical_delta_log2,
        "sd_log2": spec.sd_log2,
        "vehicle_drift_log2": spec.vehicle_drift_log2,
        "vehicle_sd_log2": spec.vehicle_sd_log2,
        "notes": spec.notes,
        "min_n_80pct_power": {
            "drop_50pct_alpha_05": min_sample_size_for_power(
                EFFECT_50PCT_DROP_LOG2,
                spec.sd_log2,
                target_power=0.80,
                design=spec.design,
                alpha=0.05,
            ),
            "drop_50pct_alpha_01": min_sample_size_for_power(
                EFFECT_50PCT_DROP_LOG2,
                spec.sd_log2,
                target_power=0.80,
                design=spec.design,
                alpha=0.01,
            ),
            "drop_35pct_alpha_05": min_sample_size_for_power(
                EFFECT_35PCT_DROP_LOG2,
                spec.sd_log2,
                target_power=0.80,
                design=spec.design,
                alpha=0.05,
            ),
            "tox_30pct_alpha_05": min_sample_size_for_power(
                EFFECT_30PCT_TOX_LOG2,
                spec.sd_log2,
                target_power=0.80,
                design=spec.design,
                alpha=0.05,
            ),
            "tox_30pct_alpha_01": min_sample_size_for_power(
                EFFECT_30PCT_TOX_LOG2,
                spec.sd_log2,
                target_power=0.80,
                design=spec.design,
                alpha=0.01,
            ),
            "drop_50pct_paired_alpha_05": min_sample_size_for_power(
                EFFECT_50PCT_DROP_LOG2, paired_sd, target_power=0.80, design="paired", alpha=0.05
            ),
            "drop_50pct_paired_alpha_01": min_sample_size_for_power(
                EFFECT_50PCT_DROP_LOG2, paired_sd, target_power=0.80, design="paired", alpha=0.01
            ),
            "tox_30pct_paired_alpha_01": min_sample_size_for_power(
                EFFECT_30PCT_TOX_LOG2, paired_sd, target_power=0.80, design="paired", alpha=0.01
            ),
        },
        "mde_80pct_power": {
            "n6_alpha_05_log2": round(mde_n6_05, 4),
            "n6_alpha_05_linear_pct": round(log2_drop_to_linear_pct(mde_n6_05), 1),
            "n6_paired_alpha_05_log2": round(mde_n6_paired_05, 4),
            "n6_paired_alpha_05_linear_pct": round(log2_drop_to_linear_pct(mde_n6_paired_05), 1),
            "n8_alpha_05_log2": round(mde_n8_05, 4),
            "n8_alpha_05_linear_pct": round(log2_drop_to_linear_pct(mde_n8_05), 1),
        },
        "power_curves": curves,
    }


def build_assay_reagent_ladder(
    seal31: dict[str, Any],
    seal32: dict[str, Any],
) -> list[dict[str, Any]]:
    """Construct the Seal #31 + #32 anchored wet-lab reagent & control ladder."""
    ctgov_by_drug: dict[str, dict[str, Any]] = {}
    arm4 = seal31.get("arm4_ctgov_human_safety", {})
    for bucket in (
        "escape_candidate_audits",
        "kit_collision_polypharmacology_audits",
        "locked_wrong_direction_controls",
    ):
        for row in arm4.get(bucket, []):
            name = str(row.get("drug_name") or row.get("drug") or "").upper()
            if name:
                ctgov_by_drug[name] = row

    gene_eng = seal32.get("arm4_human_skin_target_engagement", {}).get("per_gene", {})
    selected_roles: dict[str, tuple[str, str, str]] = {
        "MAVORIXAFOR": (
            "TEST_LEAD_TIER_A_PASSIVE_TOPICAL",
            "Stage 1 -> 2 -> 3",
            "Sole Tier-A passive-topical nanomolar clean FDA-approved escape lead (`CXCR4`).",
        ),
        "MARAVIROC": (
            "TEST_LEAD_TIER_B_ENHANCED_TOPICAL",
            "Stage 1 -> 2 -> 3",
            "FDA-approved `CCR5` antagonist (`1.29 nM`); requires enhanced topical vehicle (`514 Da`).",
        ),
        "AXATILIMAB": (
            "TEST_LEAD_TIER_C_SELECTIVE_BIOLOGIC",
            "Stage 1 -> 3",
            "FDA-approved selective anti-`CSF1R` mAb sparing `KIT` (`0/279` CT.gov pigment AEs).",
        ),
        "EMAPALUMAB": (
            "TEST_LEAD_TIER_C_SELECTIVE_BIOLOGIC",
            "Stage 1 -> 3",
            "FDA-approved anti-`IFNG` neutralizing mAb (`0/202` CT.gov pigment AEs); upstream benchmark.",
        ),
        "BASILIXIMAB": (
            "TEST_LEAD_TIER_C_SELECTIVE_BIOLOGIC",
            "Stage 1 -> 3",
            "FDA-approved anti-`IL2RA/IL2RG` mAb (`0/2,346` CT.gov pigment AEs).",
        ),
        "IGURATIMOD": (
            "DOWNGRADED_WATCH_SECONDARY",
            "Stage 1 toxicity check only",
            "Downgraded in Seal #32: weak `MIF` potency (`6.76 uM`) + `72.4%` melanocyte `MIF` watch.",
        ),
        "PAZOPANIB": (
            "POSITIVE_CONTROL_KIT_DEPIGMENTATION",
            "Stage 1 & 2 positive toxicity control",
            "Clinical `KIT`-collision positive control (`76/1,525` CT.gov pigment AEs; `KIT pChEMBL 8.74`).",
        ),
        "LINIFANIB": (
            "BLOCKED_HIDDEN_KIT_COLLISION",
            "Optional Stage 1 validation of Seal #32 catch",
            "Hidden `KIT` collision (`pChEMBL 8.77`) missed by Open Targets MoA, caught by ChEMBL 37.",
        ),
        "EDICOTINIB": (
            "BLOCKED_HIDDEN_KIT_COLLISION",
            "Blocked (do not advance)",
            "Hidden `KIT` collision (`pChEMBL 7.70`) missed by Open Targets MoA, caught by ChEMBL 37.",
        ),
    }

    ladder: list[dict[str, Any]] = []
    seen: set[str] = set()
    for lead in seal32.get("per_lead", []):
        name = str(lead.get("drug_name") or lead.get("drug") or "").upper()
        if name not in selected_roles or name in seen:
            continue
        seen.add(name)
        role, stages, rationale = selected_roles[name]
        target = str(lead.get("target", ""))
        drug_type = str(lead.get("drug_type") or "Small molecule")
        modality = "small_molecule" if drug_type.lower() == "small molecule" else drug_type.lower()
        desc = lead.get("descriptors") or {}
        pot = lead.get("chembl_potency_selectivity") or {}
        ic50_nm = pot.get("on_target_median_ic50_nm")
        if modality == "small_molecule" and isinstance(ic50_nm, (int, float)) and ic50_nm > 0:
            c1 = round(float(ic50_nm), 2)
            c10 = round(float(ic50_nm) * 10.0, 2)
            c100 = round(float(ic50_nm) * 100.0, 2)
            dose_ladder = f"{c1} nM (1x), {c10} nM (10x), {c100} nM (100x)"
            conc_10x_nm: float | None = c10
        else:
            dose_ladder = "1 ug/mL, 10 ug/mL, 50 ug/mL (isotype IgG matched)"
            conc_10x_nm = None

        kit_cs = (pot.get("counter_screen") or {}).get("KIT") or {}
        ct = ctgov_by_drug.get(name, {})
        ginfo = gene_eng.get(target, {})
        mel_lin = (ginfo.get("gse298871_by_lineage") or {}).get("Melanocyte") or {}
        ladder.append(
            {
                "drug": name,
                "target": target,
                "role": role,
                "stages": stages,
                "clinical_stage": lead.get("max_clinical_stage"),
                "modality": modality,
                "mw_da": desc.get("mw"),
                "potts_guy_log10_kp": desc.get("potts_guy_log10_kp_cm_h"),
                "permeation_class": lead.get("permeation_class"),
                "chembl_median_pchembl": pot.get("on_target_median_pchembl"),
                "chembl_median_ic50_nm": ic50_nm,
                "recommended_10x_ic50_nm": conc_10x_nm,
                "dose_ladder": dose_ladder,
                "kit_max_pchembl": kit_cs.get("max_pchembl"),
                "hidden_kit_caught": bool(lead.get("newly_caught_hidden_biochem_kit")),
                "ctgov_active_n": ct.get("active_exposures", 0),
                "ctgov_pigment_aes": ct.get("active_pigment_vitiligo_events", 0),
                "melanocyte_pct_expr": mel_lin.get("pct_positive"),
                "jak1_kd_retained_pct": ginfo.get("gse234070_jak1_kd_retained_pct"),
                "assay_tier": lead.get("assay_tier"),
                "rationale": rationale,
            }
        )

    # Append locked topical benchmark control (RUXOLITINIB) from Seal #32 references
    rux = next(
        (
            r
            for r in seal32.get("arm1_topical_permeation", {}).get("dermatology_references", [])
            if str(r.get("name", "")).upper() == "RUXOLITINIB"
        ),
        None,
    )
    ladder.append(
        {
            "drug": "RUXOLITINIB",
            "target": "JAK1/JAK2",
            "role": "BENCHMARK_APPROVED_TOPICAL_VITILIGO",
            "stages": "Stage 2 & 3 positive efficacy benchmark + add-on backbone",
            "clinical_stage": "APPROVAL (FDA vitiligo 1.5% cream)",
            "modality": "small_molecule",
            "mw_da": rux.get("mw") if rux else 306.4,
            "potts_guy_log10_kp": rux.get("potts_guy_log10_kp") if rux else -2.13,
            "permeation_class": rux.get("permeation_class") if rux else "PASSIVE_TOPICAL_WINDOW",
            "chembl_median_pchembl": None,
            "chembl_median_ic50_nm": 3.3,
            "recommended_10x_ic50_nm": 33.0,
            "dose_ladder": "30 nM (sub-maximal add-on), 300 nM (full JAK1 blockade), 1.5% cream ref",
            "kit_max_pchembl": None,
            "hidden_kit_caught": False,
            "ctgov_active_n": None,
            "ctgov_pigment_aes": 0,
            "melanocyte_pct_expr": None,
            "jak1_kd_retained_pct": None,
            "assay_tier": "BENCHMARK_VITILIGO_TOPICAL",
            "rationale": "FDA-approved topical vitiligo anchor (`log10 Kp = -2.13`); enables sub-maximal JAK1-escape synergy testing in Stage 3.",
        }
    )

    role_order = {
        "TEST_LEAD_TIER_A_PASSIVE_TOPICAL": 1,
        "TEST_LEAD_TIER_B_ENHANCED_TOPICAL": 2,
        "TEST_LEAD_TIER_C_SELECTIVE_BIOLOGIC": 3,
        "BENCHMARK_APPROVED_TOPICAL_VITILIGO": 4,
        "DOWNGRADED_WATCH_SECONDARY": 5,
        "POSITIVE_CONTROL_KIT_DEPIGMENTATION": 6,
        "BLOCKED_HIDDEN_KIT_COLLISION": 7,
    }
    ladder.sort(key=lambda r: (role_order.get(str(r["role"]), 99), str(r["drug"])))
    return ladder


def build_val_niche_wetlab_package(
    *,
    root: Path = DEFAULT_ROOT,
    gse234070_by_gsm: dict[str, dict[str, float]] | None = None,
    gse129921_by_sample: dict[str, dict[str, float]] | None = None,
    gse272551_by_gene: dict[str, np.ndarray] | None = None,
    seal31: dict[str, Any] | None = None,
    seal32: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Build complete empirically powered VAL-NICHE-2026-V1 wet-lab JSON package."""
    s31 = (
        seal31
        if seal31 is not None
        else json.loads((root / DEFAULT_SEAL31_JSON).read_text(encoding="utf-8"))
    )
    s32 = (
        seal32
        if seal32 is not None
        else json.loads((root / DEFAULT_SEAL32_JSON).read_text(encoding="utf-8"))
    )
    g234 = (
        gse234070_by_gsm
        if gse234070_by_gsm is not None
        else load_gse234070_full_panel(root / DEFAULT_GSE234070_TAR)
    )
    g129 = (
        gse129921_by_sample
        if gse129921_by_sample is not None
        else load_gse129921_full_panel(root / DEFAULT_GSE129921_TPM)
    )
    g272 = (
        gse272551_by_gene
        if gse272551_by_gene is not None
        else load_gse272551_full_panel(root / DEFAULT_GSE272551_DIR, root / DEFAULT_HGNC_PATH)
    )

    specs = compute_empirical_assay_variances(
        gse234070_by_gsm=g234,
        gse129921_by_sample=g129,
        gse272551_by_gene=g272,
    )
    endpoints = [build_power_table(sp) for sp in specs]
    by_id = {e["endpoint_id"]: e for e in endpoints}
    reagents = build_assay_reagent_ladder(s31, s32)

    mel_trophic = by_id["mel_trophic_5g"]
    mel_diff = by_id["mel_diff_5g"]
    explant_ifn = by_id["explant_ifn_jak_16g"]
    explant_cxcl9 = by_id["explant_cxcl9_single"]
    explant_trophic = by_id["explant_trophic_5g"]
    skin3d_mel = by_id["skin3d_mel_diff_5g"]

    stages = [
        {
            "stage_id": "STAGE_1_MELANOCYTE_SAFETY",
            "title": "Stage 1 — Primary Human Melanocyte Paired-Donor KIT/Trophic Safety Counter-Screen",
            "anchor_cohort": "GSE129921",
            "recommended_donors": 6,
            "design": "Paired human donor primary melanocytes (+/- IFN-gamma; 3-point ChEMBL IC50 ladder)",
            "primary_endpoint": "TROPHIC_5g (KIT/MET/EDNRB/FZD1/CDH1) & MEL_DIFF_5g (TYR/DCT/PMEL/MLANA/MITF)",
            "empirical_sd_log2": mel_trophic["sd_log2"],
            "power_at_recommended_n_30pct_tox_alpha01": exact_t_power(
                EFFECT_30PCT_TOX_LOG2, mel_trophic["sd_log2"], 6, design="paired", alpha=0.01
            ),
            "mde_linear_pct_at_n6_alpha05": mel_trophic["mde_80pct_power"][
                "n6_paired_alpha_05_linear_pct"
            ],
            "controls": [
                "Vehicle neutral: 0.1% DMSO / isotype IgG (empirical GSE129921 drift +0.21 +/- 0.10 log2)",
                "Positive KIT toxicity control: Pazopanib (100 nM / 1 uM; 76/1,525 CT.gov pigment AEs)",
                "Cytokine injury control: Recombinant human IFN-gamma (10 ng/mL; empirical TROPHIC_5g delta -1.03 log2)",
            ],
            "go_nogo_gate": (
                "PASS if at 10x ChEMBL median IC50: (a) TROPHIC_5g & MEL_DIFF_5g decline < 30% "
                "(delta > -0.515 log2) vs DMSO, (b) cell viability >= 85% (CellTiter-Glo), and "
                "(c) positive control Pazopanib suppresses KIT/MEL_DIFF >= 30%."
            ),
        },
        {
            "stage_id": "STAGE_2_3D_SKIN_TOPICAL_PERMEATION",
            "title": "Stage 2 — 3D Pigmented Human Epidermis (MEL-300-B) Topical Permeation & Barrier Rescue",
            "anchor_cohort": "GSE272551",
            "recommended_donors": 6,
            "design": "Plate-blocked topical application (3 inserts/plate x 2 donor lots = 6/arm) under basal + IFN-gamma",
            "primary_endpoint": "MEL_DIFF_5g, TROPHIC_5g, epidermal Fontana-Masson melanin, & Franz/tissue drug concentration",
            "empirical_sd_log2": skin3d_mel["sd_log2"],
            "power_at_recommended_n_30pct_tox_alpha05": exact_t_power(
                EFFECT_30PCT_TOX_LOG2, skin3d_mel["sd_log2"], 6, design="two_sample", alpha=0.05
            ),
            "mde_linear_pct_at_n6_alpha05": skin3d_mel["mde_80pct_power"]["n6_alpha_05_linear_pct"],
            "controls": [
                "Topical positive efficacy benchmark: Ruxolitinib 1.5% cream / 300 nM (Potts-Guy log10 Kp -2.13)",
                "Vehicle control: matched topical cream/hydrogel vehicle (plate-blocked within each lot)",
                "Topical safety negative comparator: Pazopanib topical control",
            ],
            "go_nogo_gate": (
                "PASS for topical small molecules (MAVORIXAFOR passive vehicle; MARAVIROC enhanced vehicle) "
                "if epidermal tissue free concentration >= 10x ChEMBL IC50 at 24h without barrier/melanin loss "
                "(MEL_DIFF_5g within 20% of vehicle)."
            ),
        },
        {
            "stage_id": "STAGE_3_EXPLANT_JAK1_ESCAPE_ADDON",
            "title": "Stage 3 — Ex Vivo Human Skin Explants: JAK1-Escape Add-On & Receptor Preservation",
            "anchor_cohort": "GSE234070",
            "recommended_donors": 8,
            "design": "Donor-matched split-skin explants (IFN-gamma + sub-maximal ruxolitinib +/- escape lead)",
            "primary_endpoint": "IFN_JAK_16g composite PD suppression & TROPHIC_5g melanocyte receptor restoration",
            "empirical_sd_log2": explant_ifn["sd_log2"],
            "power_at_recommended_n_50pct_drop_paired_alpha01": exact_t_power(
                EFFECT_50PCT_DROP_LOG2, explant_ifn["sd_log2"], 8, design="paired", alpha=0.01
            ),
            "power_at_recommended_n_50pct_drop_unpaired_alpha05": exact_t_power(
                EFFECT_50PCT_DROP_LOG2, explant_ifn["sd_log2"], 8, design="two_sample", alpha=0.05
            ),
            "mde_linear_pct_at_n8_alpha05": explant_ifn["mde_80pct_power"][
                "n8_alpha_05_linear_pct"
            ],
            "controls": [
                "Unstimulated matched explant baseline (vehicle control)",
                "IFN-gamma + sub-maximal ruxolitinib (30 nM) monotherapy comparator (models incomplete JAK1 blockade)",
                "IFN-gamma + high-dose ruxolitinib (300 nM) or Emapalumab (10 ug/mL) maximal suppression control",
            ],
            "go_nogo_gate": (
                "PASS (promotes lead from < perturbation_in_vitro to ex-vivo human validated) if add-on "
                "reduces residual IFN_JAK_16g >= 35% (delta <= -0.62 log2, p < 0.01) beyond sub-maximal "
                "ruxolitinib OR restores TROPHIC_5g >= +0.50 log2 while preserving epidermal CDH1/KIT."
            ),
        },
    ]

    # Round float powers inside stages
    for st in stages:
        for k, v in list(st.items()):
            if isinstance(v, float) and k.startswith("power_"):
                st[k] = round(v, 4)

    summary = {
        "protocol_id": PROTOCOL_ID,
        "causal_ladder_ceiling": "< perturbation_in_vitro",
        "license": "Apache-2.0",
        "n_calibration_cohorts": 3,
        "n_endpoints_calibrated": len(endpoints),
        "n_qualified_leads": sum(1 for r in reagents if str(r["role"]).startswith("TEST_LEAD_")),
        "n_controls_and_watches": sum(
            1 for r in reagents if not str(r["role"]).startswith("TEST_LEAD_")
        ),
        "explant_ifn_jak_sd_log2": explant_ifn["sd_log2"],
        "explant_cxcl9_sd_log2": explant_cxcl9["sd_log2"],
        "explant_composite_sd_reduction_ratio": round(
            explant_cxcl9["sd_log2"] / explant_ifn["sd_log2"], 2
        )
        if explant_ifn["sd_log2"] > 0
        else None,
        "explant_n_50pct_ifn_jak_paired_alpha01": explant_ifn["min_n_80pct_power"][
            "drop_50pct_paired_alpha_01"
        ],
        "explant_n_50pct_cxcl9_unpaired_alpha05": explant_cxcl9["min_n_80pct_power"][
            "drop_50pct_alpha_05"
        ],
        "melanocyte_trophic5_sd_log2": mel_trophic["sd_log2"],
        "melanocyte_n_30pct_tox_paired_alpha01": mel_trophic["min_n_80pct_power"][
            "tox_30pct_paired_alpha_01"
        ],
        "melanocyte_mel_diff_sd_log2": mel_diff["sd_log2"],
        "explant_trophic5_sd_log2": explant_trophic["sd_log2"],
        "skin3d_within_plate_sd_log2": skin3d_mel["sd_log2"],
        "skin3d_unblocked_sd_log2": skin3d_mel["vehicle_sd_log2"],
        "recommended_donors": {
            "stage1_melanocyte_safety": 6,
            "stage2_3d_skin_topical": 6,
            "stage3_explant_escape_addon": 8,
        },
    }

    return {
        "protocol_id": PROTOCOL_ID,
        "license": "Apache-2.0",
        "causal_ladder_ceiling": "< perturbation_in_vitro",
        "generated_at_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "source_seals": {
            "seal_31_protocol": s31.get("protocol_id"),
            "seal_31_sha256_prefix": s31.get("seal", {}).get("sha256_prefix"),
            "seal_32_protocol": s32.get("protocol_id"),
            "seal_32_sha256_prefix": s32.get("seal", {}).get("sha256_prefix"),
        },
        "summary": summary,
        "stages": stages,
        "endpoints": endpoints,
        "reagent_ladder": reagents,
    }


def render_val_niche_protocol_markdown(pkg: dict[str, Any]) -> str:
    """Render concise, bench-ready Markdown protocol from computed JSON package."""
    s = pkg["summary"]
    st1_pw_pct = pkg["stages"][0]["power_at_recommended_n_30pct_tox_alpha01"] * 100.0
    st3_pw_pct = pkg["stages"][2]["power_at_recommended_n_50pct_drop_paired_alpha01"] * 100.0
    lines: list[str] = [
        f"# Empirically Powered Ex-Vivo Wet-Lab Validation Protocol (`{pkg['protocol_id']}`)",
        "",
        f"- **License:** `{pkg['license']}` (reproducible from public GEO cohorts `GSE234070`, `GSE129921`, `GSE272551` + Seals #31\u2013#32)",
        f"- **Causal Ladder Ceiling:** Strictly `{pkg['causal_ladder_ceiling']}` — preclinical laboratory assay blueprint & statistical analysis plan (SAP); **not** clinical dosing or medical advice.",
        f"- **Anchored Seals:** Seal #31 (`{pkg['source_seals']['seal_31_sha256_prefix']}`) + Seal #32 (`{pkg['source_seals']['seal_32_sha256_prefix']}`)",
        f"- **Generated:** `{pkg['generated_at_utc']}`",
        "- **Summary Figure:** [`fig17_val_niche_wetlab_power.svg`](../figures/methods/fig17_val_niche_wetlab_power.svg)",
        "- **Machine-Readable Power Package:** [`val-niche-wetlab-power.json`](data/val-niche-wetlab-power.json)",
        "",
        "---",
        "",
        "## 1. Key Quantitative Power Takeaways (Exact Non-Central *t* Distribution)",
        "",
        f"- **Composite PD vs. single-gene qPCR in ex vivo skin (`GSE234070`):** Under `IFN-\u03b3`, single-gene `CXCL9` carries biological replicate `SD = {s['explant_cxcl9_sd_log2']:.3f}` log2 units (requiring **`N = {s['explant_n_50pct_cxcl9_unpaired_alpha05']}`/arm** unpaired at `\u03b1 = 0.05` for `80%` power to detect a `50%` drop). Switching to the locked 16-gene `IFN_JAK_16g` composite cuts replicate SD **`{s['explant_composite_sd_reduction_ratio']}\u00d7`** to **`{s['explant_ifn_jak_sd_log2']:.3f}` log2**, needing only **`N = {s['explant_n_50pct_ifn_jak_paired_alpha01']}` donor-matched explants** at multi-arm `\u03b1 = 0.01` (`Bonferroni` for 5 leads) — reaching **`{st3_pw_pct:.1f}%`** exact power at recommended `N = 8` donors.",
        f"- **Primary human melanocyte safety counter-screen (`GSE129921`):** Using the 5-gene melanocyte trophic composite (`TROPHIC_5g`: `KIT/MET/EDNRB/FZD1/CDH1`, paired donor `SD = {s['melanocyte_trophic5_sd_log2']:.3f}` log2), **`N = {s['melanocyte_n_30pct_tox_paired_alpha01']}` paired human donors** reaches **`{st1_pw_pct:.1f}%`** exact power at `\u03b1 = 0.01` (`>99%` at `\u03b1 = 0.05`) to detect a `>= 30%` drug-induced trophic loss (guarded by `PAZOPANIB` positive toxicity control).",
        f"- **Plate blocking in 3D pigmented epidermis (`GSE272551`, `MEL-300-B`):** Blocking treatments within each `MEL-300-B` lot reduces `MEL_DIFF_5g` SD from **`{s['skin3d_unblocked_sd_log2']:.3f}`** (unblocked cross-plate) to **`{s['skin3d_within_plate_sd_log2']:.3f}`** log2 units.",
        "",
        "![Four-panel empirically powered ex-vivo wet-lab validation design](../figures/methods/fig17_val_niche_wetlab_power.svg)",
        "",
        "---",
        "",
        "## 2. Three-Stage Go/No-Go Preclinical Cascade",
        "",
        "| Stage | Human Model System | Recommended `N` | Primary Endpoint | Empirical SD (`log2`) | Pre-Specified Go/No-Go Gate |",
        "|---|---|---:|---|---:|---|",
    ]
    for st in pkg["stages"]:
        lines.append(
            f"| **{st['title']}** | `{st['anchor_cohort']}` | `{st['recommended_donors']}` | {st['primary_endpoint']} | `{st['empirical_sd_log2']:.3f}` | {st['go_nogo_gate']} |"
        )

    lines += [
        "",
        "---",
        "",
        "## 3. Empirical Variance & Exact Non-Central *t* Sample-Size Calibration",
        "",
        "| Cohort | Readout Endpoint | Design | Empirical Δ (`log2`) | Empirical SD (`log2`) | `N` (`50%` drop, `\u03b1=0.05`) | `N` (`50%` paired, `\u03b1=0.01`) | `N` (`30%` tox paired, `\u03b1=0.01`) | MDE @ `N=6` (`\u03b1=0.05`, linear %) |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for ep in pkg["endpoints"]:
        mn = ep["min_n_80pct_power"]
        mde = ep["mde_80pct_power"]
        delta_s = (
            f"`{ep['empirical_delta_log2']:+.3f}`"
            if ep["empirical_delta_log2"] is not None
            else "—"
        )
        n50 = f"`{mn['drop_50pct_alpha_05']}`" if mn["drop_50pct_alpha_05"] is not None else "`>80`"
        n50p = (
            f"`{mn['drop_50pct_paired_alpha_01']}`"
            if mn["drop_50pct_paired_alpha_01"] is not None
            else "`>80`"
        )
        n30p = (
            f"`{mn['tox_30pct_paired_alpha_01']}`"
            if mn["tox_30pct_paired_alpha_01"] is not None
            else "`>80`"
        )
        mde_pct = (
            mde["n6_paired_alpha_05_linear_pct"]
            if ep["observed_design"] == "paired"
            else mde["n6_alpha_05_linear_pct"]
        )
        lines.append(
            f"| `{ep['cohort']}` | {ep['endpoint_label']} | `{ep['observed_design']}` | {delta_s} | `{ep['sd_log2']:.3f}` | {n50} | {n50p} | {n30p} | `{mde_pct:.1f}%` |"
        )

    lines += [
        "",
        "---",
        "",
        "## 4. `ChEMBL 37`-Anchored Reagent, Dose-Ladder, & Control Portfolio",
        "",
        "| Compound | Target | Protocol Role | Stages | MW (Da) | `log10 Kp` | `ChEMBL 37` `IC50` | Preclinical Dose Ladder | `KIT` `pChEMBL` | CT.gov Pigment AEs |",
        "|---|---|---|---|---:|---:|---|---|---:|---|",
    ]
    for r in pkg["reagent_ladder"]:
        mw_s = f"`{r['mw_da']:.1f}`" if isinstance(r["mw_da"], (int, float)) else "—"
        kp_s = (
            f"`{r['potts_guy_log10_kp']:.2f}`"
            if isinstance(r["potts_guy_log10_kp"], (int, float))
            else "—"
        )
        ic_s = (
            f"`{r['chembl_median_ic50_nm']:.2f} nM`"
            if isinstance(r["chembl_median_ic50_nm"], (int, float))
            else "Biologic/Ref"
        )
        kit_s = (
            f"**`{r['kit_max_pchembl']:.2f}`**"
            if isinstance(r["kit_max_pchembl"], (int, float))
            else "clean"
        )
        ae_s = (
            f"`{r['ctgov_pigment_aes']}/{r['ctgov_active_n']:,}`"
            if isinstance(r["ctgov_active_n"], int) and r["ctgov_active_n"] > 0
            else "—"
        )
        lines.append(
            f"| `{r['drug']}` | `{r['target']}` | `{r['role']}` | {r['stages']} | {mw_s} | {kp_s} | {ic_s} | {r['dose_ladder']} | {kit_s} | {ae_s} |"
        )

    lines += [
        "",
        "---",
        "",
        "## 5. Statistical Analysis Plan (SAP) Guardrails",
        "",
        "1. **Donor-matched blocking is mandatory:** Every treatment arm (vehicle, ruxolitinib benchmark, candidate, and positive toxicity control) must be allocated to punches/wells from the **same human donor** so inter-donor baseline expression cancels out via paired differences (`Δ_i = y_treated,i - y_control,i`).",
        "2. **Composite primary endpoints beat single-gene qPCR:** Lock `IFN_JAK_16g` (or a minimum 6-gene qPCR panel: `CXCL9, CXCL10, STAT1, IRF1, GBP1, HLA-DRA`) and `TROPHIC_5g` (`KIT, MET, EDNRB, FZD1, CDH1`) as co-primary endpoints to avoid underpowered single-gene `CXCL9` noise.",
        "3. **Multiplicity control:** Apply Dunnett or Bonferroni adjustment across active test arms vs. matched control (`\u03b1_adj = 0.01` for `k = 5` qualified leads); report exact paired effect sizes (`log2` + linear `%`) and `95%` confidence intervals regardless of significance.",
        "4. **Suction-blister / epidermal separation for `S1PR1` / `S_TRM` assays:** Per Seal #29\u2013#30, do not infer epidermal `S1PR1` or `S_TRM` changes from unseparated full-thickness 1 mm bulk biopsies (`90.7%` dermal endothelium); separate epidermis enzymatically (dispase) or use spatial / single-cell readouts.",
        "",
    ]
    return "\n".join(lines)
