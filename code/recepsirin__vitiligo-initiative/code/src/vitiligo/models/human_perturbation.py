"""Pre-registered causal human perturbation validation (GSE234070 & GSE129921).

Implements ``PREREG-HUMAN-PERTURBATION-2026-V1`` (sealed in
``forecasts/human-perturbation-preregistration.sha256``) before inspecting any
numeric TPM or count value in ``GSE234070_RAW.tar`` or
``GSE129921_tpm.mel.csv.gz``.

Evaluates five pre-registered causal hypotheses across two human systems:
1. ``GSE234070`` (n=28 ex vivo human skin explants, +/- IFN-gamma x JAK1 siRNA
   ``si3033`` vs ``siNTC`` / ``PBS`` / ``Naive``):
   - P1: Selective JAK1 silencing & locked 16-gene IFN_JAK_MODULE PD reversal.
   - P2: Escape cytokine sensitivity (IL15/IL15RA) vs JAK1-independent escape
     (IL1B/TNF/IL7).
   - P5: Full-thickness explant S1PR1 constancy diagnostic.
2. ``GSE129921`` (n=12 primary human melanocyte cultures, 4 matched donors
   ``IFNg`` vs ``PBS`` + ``DMSO`` solvent control):
   - P3: Cell-autonomous melanocyte IFN_JAK activation and direct MEL_DIFF /
     S_McSC pigment suppression vs DMSO negative control.
3. Cross-system diagnostic (P4): Causal modulation of ``PDE4B`` and
   Laminin-332 (``LAMA3/LAMB3/LAMC2`` + ``ITGA6/ITGB4``) under IFN-gamma and
   ``JAK1`` siRNA.
"""

from __future__ import annotations

import csv
import gzip
import io
import math
import tarfile
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np
from scipy.stats import mannwhitneyu, ttest_rel

from vitiligo.cellgemma.benchmark import IFN_JAK_MODULE
from vitiligo.models.follicular_score import (
    MCSC_CORE_GENES,
    MEL_DIFF_GENES,
    compute_follicular_score,
)
from vitiligo.models.trm_score import (
    CIRCULATING_EGRESS_GENES,
    HOUSEKEEPING_GENES,
    TRM_CORE_GENES,
    compute_trm_score,
)

DEFAULT_GSE234070_TAR = Path("data/geo/GSE234070/GSE234070_RAW.tar")
DEFAULT_GSE129921_TPM = Path("data/geo/GSE129921/GSE129921_tpm.mel.csv.gz")
DEFAULT_PREREG_DOC = Path("docs/durability/human-perturbation-preregistration.md")
DEFAULT_PREREG_SEAL = Path("forecasts/human-perturbation-preregistration.sha256")
DEFAULT_OUTPUT_JSON = Path("docs/durability/data/human-perturbation-validation.json")

JAK_FAMILY_GENES: tuple[str, ...] = ("JAK1", "JAK2", "JAK3", "TYK2")
ESCAPE_CYTOKINE_GENES: tuple[str, ...] = (
    "IL15",
    "IL15RA",
    "IL7",
    "IL7R",
    "IL1B",
    "IL1R1",
    "IL1RN",
    "TNF",
)
LAM332_GENES: tuple[str, ...] = ("LAMA3", "LAMB3", "LAMC2")
INTEGRIN_GENES: tuple[str, ...] = ("ITGA6", "ITGB4")
BARRIER_ECM_GENES: tuple[str, ...] = ("PDE4B", *LAM332_GENES, *INTEGRIN_GENES)

ALL_PERTURB_TRACKED_GENES: frozenset[str] = frozenset(
    tuple(IFN_JAK_MODULE)
    + MCSC_CORE_GENES
    + MEL_DIFF_GENES
    + TRM_CORE_GENES
    + CIRCULATING_EGRESS_GENES
    + HOUSEKEEPING_GENES
    + JAK_FAMILY_GENES
    + ESCAPE_CYTOKINE_GENES
    + BARRIER_ECM_GENES
)

# Exact sample metadata locked from GEO GSE234070 titles prior to reading counts
GSE234070_SAMPLES: dict[str, tuple[str, str, int]] = {
    # gsm -> (arm, treatment, replicate)
    "GSM7445026": ("Naive_Unstimulated", "Naive", 1),
    "GSM7445027": ("Naive_Unstimulated", "Naive", 2),
    "GSM7445028": ("Naive_Unstimulated", "Naive", 3),
    "GSM7445029": ("Naive_Unstimulated", "Naive", 4),
    "GSM7445030": ("PBS_Unstimulated", "PBS", 1),
    "GSM7445031": ("PBS_Unstimulated", "PBS", 2),
    "GSM7445032": ("PBS_Unstimulated", "PBS", 3),
    "GSM7445033": ("PBS_Unstimulated", "PBS", 4),
    "GSM7445034": ("siNTC_Unstimulated", "siNTC", 1),
    "GSM7445035": ("siNTC_Unstimulated", "siNTC", 2),
    "GSM7445036": ("siNTC_Unstimulated", "siNTC", 3),
    "GSM7445037": ("siNTC_Unstimulated", "siNTC", 4),
    "GSM7445038": ("si3033_Unstimulated", "si3033", 1),
    "GSM7445039": ("si3033_Unstimulated", "si3033", 2),
    "GSM7445040": ("si3033_Unstimulated", "si3033", 3),
    "GSM7445041": ("si3033_Unstimulated", "si3033", 4),
    "GSM7445042": ("PBS_Stimulated", "PBS", 1),
    "GSM7445043": ("PBS_Stimulated", "PBS", 2),
    "GSM7445044": ("PBS_Stimulated", "PBS", 3),
    "GSM7445045": ("PBS_Stimulated", "PBS", 4),
    "GSM7445046": ("siNTC_Stimulated", "siNTC", 1),
    "GSM7445047": ("siNTC_Stimulated", "siNTC", 2),
    "GSM7445048": ("siNTC_Stimulated", "siNTC", 3),
    "GSM7445049": ("siNTC_Stimulated", "siNTC", 4),
    "GSM7445050": ("si3033_Stimulated", "si3033", 1),
    "GSM7445051": ("si3033_Stimulated", "si3033", 2),
    "GSM7445052": ("si3033_Stimulated", "si3033", 3),
    "GSM7445053": ("si3033_Stimulated", "si3033", 4),
}


@dataclass(frozen=True)
class PerturbationSample:
    """Tracked linear TPM expression profile for one perturbation sample."""

    series: str
    sample_id: str
    arm: str
    donor_id: str | None
    gene_tpm: dict[str, float]


def _log2_tpm(val: float) -> float:
    return math.log2(1.0 + max(val, 0.0))


def _panel_mean_log2(gene_tpm: dict[str, float], genes: tuple[str, ...]) -> float:
    return float(np.mean([_log2_tpm(gene_tpm.get(g, 0.0)) for g in genes]))


def load_gse234070_explants(
    tar_path: Path = DEFAULT_GSE234070_TAR,
) -> list[PerturbationSample]:
    """Load all 28 RSEM isoform TPM profiles from ``GSE234070_RAW.tar``."""
    if not tar_path.is_file():
        raise FileNotFoundError(f"Missing GSE234070 archive: {tar_path}")

    samples: list[PerturbationSample] = []
    with tarfile.open(tar_path, "r") as tf:
        for member in sorted(tf.getmembers(), key=lambda m: m.name):
            if not member.isfile() or not member.name.endswith(".isoforms.results.gz"):
                continue
            gsm = Path(member.name).name.split("_", 1)[0].upper()
            meta = GSE234070_SAMPLES.get(gsm)
            if meta is None:
                continue
            arm, _tx, rep = meta
            fh = tf.extractfile(member)
            if fh is None:
                continue
            totals: dict[str, float] = dict.fromkeys(ALL_PERTURB_TRACKED_GENES, 0.0)
            with gzip.GzipFile(fileobj=io.BytesIO(fh.read()), mode="rb") as gz:
                reader = csv.DictReader(
                    io.TextIOWrapper(gz, encoding="utf-8", errors="replace"),
                    delimiter="\t",
                )
                for row in reader:
                    sym = (row.get("gene_id") or "").strip().upper()
                    if sym not in totals:
                        continue
                    try:
                        tpm = float(row.get("TPM") or 0.0)
                    except ValueError:
                        continue
                    if not math.isnan(tpm) and tpm > 0.0:
                        totals[sym] += tpm
            samples.append(
                PerturbationSample(
                    series="GSE234070",
                    sample_id=gsm,
                    arm=arm,
                    donor_id=f"rep_{rep}",
                    gene_tpm=totals,
                )
            )
    return samples


def load_gse129921_melanocytes(
    tpm_path: Path = DEFAULT_GSE129921_TPM,
) -> list[PerturbationSample]:
    """Load all 12 primary human melanocyte TPM profiles from ``GSE129921``."""
    if not tpm_path.is_file():
        raise FileNotFoundError(f"Missing GSE129921 TPM file: {tpm_path}")

    with gzip.open(tpm_path, "rt", encoding="utf-8", errors="replace") as fh:
        reader = csv.reader(fh)
        header = next(reader)
        col_names = [c.strip() for c in header[1:]]
        per_col: dict[str, dict[str, float]] = {
            c: dict.fromkeys(ALL_PERTURB_TRACKED_GENES, 0.0) for c in col_names
        }
        for row in reader:
            if not row:
                continue
            sym = row[0].strip().upper()
            if sym not in ALL_PERTURB_TRACKED_GENES:
                continue
            for idx, col in enumerate(col_names, start=1):
                if idx >= len(row):
                    continue
                try:
                    val = float(row[idx])
                except ValueError:
                    continue
                if not math.isnan(val) and val > 0.0:
                    per_col[col][sym] += val

    out: list[PerturbationSample] = []
    for col in col_names:
        parts = col.split("_")
        # e.g. NFS_19_IFNg -> donor=NFS_19, arm=IFNg
        donor = "_".join(parts[:2]) if len(parts) >= 3 else col
        arm = parts[-1] if len(parts) >= 3 else "unknown"
        out.append(
            PerturbationSample(
                series="GSE129921",
                sample_id=col,
                arm=arm,
                donor_id=donor,
                gene_tpm=per_col[col],
            )
        )
    return out


def _unpaired_contrast(
    vals_a: list[float],
    vals_b: list[float],
    *,
    alternative: str = "less",
) -> dict[str, Any]:
    """Compare group A minus group B on log2(1+TPM) scale with exact MW U."""
    a = np.asarray(vals_a, dtype=np.float64)
    b = np.asarray(vals_b, dtype=np.float64)
    mean_a = float(np.mean(a))
    mean_b = float(np.mean(b))
    diff = mean_a - mean_b
    res_one = mannwhitneyu(a, b, alternative=alternative, method="exact")
    res_two = mannwhitneyu(a, b, alternative="two-sided", method="exact")
    return {
        "n_a": len(vals_a),
        "n_b": len(vals_b),
        "mean_log2_a": mean_a,
        "mean_log2_b": mean_b,
        "log2fc_a_minus_b": diff,
        "mw_u": float(res_one.statistic),
        "p_one_sided": float(res_one.pvalue),
        "p_two_sided": float(res_two.pvalue),
    }


def _paired_contrast(
    vals_a: list[float],
    vals_b: list[float],
    *,
    alternative: str = "greater",
) -> dict[str, Any]:
    """Paired donor contrast (A minus B) with exact paired t-test & sign fraction."""
    a = np.asarray(vals_a, dtype=np.float64)
    b = np.asarray(vals_b, dtype=np.float64)
    diffs = a - b
    mean_diff = float(np.mean(diffs))
    sd_diff = float(np.std(diffs, ddof=1)) if len(diffs) > 1 else 0.0
    if sd_diff == 0.0:
        t_stat, p_one, p_two = 0.0, 1.0, 1.0
    else:
        r_one = ttest_rel(a, b, alternative=alternative)
        r_two = ttest_rel(a, b, alternative="two-sided")
        t_stat = float(r_one.statistic)
        p_one = float(r_one.pvalue)
        p_two = float(r_two.pvalue)
    n_expected = int(np.sum(diffs > 0.0) if alternative == "greater" else np.sum(diffs < 0.0))
    return {
        "n_pairs": len(vals_a),
        "mean_log2_a": float(np.mean(a)),
        "mean_log2_b": float(np.mean(b)),
        "mean_diff_a_minus_b": mean_diff,
        "sd_diff": sd_diff,
        "n_expected_direction": n_expected,
        "t_stat": t_stat,
        "p_one_sided": p_one,
        "p_two_sided": p_two,
    }


def _arm_vals_gene(samples: list[PerturbationSample], arm: str, gene: str) -> list[float]:
    return [_log2_tpm(s.gene_tpm.get(gene, 0.0)) for s in samples if s.arm == arm]


def _arm_mean_tpm(samples: list[PerturbationSample], arm: str, gene: str) -> float:
    vals = [s.gene_tpm.get(gene, 0.0) for s in samples if s.arm == arm]
    return float(np.mean(vals)) if vals else 0.0


def _arm_vals_panel(
    samples: list[PerturbationSample], arm: str, genes: tuple[str, ...]
) -> list[float]:
    return [_panel_mean_log2(s.gene_tpm, genes) for s in samples if s.arm == arm]


def evaluate_human_perturbations(
    *,
    gse234070_samples: list[PerturbationSample],
    gse129921_samples: list[PerturbationSample],
    prereg_sha256: str,
) -> dict[str, Any]:
    """Execute all pre-registered causal perturbation gates P1-P5."""
    # --- P1a: Selective JAK1 knockdown ---
    jak_stim: dict[str, Any] = {}
    jak_unstim: dict[str, Any] = {}
    for g in JAK_FAMILY_GENES:
        c_stim = _unpaired_contrast(
            _arm_vals_gene(gse234070_samples, "si3033_Stimulated", g),
            _arm_vals_gene(gse234070_samples, "siNTC_Stimulated", g),
            alternative="less",
        )
        c_stim["mean_tpm_si3033"] = _arm_mean_tpm(gse234070_samples, "si3033_Stimulated", g)
        c_stim["mean_tpm_siNTC"] = _arm_mean_tpm(gse234070_samples, "siNTC_Stimulated", g)
        jak_stim[g] = c_stim

        c_unstim = _unpaired_contrast(
            _arm_vals_gene(gse234070_samples, "si3033_Unstimulated", g),
            _arm_vals_gene(gse234070_samples, "siNTC_Unstimulated", g),
            alternative="less",
        )
        c_unstim["mean_tpm_si3033"] = _arm_mean_tpm(gse234070_samples, "si3033_Unstimulated", g)
        c_unstim["mean_tpm_siNTC"] = _arm_mean_tpm(gse234070_samples, "siNTC_Unstimulated", g)
        jak_unstim[g] = c_unstim

    jak1_stim_ok = (jak_stim["JAK1"]["log2fc_a_minus_b"] <= -1.0) and (
        jak_stim["JAK1"]["p_one_sided"] < 0.05
    )
    jak1_unstim_ok = jak_unstim["JAK1"]["p_one_sided"] < 0.05
    offtarget_ok = all(jak_unstim[g]["log2fc_a_minus_b"] > -1.0 for g in ("JAK2", "JAK3", "TYK2"))
    p1a_pass = bool(jak1_stim_ok and jak1_unstim_ok and offtarget_ok)

    # --- P1b: IFN_JAK_MODULE induction & causal reversal ---
    ifn_genes = tuple(IFN_JAK_MODULE)
    ifn_ind = _unpaired_contrast(
        _arm_vals_panel(gse234070_samples, "siNTC_Stimulated", ifn_genes),
        _arm_vals_panel(gse234070_samples, "siNTC_Unstimulated", ifn_genes),
        alternative="greater",
    )
    ifn_rev = _unpaired_contrast(
        _arm_vals_panel(gse234070_samples, "si3033_Stimulated", ifn_genes),
        _arm_vals_panel(gse234070_samples, "siNTC_Stimulated", ifn_genes),
        alternative="less",
    )
    ind_delta = ifn_ind["log2fc_a_minus_b"]
    rev_drop = -ifn_rev["log2fc_a_minus_b"]
    reversal_frac = rev_drop / ind_delta if ind_delta > 1e-9 else 0.0
    p1b_pass = bool(
        (ifn_ind["p_one_sided"] < 0.05)
        and (ind_delta >= 1.0)
        and (ifn_rev["p_one_sided"] < 0.05)
        and (reversal_frac >= 0.40)
    )

    # Per-arm summary of all locked modules on GSE234070 (including sealed compute_trm_score / compute_follicular_score)
    explant_arm_order = (
        "Naive_Unstimulated",
        "PBS_Unstimulated",
        "siNTC_Unstimulated",
        "si3033_Unstimulated",
        "PBS_Stimulated",
        "siNTC_Stimulated",
        "si3033_Stimulated",
    )
    explant_arms: dict[str, dict[str, float]] = {}
    for arm in explant_arm_order:
        arm_s = [s for s in gse234070_samples if s.arm == arm]
        if not arm_s:
            continue
        explant_arms[arm] = {
            "n": float(len(arm_s)),
            "mean_ifn_jak_log2": float(
                np.mean([_panel_mean_log2(s.gene_tpm, ifn_genes) for s in arm_s])
            ),
            "mean_mcsc_log2": float(
                np.mean([_panel_mean_log2(s.gene_tpm, MCSC_CORE_GENES) for s in arm_s])
            ),
            "mean_mel_diff_log2": float(
                np.mean([_panel_mean_log2(s.gene_tpm, MEL_DIFF_GENES) for s in arm_s])
            ),
            "mean_s_mcsc_sealed": float(
                np.mean([compute_follicular_score(s.gene_tpm).s_mcsc for s in arm_s])
            ),
            "mean_s_trm_sealed": float(
                np.mean([compute_trm_score(s.gene_tpm).normalized_score for s in arm_s])
            ),
            "mean_lam332_log2": float(
                np.mean([_panel_mean_log2(s.gene_tpm, LAM332_GENES) for s in arm_s])
            ),
            "mean_pde4b_tpm": _arm_mean_tpm(gse234070_samples, arm, "PDE4B"),
            "mean_s1pr1_tpm": _arm_mean_tpm(gse234070_samples, arm, "S1PR1"),
        }

    # --- P2: Escape cytokines (IL15, IL15RA, IL7, IL7R, IL1B, IL1R1, IL1RN, TNF) ---
    escape_table: dict[str, Any] = {}
    for g in ESCAPE_CYTOKINE_GENES:
        ind = _unpaired_contrast(
            _arm_vals_gene(gse234070_samples, "siNTC_Stimulated", g),
            _arm_vals_gene(gse234070_samples, "siNTC_Unstimulated", g),
            alternative="greater",
        )
        rev = _unpaired_contrast(
            _arm_vals_gene(gse234070_samples, "si3033_Stimulated", g),
            _arm_vals_gene(gse234070_samples, "siNTC_Stimulated", g),
            alternative="less",
        )
        escape_table[g] = {
            "mean_tpm_siNTC_unstim": _arm_mean_tpm(gse234070_samples, "siNTC_Unstimulated", g),
            "mean_tpm_siNTC_stim": _arm_mean_tpm(gse234070_samples, "siNTC_Stimulated", g),
            "mean_tpm_si3033_stim": _arm_mean_tpm(gse234070_samples, "si3033_Stimulated", g),
            "induction_stim_vs_unstim": ind,
            "suppression_si3033_vs_siNTC": rev,
        }

    il15_axis_suppressed = bool(
        (escape_table["IL15"]["suppression_si3033_vs_siNTC"]["p_one_sided"] < 0.05)
        or (escape_table["IL15RA"]["suppression_si3033_vs_siNTC"]["p_one_sided"] < 0.05)
    )
    il1b_rev = escape_table["IL1B"]["suppression_si3033_vs_siNTC"]
    il1b_escapes = bool(
        p1b_pass and ((il1b_rev["log2fc_a_minus_b"] > -1.0) or (il1b_rev["p_one_sided"] >= 0.05))
    )

    # --- P3: Primary human melanocytes (GSE129921, paired donors) ---
    mel_by_key = {(s.donor_id, s.arm): s for s in gse129921_samples}
    paired_ifng_donors = sorted(
        d
        for d in {s.donor_id for s in gse129921_samples if s.donor_id}
        if (d, "IFNg") in mel_by_key and (d, "PBS") in mel_by_key
    )
    paired_dmso_donors = sorted(
        d
        for d in {s.donor_id for s in gse129921_samples if s.donor_id}
        if (d, "DMSO") in mel_by_key and (d, "PBS") in mel_by_key
    )

    p3a_ifn = _paired_contrast(
        [_panel_mean_log2(mel_by_key[(d, "IFNg")].gene_tpm, ifn_genes) for d in paired_ifng_donors],
        [_panel_mean_log2(mel_by_key[(d, "PBS")].gene_tpm, ifn_genes) for d in paired_ifng_donors],
        alternative="greater",
    )
    p3a_pass = bool(
        (p3a_ifn["n_expected_direction"] == p3a_ifn["n_pairs"])
        and (p3a_ifn["n_pairs"] >= 4)
        and (p3a_ifn["mean_diff_a_minus_b"] >= 2.0)
        and (p3a_ifn["p_one_sided"] < 0.01)
    )

    p3b_mel_diff = _paired_contrast(
        [
            _panel_mean_log2(mel_by_key[(d, "IFNg")].gene_tpm, MEL_DIFF_GENES)
            for d in paired_ifng_donors
        ],
        [
            _panel_mean_log2(mel_by_key[(d, "PBS")].gene_tpm, MEL_DIFF_GENES)
            for d in paired_ifng_donors
        ],
        alternative="less",
    )
    p3b_mcsc = _paired_contrast(
        [
            _panel_mean_log2(mel_by_key[(d, "IFNg")].gene_tpm, MCSC_CORE_GENES)
            for d in paired_ifng_donors
        ],
        [
            _panel_mean_log2(mel_by_key[(d, "PBS")].gene_tpm, MCSC_CORE_GENES)
            for d in paired_ifng_donors
        ],
        alternative="less",
    )
    p3b_s_mcsc_sealed = _paired_contrast(
        [
            compute_follicular_score(mel_by_key[(d, "IFNg")].gene_tpm).s_mcsc
            for d in paired_ifng_donors
        ],
        [
            compute_follicular_score(mel_by_key[(d, "PBS")].gene_tpm).s_mcsc
            for d in paired_ifng_donors
        ],
        alternative="less",
    )
    p3b_mel_pass = bool(
        (p3b_mel_diff["n_expected_direction"] == p3b_mel_diff["n_pairs"])
        and (p3b_mel_diff["p_one_sided"] < 0.05)
    )
    p3b_mcsc_pass = bool(
        (p3b_mcsc["n_expected_direction"] == p3b_mcsc["n_pairs"])
        and (p3b_mcsc["p_one_sided"] < 0.05)
    )

    p3c_dmso = _paired_contrast(
        [_panel_mean_log2(mel_by_key[(d, "DMSO")].gene_tpm, ifn_genes) for d in paired_dmso_donors],
        [_panel_mean_log2(mel_by_key[(d, "PBS")].gene_tpm, ifn_genes) for d in paired_dmso_donors],
        alternative="greater",
    )
    p3c_pass = bool(abs(p3c_dmso["mean_diff_a_minus_b"]) < 0.5)

    # Individual pigment / McSC genes inside pure melanocytes
    mel_gene_shifts: dict[str, Any] = {}
    for g in MEL_DIFF_GENES + MCSC_CORE_GENES + ("CXCL9", "CXCL10", "IDO1", "HLA-A"):
        c = _paired_contrast(
            [_log2_tpm(mel_by_key[(d, "IFNg")].gene_tpm.get(g, 0.0)) for d in paired_ifng_donors],
            [_log2_tpm(mel_by_key[(d, "PBS")].gene_tpm.get(g, 0.0)) for d in paired_ifng_donors],
            alternative="less",
        )
        c["mean_tpm_pbs"] = float(
            np.mean([mel_by_key[(d, "PBS")].gene_tpm.get(g, 0.0) for d in paired_ifng_donors])
        )
        c["mean_tpm_ifng"] = float(
            np.mean([mel_by_key[(d, "IFNg")].gene_tpm.get(g, 0.0) for d in paired_ifng_donors])
        )
        mel_gene_shifts[g] = c

    # --- P4: Causal diagnostic of PDE4B & Laminin-332 across both systems ---
    p4_explant: dict[str, Any] = {}
    p4_melanocyte: dict[str, Any] = {}
    for g in BARRIER_ECM_GENES:
        p4_explant[g] = {
            "mean_tpm_siNTC_unstim": _arm_mean_tpm(gse234070_samples, "siNTC_Unstimulated", g),
            "mean_tpm_siNTC_stim": _arm_mean_tpm(gse234070_samples, "siNTC_Stimulated", g),
            "mean_tpm_si3033_stim": _arm_mean_tpm(gse234070_samples, "si3033_Stimulated", g),
            "stim_vs_unstim": _unpaired_contrast(
                _arm_vals_gene(gse234070_samples, "siNTC_Stimulated", g),
                _arm_vals_gene(gse234070_samples, "siNTC_Unstimulated", g),
                alternative="greater",
            ),
            "si3033_vs_siNTC_stim": _unpaired_contrast(
                _arm_vals_gene(gse234070_samples, "si3033_Stimulated", g),
                _arm_vals_gene(gse234070_samples, "siNTC_Stimulated", g),
                alternative="less",
            ),
        }
        pm = _paired_contrast(
            [_log2_tpm(mel_by_key[(d, "IFNg")].gene_tpm.get(g, 0.0)) for d in paired_ifng_donors],
            [_log2_tpm(mel_by_key[(d, "PBS")].gene_tpm.get(g, 0.0)) for d in paired_ifng_donors],
            alternative="greater",
        )
        pm["mean_tpm_pbs"] = float(
            np.mean([mel_by_key[(d, "PBS")].gene_tpm.get(g, 0.0) for d in paired_ifng_donors])
        )
        pm["mean_tpm_ifng"] = float(
            np.mean([mel_by_key[(d, "IFNg")].gene_tpm.get(g, 0.0) for d in paired_ifng_donors])
        )
        p4_melanocyte[g] = pm

    # --- P5: Explant S1PR1 constancy vs CXCL9/CXCL10 swing ---
    p5_genes: dict[str, Any] = {}
    for g in ("S1PR1", "CXCL9", "CXCL10", "CXCL11"):
        p5_genes[g] = {
            "mean_tpm_siNTC_unstim": _arm_mean_tpm(gse234070_samples, "siNTC_Unstimulated", g),
            "mean_tpm_siNTC_stim": _arm_mean_tpm(gse234070_samples, "siNTC_Stimulated", g),
            "mean_tpm_si3033_stim": _arm_mean_tpm(gse234070_samples, "si3033_Stimulated", g),
            "stim_vs_unstim": _unpaired_contrast(
                _arm_vals_gene(gse234070_samples, "siNTC_Stimulated", g),
                _arm_vals_gene(gse234070_samples, "siNTC_Unstimulated", g),
                alternative="greater",
            ),
            "si3033_vs_siNTC_stim": _unpaired_contrast(
                _arm_vals_gene(gse234070_samples, "si3033_Stimulated", g),
                _arm_vals_gene(gse234070_samples, "siNTC_Stimulated", g),
                alternative="less",
            ),
        }
    s1pr1_constant = bool(
        abs(p5_genes["S1PR1"]["stim_vs_unstim"]["log2fc_a_minus_b"]) < 0.5
        and abs(p5_genes["S1PR1"]["si3033_vs_siNTC_stim"]["log2fc_a_minus_b"]) < 0.5
    )

    # --- Mechanical Verdicts ---
    jak1_pd_verdict = (
        "JAK1_SIRNA_CAUSAL_PD_CONFIRMED" if (p1a_pass and p1b_pass) else "JAK1_SIRNA_PD_INCOMPLETE"
    )
    il1b_verdict = (
        "IL1B_JAK1_INDEPENDENT_ESCAPE_CONFIRMED"
        if il1b_escapes
        else "IL1B_SUPPRESSED_BY_JAK1_SIRNA"
    )
    if p3a_pass and (p3b_mel_pass or p3b_mcsc_pass):
        mel_verdict = "MELANOCYTE_AUTONOMOUS_IFN_DEDIFFERENTIATION"
    elif p3a_pass:
        mel_verdict = "MELANOCYTE_IFN_RESPONSE_ONLY"
    else:
        mel_verdict = "MELANOCYTE_PERTURBATION_FAILED"

    return {
        "preregistration_id": "PREREG-HUMAN-PERTURBATION-2026-V1",
        "preregistration_sha256": prereg_sha256,
        "generated_at": datetime.now(UTC).isoformat(),
        "cohorts": {
            "gse234070_explant_samples": len(gse234070_samples),
            "gse129921_melanocyte_samples": len(gse129921_samples),
            "gse129921_paired_ifng_donors": paired_ifng_donors,
            "gse129921_paired_dmso_donors": paired_dmso_donors,
        },
        "p1_jak1_sirna_pd": {
            "p1a_jak_family_stim": jak_stim,
            "p1a_jak_family_unstim": jak_unstim,
            "p1a_pass": p1a_pass,
            "p1b_ifn_jak_induction": ifn_ind,
            "p1b_ifn_jak_reversal": ifn_rev,
            "p1b_reversal_fraction": reversal_frac,
            "p1b_pass": p1b_pass,
            "explant_arm_summaries": explant_arms,
        },
        "p2_escape_cytokines": {
            "genes": escape_table,
            "il15_or_il15ra_suppressed_by_si3033": il15_axis_suppressed,
            "il1b_escapes_jak1_only_silencing": il1b_escapes,
        },
        "p3_melanocyte_ifng": {
            "p3a_ifn_jak_paired": p3a_ifn,
            "p3a_pass": p3a_pass,
            "p3b_mel_diff_paired": p3b_mel_diff,
            "p3b_mcsc_core_paired": p3b_mcsc,
            "p3b_s_mcsc_sealed_paired": p3b_s_mcsc_sealed,
            "p3b_mel_diff_pass": p3b_mel_pass,
            "p3b_mcsc_pass": p3b_mcsc_pass,
            "p3c_dmso_negative_control": p3c_dmso,
            "p3c_pass": p3c_pass,
            "per_gene_paired": mel_gene_shifts,
        },
        "p4_barrier_ecm_causal_diagnostic": {
            "gse234070_explant": p4_explant,
            "gse129921_melanocyte": p4_melanocyte,
        },
        "p5_explant_s1pr1_constancy": {
            "genes": p5_genes,
            "s1pr1_constant_abs_lfc_lt_0_5": s1pr1_constant,
        },
        "decision": {
            "jak1_pd_verdict": jak1_pd_verdict,
            "il1b_escape_verdict": il1b_verdict,
            "melanocyte_verdict": mel_verdict,
        },
    }
