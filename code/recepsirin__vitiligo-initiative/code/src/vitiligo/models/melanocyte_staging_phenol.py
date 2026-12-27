"""Pre-registered human melanocyte developmental staging & chemical-vitiligo validation (Seal #19).

Implements ``PREREG-MELANOCYTE-STAGING-PHENOL-2026-V1`` (cryptographically sealed in
``forecasts/melanocyte-staging-phenol-preregistration.sha256`` before downloading or
inspecting any numeric expression value) across two untouched human melanocyte cohorts:

- **Arm M (`GSE45226`, PMID 23583175):** 24 human pluripotent stem cell (hPSC) and
  primary melanocyte arrays on `GPL10904` (2 ESC day 0, 3 ESC-derived melanocyte
  progenitors day 11, 19 mature melanocytes including 3 WT ESC-Mel, 4 Primary
  HEMn/HEMa, and 12 iPSC-derived mature melanocytes). Tests developmental staging
  construct validity of locked ``MCSC_CORE`` vs ``MEL_DIFF`` and ``S1PR1`` specificity.
- **Arm C (`GSE31641`):** 7 primary neonatal human epidermal melanocyte arrays on
  `GPL570` treated with chemical-vitiligo phenolic triggers (250 uM 4-TBP and
  250 uM MBEH [monobenzone] at 3 h, 6 h, 24 h vs untreated 0 h). Tests ER-stress/UPR
  positive control and compares phenolic stress directly against IFN-gamma induction
  of ``PDE4B``, ``ITGA6``, ``IFN_JAK_MODULE``, and melanocyte dedifferentiation.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import re
import statistics
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from scipy.stats import mannwhitneyu, pearsonr, wilcoxon

from vitiligo.models.follicular_score import (
    MCSC_CORE_GENES,
    MEL_DIFF_GENES,
    compute_follicular_score,
)
from vitiligo.models.multi_context_human import IFN_JAK_MODULE

DEFAULT_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_GEO_DIR = DEFAULT_ROOT / "data" / "geo"
DEFAULT_PREREG_DOC = (
    DEFAULT_ROOT / "docs/repigmentation/melanocyte-staging-phenol-preregistration.md"
)
DEFAULT_PREREG_SEAL = DEFAULT_ROOT / "forecasts/melanocyte-staging-phenol-preregistration.sha256"
DEFAULT_OUTPUT_JSON = (
    DEFAULT_ROOT / "docs/repigmentation/data/melanocyte-staging-phenol-validation.json"
)

MCSC_EARLY_6: tuple[str, ...] = ("PAX3", "SOX10", "KIT", "EDNRB", "SNAI2", "SOX9")
UPR_STRESS_8: tuple[str, ...] = (
    "DDIT3",
    "HSPA5",
    "ATF4",
    "XBP1",
    "HMOX1",
    "SQSTM1",
    "GDF15",
    "IL6",
)
CHEM_MECHANISM_TARGETS: tuple[str, ...] = (
    "PDE4B",
    "ITGA6",
    "LAMC2",
    "IL15RA",
    "IL1B",
    "CXCL8",
    "S1PR1",
)

# Legacy Affymetrix / Illumina symbol aliases mapped strictly when canonical symbol is absent
LEGACY_HGNC_ALIASES: dict[str, str] = {
    "IL8": "CXCL8",
    "SILV": "PMEL",
    "GP100": "PMEL",
    "GADD153": "DDIT3",
    "GRP78": "HSPA5",
    "P62": "SQSTM1",
}

GSE45226_ESC_GSMS: tuple[str, ...] = ("GSM1099440", "GSM1099441")
GSE45226_PROG_GSMS: tuple[str, ...] = ("GSM1099442", "GSM1099443", "GSM1099444")
GSE45226_MATURE_WT_GSMS: tuple[str, ...] = (
    "GSM1099445",
    "GSM1099446",
    "GSM1099447",
    "GSM1099448",
    "GSM1099449",
    "GSM1099450",
    "GSM1099451",
)
GSE45226_MATURE_ALL_GSMS: tuple[str, ...] = tuple(f"GSM{i}" for i in range(1099445, 1099464))

GSE31641_SAMPLES: dict[str, tuple[str, int]] = {
    "GSM785853": ("CTRL", 0),
    "GSM785854": ("4TBP", 3),
    "GSM785855": ("4TBP", 6),
    "GSM785856": ("4TBP", 24),
    "GSM785857": ("MBEH", 3),
    "GSM785858": ("MBEH", 6),
    "GSM785859": ("MBEH", 24),
}


def _safe_float(val: str | None) -> float | None:
    if val is None:
        return None
    s = val.strip().strip('"')
    if not s or s.lower() in {"na", "nan", "null", "inf", "-inf"}:
        return None
    try:
        x = float(s)
    except ValueError:
        return None
    return x if math.isfinite(x) else None


def verify_prereg_seal(
    doc_path: Path = DEFAULT_PREREG_DOC,
    seal_path: Path = DEFAULT_PREREG_SEAL,
) -> dict[str, Any]:
    text = doc_path.read_text(encoding="utf-8")
    tokens = seal_path.read_text(encoding="utf-8").strip().split()
    sealed_hash = tokens[0] if tokens else ""
    sealed_at = tokens[-1] if len(tokens) >= 2 else ""
    original = re.sub(r"## Amendments\n\n[\s\S]*\Z", "## Amendments\n\nNone yet.\n", text)
    actual_hash = hashlib.sha256(original.encode("utf-8")).hexdigest()
    return {
        "document": str(doc_path.name),
        "sealed_sha256": sealed_hash,
        "actual_sha256": actual_hash,
        "sealed_at": sealed_at,
        "verified": actual_hash == sealed_hash,
    }


def parse_platform_probe_map(platform_gz_path: Path) -> dict[str, str]:
    """Parse GEO platform SOFT or .annot.gz table mapping probe ID -> primary HGNC symbol."""
    probe_to_gene: dict[str, str] = {}
    in_table = False
    id_idx = -1
    sym_idx = -1
    with gzip.open(platform_gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if line == "!platform_table_begin":
                in_table = True
                hdr = [c.strip() for c in fh.readline().rstrip("\r\n").split("\t")]
                low_hdr = [c.lower() for c in hdr]
                id_idx = low_hdr.index("id")
                for candidate in ("gene symbol", "symbol", "ilmn_gene", "orf"):
                    if candidate in low_hdr:
                        sym_idx = low_hdr.index(candidate)
                        break
                if sym_idx < 0:
                    sym_idx = id_idx
                continue
            if not in_table:
                continue
            if line == "!platform_table_end":
                break
            parts = line.split("\t")
            if len(parts) <= max(id_idx, sym_idx):
                continue
            pid = parts[id_idx].strip()
            raw_sym = parts[sym_idx].strip()
            if not pid or not raw_sym or raw_sym == "---":
                continue
            primary = raw_sym.split("///")[0].strip().upper()
            if primary and primary != "---":
                probe_to_gene[pid] = primary
    return probe_to_gene


def load_series_matrix_log2(
    matrix_gz_path: Path,
    probe_map: dict[str, str] | None = None,
) -> tuple[dict[str, dict[str, float]], str, float]:
    """Load GEO series matrix, auto-detect scale, and collapse probes to gene log2 means.

    Returns ``(sample_to_gene_log2, detected_scale, median_positive_raw)``.
    """
    sample_ids: list[str] = []
    raw_rows: list[tuple[str, list[float | None]]] = []
    pos_vals: list[float] = []

    in_table = False
    with gzip.open(matrix_gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if line == "!series_matrix_table_begin":
                in_table = True
                hdr = [c.strip().strip('"') for c in fh.readline().rstrip("\r\n").split("\t")]
                sample_ids = hdr[1:]
                continue
            if not in_table:
                continue
            if line == "!series_matrix_table_end":
                break
            parts = [c.strip().strip('"') for c in line.split("\t")]
            if len(parts) < 2:
                continue
            pid = parts[0]
            gene = probe_map.get(pid) if probe_map is not None else pid.upper()
            if not gene:
                continue
            vals = [_safe_float(v) for v in parts[1 : 1 + len(sample_ids)]]
            if len(vals) != len(sample_ids):
                continue
            raw_rows.append((gene, vals))
            for v in vals:
                if v is not None and v > 0.0:
                    pos_vals.append(v)

    med_pos = statistics.median(pos_vals) if pos_vals else 0.0
    scale = "linear" if med_pos > 30.0 else "already_log2"

    accum: dict[str, dict[str, list[float]]] = {sid: {} for sid in sample_ids}
    for gene, vals in raw_rows:
        for sid, raw_v in zip(sample_ids, vals, strict=True):
            if raw_v is None:
                continue
            lv = math.log2(max(raw_v, 0.0) + 1.0) if scale == "linear" else raw_v
            accum[sid].setdefault(gene, []).append(lv)

    out: dict[str, dict[str, float]] = {}
    for sid, gmap in accum.items():
        collapsed = {g: statistics.fmean(vs) for g, vs in gmap.items()}
        for alias, canonical in LEGACY_HGNC_ALIASES.items():
            if canonical not in collapsed and alias in collapsed:
                collapsed[canonical] = collapsed[alias]
        out[sid] = collapsed

    return out, scale, med_pos


def _mw_greater(a: list[float], b: list[float]) -> tuple[float, float, float]:
    """Return (u_stat, p_one_sided_a_gt_b, auroc)."""
    res = mannwhitneyu(a, b, alternative="greater", method="exact")
    u = float(res.statistic)
    auroc = u / (len(a) * len(b))
    return u, float(res.pvalue), float(auroc)


def _mean_panel(gmap: dict[str, float], panel: tuple[str, ...]) -> float:
    vals = [gmap[g] for g in panel if g in gmap]
    return statistics.fmean(vals) if vals else 0.0


def _to_linear(gmap: dict[str, float]) -> dict[str, float]:
    return {g: max((2.0**v) - 1.0, 0.0) for g, v in gmap.items()}


# ---------------------------------------------------------------------------
# Arm M: GSE45226 — Human Melanocyte Developmental Staging
# ---------------------------------------------------------------------------


def evaluate_arm_m_gse45226(matrix_gz_path: Path, gpl_soft_gz_path: Path) -> dict[str, Any]:
    """Run locked Arm M (M1a, M1b, M1c) on GSE45226."""
    probe_map = parse_platform_probe_map(gpl_soft_gz_path)
    sample_log2, scale, med_pos = load_series_matrix_log2(matrix_gz_path, probe_map)

    per_sample: list[dict[str, Any]] = []
    for gsm in (*GSE45226_ESC_GSMS, *GSE45226_PROG_GSMS, *GSE45226_MATURE_ALL_GSMS):
        gmap = sample_log2[gsm]
        stage = (
            "ESC"
            if gsm in GSE45226_ESC_GSMS
            else ("Progenitor" if gsm in GSE45226_PROG_GSMS else "Mature")
        )
        is_wt = gsm in (*GSE45226_ESC_GSMS, *GSE45226_PROG_GSMS, *GSE45226_MATURE_WT_GSMS)
        fres = compute_follicular_score(_to_linear(gmap))
        per_sample.append(
            {
                "gsm": gsm,
                "stage": stage,
                "is_wt": is_wt,
                "mcsc_core_mean_log2": round(_mean_panel(gmap, MCSC_CORE_GENES), 4),
                "mcsc_early6_mean_log2": round(_mean_panel(gmap, MCSC_EARLY_6), 4),
                "mel_diff_mean_log2": round(_mean_panel(gmap, MEL_DIFF_GENES), 4),
                "s_mcsc_sealed": round(fres.s_mcsc, 5),
                "s_mel_diff_sealed": round(fres.s_mel_diff, 5),
                "s1pr1_log2": round(gmap["S1PR1"], 4) if "S1PR1" in gmap else None,
                "pde4b_log2": round(gmap["PDE4B"], 4) if "PDE4B" in gmap else None,
                "itga6_log2": round(gmap["ITGA6"], 4) if "ITGA6" in gmap else None,
            }
        )

    esc_rows = [r for r in per_sample if r["stage"] == "ESC"]
    prog_rows = [r for r in per_sample if r["stage"] == "Progenitor"]
    mat_all_rows = [r for r in per_sample if r["stage"] == "Mature"]
    mat_wt_rows = [r for r in mat_all_rows if r["is_wt"]]

    # Per-gene stage means across MCSC_CORE + MEL_DIFF + S1PR1/PDE4B/ITGA6
    per_gene: list[dict[str, Any]] = []
    for g in (*MCSC_CORE_GENES, *MEL_DIFF_GENES, "S1PR1", "PDE4B", "ITGA6"):
        e_vals = [sample_log2[s["gsm"]][g] for s in esc_rows if g in sample_log2[s["gsm"]]]
        p_vals = [sample_log2[s["gsm"]][g] for s in prog_rows if g in sample_log2[s["gsm"]]]
        m_vals = [sample_log2[s["gsm"]][g] for s in mat_all_rows if g in sample_log2[s["gsm"]]]
        if not e_vals or not p_vals or not m_vals:
            per_gene.append({"gene": g, "present": False})
            continue
        em, pm, mm = statistics.fmean(e_vals), statistics.fmean(p_vals), statistics.fmean(m_vals)
        per_gene.append(
            {
                "gene": g,
                "present": True,
                "esc_mean_log2": round(em, 4),
                "prog_mean_log2": round(pm, 4),
                "mature_mean_log2": round(mm, 4),
                "delta_prog_vs_esc": round(pm - em, 4),
                "delta_mature_vs_prog": round(mm - pm, 4),
                "delta_mature_vs_esc": round(mm - em, 4),
            }
        )
    by_gene = {r["gene"]: r for r in per_gene}

    # M1a: Progenitor > ESC on MCSC_CORE & MCSC_EARLY_6
    mcsc_esc = [float(r["mcsc_core_mean_log2"]) for r in esc_rows]
    mcsc_prog = [float(r["mcsc_core_mean_log2"]) for r in prog_rows]
    early_esc = [float(r["mcsc_early6_mean_log2"]) for r in esc_rows]
    early_prog = [float(r["mcsc_early6_mean_log2"]) for r in prog_rows]

    delta_mcsc_prog_esc = statistics.fmean(mcsc_prog) - statistics.fmean(mcsc_esc)
    delta_early_prog_esc = statistics.fmean(early_prog) - statistics.fmean(early_esc)
    _, mw_mcsc_prog_esc_p, mw_mcsc_prog_esc_auroc = _mw_greater(mcsc_prog, mcsc_esc)

    mcsc_gene_deltas = [
        float(by_gene[g]["delta_prog_vs_esc"]) for g in MCSC_CORE_GENES if by_gene[g].get("present")
    ]
    early_gene_deltas = [
        float(by_gene[g]["delta_prog_vs_esc"]) for g in MCSC_EARLY_6 if by_gene[g].get("present")
    ]
    w_res = wilcoxon(mcsc_gene_deltas, alternative="greater")
    gene_wilcoxon_p = float(w_res.pvalue)
    n_early_up = sum(1 for d in early_gene_deltas if d > 0.0)
    m1a_pass = bool(
        delta_mcsc_prog_esc > 0.30
        and delta_early_prog_esc > 0.50
        and n_early_up >= 4
        and gene_wilcoxon_p < 0.05
    )

    # M1b: Mature > Progenitor on MEL_DIFF (larger maturation step than MCSC_CORE)
    mel_prog = [float(r["mel_diff_mean_log2"]) for r in prog_rows]
    mel_mat_all = [float(r["mel_diff_mean_log2"]) for r in mat_all_rows]
    mel_mat_wt = [float(r["mel_diff_mean_log2"]) for r in mat_wt_rows]
    mcsc_mat_all = [float(r["mcsc_core_mean_log2"]) for r in mat_all_rows]

    _, mel_p_all, mel_auroc_all = _mw_greater(mel_mat_all, mel_prog)
    _, mel_p_wt, mel_auroc_wt = _mw_greater(mel_mat_wt, mel_prog)
    delta_mel_mat_prog = statistics.fmean(mel_mat_all) - statistics.fmean(mel_prog)
    delta_mcsc_mat_prog = statistics.fmean(mcsc_mat_all) - statistics.fmean(mcsc_prog)
    delta_mel_prog_esc = statistics.fmean(mel_prog) - statistics.fmean(
        [float(r["mel_diff_mean_log2"]) for r in esc_rows]
    )

    m1b_pass = bool(
        mel_auroc_all >= 0.90
        and mel_p_all < 0.01
        and delta_mel_mat_prog >= 1.50
        and delta_mel_mat_prog > delta_mcsc_mat_prog
    )

    # M1c: S1PR1 melanocyte-lineage negative control
    s1 = by_gene.get("S1PR1", {})
    m1c_pass = bool(
        (not s1.get("present"))
        or (
            abs(float(s1.get("delta_mature_vs_esc", 0.0))) < 1.0
            and abs(float(s1.get("delta_prog_vs_esc", 0.0))) < 1.0
        )
    )

    if m1a_pass and m1b_pass:
        verdict_m = "MCSC_PROGENITOR_VS_MELDIFF_MATURE_CONFIRMED"
    elif m1b_pass:
        verdict_m = "MELDIFF_MATURE_CONFIRMED_MCSC_LATE"
    else:
        verdict_m = "MELANOCYTE_STAGING_DISCORDANT"

    return {
        "cohort": "GSE45226",
        "pmid": "23583175",
        "platform": "GPL10904 (Illumina HumanHT-12 v4)",
        "detected_scale": scale,
        "median_positive_signal": round(med_pos, 4),
        "n_mapped_genes": len(next(iter(sample_log2.values()))),
        "group_counts": {
            "ESC": len(esc_rows),
            "Progenitor": len(prog_rows),
            "Mature_All": len(mat_all_rows),
            "Mature_WT": len(mat_wt_rows),
        },
        "m1a_progenitor_activation": {
            "mcsc_core_esc_mean": round(statistics.fmean(mcsc_esc), 4),
            "mcsc_core_prog_mean": round(statistics.fmean(mcsc_prog), 4),
            "delta_mcsc_prog_vs_esc": round(delta_mcsc_prog_esc, 4),
            "mcsc_early6_esc_mean": round(statistics.fmean(early_esc), 4),
            "mcsc_early6_prog_mean": round(statistics.fmean(early_prog), 4),
            "delta_early6_prog_vs_esc": round(delta_early_prog_esc, 4),
            "n_early6_up": n_early_up,
            "mw_prog_vs_esc_auroc": round(mw_mcsc_prog_esc_auroc, 4),
            "mw_prog_vs_esc_p": round(mw_mcsc_prog_esc_p, 5),
            "gene_level_mcsc_wilcoxon_p": gene_wilcoxon_p,
            "pass": m1a_pass,
        },
        "m1b_terminal_pigment_specificity": {
            "mel_diff_esc_mean": round(
                statistics.fmean([float(r["mel_diff_mean_log2"]) for r in esc_rows]), 4
            ),
            "mel_diff_prog_mean": round(statistics.fmean(mel_prog), 4),
            "mel_diff_mature_all_mean": round(statistics.fmean(mel_mat_all), 4),
            "mel_diff_mature_wt_mean": round(statistics.fmean(mel_mat_wt), 4),
            "delta_mel_prog_vs_esc": round(delta_mel_prog_esc, 4),
            "delta_mel_mature_vs_prog": round(delta_mel_mat_prog, 4),
            "delta_mcsc_mature_vs_prog": round(delta_mcsc_mat_prog, 4),
            "mature_all_vs_prog_auroc": round(mel_auroc_all, 4),
            "mature_all_vs_prog_p": mel_p_all,
            "mature_wt_vs_prog_auroc": round(mel_auroc_wt, 4),
            "mature_wt_vs_prog_p": mel_p_wt,
            "pass": m1b_pass,
        },
        "m1c_s1pr1_negative_control": {
            "s1pr1": s1,
            "pass": m1c_pass,
        },
        "verdict": verdict_m,
        "per_gene": per_gene,
        "per_sample": per_sample,
    }


# ---------------------------------------------------------------------------
# Arm C: GSE31641 — Chemical-Vitiligo Phenolic Stress (4-TBP & MBEH)
# ---------------------------------------------------------------------------


def evaluate_arm_c_gse31641(matrix_gz_path: Path, gpl570_annot_gz_path: Path) -> dict[str, Any]:
    """Run locked Arm C (C1, C2a, C2b, C2c) on GSE31641."""
    probe_map = parse_platform_probe_map(gpl570_annot_gz_path)
    sample_log2, scale, med_pos = load_series_matrix_log2(matrix_gz_path, probe_map)

    ctrl = sample_log2["GSM785853"]
    tbp_3, tbp_6, tbp_24 = (
        sample_log2["GSM785854"],
        sample_log2["GSM785855"],
        sample_log2["GSM785856"],
    )
    mbeh_3, mbeh_6, mbeh_24 = (
        sample_log2["GSM785857"],
        sample_log2["GSM785858"],
        sample_log2["GSM785859"],
    )

    all_tracked = tuple(
        dict.fromkeys(
            (
                *UPR_STRESS_8,
                *MEL_DIFF_GENES,
                *MCSC_CORE_GENES,
                *IFN_JAK_MODULE,
                *CHEM_MECHANISM_TARGETS,
            )
        )
    )

    per_gene: dict[str, dict[str, Any]] = {}
    tbp_late_vec: list[float] = []
    mbeh_late_vec: list[float] = []
    for g in all_tracked:
        if g not in ctrl:
            per_gene[g] = {"gene": g, "present": False}
            continue
        c0 = ctrl[g]
        d_tbp_3 = tbp_3[g] - c0
        d_tbp_6 = tbp_6[g] - c0
        d_tbp_24 = tbp_24[g] - c0
        d_tbp_late = 0.5 * (d_tbp_6 + d_tbp_24)
        d_mbeh_3 = mbeh_3[g] - c0
        d_mbeh_6 = mbeh_6[g] - c0
        d_mbeh_24 = mbeh_24[g] - c0
        d_mbeh_late = 0.5 * (d_mbeh_6 + d_mbeh_24)
        tbp_late_vec.append(d_tbp_late)
        mbeh_late_vec.append(d_mbeh_late)
        per_gene[g] = {
            "gene": g,
            "present": True,
            "ctrl_0h_log2": round(c0, 4),
            "tbp_3h_lfc": round(d_tbp_3, 4),
            "tbp_6h_lfc": round(d_tbp_6, 4),
            "tbp_24h_lfc": round(d_tbp_24, 4),
            "tbp_late_mean_lfc": round(d_tbp_late, 4),
            "mbeh_3h_lfc": round(d_mbeh_3, 4),
            "mbeh_6h_lfc": round(d_mbeh_6, 4),
            "mbeh_24h_lfc": round(d_mbeh_24, 4),
            "mbeh_late_mean_lfc": round(d_mbeh_late, 4),
        }

    def _panel_summary(panel: tuple[str, ...]) -> dict[str, Any]:
        present = [per_gene[g] for g in panel if per_gene[g].get("present")]
        tbp_l = [float(r["tbp_late_mean_lfc"]) for r in present]
        mbeh_l = [float(r["mbeh_late_mean_lfc"]) for r in present]
        tbp_24_l = [float(r["tbp_24h_lfc"]) for r in present]
        mbeh_24_l = [float(r["mbeh_24h_lfc"]) for r in present]
        return {
            "n_found": len(present),
            "n_total": len(panel),
            "tbp_late_mean_lfc": round(statistics.fmean(tbp_l), 4) if tbp_l else 0.0,
            "mbeh_late_mean_lfc": round(statistics.fmean(mbeh_l), 4) if mbeh_l else 0.0,
            "tbp_24h_mean_lfc": round(statistics.fmean(tbp_24_l), 4) if tbp_24_l else 0.0,
            "mbeh_24h_mean_lfc": round(statistics.fmean(mbeh_24_l), 4) if mbeh_24_l else 0.0,
            "tbp_n_up": sum(1 for v in tbp_l if v > 0.0),
            "mbeh_n_up": sum(1 for v in mbeh_l if v > 0.0),
            "tbp_n_down": sum(1 for v in tbp_l if v < 0.0),
            "mbeh_n_down": sum(1 for v in mbeh_l if v < 0.0),
        }

    upr = _panel_summary(UPR_STRESS_8)
    mel = _panel_summary(MEL_DIFF_GENES)
    mcsc = _panel_summary(MCSC_CORE_GENES)
    ifn = _panel_summary(IFN_JAK_MODULE)

    pr = pearsonr(tbp_late_vec, mbeh_late_vec)
    r_agents = float(pr.statistic)
    p_agents = float(pr.pvalue)

    c1_pass = bool(
        float(upr["tbp_late_mean_lfc"]) >= 0.80
        and float(upr["mbeh_late_mean_lfc"]) >= 0.80
        and int(upr["tbp_n_up"]) >= 6
        and int(upr["mbeh_n_up"]) >= 6
        and r_agents >= 0.60
    )

    pde4b = per_gene["PDE4B"]
    c2a_convergent = bool(
        pde4b.get("present")
        and float(pde4b["tbp_late_mean_lfc"]) >= 1.0
        and float(pde4b["mbeh_late_mean_lfc"]) >= 1.0
    )
    c2a_verdict = (
        "PDE4B_CONVERGENT_IFN_AND_PHENOL"
        if c2a_convergent
        else "PDE4B_IFN_SPECIFIC_NOT_PHENOL_DRIVEN"
    )

    c2b_ifn = bool(
        float(ifn["tbp_late_mean_lfc"]) >= 1.0 and float(ifn["mbeh_late_mean_lfc"]) >= 1.0
    )
    c2b_verdict = (
        "PHENOL_ACTIVATES_CELL_INTRINSIC_IFN" if c2b_ifn else "PHENOL_UPR_INDEPENDENT_OF_IFN_JAK"
    )

    s1 = per_gene["S1PR1"]
    s1pr1_neg_pass = bool(
        (not s1.get("present"))
        or (
            abs(float(s1["tbp_late_mean_lfc"])) < 1.0 and abs(float(s1["mbeh_late_mean_lfc"])) < 1.0
        )
    )

    return {
        "cohort": "GSE31641",
        "platform": "GPL570 (Affymetrix HG-U133 Plus 2.0)",
        "design": "Primary neonatal human epidermal melanocytes +/- 250 uM 4-TBP or MBEH (3/6/24 h vs 0 h; n=1/timepoint)",
        "detected_scale": scale,
        "median_positive_signal": round(med_pos, 4),
        "n_mapped_genes": len(ctrl),
        "c1_upr_stress_positive_control": {
            "upr_stress_8": upr,
            "cross_agent_pearson_r": round(r_agents, 4),
            "cross_agent_pearson_p": p_agents,
            "n_tracked_genes_correlated": len(tbp_late_vec),
            "pass": c1_pass,
            "verdict": "PHENOL_UPR_POSITIVE_CONTROL_CONFIRMED"
            if c1_pass
            else "PHENOL_UPR_CONTROL_WEAK_OR_DISCORDANT",
        },
        "c2_mechanistic_comparison_vs_ifng": {
            "c2a_pde4b_verdict": c2a_verdict,
            "c2b_ifn_jak_verdict": c2b_verdict,
            "mel_diff": mel,
            "mcsc_core": mcsc,
            "ifn_jak_module": ifn,
            "s1pr1_negative_control_pass": s1pr1_neg_pass,
            "mechanism_targets": {g: per_gene[g] for g in CHEM_MECHANISM_TARGETS},
            "upr_stress_genes": {g: per_gene[g] for g in UPR_STRESS_8},
        },
    }


def run_melanocyte_staging_phenol_validation(
    geo_dir: Path = DEFAULT_GEO_DIR,
    *,
    prereg_doc: Path = DEFAULT_PREREG_DOC,
    prereg_seal: Path = DEFAULT_PREREG_SEAL,
) -> dict[str, Any]:
    """Verify Seal #19 and run locked Arms M and C."""
    seal = verify_prereg_seal(prereg_doc, prereg_seal)
    if not seal["verified"]:
        raise RuntimeError(f"Pre-registration seal verification failed: {seal}")

    arm_m = evaluate_arm_m_gse45226(
        geo_dir / "GSE45226" / "GSE45226_series_matrix.txt.gz",
        geo_dir / "GSE45226" / "GPL10904.soft.gz",
    )
    gpl570_path = geo_dir / "GSE31641" / "GPL570.annot.gz"
    if not gpl570_path.is_file():
        gpl570_path = geo_dir / "platforms" / "GPL570.annot.gz"
    arm_c = evaluate_arm_c_gse31641(
        geo_dir / "GSE31641" / "GSE31641_series_matrix.txt.gz",
        gpl570_path,
    )

    return {
        "preregistration_id": "PREREG-MELANOCYTE-STAGING-PHENOL-2026-V1",
        "generated_at": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "seal": seal,
        "decision": {
            "arm_m_staging_verdict": arm_m["verdict"],
            "arm_m_s1pr1_neg_pass": arm_m["m1c_s1pr1_negative_control"]["pass"],
            "arm_c_upr_control_verdict": arm_c["c1_upr_stress_positive_control"]["verdict"],
            "arm_c_pde4b_verdict": arm_c["c2_mechanistic_comparison_vs_ifng"]["c2a_pde4b_verdict"],
            "arm_c_ifn_verdict": arm_c["c2_mechanistic_comparison_vs_ifng"]["c2b_ifn_jak_verdict"],
            "arm_c_s1pr1_neg_pass": arm_c["c2_mechanistic_comparison_vs_ifng"][
                "s1pr1_negative_control_pass"
            ],
        },
        "arm_m_gse45226_staging": arm_m,
        "arm_c_gse31641_phenol": arm_c,
    }


def write_validation_json(payload: dict[str, Any], out_path: Path = DEFAULT_OUTPUT_JSON) -> Path:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    out_path.write_text(text, encoding="utf-8")
    return out_path
