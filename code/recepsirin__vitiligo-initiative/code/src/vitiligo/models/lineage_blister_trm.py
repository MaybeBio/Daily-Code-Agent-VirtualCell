"""Pre-registered lineage specificity, suction-blister proteomics, and endothelium-free S_TRM validation (Seal #20).

Implements ``PREREG-LINEAGE-BLISTER-TRM-SPECIFICITY-2026-V1`` (cryptographically sealed in
``forecasts/lineage-blister-trm-specificity-preregistration.sha256`` before downloading or
inspecting any numeric data) across three untouched GEO cohorts (106 total samples):

- **Arm L (`GSE45223`, `GPL10904`, `n = 36` human samples):** WA09 hESC differentiation
  timecourse comparing CNS neuroectoderm (`DSi`), Neural Crest (`NC`), and Melanocyte
  commitment (`BE`) in triplicate (`SD26, SD27, SD28`). Tests whether locked 12-gene
  ``MCSC_CORE`` and ``MEL_DIFF`` selectively separate melanocyte/neural-crest lineages
  from CNS neuroectoderm, plus 8th ``S1PR1`` negative-control check.
- **Arm P (`GSE182301`, `GPL30526`, `n = 38` human samples):** UMass Richmond suction-blister
  interstitial skin fluid Olink proteomics (`184` assays across Inflammation + Neuro
  Exploratory panels, stored as raw Fluidigm ``Ct`` where ``log2_abundance = -Ct``) across
  matched Lesional vs Non-Lesional interface-dermatitis pairs (`CLE + DM`), Healthy controls,
  and an intra-patient human vitiligo + CLE donor (`VB127`, strictly labeled ``n = 1``).
- **Arm T (`GSE169237`, `GPL19057`, `n = 32` mouse samples):** FACS-sorted melanocyte-reactive
  ``Pmel`` CD8+ T cells across 8 organs (`Skin`, `Mem_LN`, `Spleen`, `Naive`, `Lung`, `Liver`,
  `TIL`, `TDLN_D12`; ``n = 4`` each; zero vascular endothelial cells). Tests unmodified sealed
  17-gene ``S_TRM`` (``2c102804``) via exact 1-to-1 mouse orthologs to complete the causal
  double dissociation against endothelial-confounded whole skin.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import math
import re
import statistics
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from scipy.stats import mannwhitneyu, wilcoxon

from vitiligo.models.follicular_score import MCSC_CORE_GENES, MEL_DIFF_GENES
from vitiligo.models.melanocyte_staging_phenol import (
    MCSC_EARLY_6,
    load_series_matrix_log2,
    parse_platform_probe_map,
)
from vitiligo.models.trm_score import (
    CIRCULATING_EGRESS_GENES,
    HOUSEKEEPING_GENES,
    TRM_CORE_GENES,
    compute_trm_score,
)

DEFAULT_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_GEO_DIR = DEFAULT_ROOT / "data" / "geo"
DEFAULT_PREREG_DOC = (
    DEFAULT_ROOT / "docs/durability/lineage-blister-trm-specificity-preregistration.md"
)
DEFAULT_PREREG_SEAL = (
    DEFAULT_ROOT / "forecasts/lineage-blister-trm-specificity-preregistration.sha256"
)
DEFAULT_OUTPUT_JSON = (
    DEFAULT_ROOT / "docs/durability/data/lineage-blister-trm-specificity-validation.json"
)

# Canonical 1-to-1 mouse ortholog symbols for sealed 17-gene S_TRM (2c102804)
MOUSE_TO_HUMAN_STRM: dict[str, str] = {
    "CD8A": "CD8A",
    "CD8B1": "CD8B",
    "CD8B": "CD8B",
    "ITGAE": "ITGAE",
    "CD69": "CD69",
    "CXCR6": "CXCR6",
    "IL2RB": "IL2RB",
    "IL15RA": "IL15RA",
    "GZMB": "GZMB",
    "PRF1": "PRF1",
    "CXCL9": "CXCL9",
    "CXCL10": "CXCL10",
    "CCR7": "CCR7",
    "SELL": "SELL",
    "S1PR1": "S1PR1",
    "ACTB": "ACTB",
    "GAPDH": "GAPDH",
    "RPLP0": "RPLP0",
}

ARM_T_SECONDARY_GENES: tuple[str, ...] = (
    "IFNG",
    "TNF",
    "IL7R",
    "IL2RB",
    "IL2RG",
    "IL15RA",
    "PDCD1",
    "HAVCR2",
    "TOX",
    "ZFP683",
    "RUNX3",
    "PRDM1",
    "KLF2",
    "TCF7",
)

# Primary & secondary Olink protein assays in GSE182301 (canonical normalized keys -> label)
IFN_BLISTER_CORE_ASSAYS: tuple[str, ...] = ("CXCL9", "CXCL10", "CXCL11", "IFN-gamma")
BLISTER_TRACKED_ASSAYS: tuple[str, ...] = (
    "CXCL9",
    "CXCL10",
    "CXCL11",
    "IFN-gamma",
    "IL15",
    "IL-15RA",
    "IL7",
    "IL-2RB",
    "CD8A",
    "PD-L1",
    "IL8",
    "IL18",
    "IL6",
    "TNF",
    "CCL19",
    "GPNMB",
    "BST2",
    "GBP2",
    "IFI30",
)

# Exact sample metadata map for GSE45223 (36 WA09 samples: replicate, condition, day)
GSE45223_SAMPLES: dict[str, tuple[str, str, int]] = {
    "GSM1099386": ("SD26", "ESC", 0),
    "GSM1099387": ("SD26", "ESC", 1),
    "GSM1099388": ("SD26", "DSi", 3),
    "GSM1099389": ("SD26", "NC", 3),
    "GSM1099390": ("SD26", "DSi", 6),
    "GSM1099391": ("SD26", "NC", 6),
    "GSM1099392": ("SD26", "DSi", 8),
    "GSM1099393": ("SD26", "NC", 8),
    "GSM1099394": ("SD26", "BE", 8),
    "GSM1099395": ("SD26", "DSi", 11),
    "GSM1099396": ("SD26", "NC", 11),
    "GSM1099397": ("SD26", "BE", 11),
    "GSM1099398": ("SD27", "ESC", 0),
    "GSM1099399": ("SD27", "ESC", 1),
    "GSM1099400": ("SD27", "DSi", 3),
    "GSM1099401": ("SD27", "NC", 3),
    "GSM1099402": ("SD27", "DSi", 6),
    "GSM1099403": ("SD27", "NC", 6),
    "GSM1099404": ("SD27", "DSi", 8),
    "GSM1099405": ("SD27", "NC", 8),
    "GSM1099406": ("SD27", "BE", 8),
    "GSM1099407": ("SD27", "DSi", 11),
    "GSM1099408": ("SD27", "NC", 11),
    "GSM1099409": ("SD27", "BE", 11),
    "GSM1099410": ("SD28", "ESC", 0),
    "GSM1099411": ("SD28", "ESC", 1),
    "GSM1099412": ("SD28", "DSi", 3),
    "GSM1099413": ("SD28", "NC", 3),
    "GSM1099414": ("SD28", "DSi", 6),
    "GSM1099415": ("SD28", "NC", 6),
    "GSM1099416": ("SD28", "DSi", 8),
    "GSM1099417": ("SD28", "NC", 8),
    "GSM1099418": ("SD28", "BE", 8),
    "GSM1099419": ("SD28", "DSi", 11),
    "GSM1099420": ("SD28", "NC", 11),
    "GSM1099421": ("SD28", "BE", 11),
}

# Exact sample map for GSE182301 Olink blister fluid CSV -> (pair_key, disease, location, is_hem)
GSE182301_SAMPLE_META: dict[str, tuple[str, str, str, bool]] = {
    "CL 190 L 031020 BF": ("CL190_031020", "CLE", "L", False),
    "CL190 NL 031020 BF": ("CL190_031020", "CLE", "NL", False),
    "CL143 L BF": ("CL143", "CLE", "L", False),
    "CL143 NL BF": ("CL143", "CLE", "NL", False),
    "CL143 NL Hem BF": ("CL143_HEM", "CLE", "NL_HEM", True),
    "CL179 L BF_1": ("CL179", "CLE", "L", False),
    "CL179 L BF_2": ("CL179", "CLE", "L", False),
    "CL179 NL BF_1": ("CL179", "CLE", "NL", False),
    "CL179 NL BF_2": ("CL179", "CLE", "NL", False),
    "CL067 L1 BF": ("CL067", "CLE", "L", False),
    "CL067 L2 BF": ("CL067", "CLE", "L", False),
    "CL067 NL BF": ("CL067", "CLE", "NL", False),
    "VB067 L BF": ("VB067", "CLE", "L", False),
    "VB067 NL BF": ("VB067", "CLE", "NL", False),
    "VB127 LL BF": ("VB127_CLE", "CLE", "L", False),
    "VB127 VL BF": ("VB127_VIT", "Vitiligo", "L", False),
    "VB127 NL BF": ("VB127_CLE", "CLE/Vitiligo", "NL", False),
    "DM 154 L BF": ("DM154", "DM", "L", False),
    "DM 154 NL BF": ("DM154", "DM", "NL", False),
    "DM 178 L 031020 BF": ("DM178_031020", "DM", "L", False),
    "DM178 NL 031020 BF": ("DM178_031020", "DM", "NL", False),
    "DM 178 L 101719 BF": ("DM178_101719", "DM", "L", False),
    "DM178 NL 101719 BF": ("DM178_101719", "DM", "NL", False),
    "DM158 L BF": ("DM158", "DM", "L", False),
    "DM 158 NL BF": ("DM158", "DM", "NL", False),
    "DM 193 L 081720 BF": ("DM193_081720", "DM", "L", False),
    "DM193 NL 081720 BF": ("DM193_081720", "DM", "NL", False),
    "DM145 L 011419 BF": ("DM145_011419", "DM", "L", False),
    "DM145 NL 011419 BF": ("DM145_011419", "DM", "NL", False),
    "VB175 L BF": ("VB175", "Morphea", "L", False),
    "VB175 NL BF": ("VB175", "Morphea", "NL", False),
    "VB194 L BF": ("VB194", "UV", "L", False),
    "VB194 NL BF": ("VB194", "UV", "NL", False),
    "CB 035 BF": ("CB035", "Healthy", "HC", False),
    "CB 036 BF": ("CB036", "Healthy", "HC", False),
    "CB 049 020620 BF": ("CB049", "Healthy", "HC", False),
}


def verify_prereg_seal(
    doc_path: Path = DEFAULT_PREREG_DOC,
    seal_path: Path = DEFAULT_PREREG_SEAL,
) -> dict[str, Any]:
    """Verify the SHA-256 cryptographic seal of Pre-Registration #20."""
    text = doc_path.read_text(encoding="utf-8")
    tokens = seal_path.read_text(encoding="utf-8").strip().split()
    sealed_hash = tokens[0] if tokens else ""
    sealed_at = tokens[-1] if len(tokens) >= 2 else ""
    original = re.sub(r"## Amendments\n\n[\s\S]*\Z", "## Amendments\n\nNone yet.\n", text)
    actual_hash = hashlib.sha256(original.encode("utf-8")).hexdigest()
    return {
        "document": doc_path.name,
        "sealed_sha256": sealed_hash,
        "actual_sha256": actual_hash,
        "sealed_at": sealed_at,
        "verified": actual_hash == sealed_hash,
    }


def _mw_greater(a: list[float], b: list[float]) -> tuple[float, float, float]:
    """Exact one-sided Mann-Whitney U test for a > b returning (u, p, auroc)."""
    res = mannwhitneyu(a, b, alternative="greater", method="exact")
    u = float(res.statistic)
    auroc = u / (len(a) * len(b))
    return u, float(res.pvalue), auroc


def _mw_less(a: list[float], b: list[float]) -> tuple[float, float, float]:
    """Exact one-sided Mann-Whitney U test for a < b returning (u_b_gt_a, p, auroc_b_gt_a)."""
    return _mw_greater(b, a)


def _mean_genes(gmap: dict[str, float], genes: tuple[str, ...]) -> float:
    vals = [gmap[g] for g in genes if g in gmap]
    if not vals:
        return math.nan
    return statistics.fmean(vals)


def _norm_assay_key(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "", name).upper()


def evaluate_gse45223_lineage(
    matrix_gz_path: Path,
    platform_gz_path: Path,
) -> dict[str, Any]:
    """Evaluate Arm L (GSE45223): human melanocyte/NC vs CNS neuroectoderm lineage specificity."""
    probe_map = parse_platform_probe_map(platform_gz_path)
    sample_genes, scale, med_pos = load_series_matrix_log2(matrix_gz_path, probe_map)

    per_sample: list[dict[str, Any]] = []
    by_cond_day: dict[str, list[dict[str, Any]]] = {}

    for gsm, (rep, cond, day) in GSE45223_SAMPLES.items():
        if gsm not in sample_genes:
            continue
        gm = sample_genes[gsm]
        row = {
            "gsm": gsm,
            "replicate": rep,
            "condition": cond,
            "day": day,
            "group": f"{cond}_d{day}",
            "mcsc_core_mean_log2": round(_mean_genes(gm, MCSC_CORE_GENES), 4),
            "mcsc_early6_mean_log2": round(_mean_genes(gm, MCSC_EARLY_6), 4),
            "mel_diff_mean_log2": round(_mean_genes(gm, MEL_DIFF_GENES), 4),
            "s1pr1_log2": round(gm["S1PR1"], 4) if "S1PR1" in gm else None,
            "pde4b_log2": round(gm["PDE4B"], 4) if "PDE4B" in gm else None,
            "itga6_log2": round(gm["ITGA6"], 4) if "ITGA6" in gm else None,
        }
        per_sample.append(row)
        by_cond_day.setdefault(f"{cond}_d{day}", []).append(row)

    def _vals(cond: str, days: tuple[int, ...], field: str) -> list[float]:
        return [
            float(r[field])
            for r in per_sample
            if r["condition"] == cond and int(r["day"]) in days and r[field] is not None
        ]

    # L1: MCSC_CORE BE_d8_d11 vs DSi_d8_d11 & day-11 gene-level count
    be_mcsc = _vals("BE", (8, 11), "mcsc_core_mean_log2")
    nc_mcsc = _vals("NC", (8, 11), "mcsc_core_mean_log2")
    dsi_mcsc = _vals("DSi", (8, 11), "mcsc_core_mean_log2")
    be11_mcsc = _vals("BE", (11,), "mcsc_core_mean_log2")
    nc11_mcsc = _vals("NC", (11,), "mcsc_core_mean_log2")
    dsi11_mcsc = _vals("DSi", (11,), "mcsc_core_mean_log2")

    delta_be_vs_dsi = statistics.fmean(be_mcsc) - statistics.fmean(dsi_mcsc)
    delta_nc_vs_dsi = statistics.fmean(nc_mcsc) - statistics.fmean(dsi_mcsc)
    delta_be_vs_nc = statistics.fmean(be_mcsc) - statistics.fmean(nc_mcsc)
    _, p_l1_be_dsi, auroc_l1_be_dsi = _mw_greater(be_mcsc, dsi_mcsc)
    _, p_l1_nc_dsi, auroc_l1_nc_dsi = _mw_greater(nc_mcsc, dsi_mcsc)
    _, p_l1_be_nc, auroc_l1_be_nc = _mw_greater(be_mcsc, nc_mcsc)

    be11_gsms = [g for g, (_, c, d) in GSE45223_SAMPLES.items() if c == "BE" and d == 11]
    nc11_gsms = [g for g, (_, c, d) in GSE45223_SAMPLES.items() if c == "NC" and d == 11]
    dsi11_gsms = [g for g, (_, c, d) in GSE45223_SAMPLES.items() if c == "DSi" and d == 11]
    esc0_gsms = [g for g, (_, c, d) in GSE45223_SAMPLES.items() if c == "ESC" and d == 0]

    per_gene_d11: list[dict[str, Any]] = []
    n_mcsc_be11_gt_dsi11 = 0
    for gene in (*MCSC_CORE_GENES, *MEL_DIFF_GENES, "S1PR1", "PDE4B", "ITGA6"):
        if gene not in sample_genes[be11_gsms[0]]:
            continue
        m_esc0 = statistics.fmean(sample_genes[g][gene] for g in esc0_gsms)
        m_dsi11 = statistics.fmean(sample_genes[g][gene] for g in dsi11_gsms)
        m_nc11 = statistics.fmean(sample_genes[g][gene] for g in nc11_gsms)
        m_be11 = statistics.fmean(sample_genes[g][gene] for g in be11_gsms)
        if gene in MCSC_CORE_GENES and m_be11 > m_dsi11:
            n_mcsc_be11_gt_dsi11 += 1
        per_gene_d11.append(
            {
                "gene": gene,
                "esc_d0_mean": round(m_esc0, 4),
                "dsi_d11_mean": round(m_dsi11, 4),
                "nc_d11_mean": round(m_nc11, 4),
                "be_d11_mean": round(m_be11, 4),
                "delta_be11_minus_dsi11": round(m_be11 - m_dsi11, 4),
                "delta_be11_minus_nc11": round(m_be11 - m_nc11, 4),
                "delta_be11_minus_esc0": round(m_be11 - m_esc0, 4),
            }
        )

    l1_pass = (
        delta_be_vs_dsi >= 0.50
        and p_l1_be_dsi < 0.01
        and auroc_l1_be_dsi >= 0.90
        and statistics.fmean(be11_mcsc) > statistics.fmean(dsi11_mcsc)
        and n_mcsc_be11_gt_dsi11 >= 8
    )

    # L2: MEL_DIFF BE_d8_d11 vs DSi_d8_d11 and NC_d8_d11
    be_mel = _vals("BE", (8, 11), "mel_diff_mean_log2")
    nc_mel = _vals("NC", (8, 11), "mel_diff_mean_log2")
    dsi_mel = _vals("DSi", (8, 11), "mel_diff_mean_log2")
    delta_mel_be_dsi = statistics.fmean(be_mel) - statistics.fmean(dsi_mel)
    delta_mel_be_nc = statistics.fmean(be_mel) - statistics.fmean(nc_mel)
    _, p_l2_be_dsi, auroc_l2_be_dsi = _mw_greater(be_mel, dsi_mel)
    _, p_l2_be_nc, auroc_l2_be_nc = _mw_greater(be_mel, nc_mel)
    l2_pass = (
        delta_mel_be_dsi >= 1.00
        and p_l2_be_dsi < 0.01
        and delta_mel_be_nc >= 0.50
        and p_l2_be_nc < 0.05
    )

    # L3: S1PR1 negative control (8th context)
    esc0_s1 = _vals("ESC", (0,), "s1pr1_log2")
    be11_s1 = _vals("BE", (11,), "s1pr1_log2")
    be_s1 = _vals("BE", (8, 11), "s1pr1_log2")
    dsi_s1 = _vals("DSi", (8, 11), "s1pr1_log2")
    delta_s1_be11_esc0 = statistics.fmean(be11_s1) - statistics.fmean(esc0_s1)
    delta_s1_be_dsi = statistics.fmean(be_s1) - statistics.fmean(dsi_s1)
    l3_pass = abs(delta_s1_be11_esc0) < 0.50 and abs(delta_s1_be_dsi) < 0.50

    timecourse: list[dict[str, Any]] = []
    for cond, day in (
        ("ESC", 0),
        ("ESC", 1),
        ("DSi", 3),
        ("NC", 3),
        ("DSi", 6),
        ("NC", 6),
        ("DSi", 8),
        ("NC", 8),
        ("BE", 8),
        ("DSi", 11),
        ("NC", 11),
        ("BE", 11),
    ):
        grp = by_cond_day.get(f"{cond}_d{day}", [])
        if not grp:
            continue
        timecourse.append(
            {
                "condition": cond,
                "day": day,
                "n": len(grp),
                "mcsc_core_mean": round(
                    statistics.fmean(float(r["mcsc_core_mean_log2"]) for r in grp), 4
                ),
                "mcsc_early6_mean": round(
                    statistics.fmean(float(r["mcsc_early6_mean_log2"]) for r in grp), 4
                ),
                "mel_diff_mean": round(
                    statistics.fmean(float(r["mel_diff_mean_log2"]) for r in grp), 4
                ),
                "s1pr1_mean": round(statistics.fmean(float(r["s1pr1_log2"]) for r in grp), 4),
            }
        )

    return {
        "cohort": "GSE45223",
        "platform": "GPL10904 (Illumina HumanHT-12 v4)",
        "detected_scale": scale,
        "median_positive_signal": round(med_pos, 4),
        "n_samples": len(per_sample),
        "l1_mcsc_lineage_specificity": {
            "be_d8_d11_mean": round(statistics.fmean(be_mcsc), 4),
            "nc_d8_d11_mean": round(statistics.fmean(nc_mcsc), 4),
            "dsi_d8_d11_mean": round(statistics.fmean(dsi_mcsc), 4),
            "be_d11_mean": round(statistics.fmean(be11_mcsc), 4),
            "nc_d11_mean": round(statistics.fmean(nc11_mcsc), 4),
            "dsi_d11_mean": round(statistics.fmean(dsi11_mcsc), 4),
            "delta_be_minus_dsi": round(delta_be_vs_dsi, 4),
            "delta_nc_minus_dsi": round(delta_nc_vs_dsi, 4),
            "delta_be_minus_nc": round(delta_be_vs_nc, 4),
            "auroc_be_vs_dsi": round(auroc_l1_be_dsi, 4),
            "p_be_gt_dsi": p_l1_be_dsi,
            "auroc_nc_vs_dsi": round(auroc_l1_nc_dsi, 4),
            "p_nc_gt_dsi": p_l1_nc_dsi,
            "auroc_be_vs_nc": round(auroc_l1_be_nc, 4),
            "p_be_gt_nc": p_l1_be_nc,
            "n_mcsc_genes_be11_gt_dsi11": n_mcsc_be11_gt_dsi11,
            "total_mcsc_genes": len(MCSC_CORE_GENES),
            "pass": l1_pass,
            "verdict": (
                "MCSC_MELANOCYTE_LINEAGE_SPECIFIC" if l1_pass else "MCSC_NONSPECIFIC_NEUROECTODERM"
            ),
        },
        "l2_meldiff_be_specificity": {
            "be_d8_d11_mean": round(statistics.fmean(be_mel), 4),
            "nc_d8_d11_mean": round(statistics.fmean(nc_mel), 4),
            "dsi_d8_d11_mean": round(statistics.fmean(dsi_mel), 4),
            "delta_be_minus_dsi": round(delta_mel_be_dsi, 4),
            "delta_be_minus_nc": round(delta_mel_be_nc, 4),
            "auroc_be_vs_dsi": round(auroc_l2_be_dsi, 4),
            "p_be_gt_dsi": p_l2_be_dsi,
            "auroc_be_vs_nc": round(auroc_l2_be_nc, 4),
            "p_be_gt_nc": p_l2_be_nc,
            "pass": l2_pass,
            "verdict": (
                "MELDIFF_BE_COMMITMENT_SPECIFIC" if l2_pass else "MELDIFF_EARLY_OR_SHARED_NC"
            ),
        },
        "l3_s1pr1_negative_control": {
            "esc_d0_mean": round(statistics.fmean(esc0_s1), 4),
            "be_d11_mean": round(statistics.fmean(be11_s1), 4),
            "be_d8_d11_mean": round(statistics.fmean(be_s1), 4),
            "dsi_d8_d11_mean": round(statistics.fmean(dsi_s1), 4),
            "delta_be11_minus_esc0": round(delta_s1_be11_esc0, 4),
            "delta_be_minus_dsi": round(delta_s1_be_dsi, 4),
            "pass": l3_pass,
        },
        "timecourse": timecourse,
        "per_gene_d11": per_gene_d11,
        "per_sample": per_sample,
    }


def parse_olink_ct_csv(csv_gz_path: Path) -> tuple[list[str], dict[str, dict[str, float]]]:
    """Parse Olink Ct CSV into ``sample_name -> assay_name -> log2_abundance (-Ct)``.

    Per Amendment 1, Olink PEA Fluidigm qPCR Ct is inversely proportional to log2 protein
    abundance, so ``abundance_log2 = -Ct`` (higher value = higher protein concentration).
    """
    with gzip.open(csv_gz_path, "rt", encoding="utf-8-sig", errors="replace") as fh:
        rows = list(csv.reader(fh))

    assay_row_idx = -1
    for i, row in enumerate(rows[:10]):
        if row and row[0].strip().lower() == "assay":
            assay_row_idx = i
            break
    if assay_row_idx < 0:
        raise ValueError(f"Could not locate Assay header row in {csv_gz_path}")

    assay_names = [c.strip() for c in rows[assay_row_idx][1:]]
    # Skip Plate ID / blank trailing columns
    valid_cols: list[tuple[int, str]] = [
        (idx + 1, name)
        for idx, name in enumerate(assay_names)
        if name and name.lower() not in {"plate id", "qc warning"}
    ]

    sample_abund: dict[str, dict[str, float]] = {}
    for row in rows[assay_row_idx + 1 :]:
        if not row or not row[0].strip():
            continue
        sname = row[0].strip()
        if sname.lower() in {"uniprot id", "olinkid", "lod", "missing data freq."}:
            continue
        # Only data rows have numeric Ct entries
        abund_map: dict[str, float] = {}
        for col_idx, assay in valid_cols:
            if col_idx >= len(row):
                continue
            raw_s = row[col_idx].strip()
            if not raw_s:
                continue
            try:
                ct_val = float(raw_s)
            except ValueError:
                continue
            if math.isfinite(ct_val):
                # Negate Ct -> log2 relative protein abundance
                abund_map[assay] = -ct_val
        if abund_map:
            sample_abund[sname] = abund_map

    return [name for _, name in valid_cols], sample_abund


def evaluate_gse182301_blister_proteomics(csv_gz_path: Path) -> dict[str, Any]:
    """Evaluate Arm P (GSE182301): human suction-blister interstitial fluid Olink proteomics."""
    assays_all, sample_abund = parse_olink_ct_csv(csv_gz_path)
    norm_to_actual = {_norm_assay_key(a): a for a in assays_all}

    core_assays = [
        norm_to_actual[_norm_assay_key(a)]
        for a in IFN_BLISTER_CORE_ASSAYS
        if _norm_assay_key(a) in norm_to_actual
    ]
    tracked_assays = [
        norm_to_actual[_norm_assay_key(a)]
        for a in BLISTER_TRACKED_ASSAYS
        if _norm_assay_key(a) in norm_to_actual
    ]

    # Group samples by (pair_key, location) excluding Olink controls and hemorrhagic NL
    grouped: dict[tuple[str, str], list[dict[str, float]]] = {}
    pair_disease: dict[str, str] = {}
    healthy_profiles: list[dict[str, float]] = []
    hem_sample: dict[str, float] | None = None
    n_excluded_controls = 0

    for sname, amap in sample_abund.items():
        if sname.upper().startswith("CONTROL_SAMPLE"):
            n_excluded_controls += 1
            continue
        meta = GSE182301_SAMPLE_META.get(sname)
        if meta is None:
            continue
        pair_key, disease, loc, is_hem = meta
        if is_hem:
            hem_sample = amap
            continue
        if loc == "HC":
            healthy_profiles.append(amap)
            continue
        grouped.setdefault((pair_key, loc), []).append(amap)
        if pair_key not in pair_disease or loc == "L":
            pair_disease[pair_key] = disease

    def _collapse(maps: list[dict[str, float]]) -> dict[str, float]:
        keys = set().union(*maps)
        return {k: statistics.fmean(m[k] for m in maps if k in m) for k in keys}

    # Build matched (L, NL) pairs for CLE + DM interface dermatitis
    # Note: VB127 NL BF is shared between VB127_CLE (LL) and VB127_VIT (VL)
    matched_pairs: list[dict[str, Any]] = []
    cle_dm_pair_keys = sorted(
        k
        for k, dis in pair_disease.items()
        if dis in {"CLE", "DM"} and (k, "L") in grouped and (k, "NL") in grouped
    )
    for pk in cle_dm_pair_keys:
        prof_l = _collapse(grouped[(pk, "L")])
        prof_nl = _collapse(grouped[(pk, "NL")])
        core_l = statistics.fmean(prof_l[a] for a in core_assays if a in prof_l)
        core_nl = statistics.fmean(prof_nl[a] for a in core_assays if a in prof_nl)
        matched_pairs.append(
            {
                "pair_id": pk,
                "disease": pair_disease[pk],
                "ifn_core_l_neg_ct": round(core_l, 4),
                "ifn_core_nl_neg_ct": round(core_nl, 4),
                "delta_l_minus_nl": round(core_l - core_nl, 4),
                "l_gt_nl": core_l > core_nl,
                "prof_l": prof_l,
                "prof_nl": prof_nl,
            }
        )

    deltas = [float(p["delta_l_minus_nl"]) for p in matched_pairs]
    n_pairs = len(matched_pairs)
    n_l_gt_nl = sum(1 for p in matched_pairs if p["l_gt_nl"])
    med_delta = statistics.median(deltas)
    mean_delta = statistics.fmean(deltas)
    w_res = wilcoxon(deltas, alternative="greater", method="exact")
    w_p = float(w_res.pvalue)

    lesional_core_vals = [float(p["ifn_core_l_neg_ct"]) for p in matched_pairs]
    healthy_core_vals = [
        statistics.fmean(h[a] for a in core_assays if a in h) for h in healthy_profiles
    ]
    _, p_l_vs_hc, auroc_l_vs_hc = _mw_greater(lesional_core_vals, healthy_core_vals)

    p1_pass = (
        med_delta >= 1.00
        and w_p < 0.01
        and (n_l_gt_nl / max(n_pairs, 1)) >= 0.75
        and p_l_vs_hc < 0.05
    )

    # Per-protein summary across the matched CLE + DM pairs and Healthy controls
    per_protein: list[dict[str, Any]] = []
    for assay in tracked_assays:
        p_deltas = [
            float(p["prof_l"][assay]) - float(p["prof_nl"][assay])
            for p in matched_pairs
            if assay in p["prof_l"] and assay in p["prof_nl"]
        ]
        l_vals = [float(p["prof_l"][assay]) for p in matched_pairs if assay in p["prof_l"]]
        nl_vals = [float(p["prof_nl"][assay]) for p in matched_pairs if assay in p["prof_nl"]]
        hc_vals = [float(h[assay]) for h in healthy_profiles if assay in h]
        if not p_deltas:
            continue
        wp = float(wilcoxon(p_deltas, alternative="greater", method="exact").pvalue)
        per_protein.append(
            {
                "assay": assay,
                "n_pairs": len(p_deltas),
                "mean_l_neg_ct": round(statistics.fmean(l_vals), 4),
                "mean_nl_neg_ct": round(statistics.fmean(nl_vals), 4),
                "mean_hc_neg_ct": round(statistics.fmean(hc_vals), 4) if hc_vals else None,
                "median_delta_l_minus_nl": round(statistics.median(p_deltas), 4),
                "mean_delta_l_minus_nl": round(statistics.fmean(p_deltas), 4),
                "n_l_gt_nl": sum(1 for d in p_deltas if d > 0.0),
                "wilcoxon_p_one_sided": wp,
            }
        )

    # Sensitivity check: CL143 NL vs CL143 NL Hem (hemorrhagic blister contamination)
    hem_sensitivity: dict[str, Any] | None = None
    if hem_sample is not None and ("CL143", "NL") in grouped and ("CL143", "L") in grouped:
        c143_nl = _collapse(grouped[("CL143", "NL")])
        c143_l = _collapse(grouped[("CL143", "L")])
        hem_sensitivity = {
            "cl143_l_ifn_core": round(statistics.fmean(c143_l[a] for a in core_assays), 4),
            "cl143_nl_clean_ifn_core": round(statistics.fmean(c143_nl[a] for a in core_assays), 4),
            "cl143_nl_hem_ifn_core": round(statistics.fmean(hem_sample[a] for a in core_assays), 4),
        }

    # P2: VB127 intra-patient human Vitiligo vs CLE vs Non-Lesional (strictly n=1 descriptive)
    vb_nl = _collapse(grouped[("VB127_CLE", "NL")])
    vb_vl = _collapse(grouped[("VB127_VIT", "L")])
    vb_ll = _collapse(grouped[("VB127_CLE", "L")])
    vb_vl_core = statistics.fmean(vb_vl[a] for a in core_assays if a in vb_vl)
    vb_ll_core = statistics.fmean(vb_ll[a] for a in core_assays if a in vb_ll)
    vb_nl_core = statistics.fmean(vb_nl[a] for a in core_assays if a in vb_nl)
    vb_vl_delta = vb_vl_core - vb_nl_core
    vb_ll_delta = vb_ll_core - vb_nl_core
    vb_per_protein = [
        {
            "assay": a,
            "nl_neg_ct": round(vb_nl[a], 4),
            "vitiligo_l_neg_ct": round(vb_vl[a], 4),
            "cle_l_neg_ct": round(vb_ll[a], 4),
            "delta_vit_minus_nl": round(vb_vl[a] - vb_nl[a], 4),
            "delta_cle_minus_nl": round(vb_ll[a] - vb_nl[a], 4),
        }
        for a in tracked_assays
        if a in vb_nl and a in vb_vl and a in vb_ll
    ]

    # Strip raw profiles from serialized matched_pairs
    pairs_out = [
        {k: v for k, v in p.items() if k not in {"prof_l", "prof_nl"}} for p in matched_pairs
    ]

    return {
        "cohort": "GSE182301",
        "platform": "GPL30526 (Olink Target 96 Inflammation + Neuro Exploratory; 184 assays)",
        "scale_convention": "Fluidigm qPCR Ct negated to log2 protein abundance (-Ct; Amendment 1)",
        "n_assays_parsed": len(assays_all),
        "n_excluded_olink_controls": n_excluded_controls,
        "n_healthy_controls": len(healthy_profiles),
        "ifn_blister_core_assays": core_assays,
        "p1_interface_dermatitis_paired": {
            "n_matched_pairs": n_pairs,
            "n_cle_pairs": sum(1 for p in matched_pairs if p["disease"] == "CLE"),
            "n_dm_pairs": sum(1 for p in matched_pairs if p["disease"] == "DM"),
            "n_l_gt_nl": n_l_gt_nl,
            "median_delta_l_minus_nl_log2": round(med_delta, 4),
            "mean_delta_l_minus_nl_log2": round(mean_delta, 4),
            "paired_wilcoxon_p_one_sided": w_p,
            "mean_lesional_neg_ct": round(statistics.fmean(lesional_core_vals), 4),
            "mean_healthy_neg_ct": round(statistics.fmean(healthy_core_vals), 4),
            "lesional_vs_healthy_auroc": round(auroc_l_vs_hc, 4),
            "lesional_vs_healthy_mw_p": p_l_vs_hc,
            "pass": p1_pass,
            "verdict": (
                "BLISTER_IFN_PROTEIN_CONFIRMED" if p1_pass else "BLISTER_IFN_PROTEIN_NOT_CONFIRMED"
            ),
            "matched_pairs": pairs_out,
        },
        "p2_vb127_n1_vitiligo_vs_cle_descriptive": {
            "n_patients": 1,
            "note": "Strictly descriptive n=1 intra-patient human vitiligo + CLE comparison; zero inferential p-values.",
            "vitiligo_l_ifn_core_neg_ct": round(vb_vl_core, 4),
            "cle_l_ifn_core_neg_ct": round(vb_ll_core, 4),
            "nl_ifn_core_neg_ct": round(vb_nl_core, 4),
            "delta_vitiligo_minus_nl_log2": round(vb_vl_delta, 4),
            "delta_cle_minus_nl_log2": round(vb_ll_delta, 4),
            "verdict": (
                "VB127_N1_VITILIGO_BLISTER_DIRECTIONAL"
                if vb_vl_delta >= 0.50
                else "VB127_N1_VITILIGO_BLISTER_FLAT"
            ),
            "per_protein": vb_per_protein,
        },
        "hemorrhagic_sensitivity": hem_sensitivity,
        "per_protein_cle_dm": per_protein,
    }


def _classify_pmel_compartment(sample_col: str) -> str:
    low = sample_col.strip().lower()
    if low.startswith("skin"):
        return "Skin"
    if low.startswith("mem_ln"):
        return "Mem_LN"
    if low.startswith("spleen"):
        return "Spleen"
    if low.startswith("naive"):
        return "Naive"
    if low.startswith("lung"):
        return "Lung"
    if low.startswith("liver"):
        return "Liver"
    if "til" in low:
        return "TIL"
    if low.startswith("tdln"):
        return "TDLN_D12"
    return "Other"


def evaluate_gse169237_pmel_trm(expr_gz_path: Path) -> dict[str, Any]:
    """Evaluate Arm T (GSE169237): endothelium-free FACS-sorted Pmel CD8+ T cells across 8 organs."""
    with gzip.open(expr_gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        hdr_line = fh.readline().rstrip("\r\n")
        cols = [c.strip().strip('"') for c in hdr_line.split("\t")]
        # First column header may be blank or gene label
        sample_cols = cols[1:]
        sample_linear: dict[str, dict[str, float]] = {s: {} for s in sample_cols}
        sample_log2: dict[str, dict[str, float]] = {s: {} for s in sample_cols}

        needed_upper = set(MOUSE_TO_HUMAN_STRM.keys()) | set(ARM_T_SECONDARY_GENES)
        ln2 = math.log(2.0)

        for raw in fh:
            parts = raw.rstrip("\r\n").split("\t")
            if len(parts) < 1 + len(sample_cols):
                continue
            gene_up = parts[0].strip().strip('"').upper()
            if gene_up not in needed_upper:
                continue
            mapped_human = MOUSE_TO_HUMAN_STRM.get(gene_up, gene_up)
            for s, raw_v in zip(sample_cols, parts[1 : 1 + len(sample_cols)], strict=True):
                try:
                    ln_v = float(raw_v)
                except ValueError:
                    continue
                if not math.isfinite(ln_v):
                    continue
                lin_v = max(math.exp(ln_v) - 1.0, 0.0)
                l2_v = ln_v / ln2
                sample_linear[s][mapped_human] = lin_v
                sample_log2[s][mapped_human] = l2_v

    per_sample: list[dict[str, Any]] = []
    by_comp: dict[str, list[dict[str, Any]]] = {}

    for s in sample_cols:
        comp = _classify_pmel_compartment(s)
        res = compute_trm_score(sample_linear[s])
        log_trm = math.log2(1.0 + res.trm_core_mean)
        log_circ = math.log2(1.0 + res.circulating_mean)
        log_norm = math.log2(1.0 + res.housekeeping_mean)
        row = {
            "sample": s,
            "compartment": comp,
            "s_trm_sealed": round(res.normalized_score, 5),
            "raw_score": round(res.raw_score, 5),
            "log_trm": round(log_trm, 4),
            "log_circ": round(log_circ, 4),
            "log_norm": round(log_norm, 4),
            "detected_core_genes": res.detected_core_genes,
            "s1pr1_log2": round(sample_log2[s].get("S1PR1", 0.0), 4),
            "ccr7_log2": round(sample_log2[s].get("CCR7", 0.0), 4),
            "sell_log2": round(sample_log2[s].get("SELL", 0.0), 4),
            "itgae_log2": round(sample_log2[s].get("ITGAE", 0.0), 4),
            "cd69_log2": round(sample_log2[s].get("CD69", 0.0), 4),
            "cxcr6_log2": round(sample_log2[s].get("CXCR6", 0.0), 4),
        }
        per_sample.append(row)
        by_comp.setdefault(comp, []).append(row)

    def _comp_vals(comps: tuple[str, ...], field: str) -> list[float]:
        return [float(r[field]) for r in per_sample if r["compartment"] in comps]

    lymphoid = ("Mem_LN", "Spleen", "Naive")
    visceral = ("Lung", "Liver")

    skin_strm = _comp_vals(("Skin",), "s_trm_sealed")
    lymp_strm = _comp_vals(lymphoid, "s_trm_sealed")
    visc_strm = _comp_vals(visceral, "s_trm_sealed")

    skin_trm = _comp_vals(("Skin",), "log_trm")
    lymp_trm = _comp_vals(lymphoid, "log_trm")

    skin_circ = _comp_vals(("Skin",), "log_circ")
    lymp_circ = _comp_vals(lymphoid, "log_circ")

    skin_s1 = _comp_vals(("Skin",), "s1pr1_log2")
    lymp_s1 = _comp_vals(lymphoid, "s1pr1_log2")

    _, p_t1_strm, auroc_t1_strm = _mw_greater(skin_strm, lymp_strm)
    _, p_t1_trm, auroc_t1_trm = _mw_greater(skin_trm, lymp_trm)
    _, p_t1_circ_down, auroc_t1_circ_down = _mw_less(skin_circ, lymp_circ)
    _, p_t1_s1_down, auroc_t1_s1_down = _mw_less(skin_s1, lymp_s1)
    delta_s1_skin_minus_lymp = statistics.fmean(skin_s1) - statistics.fmean(lymp_s1)

    t1_pass = (
        auroc_t1_strm >= 0.95
        and p_t1_strm < 0.005
        and p_t1_trm < 0.005
        and auroc_t1_circ_down >= 0.95
        and p_t1_circ_down < 0.005
        and p_t1_s1_down < 0.005
        and delta_s1_skin_minus_lymp <= -1.0
    )

    _, p_t2_visc, auroc_t2_visc = _mw_greater(skin_strm, visc_strm)
    t2_pass = auroc_t2_visc >= 0.85 and p_t2_visc < 0.025

    compartment_summary: list[dict[str, Any]] = []
    for comp in ("Skin", "TIL", "Liver", "Lung", "TDLN_D12", "Mem_LN", "Spleen", "Naive"):
        grp = by_comp.get(comp, [])
        if not grp:
            continue
        compartment_summary.append(
            {
                "compartment": comp,
                "n": len(grp),
                "mean_s_trm_sealed": round(
                    statistics.fmean(float(r["s_trm_sealed"]) for r in grp), 5
                ),
                "mean_log_trm": round(statistics.fmean(float(r["log_trm"]) for r in grp), 4),
                "mean_log_circ": round(statistics.fmean(float(r["log_circ"]) for r in grp), 4),
                "mean_s1pr1_log2": round(statistics.fmean(float(r["s1pr1_log2"]) for r in grp), 4),
                "mean_ccr7_log2": round(statistics.fmean(float(r["ccr7_log2"]) for r in grp), 4),
                "mean_sell_log2": round(statistics.fmean(float(r["sell_log2"]) for r in grp), 4),
                "mean_itgae_log2": round(statistics.fmean(float(r["itgae_log2"]) for r in grp), 4),
                "mean_cd69_log2": round(statistics.fmean(float(r["cd69_log2"]) for r in grp), 4),
            }
        )

    skin_cols = [s for s in sample_cols if _classify_pmel_compartment(s) == "Skin"]
    lymp_cols = [s for s in sample_cols if _classify_pmel_compartment(s) in lymphoid]
    visc_cols = [s for s in sample_cols if _classify_pmel_compartment(s) in visceral]

    per_gene_table: list[dict[str, Any]] = []
    for g in (
        *TRM_CORE_GENES,
        *CIRCULATING_EGRESS_GENES,
        *HOUSEKEEPING_GENES,
        *ARM_T_SECONDARY_GENES,
    ):
        if g in {r["gene"] for r in per_gene_table}:
            continue
        if g not in sample_log2[skin_cols[0]]:
            continue
        m_skin = statistics.fmean(sample_log2[s][g] for s in skin_cols)
        m_lymp = statistics.fmean(sample_log2[s][g] for s in lymp_cols)
        m_visc = statistics.fmean(sample_log2[s][g] for s in visc_cols)
        per_gene_table.append(
            {
                "gene": g,
                "skin_mean_log2": round(m_skin, 4),
                "lymphoid_mean_log2": round(m_lymp, 4),
                "visceral_mean_log2": round(m_visc, 4),
                "delta_skin_minus_lymphoid": round(m_skin - m_lymp, 4),
                "delta_skin_minus_visceral": round(m_skin - m_visc, 4),
            }
        )

    return {
        "cohort": "GSE169237",
        "species": "Mus musculus (C57BL/6 MAV Pmel CD8+Thy1.1+ FACS-sorted T cells)",
        "platform": "GPL19057 (Illumina NextSeq 500; ln(x+1) inverted to linear via exp(v)-1; Amendment 1)",
        "n_samples": len(per_sample),
        "t1_skin_vs_lymphoid_double_dissociation": {
            "skin_n": len(skin_strm),
            "lymphoid_n": len(lymp_strm),
            "skin_mean_s_trm": round(statistics.fmean(skin_strm), 5),
            "lymphoid_mean_s_trm": round(statistics.fmean(lymp_strm), 5),
            "s_trm_auroc": round(auroc_t1_strm, 4),
            "s_trm_mw_p": p_t1_strm,
            "skin_mean_log_trm": round(statistics.fmean(skin_trm), 4),
            "lymphoid_mean_log_trm": round(statistics.fmean(lymp_trm), 4),
            "log_trm_auroc": round(auroc_t1_trm, 4),
            "log_trm_mw_p": p_t1_trm,
            "skin_mean_log_circ": round(statistics.fmean(skin_circ), 4),
            "lymphoid_mean_log_circ": round(statistics.fmean(lymp_circ), 4),
            "log_circ_down_auroc": round(auroc_t1_circ_down, 4),
            "log_circ_down_mw_p": p_t1_circ_down,
            "skin_mean_s1pr1_log2": round(statistics.fmean(skin_s1), 4),
            "lymphoid_mean_s1pr1_log2": round(statistics.fmean(lymp_s1), 4),
            "delta_s1pr1_skin_minus_lymphoid": round(delta_s1_skin_minus_lymp, 4),
            "s1pr1_down_auroc": round(auroc_t1_s1_down, 4),
            "s1pr1_down_mw_p": p_t1_s1_down,
            "pass": t1_pass,
            "verdict": (
                "ENDOTHELIUM_FREE_STRM_DOUBLE_DISSOCIATION_PROVEN"
                if t1_pass
                else "ENDOTHELIUM_FREE_STRM_FAILED"
            ),
        },
        "t2_skin_vs_visceral_specificity": {
            "skin_n": len(skin_strm),
            "visceral_n": len(visc_strm),
            "skin_mean_s_trm": round(statistics.fmean(skin_strm), 5),
            "visceral_mean_s_trm": round(statistics.fmean(visc_strm), 5),
            "s_trm_auroc": round(auroc_t2_visc, 4),
            "s_trm_mw_p": p_t2_visc,
            "pass": t2_pass,
            "verdict": (
                "STRM_SKIN_SPECIFIC_OVER_VISCERAL" if t2_pass else "STRM_SHARED_PAN_TISSUE_TRM"
            ),
        },
        "compartment_summary": compartment_summary,
        "per_gene": per_gene_table,
        "per_sample": per_sample,
    }


def run_lineage_blister_trm_validation(
    geo_dir: Path = DEFAULT_GEO_DIR,
    doc_path: Path = DEFAULT_PREREG_DOC,
    seal_path: Path = DEFAULT_PREREG_SEAL,
) -> dict[str, Any]:
    """Run all three pre-registered arms of Seal #20 after verifying the SHA-256 lock."""
    seal = verify_prereg_seal(doc_path, seal_path)
    if not seal["verified"]:
        raise RuntimeError(
            f"Pre-registration seal mismatch for {doc_path}: "
            f"expected {seal['sealed_sha256']}, got {seal['actual_sha256']}"
        )

    gpl_path = geo_dir / "GSE45226" / "GPL10904.soft.gz"
    if not gpl_path.is_file():
        gpl_path = geo_dir / "GSE45223" / "GPL10904.soft.gz"

    arm_l = evaluate_gse45223_lineage(
        geo_dir / "GSE45223" / "GSE45223_series_matrix.txt.gz",
        gpl_path,
    )
    arm_p = evaluate_gse182301_blister_proteomics(
        geo_dir / "GSE182301" / "GSE182301_20201382_Richmond_Ct_Blister_Fluid.csv.gz",
    )
    arm_t = evaluate_gse169237_pmel_trm(
        geo_dir / "GSE169237" / "GSE169237_Pmel_Bulk_RNA_Seq.txt.gz",
    )

    return {
        "preregistration_id": "PREREG-LINEAGE-BLISTER-TRM-SPECIFICITY-2026-V1",
        "generated_at": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "seal": seal,
        "decision": {
            "arm_l_mcsc_verdict": arm_l["l1_mcsc_lineage_specificity"]["verdict"],
            "arm_l_meldiff_verdict": arm_l["l2_meldiff_be_specificity"]["verdict"],
            "arm_l_s1pr1_neg_pass": arm_l["l3_s1pr1_negative_control"]["pass"],
            "arm_p_blister_ifn_verdict": arm_p["p1_interface_dermatitis_paired"]["verdict"],
            "arm_p_vb127_n1_verdict": arm_p["p2_vb127_n1_vitiligo_vs_cle_descriptive"]["verdict"],
            "arm_t_double_dissociation_verdict": arm_t["t1_skin_vs_lymphoid_double_dissociation"][
                "verdict"
            ],
            "arm_t_visceral_verdict": arm_t["t2_skin_vs_visceral_specificity"]["verdict"],
        },
        "arm_l_gse45223_lineage": arm_l,
        "arm_p_gse182301_blister_proteomics": arm_p,
        "arm_t_gse169237_pmel_trm": arm_t,
    }
