"""Pre-registered Seal #33 audit: Reversing IFN-gamma melanocyte receptor blindness (TROPHIC_5g) & acral repigmentation.

Protocol: ``PREREG-TROPHIC-RECEPTOR-RESCUE-ACRAL-2026-V1``
(``docs/repigmentation/trophic-receptor-rescue-preregistration.md``)
License: Apache-2.0 (uses strictly public GEO cohorts and ChEMBL 37 CC BY-SA 3.0;
zero CC BY-NC or HAI-DEF contamination).
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
import re
import sqlite3
import time
import urllib.parse
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np
from scipy.stats import mannwhitneyu, ttest_ind

from vitiligo.models.human_perturbation import GSE234070_SAMPLES
from vitiligo.models.human_trm_fluoxetine_microbiome import (
    _load_mouse_symbol_map,
    load_gse344141_counts,
)
from vitiligo.models.melanocyte_staging_phenol import (
    load_series_matrix_log2,
    parse_platform_probe_map,
)
from vitiligo.models.mitf_niche_uvb_vitiligo import load_gse302067_xlsx
from vitiligo.models.multi_context_human import parse_gse188603_fpkm
from vitiligo.models.topical_potency_selectivity import (
    CHEMBL_API_BASE,
    _chembl_get_json,
    compute_rdkit_topical_descriptors,
)
from vitiligo.models.wetlab_validation_design import (
    GSE272551_CRISA_HI,
    GSE272551_CRISA_LO,
    GSE272551_DMSO_HI,
    GSE272551_DMSO_LO,
    GSE272551_PF_HI,
    GSE272551_PF_LO,
    load_gse129921_full_panel,
    load_gse234070_full_panel,
    load_gse272551_full_panel,
)

ROOT = Path(__file__).resolve().parent.parent.parent.parent
PREREG_DOC = ROOT / "docs" / "repigmentation" / "trophic-receptor-rescue-preregistration.md"
PREREG_SEAL = ROOT / "forecasts" / "trophic-receptor-rescue-preregistration.sha256"
DEFAULT_CACHE_DIR = ROOT / "data" / "cache" / "seal33_trophic_rescue"
DEFAULT_DB_PATH = ROOT / "data" / "vitiligo.db"
DEFAULT_GEO_DIR = ROOT / "data" / "geo"
DEFAULT_GSE129921_TPM = DEFAULT_GEO_DIR / "GSE129921" / "GSE129921_tpm.mel.csv.gz"
DEFAULT_GSE234070_TAR = DEFAULT_GEO_DIR / "GSE234070" / "GSE234070_RAW.tar"
DEFAULT_GSE272551_DIR = DEFAULT_GEO_DIR / "GSE272551"
DEFAULT_HGNC_PATH = DEFAULT_GEO_DIR / "hgnc_complete_set.txt"

TROPHIC_5G: tuple[str, ...] = ("KIT", "MET", "EDNRB", "FZD1", "CDH1")
MEL_DIFF_5G: tuple[str, ...] = ("TYR", "DCT", "PMEL", "MLANA", "MITF")
MOUSE_TROPHIC_5G: tuple[str, ...] = ("Kit", "Met", "Ednrb", "Fzd1", "Cdh1")
MOUSE_MEL_DIFF_5G: tuple[str, ...] = ("Tyr", "Dct", "Pmel", "Mlana", "Mitf")
ALL_HUMAN_GENES = frozenset(TROPHIC_5G + MEL_DIFF_5G)

# Locked candidate panel across the 5 pre-registered R6 receptor-rescue axes
R6_CANDIDATE_SPECS: list[dict[str, Any]] = [
    {
        "drug": "ROFLUMILAST",
        "axis": "PDE4",
        "targets": ("PDE4B", "PDE4D"),
        "approved_status": "FDA_approved_topical",
    },
    {
        "drug": "CRISABOROLE",
        "axis": "PDE4",
        "targets": ("PDE4B", "PDE4D"),
        "approved_status": "FDA_approved_topical",
    },
    {
        "drug": "DIFAMILAST",
        "axis": "PDE4",
        "targets": ("PDE4B", "PDE4D"),
        "approved_status": "PMDA_approved_topical",
    },
    {
        "drug": "APREMILAST",
        "axis": "PDE4",
        "targets": ("PDE4B", "PDE4D"),
        "approved_status": "FDA_approved_oral",
    },
    {
        "drug": "TIDEGLUSIB",
        "axis": "GSK3B_WNT",
        "targets": ("GSK3B",),
        "approved_status": "Phase_2_clinical",
    },
    {
        "drug": "NETARSUDIL",
        "axis": "ROCK1_2",
        "targets": ("ROCK1", "ROCK2"),
        "approved_status": "FDA_approved_topical_ophth",
    },
    {
        "drug": "RIPASUDIL",
        "axis": "ROCK1_2",
        "targets": ("ROCK1", "ROCK2"),
        "approved_status": "PMDA_approved_topical_ophth",
    },
    {
        "drug": "BELUMOSUDIL",
        "axis": "ROCK1_2",
        "targets": ("ROCK2", "ROCK1"),
        "approved_status": "FDA_approved_oral",
    },
    {
        "drug": "FASUDIL",
        "axis": "ROCK1_2",
        "targets": ("ROCK1", "ROCK2"),
        "approved_status": "Approved_systemic",
    },
    {
        "drug": "BUSPIRONE",
        "axis": "HTR1A",
        "targets": ("HTR1A",),
        "approved_status": "FDA_approved_oral",
    },
    {
        "drug": "TANDOSPIRONE",
        "axis": "HTR1A",
        "targets": ("HTR1A",),
        "approved_status": "Approved_oral",
    },
    {
        "drug": "VILAZODONE",
        "axis": "HTR1A",
        "targets": ("HTR1A", "SLC6A4"),
        "approved_status": "FDA_approved_oral",
    },
    {
        "drug": "DERSIMELAGON",
        "axis": "MC1R",
        "targets": ("MC1R",),
        "approved_status": "Phase_3_oral",
    },
    {
        "drug": "AFAMELANOTIDE",
        "axis": "MC1R",
        "targets": ("MC1R",),
        "approved_status": "FDA_approved_implant_peptide",
    },
]

# Human ChEMBL target IDs for the 5 axes + KIT depigmentation off-target guard
CHEMBL_HUMAN_TARGETS: dict[str, str] = {
    "PDE4B": "CHEMBL275",
    "PDE4D": "CHEMBL288",
    "GSK3B": "CHEMBL262",
    "ROCK1": "CHEMBL3231",
    "ROCK2": "CHEMBL2973",
    "HTR1A": "CHEMBL214",
    "SLC6A4": "CHEMBL228",
    "MC1R": "CHEMBL4608",
    "KIT": "CHEMBL1936",
}


def verify_seal33() -> dict[str, Any]:
    """Verify cryptographic SHA-256 integrity of Seal #33 before executing."""
    text = PREREG_DOC.read_text(encoding="utf-8")
    sealed_hash, *_rest = PREREG_SEAL.read_text(encoding="utf-8").split()
    original = re.sub(r"## Amendments\n\n[\s\S]*\Z", "## Amendments\n\nNone yet.\n", text)
    actual = hashlib.sha256(original.encode("utf-8")).hexdigest()
    if actual != sealed_hash:
        raise RuntimeError(f"Seal #33 SHA-256 mismatch: expected {sealed_hash}, got {actual}")
    return {
        "protocol_id": "PREREG-TROPHIC-RECEPTOR-RESCUE-ACRAL-2026-V1",
        "sha256": sealed_hash,
        "sha256_prefix": sealed_hash[:12],
        "verified": True,
    }


def _log2p1(x: float) -> float:
    return math.log2(1.0 + max(float(x), 0.0))


def _auroc(pos: list[float], neg: list[float]) -> float:
    if not pos or not neg:
        return 0.5
    wins = 0.0
    for p in pos:
        for n in neg:
            if p > n:
                wins += 1.0
            elif p == n:
                wins += 0.5
    return round(wins / (len(pos) * len(neg)), 4)


def _welch_one_sided(a: list[float], b: list[float], alternative: str = "greater") -> float:
    if len(a) < 2 or len(b) < 2:
        return 1.0
    res = ttest_ind(a, b, equal_var=False, alternative=alternative)
    p = float(res.pvalue)
    return round(p, 6) if math.isfinite(p) else 1.0


def evaluate_r1_gse234070_jak1_kd(
    tar_path: Path = DEFAULT_GSE234070_TAR,
    gse129921_tpm: Path = DEFAULT_GSE129921_TPM,
) -> dict[str, Any]:
    """Gate R1: Does JAK1 siRNA (si3033) rescue TROPHIC_5g in IFN-gamma-challenged human skin explants?"""
    by_gsm = load_gse234070_full_panel(tar_path=tar_path, genes=ALL_HUMAN_GENES)
    arm_gsms: dict[str, list[str]] = {}
    for gsm, (arm, _trt, _rep) in GSE234070_SAMPLES.items():
        if gsm in by_gsm:
            arm_gsms.setdefault(arm, []).append(gsm)

    def _scores(arm: str, panel: tuple[str, ...]) -> list[float]:
        return [
            float(np.mean([_log2p1(by_gsm[g].get(gene, 0.0)) for gene in panel]))
            for g in sorted(arm_gsms.get(arm, []))
        ]

    ntc_stim = _scores("siNTC_Stimulated", TROPHIC_5G)
    jak_stim = _scores("si3033_Stimulated", TROPHIC_5G)
    ntc_unstim = _scores("siNTC_Unstimulated", TROPHIC_5G)
    delta_trophic = float(np.mean(jak_stim) - np.mean(ntc_stim))
    delta_ifng_vs_unstim = float(np.mean(ntc_stim) - np.mean(ntc_unstim))
    p_one = _welch_one_sided(jak_stim, ntc_stim, alternative="greater")

    per_gene: dict[str, dict[str, float]] = {}
    n_pos = 0
    for gene in TROPHIC_5G:
        v_ntc = [_log2p1(by_gsm[g].get(gene, 0.0)) for g in sorted(arm_gsms["siNTC_Stimulated"])]
        v_jak = [_log2p1(by_gsm[g].get(gene, 0.0)) for g in sorted(arm_gsms["si3033_Stimulated"])]
        d = float(np.mean(v_jak) - np.mean(v_ntc))
        if d > 0:
            n_pos += 1
        per_gene[gene] = {
            "ntc_stim_mean_log2": round(float(np.mean(v_ntc)), 4),
            "jak1_kd_stim_mean_log2": round(float(np.mean(v_jak)), 4),
            "delta_log2": round(d, 4),
        }

    mel_ntc = _scores("siNTC_Stimulated", MEL_DIFF_5G)
    mel_jak = _scores("si3033_Stimulated", MEL_DIFF_5G)
    delta_mel = float(np.mean(mel_jak) - np.mean(mel_ntc))

    # Also anchor reference IFN-gamma melanocyte stripping from GSE129921 (Seal #30 confirmation)
    mel_ref = load_gse129921_full_panel(gse129921_tpm, genes=ALL_HUMAN_GENES)
    donors = sorted(
        {
            k.removesuffix("_IFNg")
            for k in mel_ref
            if k.endswith("_IFNg") and f"{k.removesuffix('_IFNg')}_PBS" in mel_ref
        }
    )
    ifng_mel_diffs = [
        float(np.mean([_log2p1(mel_ref[f"{d}_IFNg"].get(g, 0.0)) for g in TROPHIC_5G]))
        - float(np.mean([_log2p1(mel_ref[f"{d}_PBS"].get(g, 0.0)) for g in TROPHIC_5G]))
        for d in donors
    ]

    passed = bool(delta_trophic >= 0.30 and p_one < 0.05 and n_pos >= 3)
    return {
        "gate": "R1",
        "cohort": "GSE234070",
        "n_per_arm": min(len(ntc_stim), len(jak_stim)),
        "ifng_vs_unstim_trophic5_delta_log2": round(delta_ifng_vs_unstim, 4),
        "jak1_kd_rescue_trophic5_delta_log2": round(delta_trophic, 4),
        "jak1_kd_rescue_mel_diff5_delta_log2": round(delta_mel, 4),
        "welch_p_one_sided": p_one,
        "receptors_positive_count": n_pos,
        "per_gene_trophic5": per_gene,
        "gse129921_melanocyte_ifng_anchor_delta_log2": round(float(np.mean(ifng_mel_diffs)), 4),
        "verdict": "PASS" if passed else "FAIL_JAK1_ALONE_INSUFFICIENT_FOR_TROPHIC_RESCUE",
        "passed": passed,
    }


def evaluate_r2_gse272551_pde4i(
    gse272551_dir: Path = DEFAULT_GSE272551_DIR,
    hgnc_path: Path = DEFAULT_HGNC_PATH,
) -> dict[str, Any]:
    """Gate R2: Do topical PDE4 inhibitors (Crisaborole & PF-07038124) induce TROPHIC_5g in 3D skin?"""
    by_gene = load_gse272551_full_panel(
        gse272551_dir=gse272551_dir, hgnc_path=hgnc_path, genes=ALL_HUMAN_GENES
    )

    def _col_panel(col_i: int, panel: tuple[str, ...]) -> float:
        return float(np.mean([_log2p1(float(by_gene[g][col_i])) for g in panel if g in by_gene]))

    dmso_cols = GSE272551_DMSO_LO + GSE272551_DMSO_HI
    arms_spec = {
        "crisaborole": GSE272551_CRISA_LO + GSE272551_CRISA_HI,
        "pf_07038124": GSE272551_PF_LO + GSE272551_PF_HI,
    }
    arm_out: dict[str, Any] = {}
    for name, trt_cols in arms_spec.items():
        # Compute plate-blocked mean difference across Low-GF and High-GF plates
        lo_dmso = [_col_panel(i, TROPHIC_5G) for i in dmso_cols[:3]]
        hi_dmso = [_col_panel(i, TROPHIC_5G) for i in dmso_cols[3:]]
        lo_trt = [_col_panel(i, TROPHIC_5G) for i in trt_cols[:3]]
        hi_trt = [_col_panel(i, TROPHIC_5G) for i in trt_cols[3:]]
        # Center each plate by its DMSO mean so plate effect cancels cleanly
        centered_dmso = [v - float(np.mean(lo_dmso)) for v in lo_dmso] + [
            v - float(np.mean(hi_dmso)) for v in hi_dmso
        ]
        centered_trt = [v - float(np.mean(lo_dmso)) for v in lo_trt] + [
            v - float(np.mean(hi_dmso)) for v in hi_trt
        ]
        delta_t = float(np.mean(centered_trt))
        p_t = _welch_one_sided(centered_trt, centered_dmso, alternative="greater")

        mel_lo_d = float(np.mean([_col_panel(i, MEL_DIFF_5G) for i in dmso_cols[:3]]))
        mel_hi_d = float(np.mean([_col_panel(i, MEL_DIFF_5G) for i in dmso_cols[3:]]))
        delta_m = float(
            np.mean(
                [_col_panel(i, MEL_DIFF_5G) - mel_lo_d for i in trt_cols[:3]]
                + [_col_panel(i, MEL_DIFF_5G) - mel_hi_d for i in trt_cols[3:]]
            )
        )

        per_g: dict[str, float] = {}
        n_up = 0
        for g in TROPHIC_5G:
            if g not in by_gene:
                continue
            d_lo = float(np.mean([_log2p1(by_gene[g][i]) for i in trt_cols[:3]])) - float(
                np.mean([_log2p1(by_gene[g][i]) for i in dmso_cols[:3]])
            )
            d_hi = float(np.mean([_log2p1(by_gene[g][i]) for i in trt_cols[3:]])) - float(
                np.mean([_log2p1(by_gene[g][i]) for i in dmso_cols[3:]])
            )
            dg = 0.5 * (d_lo + d_hi)
            if dg > 0:
                n_up += 1
            per_g[g] = round(dg, 4)

        arm_pass = bool(delta_t >= 0.20 and p_t < 0.05 and n_up >= 3)
        arm_out[name] = {
            "trophic5_delta_log2": round(delta_t, 4),
            "trophic5_welch_p_one_sided": p_t,
            "mel_diff5_delta_log2": round(delta_m, 4),
            "receptors_up_count": n_up,
            "per_gene_trophic5_delta_log2": per_g,
            "arm_passed": arm_pass,
        }

    passed = bool(arm_out["crisaborole"]["arm_passed"] and arm_out["pf_07038124"]["arm_passed"])
    return {
        "gate": "R2",
        "cohort": "GSE272551",
        "arms": arm_out,
        "verdict": "PASS" if passed else "FAIL_PDE4I_ENZYME_WITHOUT_FULL_TROPHIC5_RESCUE",
        "passed": passed,
    }


def evaluate_r3_nbuvb_mcbg_and_responders(geo_dir: Path = DEFAULT_GEO_DIR) -> dict[str, Any]:
    """Gate R3: NB-UVB TROPHIC_5g induction in human MCBG vs KCBG (GSE150954) & responders (GSE256271)."""

    # R3a: GSE150954 MCBG vs KCBG
    def _parse_gse150954(csv_gz: Path) -> dict[str, dict[str, float]]:
        out: dict[str, dict[str, float]] = {}
        with gzip.open(csv_gz, "rt", encoding="utf-8", errors="replace") as fh:
            reader = csv.DictReader(fh)
            for row in reader:
                sym = str(row.get("Common_name", "")).strip()
                if sym not in ALL_HUMAN_GENES:
                    continue
                c_mean = float(row.get("Control_mean") or 0.0)
                t_mean = float(row.get("Treatment_mean") or 0.0)
                lfc = _log2p1(t_mean) - _log2p1(c_mean)
                out[sym] = {
                    "control_mean": round(c_mean, 4),
                    "treated_mean": round(t_mean, 4),
                    "delta_log2": round(lfc, 4),
                }
        return out

    mcbg = _parse_gse150954(geo_dir / "GSE150954" / "GSE150954_Untreated_v_Treated_MCBG.csv.gz")
    kcbg = _parse_gse150954(geo_dir / "GSE150954" / "GSE150954_Untreated_v_Treated_KCBG.csv.gz")
    mcbg_t = [mcbg[g]["delta_log2"] for g in TROPHIC_5G if g in mcbg]
    kcbg_t = [kcbg[g]["delta_log2"] for g in TROPHIC_5G if g in kcbg]
    mcbg_m = [mcbg[g]["delta_log2"] for g in MEL_DIFF_5G if g in mcbg]
    mcbg_mean = float(np.mean(mcbg_t)) if mcbg_t else 0.0
    kcbg_mean = float(np.mean(kcbg_t)) if kcbg_t else 0.0
    mcbg_up = sum(1 for v in mcbg_t if v > 0)
    r3a_pass = bool(mcbg_mean >= 0.25 and mcbg_up >= 3 and mcbg_mean > kcbg_mean)

    # R3b: GSE256271 Responding vs NonResponding paired patients (n=4 vs 4)
    g256_path = geo_dir / "GSE256271" / "GSE256271_deseq_table_Normalized_all_IE_Final.csv.gz"
    resp_vals: dict[str, list[float]] = {f"P{i}": [] for i in range(1, 5)}
    non_vals: dict[str, list[float]] = {f"P{i}": [] for i in range(1, 5)}
    g256_per_gene: dict[str, float] = {}
    with gzip.open(g256_path, "rt", encoding="utf-8", errors="replace") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            sym = str(row.get("Gene", "")).strip()
            if sym not in TROPHIC_5G:
                continue
            r_list = [_log2p1(float(row[f"Patient_{i}_IE_Responding"])) for i in range(1, 5)]
            n_list = [_log2p1(float(row[f"Patient_{i}_IE_NonResponding"])) for i in range(1, 5)]
            for idx_p in range(4):
                resp_vals[f"P{idx_p + 1}"].append(r_list[idx_p])
                non_vals[f"P{idx_p + 1}"].append(n_list[idx_p])
            g256_per_gene[sym] = round(float(np.mean(r_list) - np.mean(n_list)), 4)

    p_resp = [float(np.mean(resp_vals[f"P{i}"])) for i in range(1, 5)]
    p_non = [float(np.mean(non_vals[f"P{i}"])) for i in range(1, 5)]
    delta_r3b = float(np.mean(p_resp) - np.mean(p_non))
    auroc_r3b = _auroc(p_resp, p_non)
    r3b_pass = bool(delta_r3b > 0.0)

    passed = bool(r3a_pass and r3b_pass)
    return {
        "gate": "R3",
        "r3a_gse150954_mcbg": {
            "mcbg_trophic5_delta_log2": round(mcbg_mean, 4),
            "kcbg_trophic5_delta_log2": round(kcbg_mean, 4),
            "mcbg_mel_diff5_delta_log2": round(float(np.mean(mcbg_m)) if mcbg_m else 0.0, 4),
            "mcbg_receptors_up": mcbg_up,
            "per_gene_mcbg": {g: mcbg[g]["delta_log2"] for g in TROPHIC_5G if g in mcbg},
            "per_gene_kcbg": {g: kcbg[g]["delta_log2"] for g in TROPHIC_5G if g in kcbg},
            "passed": r3a_pass,
        },
        "r3b_gse256271_responders": {
            "responder_minus_nonresponder_trophic5_delta_log2": round(delta_r3b, 4),
            "auroc": auroc_r3b,
            "paired_patients_positive": sum(1 for a, b in zip(p_resp, p_non, strict=True) if a > b),
            "per_gene_delta_log2": g256_per_gene,
            "passed": r3b_pass,
        },
        "verdict": "PASS" if passed else ("PARTIAL_R3" if (r3a_pass or r3b_pass) else "FAIL"),
        "passed": passed,
    }


def evaluate_r4_gse302067_hairless_acral(geo_dir: Path = DEFAULT_GEO_DIR) -> dict[str, Any]:
    """Gate R4: Hairless/acral-like epidermal vitiligo TROPHIC_5g ortholog collapse (GSE302067)."""
    samples = load_gse302067_xlsx(geo_dir / "GSE302067" / "GSE302067_PR4188_gene_expression.xlsx")
    vit_s = [s for s in samples.values() if str(s["group"]).lower() == "vitiligo"]
    ctrl_s = [s for s in samples.values() if str(s["group"]).lower() == "control"]

    def _sc(sample_list: list[dict[str, Any]], panel: tuple[str, ...]) -> list[float]:
        return [
            float(
                np.mean(
                    [_log2p1(float(s["tpm"].get(g.upper(), s["tpm"].get(g, 0.0)))) for g in panel]
                )
            )
            for s in sample_list
        ]

    vit_t = _sc(vit_s, MOUSE_TROPHIC_5G)
    ctrl_t = _sc(ctrl_s, MOUSE_TROPHIC_5G)
    vit_m = _sc(vit_s, MOUSE_MEL_DIFF_5G)
    ctrl_m = _sc(ctrl_s, MOUSE_MEL_DIFF_5G)
    delta_t = float(np.mean(vit_t) - np.mean(ctrl_t))
    delta_m = float(np.mean(vit_m) - np.mean(ctrl_m))
    # Higher score in control vs vitiligo -> AUROC of control > vitiligo
    auroc_collapse = _auroc(ctrl_t, vit_t)
    p_mwu = float(mannwhitneyu(ctrl_t, vit_t, alternative="greater").pvalue)

    per_gene: dict[str, float] = {}
    n_down = 0
    for g in MOUSE_TROPHIC_5G:
        d = float(
            np.mean([_log2p1(s["tpm"].get(g.upper(), s["tpm"].get(g, 0.0))) for s in vit_s])
        ) - float(np.mean([_log2p1(s["tpm"].get(g.upper(), s["tpm"].get(g, 0.0))) for s in ctrl_s]))
        if d < 0:
            n_down += 1
        per_gene[g] = round(d, 4)

    passed = bool(delta_t <= -0.50 and auroc_collapse >= 0.90 and n_down >= 4)
    return {
        "gate": "R4",
        "cohort": "GSE302067",
        "n_vitiligo": len(vit_s),
        "n_control": len(ctrl_s),
        "trophic5_delta_log2": round(delta_t, 4),
        "mel_diff5_delta_log2": round(delta_m, 4),
        "collapse_auroc": auroc_collapse,
        "mwu_p_one_sided": round(p_mwu, 6),
        "receptors_down_count": n_down,
        "per_gene_delta_log2": per_gene,
        "verdict": "PASS" if passed else "FAIL_HAIRLESS_TROPHIC5_PARTIAL_OR_SPARED",
        "passed": passed,
    }


def evaluate_r5_specificity_controls(geo_dir: Path = DEFAULT_GEO_DIR) -> dict[str, Any]:
    """Gate R5: Specificity controls (GSE188603 HCQ, GSE344141 Fluoxetine/NB-UVB, GSE31641 Phenols)."""
    # R5a: GSE188603 PIG3V +/- HCQ (negative control)
    hcq_genes = parse_gse188603_fpkm(
        geo_dir / "GSE188603" / "GSE188603_genes_fpkm_expression.txt.gz"
    )
    hcq_per_g: dict[str, float] = {}
    for g in TROPHIC_5G:
        if g in hcq_genes:
            rec = hcq_genes[g]
            c_m = float(np.mean([_log2p1(v) for k, v in rec.items() if k.lower().startswith("ng")]))
            t_m = float(
                np.mean([_log2p1(v) for k, v in rec.items() if k.lower().startswith("hcq")])
            )
            hcq_per_g[g] = round(t_m - c_m, 4)
    hcq_delta = float(np.mean(list(hcq_per_g.values()))) if hcq_per_g else 0.0
    r5a_pass = abs(hcq_delta) < 0.25

    # R5b: GSE344141 Fluoxetine vs NB-UVB Day-3 dorsal skin
    ens_map = _load_mouse_symbol_map(geo_dir)
    g344 = load_gse344141_counts(
        geo_dir / "GSE344141" / "GSE344141_raw_counts_All_Samples.txt.gz", ens_map
    )
    by_grp: dict[str, list[dict[str, Any]]] = {}
    for s in g344.values():
        by_grp.setdefault(str(s["group"]), []).append(s)

    def _grp_delta(
        grp_trt: str, grp_ref: str, panel: tuple[str, ...]
    ) -> tuple[float, dict[str, float]]:
        t_list = by_grp.get(grp_trt, [])
        r_list = by_grp.get(grp_ref, [])
        pg: dict[str, float] = {}
        for g in panel:
            tv = [_log2p1(float(s["cpm"].get(g.upper(), s["cpm"].get(g, 0.0)))) for s in t_list]
            rv = [_log2p1(float(s["cpm"].get(g.upper(), s["cpm"].get(g, 0.0)))) for s in r_list]
            if tv and rv:
                pg[g] = round(float(np.mean(tv) - np.mean(rv)), 4)
        return (round(float(np.mean(list(pg.values()))), 4) if pg else 0.0), pg

    flx_t, flx_pg = _grp_delta("Flu", "Ctrl", MOUSE_TROPHIC_5G)
    uvb_t, uvb_pg = _grp_delta("NB-UVB", "Ctrl", MOUSE_TROPHIC_5G)
    flx_m, _ = _grp_delta("Flu", "Ctrl", MOUSE_MEL_DIFF_5G)
    uvb_m, _ = _grp_delta("NB-UVB", "Ctrl", MOUSE_MEL_DIFF_5G)

    # R5c: GSE31641 Chemical phenols (4-TBP / MBEH late 6h+24h vs ctrl)
    probe_map = parse_platform_probe_map(geo_dir / "GSE31641" / "GPL570.annot.gz")
    mat_log2, _, _ = load_series_matrix_log2(
        geo_dir / "GSE31641" / "GSE31641_series_matrix.txt.gz", probe_map
    )
    ctrl = mat_log2["GSM785853"]
    tbp_late = {
        g: round(0.5 * (mat_log2["GSM785855"][g] + mat_log2["GSM785856"][g]) - ctrl[g], 4)
        for g in TROPHIC_5G
        if g in ctrl
    }
    mbeh_late = {
        g: round(0.5 * (mat_log2["GSM785858"][g] + mat_log2["GSM785859"][g]) - ctrl[g], 4)
        for g in TROPHIC_5G
        if g in ctrl
    }

    return {
        "gate": "R5",
        "r5a_hcq_negative_control": {
            "cohort": "GSE188603",
            "trophic5_delta_log2": round(hcq_delta, 4),
            "per_gene_delta_log2": hcq_per_g,
            "passed": r5a_pass,
        },
        "r5b_fluoxetine_vs_nbuvb_day3": {
            "cohort": "GSE344141",
            "fluoxetine_trophic5_delta_log2": flx_t,
            "fluoxetine_mel_diff5_delta_log2": flx_m,
            "fluoxetine_per_gene": flx_pg,
            "nbuvb_trophic5_delta_log2": uvb_t,
            "nbuvb_mel_diff5_delta_log2": uvb_m,
            "nbuvb_per_gene": uvb_pg,
        },
        "r5c_chemical_phenols": {
            "cohort": "GSE31641",
            "tbp_late_trophic5_delta_log2": round(float(np.mean(list(tbp_late.values()))), 4),
            "tbp_late_per_gene": tbp_late,
            "mbeh_late_trophic5_delta_log2": round(float(np.mean(list(mbeh_late.values()))), 4),
            "mbeh_late_per_gene": mbeh_late,
        },
        "verdict": "PASS" if r5a_pass else "FAIL_NEG_CONTROL_DRIFT",
        "passed": r5a_pass,
    }


def _check_ctgov_pigment_aes(drug_name: str, db_path: Path = DEFAULT_DB_PATH) -> dict[str, Any]:
    """Query local vitiligo.db posted CT.gov safety tables for depigmentation / vitiligo AEs."""
    if not db_path.exists():
        return {"posted_trials": 0, "pigment_ae_mentions": 0}
    con = sqlite3.connect(db_path)
    cur = con.cursor()
    rows = cur.execute(
        """
        SELECT o.name, e.evidence
        FROM graph_edges e
        JOIN graph_entities s ON s.id = e.subject_id
        JOIN graph_entities o ON o.id = e.object_id
        WHERE s.kind = 'DRUG' AND LOWER(s.name) LIKE ? AND e.predicate IN ('CHANGES', 'CAUSES')
        """,
        (f"%{drug_name.lower()}%",),
    ).fetchall()
    con.close()
    pigment_terms = (
        "vitiligo",
        "depigment",
        "hypopigment",
        "leukoderma",
        "poliosis",
        "hair colour",
        "skin hypopigmentation",
    )
    pig_hits = 0
    trials_seen: set[str] = set()
    for oname, ev_raw in rows:
        ev = json.loads(ev_raw) if ev_raw else []
        for it in ev:
            if it.get("source_type") == "posted_result":
                trials_seen.add(str(it.get("source_id", "")))
                if (
                    any(pt in str(oname).lower() for pt in pigment_terms)
                    and int(it.get("affected") or 0) > 0
                ):
                    pig_hits += int(it.get("affected") or 0)
    return {"posted_trials": len(trials_seen), "pigment_ae_events": pig_hits}


def evaluate_r6_chembl37_topical_rescue_portfolio(
    *,
    cache_dir: Path = DEFAULT_CACHE_DIR,
    db_path: Path = DEFAULT_DB_PATH,
    use_cache: bool = True,
) -> dict[str, Any]:
    """Gate R6: ChEMBL 37 potency, Potts-Guy topicality, KIT selectivity, and CT.gov safety audit."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_file = cache_dir / "chembl37_r6_rescue_candidates.json"

    raw_records: dict[str, Any] = {}
    if use_cache and cache_file.is_file():
        raw_records = json.loads(cache_file.read_text(encoding="utf-8"))
    else:
        for spec in R6_CANDIDATE_SPECS:
            dname = spec["drug"]
            qs = urllib.parse.urlencode({"pref_name__iexact": dname, "limit": 5})
            resp = _chembl_get_json(f"{CHEMBL_API_BASE}/molecule.json?{qs}")
            mols = resp.get("molecules") or []
            mols.sort(
                key=lambda m: (
                    int(bool((m.get("molecule_structures") or {}).get("canonical_smiles"))),
                    float(m.get("max_phase") or 0.0),
                ),
                reverse=True,
            )
            if not mols:
                raw_records[dname] = {"found": False}
                continue
            mol = mols[0]
            cid = str(mol["molecule_chembl_id"])
            parent_cid = str((mol.get("molecule_hierarchy") or {}).get("parent_chembl_id") or cid)
            cids = sorted({cid, parent_cid})
            smiles = (mol.get("molecule_structures") or {}).get("canonical_smiles")
            if not smiles and parent_cid != cid:
                pmol = _chembl_get_json(f"{CHEMBL_API_BASE}/molecule/{parent_cid}.json")
                smiles = (pmol.get("molecule_structures") or {}).get("canonical_smiles")

            # Fetch pChEMBL activities on on-target(s) and KIT off-target
            target_pchembls: dict[str, list[float]] = {}
            t_query_syms = [*list(spec["targets"]), "KIT"]
            for tsym in t_query_syms:
                tcid = CHEMBL_HUMAN_TARGETS[tsym]
                vals: list[float] = []
                for qcid in cids:
                    aqs = urllib.parse.urlencode(
                        {
                            "molecule_chembl_id": qcid,
                            "target_chembl_id": tcid,
                            "pchembl_value__isnull": "false",
                            "limit": 100,
                        }
                    )
                    aresp = _chembl_get_json(f"{CHEMBL_API_BASE}/activity.json?{aqs}")
                    for act in aresp.get("activities") or []:
                        pv = act.get("pchembl_value")
                        if pv is not None:
                            vals.append(float(pv))
                    time.sleep(0.06)
                if vals:
                    target_pchembls[tsym] = vals

            raw_records[dname] = {
                "found": True,
                "chembl_id": cid,
                "parent_chembl_id": parent_cid,
                "max_phase": mol.get("max_phase"),
                "molecule_type": mol.get("molecule_type"),
                "smiles": smiles,
                "target_pchembls": target_pchembls,
            }
            time.sleep(0.06)
        cache_file.write_text(json.dumps(raw_records, indent=2) + "\n", encoding="utf-8")

    evaluated: list[dict[str, Any]] = []
    passing_axes: set[str] = set()
    for spec in R6_CANDIDATE_SPECS:
        dname = spec["drug"]
        rec = raw_records.get(dname, {})
        smiles = rec.get("smiles")
        desc = compute_rdkit_topical_descriptors(smiles) if smiles else None
        mw = float(desc["mw"]) if desc and desc.get("mw") is not None else None
        kp = (
            float(desc["potts_guy_log10_kp_cm_h"])
            if desc and desc.get("potts_guy_log10_kp_cm_h") is not None
            else None
        )
        tmap: dict[str, list[float]] = rec.get("target_pchembls") or {}
        on_vals = [v for t in spec["targets"] for v in tmap.get(t, [])]
        med_pchembl = round(float(np.median(on_vals)), 2) if on_vals else None
        ic50_nm = round(10.0 ** (9.0 - med_pchembl), 2) if med_pchembl is not None else None
        kit_vals = tmap.get("KIT", [])
        kit_max = round(max(kit_vals), 2) if kit_vals else None
        ctgov = _check_ctgov_pigment_aes(dname, db_path)

        pass_topical = bool(mw is not None and kp is not None and mw <= 500.0 and kp >= -3.0)
        pass_potency = bool(med_pchembl is not None and med_pchembl >= 7.0)
        pass_kit = bool(kit_max is None or kit_max < 6.0)
        pass_safety = bool(ctgov["pigment_ae_events"] == 0)
        all_pass = bool(pass_topical and pass_potency and pass_kit and pass_safety)
        if all_pass:
            passing_axes.add(spec["axis"])

        evaluated.append(
            {
                "drug": dname,
                "axis": spec["axis"],
                "targets": list(spec["targets"]),
                "approved_status": spec["approved_status"],
                "chembl_id": rec.get("chembl_id"),
                "max_phase": rec.get("max_phase"),
                "mw_da": round(mw, 1) if mw is not None else None,
                "potts_guy_log10_kp": round(kp, 2) if kp is not None else None,
                "target_median_pchembl": med_pchembl,
                "target_median_ic50_nm": ic50_nm,
                "kit_max_pchembl": kit_max,
                "ctgov_posted_trials": ctgov["posted_trials"],
                "ctgov_pigment_ae_events": ctgov["pigment_ae_events"],
                "gates": {
                    "topical_passive": pass_topical,
                    "nanomolar_potency": pass_potency,
                    "kit_clean": pass_kit,
                    "ctgov_pigment_clean": pass_safety,
                },
                "qualified_topical_rescue_addon": all_pass,
            }
        )

    evaluated.sort(
        key=lambda x: (
            not x["qualified_topical_rescue_addon"],
            -(x["target_median_pchembl"] or 0.0),
            x["drug"],
        )
    )
    passed = len(passing_axes) >= 2
    return {
        "gate": "R6",
        "n_candidates_audited": len(evaluated),
        "n_qualified_addons": sum(1 for x in evaluated if x["qualified_topical_rescue_addon"]),
        "qualified_axes": sorted(passing_axes),
        "candidates": evaluated,
        "verdict": "PASS" if passed else "FAIL_INSUFFICIENT_TOPICAL_RESCUE_AXES",
        "passed": passed,
    }


def run_seal33_trophic_receptor_rescue_audit(
    *,
    geo_dir: Path = DEFAULT_GEO_DIR,
    db_path: Path = DEFAULT_DB_PATH,
    cache_dir: Path = DEFAULT_CACHE_DIR,
    use_cache: bool = True,
) -> dict[str, Any]:
    """Execute all six pre-registered gates (R1-R6) of Seal #33 after SHA-256 verification."""
    seal = verify_seal33()
    r1 = evaluate_r1_gse234070_jak1_kd(
        tar_path=geo_dir / "GSE234070" / "GSE234070_RAW.tar",
        gse129921_tpm=geo_dir / "GSE129921" / "GSE129921_tpm.mel.csv.gz",
    )
    r2 = evaluate_r2_gse272551_pde4i(
        gse272551_dir=geo_dir / "GSE272551",
        hgnc_path=geo_dir / "hgnc_complete_set.txt",
    )
    r3 = evaluate_r3_nbuvb_mcbg_and_responders(geo_dir=geo_dir)
    r4 = evaluate_r4_gse302067_hairless_acral(geo_dir=geo_dir)
    r5 = evaluate_r5_specificity_controls(geo_dir=geo_dir)
    r6 = evaluate_r6_chembl37_topical_rescue_portfolio(
        cache_dir=cache_dir, db_path=db_path, use_cache=use_cache
    )

    gates = [r1, r2, r3, r4, r5, r6]
    n_pass = sum(1 for g in gates if g["passed"])
    return {
        "schema_version": "1.0",
        "seal": seal,
        "generated_at_utc": datetime.now(UTC).isoformat(),
        "license": "Apache-2.0",
        "locked_panels": {
            "TROPHIC_5g": list(TROPHIC_5G),
            "MEL_DIFF_5g": list(MEL_DIFF_5G),
        },
        "summary": {
            "gates_passed": n_pass,
            "gates_total": len(gates),
            "r1_jak1_kd_rescues_trophic5": r1["passed"],
            "r2_pde4i_rescues_trophic5": r2["passed"],
            "r3_nbuvb_mcbg_and_responders": r3["passed"],
            "r4_hairless_acral_trophic5_collapse": r4["passed"],
            "r5_hcq_negative_control_clean": r5["passed"],
            "r6_topical_rescue_axes_qualified": r6["qualified_axes"],
            "r6_n_qualified_addons": r6["n_qualified_addons"],
        },
        "R1_gse234070_jak1_kd": r1,
        "R2_gse272551_pde4i": r2,
        "R3_nbuvb_mcbg_responders": r3,
        "R4_gse302067_hairless_acral": r4,
        "R5_specificity_controls": r5,
        "R6_chembl37_topical_rescue_portfolio": r6,
    }
