"""Pre-registered multi-context human vitiligo validation (Seal #18).

Implements ``PREREG-MULTI-CONTEXT-HUMAN-2026-V1`` (cryptographically sealed in
``forecasts/multi-context-human-preregistration.sha256`` before downloading or
inspecting any numeric data row) across four untouched human GEO cohorts:

- **Arm A (`GSE229557`, PMID 37680638):** 10 matched checkpoint-inhibitor (ICI)
  vitiligo patients (42 tissue/blood TCRbeta-seq repertoires: 10 vitiligo skin,
  10 matched PBMCs, 17 primary melanomas, 5 metastases).
- **Arm B (`GSE295344`, PMID 40909278):** 6 primary human neutrophil RNA-seq
  samples (3 Control vs 3 IFN-gamma 10 ng/mL; halo nevi / leukoderma DESeq2).
- **Arm C (`GSE188603`):** 4 human vitiligo melanocyte (`PIG3V`) RNA-seq FPKM
  samples (2 hydroxychloroquine 1 ug/mL 24 h vs 2 untreated; module-level).
- **Arm D (`GSE168325`):** ``n = 1`` paired human vitiligo skin Affymetrix
  PrimeView (`GPL15207`) microarray (`GSM5136289` LS vs `GSM5136288` NL;
  strictly directional corroboration, never pooled as an inferential cohort).
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
import re
import statistics
import xml.etree.ElementTree as ET
import zipfile
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from scipy.stats import wilcoxon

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

# Exact 16-gene IFN_JAK_MODULE sealed in docs/durability/multi-context-human-preregistration.md
IFN_JAK_MODULE: tuple[str, ...] = (
    "STAT1",
    "IRF1",
    "CXCL9",
    "CXCL10",
    "GBP1",
    "GBP4",
    "GBP5",
    "ISG15",
    "MX1",
    "OAS1",
    "IFIT1",
    "IFIT3",
    "B2M",
    "HLA-A",
    "HLA-B",
    "TAP1",
)

DEFAULT_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_GEO_DIR = DEFAULT_ROOT / "data" / "geo"
DEFAULT_PREREG_DOC = DEFAULT_ROOT / "docs/durability/multi-context-human-preregistration.md"
DEFAULT_PREREG_SEAL = DEFAULT_ROOT / "forecasts/multi-context-human-preregistration.sha256"
DEFAULT_OUTPUT_JSON = DEFAULT_ROOT / "docs/durability/data/multi-context-human-validation.json"

HCQ_ENGAGEMENT_GENES: tuple[str, ...] = (
    "SQSTM1",
    "MAP1LC3B",
    "DDIT3",
    "HSPA5",
    "ATF4",
    "LAMP1",
)
MECHANISM_CROSSTALK_GENES: tuple[str, ...] = (
    "CD274",
    "IL15",
    "IL15RA",
    "IL7R",
    "IL1B",
    "NLRP1",
    "NLRP3",
    "PDE4B",
    "LAMC2",
    "ITGA6",
    "S1PR1",
)
MATURE_MEL_5_GENES: tuple[str, ...] = ("TYR", "TYRP1", "DCT", "PMEL", "MLANA")

_CELL_REF_RE = re.compile(r"^([A-Z]+)")


def _safe_float(val: str | None) -> float | None:
    if val is None:
        return None
    s = val.strip()
    if not s or s.lower() in {"na", "nan", "null", "inf", "-inf", "#n/a", "-"}:
        return None
    s = s.replace(",", ".")
    try:
        x = float(s)
    except ValueError:
        return None
    return x if math.isfinite(x) else None


def _col_ref_to_index(cell_ref: str) -> int:
    m = _CELL_REF_RE.match(cell_ref)
    if not m:
        return 0
    idx = 0
    for ch in m.group(1):
        idx = idx * 26 + (ord(ch) - ord("A") + 1)
    return idx - 1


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


def _wilcoxon_p(
    x: list[float],
    y: list[float] | None = None,
    *,
    alternative: str = "two-sided",
) -> tuple[float | None, float | None]:
    diffs = [a - b for a, b in zip(x, y, strict=True)] if y is not None else list(x)
    nonzero = [d for d in diffs if abs(d) > 1e-12]
    if not nonzero:
        return None, 1.0
    res = wilcoxon(nonzero, alternative=alternative, zero_method="wilcox")
    return float(res.statistic), float(res.pvalue)


def morisita_horn(p: list[float], q: list[float]) -> float:
    """Compute Morisita-Horn overlap index between two non-negative abundance vectors."""
    sp = sum(p)
    sq = sum(q)
    if sp <= 0.0 or sq <= 0.0:
        return 0.0
    dp = sum(v * v for v in p) / (sp * sp)
    dq = sum(v * v for v in q) / (sq * sq)
    denom = (dp + dq) * sp * sq
    if denom <= 0.0:
        return 0.0
    return float(2.0 * sum(a * b for a, b in zip(p, q, strict=True)) / denom)


# ---------------------------------------------------------------------------
# Arm A: GSE229557 — Human ICI-Vitiligo Multi-Tissue TCRbeta Repertoire
# ---------------------------------------------------------------------------


def parse_gse229557_patient_csv(csv_gz_path: Path, patient_id: str) -> dict[str, Any]:
    """Parse one Adaptive ImmunoSEQ Combined_Rearrangements semicolon CSV."""
    with gzip.open(csv_gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        reader = csv.reader(fh, delimiter=";")
        raw_header = next(reader)
        header = [h.strip() for h in raw_header]

        vit_idx: int | None = None
        pbmc_idx: int | None = None
        present_idx: int | None = None
        primary_idxs: list[int] = []
        tumor_idxs: list[int] = []

        for idx, name in enumerate(header):
            low = name.lower()
            if not low:
                continue
            if low == "vitiligo":
                vit_idx = idx
            elif low == "pbmcs":
                pbmc_idx = idx
            elif low == "present in":
                present_idx = idx
            elif "melanoma" in low:
                primary_idxs.append(idx)
                tumor_idxs.append(idx)
            elif "metastasis" in low or "omentum" in low:
                tumor_idxs.append(idx)

        if vit_idx is None or pbmc_idx is None or not tumor_idxs:
            raise ValueError(f"{patient_id}: missing required columns in {header}")

        clones: list[dict[str, Any]] = []
        min_present: int | None = None
        for row in reader:
            if not row or not row[0].strip():
                continue
            seq = row[0].strip().upper()
            vit = _safe_float(row[vit_idx] if vit_idx < len(row) else None) or 0.0
            pbmc = _safe_float(row[pbmc_idx] if pbmc_idx < len(row) else None) or 0.0
            t_vals = [_safe_float(row[i] if i < len(row) else None) or 0.0 for i in tumor_idxs]
            p_vals = [_safe_float(row[i] if i < len(row) else None) or 0.0 for i in primary_idxs]
            t_mean = sum(t_vals) / len(t_vals) if t_vals else 0.0
            p_mean = sum(p_vals) / len(p_vals) if p_vals else 0.0
            t_max = max(t_vals) if t_vals else 0.0
            if present_idx is not None and present_idx < len(row):
                pv = _safe_float(row[present_idx])
                if pv is not None:
                    ip = round(pv)
                    min_present = ip if min_present is None else min(min_present, ip)
            clones.append(
                {
                    "seq": seq,
                    "vitiligo": vit,
                    "pbmc": pbmc,
                    "tumor_mean": t_mean,
                    "primary_mean": p_mean,
                    "tumor_max": t_max,
                }
            )

    return {
        "patient_id": patient_id,
        "n_rows": len(clones),
        "n_primary_columns": len(primary_idxs),
        "n_tumor_columns": len(tumor_idxs),
        "min_present_in": min_present,
        "clones": clones,
    }


def evaluate_arm_a_gse229557(gse_dir: Path) -> dict[str, Any]:
    """Run locked Arm A (A1, A2, A3) on GSE229557 VIT-1..VIT-10."""
    patients_out: list[dict[str, Any]] = []
    vit_clone_maps: dict[str, dict[str, float]] = {}

    for idx in range(1, 11):
        pid = f"VIT-{idx}"
        fpath = gse_dir / f"GSE229557_{pid}_Combined_Rearrangements.csv.gz"
        parsed = parse_gse229557_patient_csv(fpath, pid)
        clones = parsed["clones"]

        vit_vec = [c["vitiligo"] for c in clones]
        pbmc_vec = [c["pbmc"] for c in clones]
        tum_vec = [c["tumor_mean"] for c in clones]
        pri_vec = [c["primary_mean"] for c in clones]

        vit_pos = [c for c in clones if c["vitiligo"] > 0.0]
        vit_pos_sorted = sorted(vit_pos, key=lambda c: c["vitiligo"], reverse=True)
        k_top = min(20, len(vit_pos_sorted))
        top_k = vit_pos_sorted[:k_top]

        top20_vit_sum = sum(c["vitiligo"] for c in top_k)
        top20_pbmc_sum = sum(c["pbmc"] for c in top_k)
        top20_tum_sum = sum(c["tumor_mean"] for c in top_k)
        enrichment_top20 = top20_vit_sum / max(top20_pbmc_sum, 1e-6)
        frac_vit_gt_pbmc = (
            sum(1 for c in vit_pos if c["vitiligo"] > c["pbmc"]) / len(vit_pos) if vit_pos else 0.0
        )
        frac_top20_absent_pbmc = (
            sum(1 for c in top_k if c["pbmc"] <= 0.0) / k_top if k_top > 0 else 0.0
        )
        frac_all_vit_absent_pbmc = (
            sum(1 for c in vit_pos if c["pbmc"] <= 0.0) / len(vit_pos) if vit_pos else 0.0
        )

        mh_vit_tum = morisita_horn(vit_vec, tum_vec)
        mh_vit_pri = morisita_horn(vit_vec, pri_vec)
        mh_vit_pbmc = morisita_horn(vit_vec, pbmc_vec)

        vit_clone_maps[pid] = {c["seq"]: c["vitiligo"] for c in vit_pos}

        patients_out.append(
            {
                "patient_id": pid,
                "n_rows": parsed["n_rows"],
                "min_present_in": parsed["min_present_in"],
                "n_tumor_columns": parsed["n_tumor_columns"],
                "n_primary_columns": parsed["n_primary_columns"],
                "n_vitiligo_clones": len(vit_pos),
                "n_pbmc_clones": sum(1 for c in clones if c["pbmc"] > 0.0),
                "n_tumor_clones": sum(1 for c in clones if c["tumor_max"] > 0.0),
                "sum_freq_vitiligo": round(sum(vit_vec), 6),
                "sum_freq_pbmc": round(sum(pbmc_vec), 6),
                "sum_freq_tumor_mean": round(sum(tum_vec), 6),
                "k_top": k_top,
                "top20_vit_sum": round(top20_vit_sum, 6),
                "top20_pbmc_sum": round(top20_pbmc_sum, 6),
                "top20_tumor_mean_sum": round(top20_tum_sum, 6),
                "enrichment_top20_vit_over_pbmc": round(enrichment_top20, 3),
                "frac_vit_gt_pbmc": round(frac_vit_gt_pbmc, 4),
                "frac_top20_absent_in_pbmc": round(frac_top20_absent_pbmc, 4),
                "frac_all_vit_absent_in_pbmc": round(frac_all_vit_absent_pbmc, 4),
                "mh_vitiligo_tumor_mean": round(mh_vit_tum, 5),
                "mh_vitiligo_primary_mean": round(mh_vit_pri, 5),
                "mh_vitiligo_pbmc": round(mh_vit_pbmc, 5),
            }
        )

    shared_only = any((p["min_present_in"] or 0) >= 2 for p in patients_out)

    # A1: Top-20 vitiligo skin frequency vs matched PBMC frequency
    top20_vits = [float(p["top20_vit_sum"]) for p in patients_out]
    top20_pbmcs = [float(p["top20_pbmc_sum"]) for p in patients_out]
    enrichments = [float(p["enrichment_top20_vit_over_pbmc"]) for p in patients_out]
    n_vit_gt = sum(1 for a, b in zip(top20_vits, top20_pbmcs, strict=True) if a > b)
    a1_stat, a1_p = _wilcoxon_p(top20_vits, top20_pbmcs, alternative="greater")
    med_enrich = statistics.median(enrichments)
    a1_pass = bool(a1_p is not None and a1_p < 0.01 and n_vit_gt >= 8 and med_enrich >= 5.0)
    a1_verdict = (
        "TCR_SKIN_COMPARTMENTALIZATION_CONFIRMED" if a1_pass else "TCR_SKIN_BLOOD_EQUIVALENT"
    )

    # A2: Morisita-Horn(Vitiligo, Tumor) vs Morisita-Horn(Vitiligo, PBMC)
    mh_tums = [float(p["mh_vitiligo_tumor_mean"]) for p in patients_out]
    mh_pris = [float(p["mh_vitiligo_primary_mean"]) for p in patients_out]
    mh_pbmcs = [float(p["mh_vitiligo_pbmc"]) for p in patients_out]
    a2_stat_gt, a2_p_gt = _wilcoxon_p(mh_tums, mh_pbmcs, alternative="greater")
    _, a2_p_two = _wilcoxon_p(mh_tums, mh_pbmcs, alternative="two-sided")
    _, a2_pri_p_gt = _wilcoxon_p(mh_pris, mh_pbmcs, alternative="greater")
    _, a2_pri_p_two = _wilcoxon_p(mh_pris, mh_pbmcs, alternative="two-sided")
    n_tum_gt_pbmc = sum(1 for a, b in zip(mh_tums, mh_pbmcs, strict=True) if a > b)
    if a2_p_gt is not None and a2_p_gt < 0.05:
        a2_verdict = "TCR_VITILIGO_TUMOR_CONVERGENCE"
    elif (
        a2_p_two is not None
        and a2_p_two < 0.05
        and statistics.median(mh_pbmcs) > statistics.median(mh_tums)
    ):
        a2_verdict = "TCR_VITILIGO_BLOOD_CONVERGENCE"
    else:
        a2_verdict = "TCR_COMPARTMENT_SIMILARITY_EQUIVALENT"

    # A3: Public vs private vitiligo clonotypes across all 10 patients
    clone_patient_counts: dict[str, int] = {}
    for cmap in vit_clone_maps.values():
        for seq in cmap:
            clone_patient_counts[seq] = clone_patient_counts.get(seq, 0) + 1
    n_unique = len(clone_patient_counts)
    n_public = sum(1 for cnt in clone_patient_counts.values() if cnt >= 2)
    max_shared = max(clone_patient_counts.values()) if clone_patient_counts else 0
    pub_frac = n_public / n_unique if n_unique > 0 else 0.0

    pids = list(vit_clone_maps.keys())
    cross_mhs: list[float] = []
    for i in range(len(pids)):
        for j in range(i + 1, len(pids)):
            m1 = vit_clone_maps[pids[i]]
            m2 = vit_clone_maps[pids[j]]
            union = set(m1) | set(m2)
            v1 = [m1.get(s, 0.0) for s in union]
            v2 = [m2.get(s, 0.0) for s in union]
            cross_mhs.append(morisita_horn(v1, v2))
    a3_verdict = (
        "TCR_REPERTOIRE_PREDOMINANTLY_PRIVATE"
        if pub_frac < 0.05
        else "TCR_PUBLIC_CLONOTYPES_DETECTED"
    )

    return {
        "cohort": "GSE229557",
        "pmid": "37680638",
        "n_patients": len(patients_out),
        "export_audit": {
            "combined_export_shared_only": shared_only,
            "min_present_in_across_patients": min(
                (p["min_present_in"] for p in patients_out if p["min_present_in"] is not None),
                default=None,
            ),
            "median_sum_freq_vitiligo": round(
                statistics.median(p["sum_freq_vitiligo"] for p in patients_out), 4
            ),
            "median_sum_freq_pbmc": round(
                statistics.median(p["sum_freq_pbmc"] for p in patients_out), 4
            ),
            "median_sum_freq_tumor_mean": round(
                statistics.median(p["sum_freq_tumor_mean"] for p in patients_out), 4
            ),
        },
        "a1_skin_vs_blood_compartmentalization": {
            "n_patients_vit_gt_pbmc": n_vit_gt,
            "median_top20_vit_sum": round(statistics.median(top20_vits), 5),
            "median_top20_pbmc_sum": round(statistics.median(top20_pbmcs), 5),
            "median_enrichment_top20": round(med_enrich, 2),
            "median_frac_vit_gt_pbmc": round(
                statistics.median(p["frac_vit_gt_pbmc"] for p in patients_out), 4
            ),
            "median_frac_top20_absent_in_pbmc": round(
                statistics.median(p["frac_top20_absent_in_pbmc"] for p in patients_out), 4
            ),
            "median_frac_all_vit_absent_in_pbmc": round(
                statistics.median(p["frac_all_vit_absent_in_pbmc"] for p in patients_out), 4
            ),
            "wilcoxon_stat": a1_stat,
            "wilcoxon_p_one_sided": a1_p,
            "pass": a1_pass,
            "verdict": a1_verdict,
        },
        "a2_vitiligo_tumor_vs_blood_similarity": {
            "median_mh_vitiligo_tumor_mean": round(statistics.median(mh_tums), 5),
            "mean_mh_vitiligo_tumor_mean": round(statistics.fmean(mh_tums), 5),
            "median_mh_vitiligo_primary_mean": round(statistics.median(mh_pris), 5),
            "median_mh_vitiligo_pbmc": round(statistics.median(mh_pbmcs), 5),
            "mean_mh_vitiligo_pbmc": round(statistics.fmean(mh_pbmcs), 5),
            "n_patients_tumor_gt_pbmc": n_tum_gt_pbmc,
            "wilcoxon_stat": a2_stat_gt,
            "wilcoxon_p_one_sided_tumor_gt_pbmc": a2_p_gt,
            "wilcoxon_p_two_sided": a2_p_two,
            "primary_only_p_one_sided": a2_pri_p_gt,
            "primary_only_p_two_sided": a2_pri_p_two,
            "verdict": a2_verdict,
        },
        "a3_private_vs_public_repertoire": {
            "n_unique_vitiligo_clones": n_unique,
            "n_public_clones_ge2_patients": n_public,
            "public_clone_fraction": round(pub_frac, 5),
            "max_patients_sharing_clone": max_shared,
            "n_cross_patient_pairs": len(cross_mhs),
            "mean_cross_patient_mh": round(statistics.fmean(cross_mhs), 6) if cross_mhs else 0.0,
            "median_cross_patient_mh": round(statistics.median(cross_mhs), 6) if cross_mhs else 0.0,
            "verdict": a3_verdict,
        },
        "per_patient": patients_out,
    }


# ---------------------------------------------------------------------------
# Arm B: GSE295344 — Primary Human Neutrophils +/- IFN-gamma (DESeq2 xlsx)
# ---------------------------------------------------------------------------


def parse_gse295344_deseq_xlsx(xlsx_path: Path) -> dict[str, dict[str, Any]]:
    """Parse sheet1 of GSE295344_C1_3_vs_I1_3.DESeq.xlsx using pure stdlib."""
    ns_main = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    genes: dict[str, dict[str, Any]] = {}

    with zipfile.ZipFile(xlsx_path) as zf:
        shared_strings: list[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in root.findall(f"{ns_main}si"):
                shared_strings.append("".join(t.text or "" for t in si.iter(f"{ns_main}t")))

        header_map: dict[str, int] = {}
        with zf.open("xl/worksheets/sheet1.xml") as sf:
            for _ev, elem in ET.iterparse(sf, events=("end",)):
                if elem.tag != f"{ns_main}row":
                    continue
                row_num = int(elem.attrib.get("r", "0"))
                cells: dict[int, str] = {}
                for c in elem:
                    c_idx = _col_ref_to_index(c.attrib.get("r", "A1"))
                    c_type = c.attrib.get("t", "")
                    if c_type == "inlineStr":
                        val_str = "".join(t.text or "" for t in c.iter(f"{ns_main}t"))
                    else:
                        v_el = c.find(f"{ns_main}v")
                        if v_el is None or v_el.text is None:
                            val_str = ""
                        elif c_type == "s":
                            val_str = shared_strings[int(v_el.text)]
                        else:
                            val_str = v_el.text
                    cells[c_idx] = val_str

                if row_num == 1:
                    for col_idx, name in cells.items():
                        header_map[name.strip()] = col_idx
                    elem.clear()
                    continue

                sym_idx = header_map.get("Name")
                if sym_idx is None:
                    elem.clear()
                    continue
                sym = cells.get(sym_idx, "").strip().upper()
                if not sym or sym in {"-", "NA"}:
                    elem.clear()
                    continue

                base_mean = _safe_float(cells.get(header_map.get("baseMean", -1))) or 0.0
                prev = genes.get(sym)
                if prev is not None and float(prev["base_mean"]) >= base_mean:
                    elem.clear()
                    continue

                genes[sym] = {
                    "gene": sym,
                    "base_mean": round(base_mean, 4),
                    "base_mean_control": _safe_float(
                        cells.get(header_map.get("baseMean_C1_3", -1))
                    ),
                    "base_mean_ifng": _safe_float(cells.get(header_map.get("baseMean_I1_3", -1))),
                    "log2fc": _safe_float(cells.get(header_map.get("log2FoldChange", -1))),
                    "pval": _safe_float(cells.get(header_map.get("pval", -1))),
                    "padj": _safe_float(cells.get(header_map.get("padj", -1))),
                }
                elem.clear()

    return genes


def evaluate_arm_b_gse295344(xlsx_path: Path) -> dict[str, Any]:
    """Run locked Arm B (B1, B2) on GSE295344 primary human neutrophils."""
    genes = parse_gse295344_deseq_xlsx(xlsx_path)

    ifn_rows: list[dict[str, Any]] = []
    for g in IFN_JAK_MODULE:
        rec = genes.get(g)
        ifn_rows.append(
            rec
            if rec is not None
            else {
                "gene": g,
                "base_mean": 0.0,
                "base_mean_control": None,
                "base_mean_ifng": None,
                "log2fc": None,
                "pval": None,
                "padj": None,
            }
        )

    valid_ifn_lfc = [float(r["log2fc"]) for r in ifn_rows if r["log2fc"] is not None]
    mean_ifn_lfc = statistics.fmean(valid_ifn_lfc) if valid_ifn_lfc else 0.0
    n_ifn_sig_up = sum(
        1
        for r in ifn_rows
        if r["log2fc"] is not None
        and r["padj"] is not None
        and float(r["log2fc"]) > 1.0
        and float(r["padj"]) < 0.05
    )

    cd274 = genes.get("CD274")
    cd274_pass = bool(
        cd274
        and cd274["log2fc"] is not None
        and cd274["padj"] is not None
        and float(cd274["log2fc"]) >= 1.5
        and float(cd274["padj"]) < 0.05
    )
    b1_pass = bool(mean_ifn_lfc >= 2.0 and n_ifn_sig_up >= 10 and cd274_pass)
    b1_verdict = "NEUTROPHIL_IFN_PDL1_CONFIRMED" if b1_pass else "NEUTROPHIL_IFN_CONTROL_FAILED"

    crosstalk: dict[str, dict[str, Any]] = {}
    for g in MECHANISM_CROSSTALK_GENES:
        rec = genes.get(g)
        if rec is None:
            crosstalk[g] = {
                "present": False,
                "base_mean_control": None,
                "base_mean_ifng": None,
                "log2fc": None,
                "padj": None,
                "induced_sig": False,
            }
        else:
            induced = bool(
                rec["log2fc"] is not None
                and rec["padj"] is not None
                and float(rec["log2fc"]) >= 1.0
                and float(rec["padj"]) < 0.05
            )
            crosstalk[g] = {
                "present": True,
                "base_mean_control": rec["base_mean_control"],
                "base_mean_ifng": rec["base_mean_ifng"],
                "log2fc": rec["log2fc"],
                "pval": rec["pval"],
                "padj": rec["padj"],
                "induced_sig": induced,
            }

    s1pr1 = crosstalk["S1PR1"]
    s1pr1_neg_pass = bool(
        (not s1pr1["present"])
        or (s1pr1["base_mean_ifng"] is not None and float(s1pr1["base_mean_ifng"]) < 50.0)
        or (s1pr1["log2fc"] is not None and float(s1pr1["log2fc"]) < 1.0)
    )

    return {
        "cohort": "GSE295344",
        "pmid": "40909278",
        "n_genes_parsed": len(genes),
        "b1_ifn_pdl1_positive_control": {
            "ifn_jak_genes_found": len(valid_ifn_lfc),
            "ifn_jak_mean_log2fc": round(mean_ifn_lfc, 4),
            "ifn_jak_n_sig_up_gt1": n_ifn_sig_up,
            "cd274": cd274,
            "cd274_pass": cd274_pass,
            "pass": b1_pass,
            "verdict": b1_verdict,
            "per_gene_ifn_jak": ifn_rows,
        },
        "b2_mechanism_crosstalk": {
            "il15_axis_induced": bool(
                crosstalk["IL15"]["induced_sig"] or crosstalk["IL15RA"]["induced_sig"]
            ),
            "il1b_induced": bool(crosstalk["IL1B"]["induced_sig"]),
            "pde4b_induced": bool(crosstalk["PDE4B"]["induced_sig"]),
            "s1pr1_negative_control_pass": s1pr1_neg_pass,
            "genes": crosstalk,
        },
    }


# ---------------------------------------------------------------------------
# Arm C: GSE188603 — PIG3V Vitiligo Melanocytes +/- Hydroxychloroquine
# ---------------------------------------------------------------------------


def parse_gse188603_fpkm(fpkm_gz_path: Path) -> dict[str, dict[str, float]]:
    """Parse GSE188603_genes_fpkm_expression.txt.gz summing duplicate symbols."""
    genes: dict[str, dict[str, float]] = {}
    with gzip.open(fpkm_gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        header = fh.readline().split()
        if len(header) < 6:
            raise ValueError(f"Unexpected GSE188603 header: {header}")
        for line in fh:
            parts = line.split()
            if len(parts) < 6:
                continue
            sym = parts[1].strip().upper()
            if not sym or sym == "-":
                continue
            vals = [_safe_float(parts[i]) for i in (2, 3, 4, 5)]
            if any(v is None for v in vals):
                continue
            hcq1, hcq2, ng1, ng2 = (float(v) for v in vals if v is not None)
            slot = genes.setdefault(sym, {"HCQ1": 0.0, "HCQ2": 0.0, "NG1": 0.0, "NG2": 0.0})
            slot["HCQ1"] += hcq1
            slot["HCQ2"] += hcq2
            slot["NG1"] += ng1
            slot["NG2"] += ng2
    return genes


def _gene_hcq_stats(genes: dict[str, dict[str, float]], sym: str) -> dict[str, Any]:
    rec = genes.get(sym)
    if rec is None:
        return {
            "gene": sym,
            "present": False,
            "mean_ng_fpkm": None,
            "mean_hcq_fpkm": None,
            "log2fc_hcq_vs_ng": None,
        }
    mean_hcq = 0.5 * (rec["HCQ1"] + rec["HCQ2"])
    mean_ng = 0.5 * (rec["NG1"] + rec["NG2"])
    lfc = math.log2((mean_hcq + 1.0) / (mean_ng + 1.0))
    return {
        "gene": sym,
        "present": True,
        "mean_ng_fpkm": round(mean_ng, 4),
        "mean_hcq_fpkm": round(mean_hcq, 4),
        "log2fc_hcq_vs_ng": round(lfc, 4),
    }


def _module_hcq_summary(
    genes: dict[str, dict[str, float]],
    panel: tuple[str, ...],
) -> dict[str, Any]:
    rows = [_gene_hcq_stats(genes, g) for g in panel]
    lfcs = [float(r["log2fc_hcq_vs_ng"]) for r in rows if r["log2fc_hcq_vs_ng"] is not None]
    mean_lfc = statistics.fmean(lfcs) if lfcs else 0.0
    med_lfc = statistics.median(lfcs) if lfcs else 0.0
    w_stat, w_p = _wilcoxon_p(lfcs, alternative="two-sided") if len(lfcs) >= 4 else (None, None)
    return {
        "n_genes_found": len(lfcs),
        "n_total": len(panel),
        "n_up": sum(1 for v in lfcs if v > 0.0),
        "n_down": sum(1 for v in lfcs if v < 0.0),
        "mean_log2fc": round(mean_lfc, 4),
        "median_log2fc": round(med_lfc, 4),
        "wilcoxon_stat": w_stat,
        "wilcoxon_p_two_sided": w_p,
        "per_gene": rows,
    }


def evaluate_arm_c_gse188603(fpkm_gz_path: Path) -> dict[str, Any]:
    """Run locked Arm C (C1, C2) on GSE188603 PIG3V melanocytes +/- HCQ."""
    genes = parse_gse188603_fpkm(fpkm_gz_path)
    c1 = _module_hcq_summary(genes, HCQ_ENGAGEMENT_GENES)
    hcq_engaged = bool(float(c1["mean_log2fc"]) >= 0.30 and int(c1["n_up"]) >= 4)

    mel_diff = _module_hcq_summary(genes, MEL_DIFF_GENES)
    mcsc = _module_hcq_summary(genes, MCSC_CORE_GENES)
    ifn_jak = _module_hcq_summary(genes, IFN_JAK_MODULE)

    exploratory = {
        g: _gene_hcq_stats(genes, g) for g in ("PDE4B", "ITGA6", "LAMC2", "IL15RA", "IL1B", "S1PR1")
    }

    mcsc_trigger = bool(
        abs(float(mcsc["mean_log2fc"])) >= 0.50
        and mcsc["wilcoxon_p_two_sided"] is not None
        and float(mcsc["wilcoxon_p_two_sided"]) < 0.05
    )
    ifn_trigger = bool(
        abs(float(ifn_jak["mean_log2fc"])) >= 0.50
        and ifn_jak["wilcoxon_p_two_sided"] is not None
        and float(ifn_jak["wilcoxon_p_two_sided"]) < 0.05
    )
    verdict = (
        "HCQ_MODULATES_MELANOCYTE_AXIS"
        if (mcsc_trigger or ifn_trigger)
        else "HCQ_BASAL_PIG3V_NEUTRAL_OR_UNDERPOWERED"
    )

    return {
        "cohort": "GSE188603",
        "cell_line": "PIG3V human vitiligo melanocytes",
        "design": "2 HCQ (1 ug/mL, 24 h) vs 2 untreated (module-level inference only)",
        "n_genes_parsed": len(genes),
        "c1_hcq_target_engagement": {
            **c1,
            "hcq_engagement_detected": hcq_engaged,
            "flag": "HCQ_ENGAGEMENT_DETECTED" if hcq_engaged else "HCQ_LOW_DOSE_WEAK_ENGAGEMENT",
        },
        "c2_vitiligo_melanocyte_modules": {
            "mel_diff": mel_diff,
            "mcsc_core": mcsc,
            "ifn_jak_module": ifn_jak,
            "exploratory_mechanism_genes": exploratory,
            "mcsc_trigger": mcsc_trigger,
            "ifn_trigger": ifn_trigger,
            "verdict": verdict,
        },
    }


# ---------------------------------------------------------------------------
# Arm D: GSE168325 — n=1 Paired Vitiligo Skin PrimeView Microarray (GPL15207)
# ---------------------------------------------------------------------------


def parse_gpl15207_probe_map(soft_gz_path: Path) -> dict[str, str]:
    """Map Affymetrix PrimeView probe IDs to primary HGNC gene symbols."""
    probe_to_gene: dict[str, str] = {}
    in_table = False
    id_idx = -1
    sym_idx = -1
    with gzip.open(soft_gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if line == "!platform_table_begin":
                in_table = True
                hdr = fh.readline().rstrip("\r\n").split("\t")
                id_idx = hdr.index("ID")
                sym_idx = hdr.index("Gene Symbol")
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


def evaluate_arm_d_gse168325(matrix_gz_path: Path, gpl_soft_gz_path: Path) -> dict[str, Any]:
    """Run locked Arm D (n=1 directional corroboration) on GSE168325."""
    probe_map = parse_gpl15207_probe_map(gpl_soft_gz_path)
    raw_probes: list[tuple[str, float, float]] = []
    pos_vals: list[float] = []

    in_table = False
    nl_idx = 1
    ls_idx = 2
    with gzip.open(matrix_gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if line == "!series_matrix_table_begin":
                in_table = True
                hdr = [c.strip().strip('"') for c in fh.readline().rstrip("\r\n").split("\t")]
                if "GSM5136288" in hdr and "GSM5136289" in hdr:
                    nl_idx = hdr.index("GSM5136288")
                    ls_idx = hdr.index("GSM5136289")
                continue
            if not in_table:
                continue
            if line == "!series_matrix_table_end":
                break
            parts = [c.strip().strip('"') for c in line.split("\t")]
            if len(parts) <= max(nl_idx, ls_idx):
                continue
            pid = parts[0]
            gene = probe_map.get(pid)
            if gene is None:
                continue
            nl = _safe_float(parts[nl_idx])
            ls = _safe_float(parts[ls_idx])
            if nl is None or ls is None:
                continue
            raw_probes.append((gene, nl, ls))
            if nl > 0.0:
                pos_vals.append(nl)
            if ls > 0.0:
                pos_vals.append(ls)

    med_pos = statistics.median(pos_vals) if pos_vals else 0.0
    scale = "linear" if med_pos > 30.0 else "already_log2"

    # Collapse probes per gene on log2 scale
    gene_accum: dict[str, tuple[list[float], list[float]]] = {}
    for gene, nl_raw, ls_raw in raw_probes:
        nl_log = math.log2(max(nl_raw, 0.0) + 1.0) if scale == "linear" else nl_raw
        ls_log = math.log2(max(ls_raw, 0.0) + 1.0) if scale == "linear" else ls_raw
        bucket = gene_accum.setdefault(gene, ([], []))
        bucket[0].append(nl_log)
        bucket[1].append(ls_log)

    gene_log2_nl = {g: statistics.fmean(v[0]) for g, v in gene_accum.items()}
    gene_log2_ls = {g: statistics.fmean(v[1]) for g, v in gene_accum.items()}

    # Restore non-negative linear values for exact sealed score formulas
    def _to_linear(log_map: dict[str, float]) -> dict[str, float]:
        return {g: max((2.0**v) - 1.0, 0.0) for g, v in log_map.items()}

    lin_nl = _to_linear(gene_log2_nl)
    lin_ls = _to_linear(gene_log2_ls)

    # D1: 5-gene mature melanocyte control
    d1_rows: list[dict[str, Any]] = []
    for g in MATURE_MEL_5_GENES:
        nl_v = gene_log2_nl.get(g)
        ls_v = gene_log2_ls.get(g)
        d1_rows.append(
            {
                "gene": g,
                "nl_log2": round(nl_v, 4) if nl_v is not None else None,
                "ls_log2": round(ls_v, 4) if ls_v is not None else None,
                "delta_ls_minus_nl": round(ls_v - nl_v, 4)
                if (nl_v is not None and ls_v is not None)
                else None,
            }
        )
    d1_deltas = [
        float(r["delta_ls_minus_nl"]) for r in d1_rows if r["delta_ls_minus_nl"] is not None
    ]
    d1_n_down = sum(1 for d in d1_deltas if d < 0.0)
    d1_mean = statistics.fmean(d1_deltas) if d1_deltas else 0.0
    d1_pass = bool(d1_n_down >= 4 and d1_mean <= -0.50)

    # D2: Sealed 12-gene S_McSC directional corroboration
    mcsc_nl = compute_follicular_score(lin_nl)
    mcsc_ls = compute_follicular_score(lin_ls)
    d2_rows: list[dict[str, Any]] = []
    for g in MCSC_CORE_GENES:
        nl_v = gene_log2_nl.get(g)
        ls_v = gene_log2_ls.get(g)
        d2_rows.append(
            {
                "gene": g,
                "nl_log2": round(nl_v, 4) if nl_v is not None else None,
                "ls_log2": round(ls_v, 4) if ls_v is not None else None,
                "delta_ls_minus_nl": round(ls_v - nl_v, 4)
                if (nl_v is not None and ls_v is not None)
                else None,
            }
        )
    d2_n_down = sum(
        1
        for r in d2_rows
        if r["delta_ls_minus_nl"] is not None and float(r["delta_ls_minus_nl"]) < 0.0
    )
    delta_s_mcsc = mcsc_ls.s_mcsc - mcsc_nl.s_mcsc
    d2_pass = bool(delta_s_mcsc < 0.0 and d2_n_down >= 8)

    # D3: Sealed S_TRM & S1PR1 whole-skin diagnostic
    trm_nl = compute_trm_score(lin_nl)
    trm_ls = compute_trm_score(lin_ls)

    verdict = (
        "GSE168325_N1_MCSC_DIRECTIONAL_CONFIRMED"
        if (d1_pass and d2_pass)
        else "GSE168325_N1_DISCORDANT_OR_INCONCLUSIVE"
    )

    return {
        "cohort": "GSE168325",
        "platform": "GPL15207 (Affymetrix PrimeView)",
        "scope_warning": "n=1 paired LS vs NL arrays; directional corroboration only (never inferential)",
        "detected_scale": scale,
        "median_positive_signal": round(med_pos, 4),
        "n_mapped_genes": len(gene_log2_nl),
        "d1_mature_melanocyte_control": {
            "n_down_ls_lt_nl": d1_n_down,
            "n_total": len(MATURE_MEL_5_GENES),
            "mean_delta_log2": round(d1_mean, 4),
            "pass": d1_pass,
            "per_gene": d1_rows,
        },
        "d2_mcsc_directional_corroboration": {
            "s_mcsc_nl": round(mcsc_nl.s_mcsc, 5),
            "s_mcsc_ls": round(mcsc_ls.s_mcsc, 5),
            "delta_s_mcsc": round(delta_s_mcsc, 5),
            "s_mel_diff_nl": round(mcsc_nl.s_mel_diff, 5),
            "s_mel_diff_ls": round(mcsc_ls.s_mel_diff, 5),
            "n_mcsc_genes_down": d2_n_down,
            "n_total": len(MCSC_CORE_GENES),
            "pass": d2_pass,
            "per_gene": d2_rows,
        },
        "d3_whole_skin_trm_s1pr1_diagnostic": {
            "s_trm_nl": round(trm_nl.normalized_score, 5),
            "s_trm_ls": round(trm_ls.normalized_score, 5),
            "delta_s_trm": round(trm_ls.normalized_score - trm_nl.normalized_score, 5),
            "log_trm_nl": round(math.log2(1.0 + trm_nl.trm_core_mean), 5),
            "log_trm_ls": round(math.log2(1.0 + trm_ls.trm_core_mean), 5),
            "log_circ_nl": round(math.log2(1.0 + trm_nl.circulating_mean), 5),
            "log_circ_ls": round(math.log2(1.0 + trm_ls.circulating_mean), 5),
            "s1pr1_nl_log2": round(gene_log2_nl["S1PR1"], 4) if "S1PR1" in gene_log2_nl else None,
            "s1pr1_ls_log2": round(gene_log2_ls["S1PR1"], 4) if "S1PR1" in gene_log2_ls else None,
            "trm_core_present": sum(1 for g in TRM_CORE_GENES if g in gene_log2_nl),
            "trm_circ_present": sum(1 for g in CIRCULATING_EGRESS_GENES if g in gene_log2_nl),
            "trm_hk_present": sum(1 for g in HOUSEKEEPING_GENES if g in gene_log2_nl),
        },
        "verdict": verdict,
    }


def run_multi_context_validation(
    geo_dir: Path = DEFAULT_GEO_DIR,
    *,
    prereg_doc: Path = DEFAULT_PREREG_DOC,
    prereg_seal: Path = DEFAULT_PREREG_SEAL,
) -> dict[str, Any]:
    """Execute all four pre-registered arms and assemble strict RFC 8259 JSON."""
    seal = verify_prereg_seal(prereg_doc, prereg_seal)
    if not seal["verified"]:
        raise RuntimeError(f"Pre-registration seal verification failed: {seal}")

    arm_a = evaluate_arm_a_gse229557(geo_dir / "GSE229557")
    arm_b = evaluate_arm_b_gse295344(geo_dir / "GSE295344" / "GSE295344_C1_3_vs_I1_3.DESeq.xlsx")
    arm_c = evaluate_arm_c_gse188603(
        geo_dir / "GSE188603" / "GSE188603_genes_fpkm_expression.txt.gz"
    )
    arm_d = evaluate_arm_d_gse168325(
        geo_dir / "GSE168325" / "GSE168325_series_matrix.txt.gz",
        geo_dir / "GSE168325" / "GPL15207.soft.gz",
    )

    return {
        "preregistration_id": "PREREG-MULTI-CONTEXT-HUMAN-2026-V1",
        "generated_at": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "seal": seal,
        "decision": {
            "arm_a_tcr_compartment_verdict": arm_a["a1_skin_vs_blood_compartmentalization"][
                "verdict"
            ],
            "arm_a_tcr_similarity_verdict": arm_a["a2_vitiligo_tumor_vs_blood_similarity"][
                "verdict"
            ],
            "arm_a_tcr_privacy_verdict": arm_a["a3_private_vs_public_repertoire"]["verdict"],
            "arm_b_neutrophil_ifn_verdict": arm_b["b1_ifn_pdl1_positive_control"]["verdict"],
            "arm_b_s1pr1_neg_control_pass": arm_b["b2_mechanism_crosstalk"][
                "s1pr1_negative_control_pass"
            ],
            "arm_c_hcq_verdict": arm_c["c2_vitiligo_melanocyte_modules"]["verdict"],
            "arm_d_n1_skin_verdict": arm_d["verdict"],
        },
        "arm_a_gse229557_tcr": arm_a,
        "arm_b_gse295344_neutrophils": arm_b,
        "arm_c_gse188603_pig3v_hcq": arm_c,
        "arm_d_gse168325_n1_skin": arm_d,
    }


def write_validation_json(payload: dict[str, Any], out_path: Path = DEFAULT_OUTPUT_JSON) -> Path:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    out_path.write_text(text, encoding="utf-8")
    return out_path
