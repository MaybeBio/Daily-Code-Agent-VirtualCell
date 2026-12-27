"""Pre-registered human 4-tissue CD8+ T_RM scRNA+scTCR, Fluoxetine vs NB-UVB, microbiome/HA, and ear-skin validation (Seal #22).

Implements ``PREREG-HUMAN-TRM-SCRNA-FLUOXETINE-MICROBIOME-2026-V1`` (cryptographically sealed in
``forecasts/human-trm-fluoxetine-microbiome-preregistration.sha256`` before reading any numeric
matrix) across four untouched GEO cohorts (64 total samples):

- **Arm H (`GSE176487`, `Homo sapiens`, `n = 1` human donor `PT649`, 4 matched tissues: `Skin`,
  `Blood`, `LN`, `Tumor`; 4 10x scRNA-seq + 4 paired scTCR-seq libraries):** Endothelium-free
  human `CD8+` T-cell test of unmodified sealed 17-gene ``S_TRM`` (``2c102804``), T-cell-intrinsic
  ``S1PR1`` suppression, and paired single-cell `TRB` clonotype residency coupling.
- **Arm F (`GSE344141`, 2026, `n = 12` mouse dorsal skin: `3 Ctrl`, `3 RPT`, `3 RPT+Flu`,
  `3 RPT+NB-UVB`):** Pharmacological topical fluoxetine vs NB-UVB McSC/Wnt mobilization,
  inflammatory head-to-head audit, and 12th ``S1pr1`` negative-control check.
- **Arm G (`GSE273242`, `PMID 40329424`, `n = 38` mouse tail skin):** High-powered ``9 vs 9``
  vitiligo conservation, gut-microbiome antibiotic depletion (``Vitiligo+ABX`` `n = 6` vs
  ``Vitiligo`` `n = 9`), sterile hippuric acid oxidative-stress orthogonality (``Ctrl+HA`` `n = 5`
  vs ``Vehicle`` `n = 3`), and 13th ``S1pr1`` negative-control check.
- **Arm E (`GSE53147`, `PMID 24523323`, `n = 6` Illumina `GPL6887` mouse ear-skin microarrays):**
  Cross-platform ear-skin vitiligo conservation (``3`` Vitiligo vs ``3`` Control) and 14th
  ``S1pr1`` negative-control check.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import math
import re
import statistics
import tarfile
from collections import Counter
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np
from scipy.io import mmread
from scipy.sparse import csc_array
from scipy.stats import mannwhitneyu

from vitiligo.models.follicular_score import MCSC_CORE_GENES, MEL_DIFF_GENES
from vitiligo.models.mitf_niche_uvb_vitiligo import (
    IFN_JAK_SLOTS,
    ISG_INNATE_SLOTS,
    MCSC_CORE_SLOTS,
    MECHANISM_TARGETS,
    MEL_DIFF_SLOTS,
    _auroc,
    _compute_mouse_strm,
    _module_score,
    _mwu_summary,
)
from vitiligo.models.trm_score import compute_trm_score

DEFAULT_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_GEO_DIR = DEFAULT_ROOT / "data" / "geo"
DEFAULT_PREREG_DOC = (
    DEFAULT_ROOT / "docs/durability/human-trm-fluoxetine-microbiome-preregistration.md"
)
DEFAULT_PREREG_SEAL = (
    DEFAULT_ROOT / "forecasts/human-trm-fluoxetine-microbiome-preregistration.sha256"
)
DEFAULT_OUTPUT_JSON = (
    DEFAULT_ROOT / "docs/durability/data/human-trm-fluoxetine-microbiome-validation.json"
)

UPR_STRESS_8: tuple[str, ...] = (
    "DDIT3",
    "HMOX1",
    "GDF15",
    "HSPA5",
    "XBP1",
    "ATF4",
    "SQSTM1",
    "IL6",
)
UPR_STRESS_SLOTS: tuple[tuple[str, tuple[str, ...]], ...] = tuple((g, (g,)) for g in UPR_STRESS_8)

WNT_HTR1A_8: tuple[str, ...] = (
    "HTR1A",
    "WNT7A",
    "WNT10B",
    "CTNNB1",
    "AXIN2",
    "LEF1",
    "TCF7",
    "WLS",
)
WNT_HTR1A_SLOTS: tuple[tuple[str, tuple[str, ...]], ...] = tuple((g, (g,)) for g in WNT_HTR1A_8)

ARM_H_AUDIT_GENES: tuple[str, ...] = (
    "IL2RB",
    "IL7R",
    "IL2RG",
    "IL15RA",
    "CXCR6",
    "CD69",
    "ITGAE",
    "ZNF683",
    "PDCD1",
    "PDE4B",
    "GZMB",
    "PRF1",
    "IFNG",
    "S1PR1",
    "CCR7",
    "SELL",
    "CD8A",
    "CD8B",
    "CXCL9",
    "CXCL10",
    "ACTB",
    "GAPDH",
    "RPLP0",
)

ARM_H_TISSUE_PREFIXES: dict[str, tuple[str, str]] = {
    "Blood": ("GSM5366303_PT649_blood", "GSM5366307_PT649_blood"),
    "Skin": ("GSM5366304_PT649_skin", "GSM5366308_PT649_skin"),
    "Tumor": ("GSM5366305_PT649_tumor", "GSM5366309_PT649_tumor"),
    "LN": ("GSM5366306_PT649_LN", "GSM5366310_PT649_LN"),
}


def verify_prereg_seal(
    doc_path: Path = DEFAULT_PREREG_DOC,
    seal_path: Path = DEFAULT_PREREG_SEAL,
) -> dict[str, Any]:
    """Verify the pre-amendments SHA-256 cryptographic seal of PREREG #22."""
    raw = doc_path.read_text(encoding="utf-8")
    tokens = seal_path.read_text(encoding="utf-8").strip().split()
    sealed = tokens[0] if tokens else ""
    timestamp = tokens[-1] if len(tokens) >= 2 else ""
    original = re.sub(r"## Amendments\n\n[\s\S]*\Z", "## Amendments\n\nNone yet.\n", raw)
    computed = hashlib.sha256(original.encode("utf-8")).hexdigest()
    if computed != sealed:
        raise ValueError(
            f"Pre-registration seal mismatch for {doc_path}: computed={computed} sealed={sealed}"
        )
    return {
        "prereg_id": "PREREG-HUMAN-TRM-SCRNA-FLUOXETINE-MICROBIOME-2026-V1",
        "sealed_sha256": sealed,
        "computed_sha256": computed,
        "sealed_utc": timestamp,
        "verified": True,
    }


def _morisita_horn(counts_a: Counter[str], counts_b: Counter[str]) -> float:
    """Standard Morisita-Horn overlap index between two repertoire count distributions."""
    na = sum(counts_a.values())
    nb = sum(counts_b.values())
    if na == 0 or nb == 0:
        return 0.0
    da = sum((v / na) ** 2 for v in counts_a.values())
    db = sum((v / nb) ** 2 for v in counts_b.values())
    denom = da + db
    if denom == 0.0:
        return 0.0
    shared = set(counts_a) & set(counts_b)
    num = 2.0 * sum((counts_a[k] / na) * (counts_b[k] / nb) for k in shared)
    return num / denom


def _compute_human_strm(cp10k: dict[str, float]) -> dict[str, Any]:
    """Run unmodified sealed 17-gene S_TRM (2c102804) on linear human CP10K."""
    res = compute_trm_score(cp10k)
    return {
        "s_trm": round(float(res.normalized_score), 4),
        "raw_score": round(float(res.raw_score), 4),
        "log_trm": round(math.log2(1.0 + float(res.trm_core_mean)), 4),
        "log_circ": round(math.log2(1.0 + float(res.circulating_mean)), 4),
        "log_norm": round(math.log2(1.0 + float(res.housekeeping_mean)), 4),
        "detected_core_genes": int(res.detected_core_genes),
        "total_core_genes": int(res.total_core_genes),
    }


def _parse_10x_trb_contigs(csv_gz_bytes: bytes) -> dict[str, str]:
    """Extract primary productive TRB CDR3 amino acid per cell barcode from 10x VDJ contigs."""
    best: dict[str, tuple[int, int, str]] = {}
    with gzip.open(io.BytesIO(csv_gz_bytes), "rt", encoding="utf-8", errors="replace") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            if row.get("chain") != "TRB":
                continue
            if str(row.get("is_cell", "")).lower() != "true":
                continue
            if str(row.get("high_confidence", "")).lower() != "true":
                continue
            if str(row.get("productive", "")).lower() != "true":
                continue
            cdr3 = (row.get("cdr3") or "").strip()
            bc = (row.get("barcode") or "").strip()
            if not cdr3 or not bc or cdr3.lower() == "none":
                continue
            umis = int(float(row.get("umis") or 0))
            reads = int(float(row.get("reads") or 0))
            prev = best.get(bc)
            if prev is None or (umis, reads) > (prev[0], prev[1]):
                best[bc] = (umis, reads, cdr3)
    return {bc: tup[2] for bc, tup in best.items()}


def load_gse176487_human_trm_tar(tar_path: Path) -> dict[str, dict[str, Any]]:
    """Load all 4 matched human PT649 tissues (10x scRNA-seq + paired scTCR TRB) from tar."""
    tissues: dict[str, dict[str, Any]] = {}
    with tarfile.open(tar_path, "r") as tf:
        members = {Path(m.name).name: m for m in tf.getmembers()}
        for tissue, (gex_pref, tcr_pref) in ARM_H_TISSUE_PREFIXES.items():
            bc_m = members[f"{gex_pref}_barcodes.tsv.gz"]
            ft_m = members[f"{gex_pref}_features.tsv.gz"]
            mx_m = members[f"{gex_pref}_matrix.mtx.gz"]
            tc_m = members[f"{tcr_pref}_filtered_contig_annotations.csv.gz"]

            bc_f = tf.extractfile(bc_m)
            ft_f = tf.extractfile(ft_m)
            mx_f = tf.extractfile(mx_m)
            tc_f = tf.extractfile(tc_m)
            assert bc_f and ft_f and mx_f and tc_f

            with gzip.open(bc_f, "rt", encoding="utf-8") as gz_bc:
                barcodes = [line.strip() for line in gz_bc if line.strip()]
            with gzip.open(ft_f, "rt", encoding="utf-8") as gz_ft:
                features = [line.rstrip("\n").split("\t")[1].strip().upper() for line in gz_ft]
            with gzip.open(mx_f, "rb") as gz_mx:
                mat = csc_array(mmread(gz_mx, spmatrix=False))
            trb_by_bc = _parse_10x_trb_contigs(tc_f.read())

            # Vectorized QC (n_genes >= 200, n_umi >= 500, pct_mt <= 20%)
            total_umi = np.asarray(mat.sum(axis=0)).ravel().astype(np.float64)
            n_genes = np.diff(mat.indptr)
            mt_idx = [i for i, sym in enumerate(features) if sym.startswith("MT-")]
            if mt_idx:
                mt_umi = np.asarray(mat[mt_idx, :].sum(axis=0)).ravel().astype(np.float64)
            else:
                mt_umi = np.zeros_like(total_umi)
            pct_mt = np.divide(mt_umi * 100.0, np.maximum(total_umi, 1.0))
            qc_mask = (n_genes >= 200) & (total_umi >= 500.0) & (pct_mt <= 20.0)

            # Map symbols -> list of feature indices (handle any duplicate gene symbols cleanly)
            sym_to_idx: dict[str, list[int]] = {}
            for idx, sym in enumerate(features):
                sym_to_idx.setdefault(sym, []).append(idx)

            def _gene_vec(
                sym: str,
                _mat: csc_array = mat,
                _s2i: dict[str, list[int]] = sym_to_idx,
            ) -> np.ndarray:
                idxs = _s2i.get(sym, [])
                if not idxs:
                    return np.zeros(_mat.shape[1], dtype=np.float64)
                return np.asarray(_mat[idxs, :].sum(axis=0)).ravel().astype(np.float64)

            cd3 = _gene_vec("CD3D") + _gene_vec("CD3E") + _gene_vec("CD3G")
            cd8 = _gene_vec("CD8A") + _gene_vec("CD8B")
            cd4 = _gene_vec("CD4")
            cd8_mask = qc_mask & (cd3 > 0) & (cd8 > 0) & (cd4 == 0)
            cd8_cols = np.flatnonzero(cd8_mask)

            # Pseudobulk linear CP10K across pure QC CD8+ T cells
            cd8_total_umi = float(total_umi[cd8_cols].sum())
            scale_pb = 10_000.0 / max(cd8_total_umi, 1.0)
            pb_cp10k: dict[str, float] = {}
            pct_expr: dict[str, float] = {}
            sc_log2: dict[str, np.ndarray] = {}

            cd8_umi_vec = total_umi[cd8_cols]
            for g in ARM_H_AUDIT_GENES:
                vec = _gene_vec(g)[cd8_cols]
                pb_cp10k[g] = float(vec.sum()) * scale_pb
                pct_expr[g] = float((vec > 0).mean()) * 100.0 if len(cd8_cols) else 0.0
                sc_log2[g] = np.log2(1.0 + vec / np.maximum(cd8_umi_vec, 1.0) * 10_000.0)

            cd8_barcodes = [barcodes[int(i)] for i in cd8_cols]
            tissues[tissue] = {
                "tissue": tissue,
                "n_raw_cells": int(mat.shape[1]),
                "n_qc_cells": int(qc_mask.sum()),
                "n_cd8_cells": len(cd8_cols),
                "cd8_total_umi": round(cd8_total_umi),
                "pb_cp10k": pb_cp10k,
                "pct_expr": pct_expr,
                "sc_log2": sc_log2,
                "cd8_barcodes": cd8_barcodes,
                "trb_by_bc": trb_by_bc,
            }
    return tissues


def evaluate_gse176487_human_trm(tissues: dict[str, dict[str, Any]]) -> dict[str, Any]:
    """Arm H: Evaluate human PT649 endothelium-free CD8+ S_TRM, S1PR1, and paired scTCR."""
    # H1: Pseudobulk sealed S_TRM and S1PR1 across all 4 tissues
    tissue_summary: dict[str, Any] = {}
    for name in ("Skin", "Blood", "LN", "Tumor"):
        t = tissues[name]
        strm = _compute_human_strm(t["pb_cp10k"])
        s1_cp10k = t["pb_cp10k"].get("S1PR1", 0.0)
        tissue_summary[name] = {
            "n_raw_cells": t["n_raw_cells"],
            "n_qc_cells": t["n_qc_cells"],
            "n_cd8_cells": t["n_cd8_cells"],
            **strm,
            "s1pr1_pb_cp10k": round(s1_cp10k, 4),
            "s1pr1_pb_log2": round(math.log2(1.0 + s1_cp10k), 4),
        }

    skin_s1 = tissue_summary["Skin"]["s1pr1_pb_log2"]
    blood_s1 = tissue_summary["Blood"]["s1pr1_pb_log2"]
    ln_s1 = tissue_summary["LN"]["s1pr1_pb_log2"]

    skin_s1_sc = tissues["Skin"]["sc_log2"]["S1PR1"]
    blood_s1_sc = tissues["Blood"]["sc_log2"]["S1PR1"]
    sc_s1_res = mannwhitneyu(skin_s1_sc, blood_s1_sc, alternative="less")

    skin_cd69_sc = tissues["Skin"]["sc_log2"]["CD69"]
    blood_cd69_sc = tissues["Blood"]["sc_log2"]["CD69"]
    sc_cd69_res = mannwhitneyu(skin_cd69_sc, blood_cd69_sc, alternative="greater")

    h1_pass = (
        tissue_summary["Skin"]["s_trm"] > tissue_summary["Blood"]["s_trm"]
        and tissue_summary["Skin"]["s_trm"] > tissue_summary["LN"]["s_trm"]
        and tissue_summary["Skin"]["s_trm"] > 0.20
        and (skin_s1 - blood_s1) <= -1.0
        and (skin_s1 - ln_s1) <= -1.0
        and float(sc_s1_res.pvalue) < 1e-5
        and float(sc_cd69_res.pvalue) < 1e-5
    )
    h1_verdict = (
        "HUMAN_FACS_CD8_STRM_DOUBLE_DISSOCIATION_CONFIRMED"
        if h1_pass
        else "HUMAN_FACS_CD8_STRM_NOT_CONFIRMED"
    )

    # H2: Paired scTCR clonotypes linked to QC CD8+ T cells
    cd8_trb_counts: dict[str, Counter[str]] = {}
    for name in ("Skin", "Blood", "LN", "Tumor"):
        t = tissues[name]
        cnt: Counter[str] = Counter()
        for bc in t["cd8_barcodes"]:
            cdr3 = t["trb_by_bc"].get(bc)
            if cdr3:
                cnt[cdr3] += 1
        cd8_trb_counts[name] = cnt

    skin_clones = set(cd8_trb_counts["Skin"])
    blood_clones = set(cd8_trb_counts["Blood"])
    ln_clones = set(cd8_trb_counts["LN"])
    tumor_clones = set(cd8_trb_counts["Tumor"])

    skin_absent_blood = skin_clones - blood_clones
    frac_skin_absent_blood = len(skin_absent_blood) / max(len(skin_clones), 1)

    overlap_matrix: dict[str, dict[str, Any]] = {}
    for a in ("Skin", "Blood", "LN", "Tumor"):
        overlap_matrix[a] = {}
        sa = set(cd8_trb_counts[a])
        for b in ("Skin", "Blood", "LN", "Tumor"):
            sb = set(cd8_trb_counts[b])
            union = len(sa | sb)
            overlap_matrix[a][b] = {
                "shared_clones": len(sa & sb),
                "jaccard": round(len(sa & sb) / max(union, 1), 4),
                "morisita_horn": round(_morisita_horn(cd8_trb_counts[a], cd8_trb_counts[b]), 4),
            }

    # Single-cell SC_RESIDENCY_6: Skin-exclusive vs Skin+Blood shared (in Skin & Blood) vs Blood-exclusive
    def _residency_vec(t_obj: dict[str, Any]) -> np.ndarray:
        sc = t_obj["sc_log2"]
        pos = (sc["CD69"] + sc["ITGAE"] + sc["CXCR6"]) / 3.0
        neg = (sc["S1PR1"] + sc["CCR7"] + sc["SELL"]) / 3.0
        return np.asarray(pos - neg, dtype=np.float64)

    skin_res = _residency_vec(tissues["Skin"])
    blood_res = _residency_vec(tissues["Blood"])
    ln_res = _residency_vec(tissues["LN"])
    tumor_res = _residency_vec(tissues["Tumor"])

    skin_excl_vals: list[float] = []
    skin_shared_in_skin_vals: list[float] = []
    for idx, bc in enumerate(tissues["Skin"]["cd8_barcodes"]):
        cdr3 = tissues["Skin"]["trb_by_bc"].get(bc)
        if not cdr3:
            continue
        if cdr3 in blood_clones:
            skin_shared_in_skin_vals.append(float(skin_res[idx]))
        else:
            skin_excl_vals.append(float(skin_res[idx]))

    blood_excl_vals: list[float] = []
    blood_shared_in_blood_vals: list[float] = []
    for idx, bc in enumerate(tissues["Blood"]["cd8_barcodes"]):
        cdr3 = tissues["Blood"]["trb_by_bc"].get(bc)
        if not cdr3:
            continue
        if cdr3 in skin_clones:
            blood_shared_in_blood_vals.append(float(blood_res[idx]))
        else:
            blood_excl_vals.append(float(blood_res[idx]))

    res_cmp = mannwhitneyu(skin_excl_vals, blood_excl_vals, alternative="greater")
    delta_res_excl = statistics.fmean(skin_excl_vals) - statistics.fmean(blood_excl_vals)
    u_norm = float(res_cmp.statistic) / max(len(skin_excl_vals) * len(blood_excl_vals), 1)

    h2_pass = (
        frac_skin_absent_blood >= 0.50 and delta_res_excl >= 0.50 and float(res_cmp.pvalue) < 1e-5
    )
    h2_verdict = (
        "HUMAN_SCTCR_SKIN_RESIDENCY_COUPLED" if h2_pass else "HUMAN_SCTCR_RESIDENCY_UNCOUPLED"
    )

    # H3: Survival receptor & effector audit across all 4 human tissues
    gene_audit: dict[str, dict[str, Any]] = {}
    for g in ARM_H_AUDIT_GENES:
        row: dict[str, Any] = {}
        for name in ("Skin", "Blood", "LN", "Tumor"):
            cp = tissues[name]["pb_cp10k"].get(g, 0.0)
            row[name] = {
                "cp10k": round(cp, 3),
                "log2_cp10k": round(math.log2(1.0 + cp), 4),
                "pct_cells": round(tissues[name]["pct_expr"].get(g, 0.0), 2),
            }
        row["delta_skin_minus_blood_log2"] = round(
            row["Skin"]["log2_cp10k"] - row["Blood"]["log2_cp10k"], 4
        )
        row["delta_skin_minus_ln_log2"] = round(
            row["Skin"]["log2_cp10k"] - row["LN"]["log2_cp10k"], 4
        )
        gene_audit[g] = row

    return {
        "accession": "GSE176487",
        "donor": "PT649 (strictly n = 1 human long-term melanoma survivor; intra-donor single-cell & clonotype stats)",
        "n_libraries": 8,
        "tissues": tissue_summary,
        "h1_double_dissociation": {
            "skin_s_trm": tissue_summary["Skin"]["s_trm"],
            "blood_s_trm": tissue_summary["Blood"]["s_trm"],
            "ln_s_trm": tissue_summary["LN"]["s_trm"],
            "tumor_s_trm": tissue_summary["Tumor"]["s_trm"],
            "delta_s1pr1_skin_minus_blood_log2": round(skin_s1 - blood_s1, 4),
            "delta_s1pr1_skin_minus_ln_log2": round(skin_s1 - ln_s1, 4),
            "sc_skin_vs_blood_s1pr1_mean_diff": round(
                float(skin_s1_sc.mean() - blood_s1_sc.mean()), 4
            ),
            "sc_skin_vs_blood_s1pr1_p_less": float(sc_s1_res.pvalue),
            "sc_skin_vs_blood_cd69_mean_diff": round(
                float(skin_cd69_sc.mean() - blood_cd69_sc.mean()), 4
            ),
            "sc_skin_vs_blood_cd69_p_greater": float(sc_cd69_res.pvalue),
            "verdict": h1_verdict,
        },
        "h2_paired_sctcr_residency": {
            "unique_cd8_trb_clones": {k: len(v) for k, v in cd8_trb_counts.items()},
            "cd8_cells_with_trb": {k: int(sum(v.values())) for k, v in cd8_trb_counts.items()},
            "skin_clones_absent_in_blood": len(skin_absent_blood),
            "frac_skin_clones_absent_in_blood": round(frac_skin_absent_blood, 4),
            "skin_shared_with_ln": len(skin_clones & ln_clones),
            "skin_shared_with_tumor": len(skin_clones & tumor_clones),
            "overlap_matrix": overlap_matrix,
            "sc_residency_6_by_tissue_mean": {
                "Skin": round(float(skin_res.mean()), 4),
                "Tumor": round(float(tumor_res.mean()), 4),
                "LN": round(float(ln_res.mean()), 4),
                "Blood": round(float(blood_res.mean()), 4),
            },
            "skin_exclusive_n_cells": len(skin_excl_vals),
            "skin_exclusive_mean_residency": round(statistics.fmean(skin_excl_vals), 4)
            if skin_excl_vals
            else math.nan,
            "skin_shared_in_skin_n_cells": len(skin_shared_in_skin_vals),
            "skin_shared_in_skin_mean_residency": round(
                statistics.fmean(skin_shared_in_skin_vals), 4
            )
            if skin_shared_in_skin_vals
            else math.nan,
            "blood_shared_in_blood_n_cells": len(blood_shared_in_blood_vals),
            "blood_shared_in_blood_mean_residency": round(
                statistics.fmean(blood_shared_in_blood_vals), 4
            )
            if blood_shared_in_blood_vals
            else math.nan,
            "blood_exclusive_n_cells": len(blood_excl_vals),
            "blood_exclusive_mean_residency": round(statistics.fmean(blood_excl_vals), 4)
            if blood_excl_vals
            else math.nan,
            "delta_skin_excl_minus_blood_excl": round(delta_res_excl, 4),
            "auroc_skin_excl_vs_blood_excl": round(u_norm, 4),
            "p_skin_excl_gt_blood_excl": float(res_cmp.pvalue),
            "verdict": h2_verdict,
        },
        "h3_gene_audit": gene_audit,
    }


def load_gse344141_counts(
    counts_gz_path: Path,
    ens_to_sym: dict[str, str],
) -> dict[str, dict[str, Any]]:
    """Parse GSE344141 raw counts (12 samples across Ctrl, RPT, Flu, NB-UVB) into CPM & log2(1+CPM)."""
    with gzip.open(counts_gz_path, "rt", encoding="utf-8", errors="replace") as gz:
        header = gz.readline().rstrip("\n").split("\t")
        sample_cols = header[1:]
        counts_by_sample: dict[str, dict[str, float]] = {c: {} for c in sample_cols}
        totals: dict[str, float] = dict.fromkeys(sample_cols, 0.0)
        n_rows = 0
        for line in gz:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < len(header):
                continue
            gid = parts[0].split(".")[0]
            if not gid.startswith("ENSMUSG"):
                continue
            n_rows += 1
            sym = ens_to_sym.get(gid)
            for idx, col in enumerate(sample_cols, start=1):
                val = float(parts[idx])
                totals[col] += val
                if sym:
                    counts_by_sample[col][sym] = counts_by_sample[col].get(sym, 0.0) + val

    samples: dict[str, dict[str, Any]] = {}
    for col in sample_cols:
        if col.startswith("Ctrl_"):
            group = "Ctrl"
        elif col.startswith("RPT_"):
            group = "RPT"
        elif col.startswith("Flu_"):
            group = "Flu"
        elif col.startswith("NB-UVB_"):
            group = "NB-UVB"
        else:
            raise ValueError(f"Unexpected GSE344141 column: {col}")
        scale = 1_000_000.0 / max(totals[col], 1.0)
        cpm = {s: v * scale for s, v in counts_by_sample[col].items()}
        log2_cpm = {s: math.log2(1.0 + v) for s, v in cpm.items()}
        samples[col] = {
            "sample_id": col,
            "group": group,
            "total_mapped_counts": round(totals[col]),
            "n_rows": n_rows,
            "cpm": cpm,
            "log2": log2_cpm,
        }
    return samples


def evaluate_gse344141_fluoxetine(samples: dict[str, dict[str, Any]]) -> dict[str, Any]:
    """Arm F: Evaluate RPT+Fluoxetine vs RPT vs NB-UVB vs Ctrl in 2026 mouse McSC-depletion skin."""
    groups = {
        g: [s for s in samples.values() if s["group"] == g]
        for g in ("Ctrl", "RPT", "Flu", "NB-UVB")
    }
    for g, lst in groups.items():
        if len(lst) != 3:
            raise ValueError(f"Expected 3 samples in {g}, got {len(lst)}")

    def _scores(grp: str, slots: tuple[tuple[str, tuple[str, ...]], ...]) -> list[float]:
        return [_module_score(s["log2"], slots)[0] for s in groups[grp]]

    def _compare_pair(
        pos_grp: str,
        neg_grp: str,
    ) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for name, slots in (
            ("MCSC_CORE", MCSC_CORE_SLOTS),
            ("MEL_DIFF", MEL_DIFF_SLOTS),
            ("WNT_HTR1A_8", WNT_HTR1A_SLOTS),
            ("IFN_JAK_MODULE", IFN_JAK_SLOTS),
            ("ISG_INNATE_12", ISG_INNATE_SLOTS),
            ("UPR_STRESS_8", UPR_STRESS_SLOTS),
        ):
            alt = "greater" if name in ("MCSC_CORE", "MEL_DIFF", "WNT_HTR1A_8") else "two-sided"
            out[name] = _mwu_summary(
                _scores(pos_grp, slots), _scores(neg_grp, slots), alternative=alt
            )
        out["S_TRM"] = _mwu_summary(
            [_compute_mouse_strm(s["cpm"])["s_trm"] for s in groups[pos_grp]],
            [_compute_mouse_strm(s["cpm"])["s_trm"] for s in groups[neg_grp]],
            alternative="two-sided",
        )
        return out

    flu_vs_rpt = _compare_pair("Flu", "RPT")
    uvb_vs_rpt = _compare_pair("NB-UVB", "RPT")
    rpt_vs_ctrl = _compare_pair("RPT", "Ctrl")
    flu_vs_uvb = _compare_pair("Flu", "NB-UVB")

    def _passes_f1(stat: dict[str, float]) -> bool:
        return (
            stat["delta_mean"] >= 0.30
            and stat["auroc"] >= 1.0 - 1e-12
            and stat["p_value"] <= 0.05 + 1e-12
        )

    f1_pass = any(_passes_f1(flu_vs_rpt[m]) for m in ("MCSC_CORE", "MEL_DIFF", "WNT_HTR1A_8"))
    f1_verdict = (
        "FLUOXETINE_MOBILIZES_MCSC_OR_WNT" if f1_pass else "FLUOXETINE_NO_BULK_MCSC_WNT_SIGNAL"
    )

    tracked = (
        "HTR1A",
        "WNT7A",
        "WNT10B",
        "CTNNB1",
        "AXIN2",
        "LEF1",
        "TCF7",
        "WLS",
        "DCT",
        "MITF",
        "TYR",
        "TYRP1",
        "PMEL",
        "MLANA",
        *MECHANISM_TARGETS,
    )
    seen: set[str] = set()
    gene_audit: dict[str, dict[str, Any]] = {}
    for g in tracked:
        if g in seen:
            continue
        seen.add(g)
        vals = {grp: [s["log2"].get(g, 0.0) for s in groups[grp]] for grp in groups}
        gene_audit[g] = {
            "means": {grp: round(statistics.fmean(v), 4) for grp, v in vals.items()},
            "flu_vs_rpt": _mwu_summary(vals["Flu"], vals["RPT"], alternative="two-sided"),
            "uvb_vs_rpt": _mwu_summary(vals["NB-UVB"], vals["RPT"], alternative="two-sided"),
            "flu_vs_uvb": _mwu_summary(vals["Flu"], vals["NB-UVB"], alternative="two-sided"),
        }

    s1_flu_d = gene_audit["S1PR1"]["flu_vs_rpt"]["delta_mean"]
    s1_uvb_d = gene_audit["S1PR1"]["uvb_vs_rpt"]["delta_mean"]
    f2_s1pr1_verdict = (
        "S1PR1_FLU_UVB_WHOLE_SKIN_CONSTANT"
        if (abs(s1_flu_d) < 0.50 and abs(s1_uvb_d) < 0.50)
        else "S1PR1_FLU_UVB_SHIFTED"
    )

    return {
        "accession": "GSE344141",
        "n_samples": len(samples),
        "groups": {k: len(v) for k, v in groups.items()},
        "f1_flu_vs_rpt": {**flu_vs_rpt, "verdict": f1_verdict},
        "f1_uvb_vs_rpt": uvb_vs_rpt,
        "f1_rpt_vs_ctrl": rpt_vs_ctrl,
        "f2_flu_vs_uvb": flu_vs_uvb,
        "f2_gene_audit": gene_audit,
        "f2_s1pr1": {
            "means": gene_audit["S1PR1"]["means"],
            "delta_flu_minus_rpt": s1_flu_d,
            "delta_uvb_minus_rpt": s1_uvb_d,
            "verdict": f2_s1pr1_verdict,
        },
    }


def load_gse273242_counts(
    counts_gz_path: Path,
    ens_to_sym: dict[str, str],
) -> dict[str, dict[str, Any]]:
    """Parse GSE273242 38-sample mouse tail skin counts into CPM & log2(1+CPM)."""
    with gzip.open(counts_gz_path, "rt", encoding="utf-8", errors="replace") as gz:
        header = gz.readline().rstrip("\n").split("\t")
        sym_col = header.index("Symbol")
        sample_cols = [c for c in header[1:sym_col] if c.endswith("_count")]
        col_indices = {c: header.index(c) for c in sample_cols}
        counts_by_sample: dict[str, dict[str, float]] = {c: {} for c in sample_cols}
        totals: dict[str, float] = dict.fromkeys(sample_cols, 0.0)

        for line in gz:
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= sym_col:
                continue
            gid = parts[0].split(".")[0]
            if not gid.startswith("ENSMUSG"):
                continue
            sym = parts[sym_col].strip().upper() or ens_to_sym.get(gid, "")
            for col, idx in col_indices.items():
                raw_v = parts[idx].strip()
                val = float(raw_v) if raw_v else 0.0
                totals[col] += val
                if sym:
                    counts_by_sample[col][sym] = counts_by_sample[col].get(sym, 0.0) + val

    samples: dict[str, dict[str, Any]] = {}
    for col in sample_cols:
        name = col.removesuffix("_count")
        if name.startswith("VitiligoABX"):
            group = "VitiligoABX"
        elif name.startswith("NoinductionABX"):
            group = "NoinductionABX"
        elif name.startswith("Vitiligo"):
            group = "Vitiligo"
        elif name.startswith("Noinduction"):
            group = "Noinduction"
        elif name.startswith("Ctrl-HA"):
            group = "Ctrl-HA"
        elif name.startswith("Vehicle"):
            group = "Vehicle"
        else:
            raise ValueError(f"Unexpected GSE273242 sample column: {col}")
        scale = 1_000_000.0 / max(totals[col], 1.0)
        cpm = {s: v * scale for s, v in counts_by_sample[col].items()}
        log2_cpm = {s: math.log2(1.0 + v) for s, v in cpm.items()}
        samples[name] = {
            "sample_id": name,
            "group": group,
            "total_mapped_counts": round(totals[col]),
            "cpm": cpm,
            "log2": log2_cpm,
        }
    return samples


def evaluate_gse273242_microbiome(samples: dict[str, dict[str, Any]]) -> dict[str, Any]:
    """Arm G: Evaluate 38 tail-skin samples (Vitiligo 9v9, Vitiligo+ABX 6v9, Hippuric Acid 5v3)."""
    by_grp: dict[str, list[dict[str, Any]]] = {}
    for s in samples.values():
        by_grp.setdefault(s["group"], []).append(s)

    expected = {
        "Vitiligo": 9,
        "Noinduction": 9,
        "VitiligoABX": 6,
        "NoinductionABX": 6,
        "Ctrl-HA": 5,
        "Vehicle": 3,
    }
    for g, n_exp in expected.items():
        if len(by_grp.get(g, [])) != n_exp:
            raise ValueError(f"Expected {n_exp} samples in {g}, got {len(by_grp.get(g, []))}")

    def _scores(grp: str, slots: tuple[tuple[str, tuple[str, ...]], ...]) -> list[float]:
        return [_module_score(s["log2"], slots)[0] for s in by_grp[grp]]

    def _strm(grp: str) -> list[float]:
        return [_compute_mouse_strm(s["cpm"])["s_trm"] for s in by_grp[grp]]

    # G1: Vitiligo (9) vs Noinduction WT (9)
    mel_vit, mel_wt = _scores("Vitiligo", MEL_DIFF_SLOTS), _scores("Noinduction", MEL_DIFF_SLOTS)
    mel_g1 = _mwu_summary(mel_vit, mel_wt, alternative="less")
    mel_g1["auroc_depleted"] = round(_auroc(mel_wt, mel_vit), 4)
    ifn_g1 = _mwu_summary(
        _scores("Vitiligo", IFN_JAK_SLOTS),
        _scores("Noinduction", IFN_JAK_SLOTS),
        alternative="greater",
    )
    isg_g1 = _mwu_summary(
        _scores("Vitiligo", ISG_INNATE_SLOTS),
        _scores("Noinduction", ISG_INNATE_SLOTS),
        alternative="greater",
    )
    mcsc_g1 = _mwu_summary(
        _scores("Vitiligo", MCSC_CORE_SLOTS),
        _scores("Noinduction", MCSC_CORE_SLOTS),
        alternative="two-sided",
    )
    upr_g1 = _mwu_summary(
        _scores("Vitiligo", UPR_STRESS_SLOTS),
        _scores("Noinduction", UPR_STRESS_SLOTS),
        alternative="two-sided",
    )
    strm_g1 = _mwu_summary(_strm("Vitiligo"), _strm("Noinduction"), alternative="greater")

    g1_pass = (
        mel_g1["delta_mean"] <= -0.75
        and mel_g1["auroc_depleted"] >= 0.85
        and mel_g1["p_value"] < 0.01
        and ifn_g1["delta_mean"] >= 0.50
        and ifn_g1["auroc"] >= 0.85
        and ifn_g1["p_value"] < 0.01
    )
    g1_verdict = "TAIL_VITILIGO_CONSERVATION_CONFIRMED" if g1_pass else "TAIL_VITILIGO_DIVERGENT"

    # G2: VitiligoABX (6) vs Vitiligo (9)
    abx_ifn = _mwu_summary(
        _scores("VitiligoABX", IFN_JAK_SLOTS),
        _scores("Vitiligo", IFN_JAK_SLOTS),
        alternative="less",
    )
    abx_mel = _mwu_summary(
        _scores("VitiligoABX", MEL_DIFF_SLOTS),
        _scores("Vitiligo", MEL_DIFF_SLOTS),
        alternative="greater",
    )
    abx_isg = _mwu_summary(
        _scores("VitiligoABX", ISG_INNATE_SLOTS),
        _scores("Vitiligo", ISG_INNATE_SLOTS),
        alternative="two-sided",
    )
    abx_upr = _mwu_summary(
        _scores("VitiligoABX", UPR_STRESS_SLOTS),
        _scores("Vitiligo", UPR_STRESS_SLOTS),
        alternative="two-sided",
    )
    abx_mcsc = _mwu_summary(
        _scores("VitiligoABX", MCSC_CORE_SLOTS),
        _scores("Vitiligo", MCSC_CORE_SLOTS),
        alternative="two-sided",
    )
    abx_strm = _mwu_summary(_strm("VitiligoABX"), _strm("Vitiligo"), alternative="less")

    g2_pass = (abx_ifn["delta_mean"] <= -0.30 and abx_ifn["p_value"] < 0.05) or (
        abx_mel["delta_mean"] >= 0.50 and abx_mel["p_value"] < 0.05
    )
    g2_verdict = "ABX_ATTENUATES_VITILIGO_SIGNATURE" if g2_pass else "ABX_NO_BULK_VITILIGO_REVERSAL"

    # Baseline ABX control: NoinductionABX (6) vs Noinduction (9)
    abx_wt_ctrl = {
        "IFN_JAK_MODULE": _mwu_summary(
            _scores("NoinductionABX", IFN_JAK_SLOTS),
            _scores("Noinduction", IFN_JAK_SLOTS),
            alternative="two-sided",
        ),
        "MEL_DIFF": _mwu_summary(
            _scores("NoinductionABX", MEL_DIFF_SLOTS),
            _scores("Noinduction", MEL_DIFF_SLOTS),
            alternative="two-sided",
        ),
        "UPR_STRESS_8": _mwu_summary(
            _scores("NoinductionABX", UPR_STRESS_SLOTS),
            _scores("Noinduction", UPR_STRESS_SLOTS),
            alternative="two-sided",
        ),
    }

    # G3: Sterile Hippuric Acid (Ctrl-HA 5 vs Vehicle 3)
    ha_upr = _mwu_summary(
        _scores("Ctrl-HA", UPR_STRESS_SLOTS),
        _scores("Vehicle", UPR_STRESS_SLOTS),
        alternative="greater",
    )
    ha_ifn = _mwu_summary(
        _scores("Ctrl-HA", IFN_JAK_SLOTS),
        _scores("Vehicle", IFN_JAK_SLOTS),
        alternative="greater",
    )
    ha_isg = _mwu_summary(
        _scores("Ctrl-HA", ISG_INNATE_SLOTS),
        _scores("Vehicle", ISG_INNATE_SLOTS),
        alternative="two-sided",
    )
    ha_mel = _mwu_summary(
        _scores("Ctrl-HA", MEL_DIFF_SLOTS),
        _scores("Vehicle", MEL_DIFF_SLOTS),
        alternative="two-sided",
    )
    ha_mcsc = _mwu_summary(
        _scores("Ctrl-HA", MCSC_CORE_SLOTS),
        _scores("Vehicle", MCSC_CORE_SLOTS),
        alternative="two-sided",
    )

    if ha_upr["delta_mean"] >= 0.30 and ha_upr["auroc"] >= 0.80 and ha_ifn["delta_mean"] < 0.50:
        g3_verdict = "HIPPURIC_ACID_STRESS_WITHOUT_IFN"
    elif ha_ifn["delta_mean"] >= 0.50 and ha_ifn["auroc"] >= 0.80:
        g3_verdict = "HIPPURIC_ACID_ACTIVATES_IFN"
    else:
        g3_verdict = "HIPPURIC_ACID_BULK_NEUTRAL"

    # Gene audit across Vit vs WT, VitABX vs Vit, and HA vs Vehicle
    tracked = (
        *MEL_DIFF_GENES,
        *MCSC_CORE_GENES,
        *MECHANISM_TARGETS,
        "CXCL9",
        "CXCL10",
        "IFNG",
        "CD8A",
        "CD8B1",
        "CXCR6",
        "CXCL16",
        *UPR_STRESS_8,
    )
    seen: set[str] = set()
    gene_audit: dict[str, dict[str, Any]] = {}
    for g in tracked:
        if g in seen:
            continue
        seen.add(g)
        gene_audit[g] = {
            "vit_vs_wt": _mwu_summary(
                [s["log2"].get(g, 0.0) for s in by_grp["Vitiligo"]],
                [s["log2"].get(g, 0.0) for s in by_grp["Noinduction"]],
                alternative="two-sided",
            ),
            "vitabx_vs_vit": _mwu_summary(
                [s["log2"].get(g, 0.0) for s in by_grp["VitiligoABX"]],
                [s["log2"].get(g, 0.0) for s in by_grp["Vitiligo"]],
                alternative="two-sided",
            ),
            "ha_vs_veh": _mwu_summary(
                [s["log2"].get(g, 0.0) for s in by_grp["Ctrl-HA"]],
                [s["log2"].get(g, 0.0) for s in by_grp["Vehicle"]],
                alternative="two-sided",
            ),
        }

    s1_vit = gene_audit["S1PR1"]["vit_vs_wt"]
    g4_verdict = (
        "S1PR1_TAIL_VITILIGO_CONSTANT"
        if abs(s1_vit["delta_mean"]) < 0.50
        else "S1PR1_TAIL_VITILIGO_SHIFTED"
    )
    _, ifn_matched = _module_score(by_grp["Vitiligo"][0]["log2"], IFN_JAK_SLOTS)

    return {
        "accession": "GSE273242",
        "n_samples": len(samples),
        "groups": {k: len(v) for k, v in by_grp.items()},
        "ifn_jak_genes_matched": len(ifn_matched),
        "g1_vitiligo_vs_wt": {
            "MEL_DIFF": mel_g1,
            "IFN_JAK_MODULE": ifn_g1,
            "ISG_INNATE_12": isg_g1,
            "MCSC_CORE": mcsc_g1,
            "UPR_STRESS_8": upr_g1,
            "S_TRM": strm_g1,
            "verdict": g1_verdict,
        },
        "g2_abx_rescue": {
            "IFN_JAK_MODULE": abx_ifn,
            "MEL_DIFF": abx_mel,
            "ISG_INNATE_12": abx_isg,
            "MCSC_CORE": abx_mcsc,
            "UPR_STRESS_8": abx_upr,
            "S_TRM": abx_strm,
            "baseline_wt_abx_control": abx_wt_ctrl,
            "verdict": g2_verdict,
        },
        "g3_hippuric_acid": {
            "UPR_STRESS_8": ha_upr,
            "IFN_JAK_MODULE": ha_ifn,
            "ISG_INNATE_12": ha_isg,
            "MEL_DIFF": ha_mel,
            "MCSC_CORE": ha_mcsc,
            "verdict": g3_verdict,
        },
        "g4_s1pr1": {
            "vitiligo_mean_log2": s1_vit["mean_pos"],
            "wt_mean_log2": s1_vit["mean_neg"],
            "delta_log2": s1_vit["delta_mean"],
            "p_two_sided": s1_vit["p_value"],
            "verdict": g4_verdict,
        },
        "gene_audit": gene_audit,
    }


def load_gse53147_series_matrix(
    matrix_gz_path: Path,
    gpl_annot_gz_path: Path,
) -> dict[str, dict[str, Any]]:
    """Parse GSE53147 quantile-normalized Illumina series matrix + GPL6887 probe map."""
    probe_to_sym: dict[str, str] = {}
    with gzip.open(gpl_annot_gz_path, "rt", encoding="utf-8", errors="replace") as gz:
        in_tbl = False
        id_idx = 0
        sym_idx = 2
        for line in gz:
            if line.startswith("!platform_table_begin"):
                hdr = gz.readline().rstrip("\n").split("\t")
                id_idx = hdr.index("ID")
                sym_idx = hdr.index("Gene symbol")
                in_tbl = True
                continue
            if in_tbl:
                if line.startswith("!platform_table_end"):
                    break
                p = line.rstrip("\n").split("\t")
                if len(p) > max(id_idx, sym_idx) and p[sym_idx].strip():
                    first_sym = p[sym_idx].split("///")[0].strip().upper()
                    if first_sym:
                        probe_to_sym[p[id_idx].strip()] = first_sym

    titles: list[str] = []
    gsms: list[str] = []
    # Map symbol -> (best_mean, linear_vals_per_sample)
    best_probe: dict[str, tuple[float, list[float]]] = {}
    with gzip.open(matrix_gz_path, "rt", encoding="utf-8", errors="replace") as gz:
        in_tbl = False
        for line in gz:
            if line.startswith("!Sample_title"):
                titles = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession"):
                gsms = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!series_matrix_table_begin"):
                _hdr = gz.readline()
                in_tbl = True
            elif in_tbl:
                if line.startswith("!series_matrix_table_end"):
                    break
                p = line.rstrip("\n").split("\t")
                pid = p[0].strip().strip('"')
                sym = probe_to_sym.get(pid)
                if not sym or len(p) < len(gsms) + 1:
                    continue
                vals = [float(x) for x in p[1 : len(gsms) + 1]]
                mean_v = statistics.fmean(vals)
                prev = best_probe.get(sym)
                if prev is None or mean_v > prev[0]:
                    best_probe[sym] = (mean_v, vals)

    samples: dict[str, dict[str, Any]] = {}
    for i, (gsm, title) in enumerate(zip(gsms, titles, strict=True)):
        low = title.lower()
        if "vitiligo" in low:
            group = "Vitiligo"
        elif "control" in low:
            group = "Control"
        else:
            raise ValueError(f"Unexpected GSE53147 sample title: {title}")
        linear = {sym: max(vals[i], 0.0) for sym, (_m, vals) in best_probe.items()}
        log2_v = {sym: math.log2(max(vals[i], 1.0)) for sym, (_m, vals) in best_probe.items()}
        samples[gsm] = {
            "gsm": gsm,
            "title": title,
            "group": group,
            "linear": linear,
            "log2": log2_v,
        }
    return samples


def evaluate_gse53147_ear_vitiligo(samples: dict[str, dict[str, Any]]) -> dict[str, Any]:
    """Arm E: Evaluate GSE53147 mouse ear-skin vitiligo microarrays (3 Vitiligo vs 3 Control)."""
    vit = [s for s in samples.values() if s["group"] == "Vitiligo"]
    ctrl = [s for s in samples.values() if s["group"] == "Control"]
    if len(vit) != 3 or len(ctrl) != 3:
        raise ValueError(
            f"Expected 3 Vitiligo and 3 Control in GSE53147, got {len(vit)} vs {len(ctrl)}"
        )

    def _scores(
        grp: list[dict[str, Any]], slots: tuple[tuple[str, tuple[str, ...]], ...]
    ) -> list[float]:
        return [_module_score(s["log2"], slots)[0] for s in grp]

    ifn = _mwu_summary(
        _scores(vit, IFN_JAK_SLOTS), _scores(ctrl, IFN_JAK_SLOTS), alternative="greater"
    )
    isg = _mwu_summary(
        _scores(vit, ISG_INNATE_SLOTS), _scores(ctrl, ISG_INNATE_SLOTS), alternative="greater"
    )
    mel = _mwu_summary(
        _scores(vit, MEL_DIFF_SLOTS), _scores(ctrl, MEL_DIFF_SLOTS), alternative="less"
    )
    mcsc = _mwu_summary(
        _scores(vit, MCSC_CORE_SLOTS), _scores(ctrl, MCSC_CORE_SLOTS), alternative="two-sided"
    )
    strm = _mwu_summary(
        [_compute_mouse_strm(s["linear"])["s_trm"] for s in vit],
        [_compute_mouse_strm(s["linear"])["s_trm"] for s in ctrl],
        alternative="greater",
    )

    e1_pass = (
        ifn["delta_mean"] >= 0.50 and ifn["auroc"] >= 1.0 - 1e-12 and ifn["p_value"] <= 0.05 + 1e-12
    )
    e1_verdict = "EAR_VITILIGO_IFN_CONFIRMED" if e1_pass else "EAR_VITILIGO_IFN_NOT_CONFIRMED"

    tracked = (
        *MECHANISM_TARGETS,
        "CXCL9",
        "CXCL10",
        "IFNG",
        "CD8A",
        "CD8B1",
        "STAT1",
        "IRF1",
        "TYR",
        "DCT",
        "PMEL",
        "MLANA",
    )
    seen: set[str] = set()
    gene_audit: dict[str, dict[str, float]] = {}
    for g in tracked:
        if g in seen:
            continue
        seen.add(g)
        gene_audit[g] = _mwu_summary(
            [s["log2"].get(g, 0.0) for s in vit],
            [s["log2"].get(g, 0.0) for s in ctrl],
            alternative="two-sided",
        )

    s1 = gene_audit["S1PR1"]
    e2_verdict = (
        "S1PR1_EAR_VITILIGO_CONSTANT"
        if abs(s1["delta_mean"]) < 0.50
        else "S1PR1_EAR_VITILIGO_SHIFTED"
    )

    return {
        "accession": "GSE53147",
        "n_samples": len(samples),
        "n_vitiligo": len(vit),
        "n_control": len(ctrl),
        "e1_modules": {
            "IFN_JAK_MODULE": ifn,
            "ISG_INNATE_12": isg,
            "MEL_DIFF": mel,
            "MCSC_CORE": mcsc,
            "S_TRM": strm,
            "verdict": e1_verdict,
        },
        "e2_s1pr1": {
            "vitiligo_mean_log2": s1["mean_pos"],
            "control_mean_log2": s1["mean_neg"],
            "delta_log2": s1["delta_mean"],
            "verdict": e2_verdict,
        },
        "gene_audit": gene_audit,
    }


def _load_mouse_symbol_map(geo_dir: Path) -> dict[str, str]:
    mapping: dict[str, str] = {}
    local_tsv = geo_dir / "GSE344141" / "ensembl_mouse_symbols.tsv"
    if local_tsv.is_file():
        with local_tsv.open("r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) >= 2 and p[0].startswith("ENSMUSG") and p[1].strip():
                    mapping[p[0].split(".")[0]] = p[1].strip().upper()
    gse180647 = geo_dir / "GSE180647" / "GSE180647_featurecounts.readcounts_tpm.ann.tsv.gz"
    if gse180647.is_file():
        with gzip.open(gse180647, "rt", encoding="utf-8", errors="replace") as gz:
            gz.readline()
            for line in gz:
                p = line.rstrip("\n").split("\t", 2)
                if len(p) >= 2 and p[0].startswith("ENSMUSG") and p[1].strip():
                    k = p[0].split(".")[0]
                    if k not in mapping:
                        mapping[k] = p[1].strip().upper()
    return mapping


def run_human_trm_fluoxetine_microbiome_validation(
    geo_dir: Path = DEFAULT_GEO_DIR,
    doc_path: Path = DEFAULT_PREREG_DOC,
    seal_path: Path = DEFAULT_PREREG_SEAL,
) -> dict[str, Any]:
    """Verify Seal #22 and execute all four pre-registered validation arms."""
    seal = verify_prereg_seal(doc_path=doc_path, seal_path=seal_path)
    ens_to_sym = _load_mouse_symbol_map(geo_dir)

    arm_h = evaluate_gse176487_human_trm(
        load_gse176487_human_trm_tar(geo_dir / "GSE176487" / "GSE176487_RAW.tar")
    )
    arm_f = evaluate_gse344141_fluoxetine(
        load_gse344141_counts(
            geo_dir / "GSE344141" / "GSE344141_raw_counts_All_Samples.txt.gz",
            ens_to_sym,
        )
    )
    arm_g = evaluate_gse273242_microbiome(
        load_gse273242_counts(
            geo_dir / "GSE273242" / "GSE273242_All_reads_counts.txt.gz",
            ens_to_sym,
        )
    )
    arm_e = evaluate_gse53147_ear_vitiligo(
        load_gse53147_series_matrix(
            geo_dir / "GSE53147" / "GSE53147_series_matrix.txt.gz",
            geo_dir / "GSE53147" / "GPL6887.annot.gz",
        )
    )

    return {
        "generated_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "seal": seal,
        "total_samples": (
            arm_h["n_libraries"] + arm_f["n_samples"] + arm_g["n_samples"] + arm_e["n_samples"]
        ),
        "decision": {
            "H1_human_cd8_strm": arm_h["h1_double_dissociation"]["verdict"],
            "H2_human_sctcr_residency": arm_h["h2_paired_sctcr_residency"]["verdict"],
            "F1_fluoxetine_mcsc_wnt": arm_f["f1_flu_vs_rpt"]["verdict"],
            "F2_s1pr1_context12": arm_f["f2_s1pr1"]["verdict"],
            "G1_tail_vitiligo": arm_g["g1_vitiligo_vs_wt"]["verdict"],
            "G2_abx_rescue": arm_g["g2_abx_rescue"]["verdict"],
            "G3_hippuric_acid": arm_g["g3_hippuric_acid"]["verdict"],
            "G4_s1pr1_context13": arm_g["g4_s1pr1"]["verdict"],
            "E1_ear_vitiligo": arm_e["e1_modules"]["verdict"],
            "E2_s1pr1_context14": arm_e["e2_s1pr1"]["verdict"],
        },
        "arm_h_gse176487": arm_h,
        "arm_f_gse344141": arm_f,
        "arm_g_gse273242": arm_g,
        "arm_e_gse53147": arm_e,
    }
