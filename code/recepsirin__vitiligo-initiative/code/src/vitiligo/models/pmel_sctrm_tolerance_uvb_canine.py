"""Pre-registered single-cell Pmel T_RM, Dct-/- tolerance, UVB scRNA-seq, and canine vitiligo validation (Seal #23).

Implements ``PREREG-PMEL-SCTRM-TOLERANCE-UVB-CANINE-2026-V1`` (cryptographically sealed in
``forecasts/pmel-sctrm-tolerance-uvb-canine-preregistration.sha256`` before reading any counts)
across four untouched GEO cohorts (33 libraries/samples):

- **Arm P (`GSE171161`, `5,727` scRNA-seq `Pmel` `CD8+` cells across `Skin`, `LN`, `Lung`, `Liver`):**
  Single-cell counterpart to bulk `GSE169237` (Seal #20), testing unmodified sealed `S_TRM`
  (`2c102804`) and linear `S1pr1` suppression across organs.
- **Arm T (`GSE171221` Experiment 1 bulk RNA-seq, `n = 6`: `3 WT` tolerant vs `3 Dct-/-` non-tolerant
  splenic `Trp2`-specific `CD8+` T cells):** Tests whether peripheral melanocyte-antigen tolerance
  in spleen remains distinct from cutaneous `S_TRM` and `S1pr1` shutdown.
- **Arm S (`GSE247694`, `n = 3` 10x immune-enriched dorsal skin scRNA-seq libraries: `WTctrl`,
  `WTUV`, `RPUV` [COX-2 OE + 3x UVB]):** Resolves cutaneous myeloid vs T-cell compartments driving
  UVB-induced `Il1b` and niche cytokine remodeling.
- **Arm C (`GSE154024`, `Canis lupus familiaris`, `n = 8` archival skin biopsies on 156-endogenous-probe
  custom NanoString panel: `2 VKH + 1 spontaneous vitiligo` vs `5 Healthy`):** Tests 3rd-species
  autoimmune depigmentation IFN/ISG and pigment/cytotoxic conservation.
"""

from __future__ import annotations

import gzip
import hashlib
import math
import re
import statistics
import tarfile
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np
from scipy.io import mmread
from scipy.sparse import csc_array
from scipy.stats import mannwhitneyu

from vitiligo.models.human_trm_fluoxetine_microbiome import _load_mouse_symbol_map
from vitiligo.models.mitf_niche_uvb_vitiligo import (
    _compute_mouse_strm,
    _mwu_summary,
    load_xlsx_sheet1_rows,
)

DEFAULT_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_GEO_DIR = DEFAULT_ROOT / "data" / "geo"
DEFAULT_PREREG_DOC = (
    DEFAULT_ROOT / "docs/durability/pmel-sctrm-tolerance-uvb-canine-preregistration.md"
)
DEFAULT_PREREG_SEAL = (
    DEFAULT_ROOT / "forecasts/pmel-sctrm-tolerance-uvb-canine-preregistration.sha256"
)
DEFAULT_OUTPUT_JSON = (
    DEFAULT_ROOT / "docs/durability/data/pmel-sctrm-tolerance-uvb-canine-validation.json"
)

ARM_P_ORGAN_MAP: dict[str, str] = {
    "skin2": "Skin",
    "D45.ln2": "LN",
    "lung": "Lung",
    "liver": "Liver",
}

ARM_P_AUDIT_GENES: tuple[str, ...] = (
    "CD69",
    "ITGAE",
    "CXCR6",
    "IL2RB",
    "IL7R",
    "IL2RG",
    "IL15RA",
    "PDE4B",
    "GZMB",
    "PRF1",
    "IFNG",
    "PDCD1",
    "TOX",
    "S1PR1",
    "CCR7",
    "SELL",
    "CD8A",
    "CD8B1",
    "CXCL9",
    "CXCL10",
    "ACTB",
    "GAPDH",
    "RPLP0",
)

ARM_T_AUDIT_GENES: tuple[str, ...] = (
    "S1PR1",
    "CCR7",
    "SELL",
    "CD69",
    "ITGAE",
    "CXCR6",
    "IL2RB",
    "IL7R",
    "IL2RG",
    "PDCD1",
    "TOX",
    "PDE4B",
    "GZMB",
    "PRF1",
    "IFNG",
    "CD8A",
    "CD8B1",
)

ARM_S_PREFIXES: dict[str, str] = {
    "WTctrl": "GSM7898982_WTctrl",
    "WTUV": "GSM7898983_WTUV",
    "RPUV": "GSM7898984_RPUV",
}

ARM_S_AUDIT_GENES: tuple[str, ...] = (
    "IL1B",
    "CXCL16",
    "CXCL9",
    "CXCL10",
    "IL15",
    "IL15RA",
    "IL7",
    "IL7R",
    "IL2RB",
    "IL2RG",
    "PDE4B",
    "S1PR1",
    "CCR7",
    "SELL",
    "CD69",
    "ITGAE",
    "CXCR6",
    "CD8A",
    "CD8B1",
    "GZMB",
    "PRF1",
    "ACTB",
    "GAPDH",
    "RPLP0",
)

CANINE_LOCKED_IFN_ISG_4: tuple[str, ...] = ("CXCL10", "CXCL11", "ISG15", "USP18")
CANINE_TRACKED_PROBES: tuple[str, ...] = (
    "CXCL10",
    "CXCL11",
    "ISG15",
    "USP18",
    "IFNG",
    "CD8A",
    "GZMB",
    "GZMA",
    "PRF1",
    "TBX21",
    "EOMES",
    "IL15",
    "CD215",
    "CXCL16",
    "IL21",
    "IL21R",
    "IL1",
    "CXCL8",
    "IL6",
    "TNF",
    "CD207",
    "TYR",
    "DCT",
    "KIT",
    "MC1R",
    "POMC",
)


def verify_prereg_seal(
    doc_path: Path = DEFAULT_PREREG_DOC,
    seal_path: Path = DEFAULT_PREREG_SEAL,
) -> dict[str, Any]:
    """Verify the pre-amendments SHA-256 cryptographic seal of PREREG #23."""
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
        "prereg_id": "PREREG-PMEL-SCTRM-TOLERANCE-UVB-CANINE-2026-V1",
        "sealed_sha256": sealed,
        "computed_sha256": computed,
        "sealed_utc": timestamp,
        "verified": True,
    }


def load_gse171161_pmel_sc(counts_gz_path: Path) -> dict[str, dict[str, Any]]:
    """Stream-parse GSE171161 R-format Pmel scRNA-seq counts (5,727 cells across 4 organs)."""
    wanted_set = set(ARM_P_AUDIT_GENES)
    with gzip.open(counts_gz_path, "rt", encoding="utf-8", errors="replace") as gz:
        header = gz.readline().rstrip("\n").split("\t")
        # Handle optional leading blank/gene header vs pure R write.table header
        first_data = gz.readline().rstrip("\n").split("\t")
        if len(first_data) == len(header) + 1:
            cell_ids = header
        elif len(first_data) == len(header):
            cell_ids = header[1:]
        else:
            raise ValueError(
                f"Unexpected column alignment in GSE171161: hdr={len(header)} row1={len(first_data)}"
            )

        n_cells = len(cell_ids)
        total_umi = np.zeros(n_cells, dtype=np.float64)
        n_genes = np.zeros(n_cells, dtype=np.int32)
        mt_umi = np.zeros(n_cells, dtype=np.float64)
        gene_vecs: dict[str, np.ndarray] = {}

        def _process_row(parts: list[str]) -> None:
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
            if sym in wanted_set:
                if sym in gene_vecs:
                    gene_vecs[sym] += vals
                else:
                    gene_vecs[sym] = vals.astype(np.float64)

        _process_row(first_data)
        for line in gz:
            _process_row(line.rstrip("\n").split("\t"))

    pct_mt = np.divide(mt_umi * 100.0, np.maximum(total_umi, 1.0))
    qc_mask = (n_genes >= 200) & (total_umi >= 500.0) & (pct_mt <= 20.0)

    organ_indices: dict[str, list[int]] = {v: [] for v in ARM_P_ORGAN_MAP.values()}
    raw_counts: dict[str, int] = dict.fromkeys(ARM_P_ORGAN_MAP.values(), 0)
    for idx, cid in enumerate(cell_ids):
        pref = cid.split("_", 1)[0]
        organ = ARM_P_ORGAN_MAP.get(pref)
        if organ is None:
            continue
        raw_counts[organ] += 1
        if qc_mask[idx]:
            organ_indices[organ].append(idx)

    organs: dict[str, dict[str, Any]] = {}
    for organ in ("Skin", "LN", "Lung", "Liver"):
        cols = np.array(organ_indices[organ], dtype=np.int64)
        org_umi_vec = total_umi[cols]
        org_total_umi = float(org_umi_vec.sum())
        scale_pb = 10_000.0 / max(org_total_umi, 1.0)
        pb_cp10k: dict[str, float] = {}
        pct_expr: dict[str, float] = {}
        sc_log2: dict[str, np.ndarray] = {}
        for g in ARM_P_AUDIT_GENES:
            vec = gene_vecs[g][cols] if g in gene_vecs else np.zeros(len(cols), dtype=np.float64)
            pb_cp10k[g] = float(vec.sum()) * scale_pb
            pct_expr[g] = float((vec > 0).mean()) * 100.0 if len(cols) else 0.0
            sc_log2[g] = np.log2(1.0 + vec / np.maximum(org_umi_vec, 1.0) * 10_000.0)
        organs[organ] = {
            "organ": organ,
            "n_raw_cells": raw_counts[organ],
            "n_qc_cells": len(cols),
            "total_umi": round(org_total_umi),
            "pb_cp10k": pb_cp10k,
            "pct_expr": pct_expr,
            "sc_log2": sc_log2,
        }
    return organs


def evaluate_gse171161_pmel_sc(organs: dict[str, dict[str, Any]]) -> dict[str, Any]:
    """Arm P: Evaluate single-cell MAV Pmel CD8+ T cells across Skin, LN, Lung, and Liver."""
    organ_summary: dict[str, Any] = {}
    residency_by_organ: dict[str, np.ndarray] = {}
    for name in ("Skin", "LN", "Lung", "Liver"):
        o = organs[name]
        strm = _compute_mouse_strm(o["pb_cp10k"])
        sc = o["sc_log2"]
        res_vec = (sc["CD69"] + sc["ITGAE"] + sc["CXCR6"]) / 3.0 - (
            sc["S1PR1"] + sc["CCR7"] + sc["SELL"]
        ) / 3.0
        residency_by_organ[name] = res_vec
        s1 = o["pb_cp10k"].get("S1PR1", 0.0)
        organ_summary[name] = {
            "n_raw_cells": o["n_raw_cells"],
            "n_qc_cells": o["n_qc_cells"],
            **strm,
            "s1pr1_pb_cp10k": round(s1, 4),
            "cd69_pb_cp10k": round(o["pb_cp10k"].get("CD69", 0.0), 4),
            "sc_residency_6_mean": round(float(res_vec.mean()), 4),
        }

    s1_skin = organ_summary["Skin"]["s1pr1_pb_cp10k"]
    s1_ln = organ_summary["LN"]["s1pr1_pb_cp10k"]
    s1_ratio = s1_skin / max(s1_ln, 1e-9)

    sc_s1_res = mannwhitneyu(
        organs["Skin"]["sc_log2"]["S1PR1"],
        organs["LN"]["sc_log2"]["S1PR1"],
        alternative="less",
    )
    sc_cd69_res = mannwhitneyu(
        organs["Skin"]["sc_log2"]["CD69"],
        organs["LN"]["sc_log2"]["CD69"],
        alternative="greater",
    )
    sc_res_cmp = mannwhitneyu(
        residency_by_organ["Skin"],
        residency_by_organ["LN"],
        alternative="greater",
    )
    res_auroc = float(sc_res_cmp.statistic) / max(
        len(residency_by_organ["Skin"]) * len(residency_by_organ["LN"]), 1
    )

    p1_pass = (
        organ_summary["Skin"]["s_trm"] > organ_summary["LN"]["s_trm"]
        and organ_summary["Skin"]["s_trm"] > organ_summary["Lung"]["s_trm"]
        and organ_summary["Skin"]["s_trm"] > organ_summary["Liver"]["s_trm"]
        and organ_summary["Skin"]["s_trm"] > 0.20
        and s1_ratio <= 0.50
        and float(sc_s1_res.pvalue) < 1e-5
        and float(sc_cd69_res.pvalue) < 1e-5
    )
    p1_verdict = (
        "SC_PMEL_SKIN_STRM_AND_S1PR1_CONFIRMED" if p1_pass else "SC_PMEL_SKIN_STRM_NOT_CONFIRMED"
    )

    gene_audit: dict[str, dict[str, Any]] = {}
    for g in ARM_P_AUDIT_GENES:
        gene_audit[g] = {
            name: {
                "cp10k": round(organs[name]["pb_cp10k"].get(g, 0.0), 3),
                "pct_cells": round(organs[name]["pct_expr"].get(g, 0.0), 2),
            }
            for name in ("Skin", "LN", "Lung", "Liver")
        }

    return {
        "accession": "GSE171161",
        "n_organs": 4,
        "total_qc_cells": sum(o["n_qc_cells"] for o in organs.values()),
        "organs": organ_summary,
        "p1_skin_strm_s1pr1": {
            "skin_s_trm": organ_summary["Skin"]["s_trm"],
            "ln_s_trm": organ_summary["LN"]["s_trm"],
            "lung_s_trm": organ_summary["Lung"]["s_trm"],
            "liver_s_trm": organ_summary["Liver"]["s_trm"],
            "s1pr1_skin_over_ln_ratio": round(s1_ratio, 4),
            "s1pr1_ln_over_skin_fold": round(s1_ln / max(s1_skin, 1e-9), 2),
            "sc_s1pr1_p_less": float(sc_s1_res.pvalue),
            "sc_cd69_p_greater": float(sc_cd69_res.pvalue),
            "sc_residency_skin_vs_ln_auroc": round(res_auroc, 4),
            "sc_residency_skin_vs_ln_p": float(sc_res_cmp.pvalue),
            "verdict": p1_verdict,
        },
        "p2_gene_audit": gene_audit,
    }


def load_gse171221_bulk(
    counts_gz_path: Path,
    ens_to_sym: dict[str, str],
) -> dict[str, dict[str, Any]]:
    """Parse GSE171221 Experiment 1 bulk RNA-seq raw counts (3 KO vs 3 WT splenic Trp2 CD8+ T cells)."""
    with gzip.open(counts_gz_path, "rt", encoding="utf-8", errors="replace") as gz:
        header = gz.readline().rstrip("\n").split("\t")
        sample_cols = header[1:]
        counts_by_sample: dict[str, dict[str, float]] = {c: {} for c in sample_cols}
        totals: dict[str, float] = dict.fromkeys(sample_cols, 0.0)
        for line in gz:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < len(header):
                continue
            gid = parts[0].split(".")[0]
            if not gid.startswith("ENSMUSG"):
                continue
            sym = ens_to_sym.get(gid)
            for idx, col in enumerate(sample_cols, start=1):
                val = float(parts[idx])
                totals[col] += val
                if sym:
                    counts_by_sample[col][sym] = counts_by_sample[col].get(sym, 0.0) + val

    samples: dict[str, dict[str, Any]] = {}
    for col in sample_cols:
        group = "WT" if col.startswith("WT") else ("DctKO" if col.startswith("KO") else "")
        if not group:
            raise ValueError(f"Unexpected GSE171221 column: {col}")
        scale = 1_000_000.0 / max(totals[col], 1.0)
        cpm = {s: v * scale for s, v in counts_by_sample[col].items()}
        log2_cpm = {s: math.log2(1.0 + v) for s, v in cpm.items()}
        samples[col] = {
            "sample_id": col,
            "group": group,
            "total_mapped_counts": round(totals[col]),
            "cpm": cpm,
            "log2": log2_cpm,
        }
    return samples


def evaluate_gse171221_tolerance(samples: dict[str, dict[str, Any]]) -> dict[str, Any]:
    """Arm T: Evaluate WT tolerant (n=3) vs Dct-/- non-tolerant (n=3) splenic Trp2 CD8+ T cells."""
    wt = [s for s in samples.values() if s["group"] == "WT"]
    ko = [s for s in samples.values() if s["group"] == "DctKO"]
    if len(wt) != 3 or len(ko) != 3:
        raise ValueError(f"Expected 3 WT and 3 DctKO in GSE171221, got {len(wt)} vs {len(ko)}")

    strm_wt = [_compute_mouse_strm(s["cpm"])["s_trm"] for s in wt]
    strm_ko = [_compute_mouse_strm(s["cpm"])["s_trm"] for s in ko]
    strm_cmp = _mwu_summary(strm_wt, strm_ko, alternative="two-sided")

    gene_audit: dict[str, dict[str, float]] = {}
    for g in ARM_T_AUDIT_GENES:
        gene_audit[g] = _mwu_summary(
            [s["log2"].get(g, 0.0) for s in wt],
            [s["log2"].get(g, 0.0) for s in ko],
            alternative="two-sided",
        )

    s1 = gene_audit["S1PR1"]
    t1_pass = (
        strm_cmp["mean_pos"] < 0.15
        and strm_cmp["mean_neg"] < 0.15
        and s1["mean_pos"] > 4.0
        and s1["mean_neg"] > 4.0
        and abs(s1["delta_mean"]) < 0.75
    )
    t1_verdict = (
        "SPLENIC_TOLERANCE_DISTINCT_FROM_SKIN_TRM"
        if t1_pass
        else "SPLENIC_TOLERANCE_ALTERS_STRM_OR_S1PR1"
    )

    return {
        "accession": "GSE171221",
        "n_samples": len(samples),
        "t1_tolerance_vs_strm": {
            "S_TRM": strm_cmp,
            "S1PR1": s1,
            "verdict": t1_verdict,
        },
        "t2_gene_audit": gene_audit,
    }


def load_gse247694_uvb_sc_tar(tar_path: Path) -> dict[str, dict[str, Any]]:
    """Load all 3 GSE247694 10x immune-enriched mouse dorsal skin scRNA-seq libraries."""
    conds: dict[str, dict[str, Any]] = {}
    with tarfile.open(tar_path, "r") as tf:
        members = {Path(m.name).name: m for m in tf.getmembers()}
        for cond, pref in ARM_S_PREFIXES.items():
            ft_f = tf.extractfile(members[f"{pref}_features.tsv.gz"])
            mx_f = tf.extractfile(members[f"{pref}_matrix.mtx.gz"])
            assert ft_f and mx_f
            with gzip.open(ft_f, "rt", encoding="utf-8") as gz_ft:
                features = [line.rstrip("\n").split("\t")[1].strip().upper() for line in gz_ft]
            with gzip.open(mx_f, "rb") as gz_mx:
                mat = csc_array(mmread(gz_mx, spmatrix=False))

            total_umi = np.asarray(mat.sum(axis=0)).ravel().astype(np.float64)
            n_genes = np.diff(mat.indptr)
            mt_idx = [i for i, sym in enumerate(features) if sym.startswith("MT-")]
            mt_umi = (
                np.asarray(mat[mt_idx, :].sum(axis=0)).ravel().astype(np.float64)
                if mt_idx
                else np.zeros_like(total_umi)
            )
            pct_mt = np.divide(mt_umi * 100.0, np.maximum(total_umi, 1.0))
            qc_mask = (n_genes >= 200) & (total_umi >= 500.0) & (pct_mt <= 20.0)

            sym_to_idx: dict[str, list[int]] = {}
            for idx, sym in enumerate(features):
                sym_to_idx.setdefault(sym, []).append(idx)

            def _vec(
                sym: str,
                _mat: csc_array = mat,
                _s2i: dict[str, list[int]] = sym_to_idx,
            ) -> np.ndarray:
                idxs = _s2i.get(sym, [])
                if not idxs:
                    return np.zeros(_mat.shape[1], dtype=np.float64)
                return np.asarray(_mat[idxs, :].sum(axis=0)).ravel().astype(np.float64)

            mye_sig = _vec("ITGAM") + _vec("ITGAX") + _vec("CD68") + _vec("LYZ2") + _vec("CD207")
            t_sig = _vec("CD3D") + _vec("CD3E") + _vec("CD3G")
            mye_mask = qc_mask & (mye_sig > 0) & (t_sig == 0)
            t_mask = qc_mask & (t_sig > 0) & ((_vec("CD68") + _vec("LYZ2")) == 0)

            comp_data: dict[str, Any] = {}
            for cname, mask in (("Myeloid", mye_mask), ("T_cells", t_mask), ("All_QC", qc_mask)):
                cols = np.flatnonzero(mask)
                c_umi = total_umi[cols]
                tot = float(c_umi.sum())
                scale = 10_000.0 / max(tot, 1.0)
                pb: dict[str, float] = {}
                pct: dict[str, float] = {}
                sc_il1b = np.zeros(len(cols), dtype=np.float64)
                for g in ARM_S_AUDIT_GENES:
                    v = _vec(g)[cols]
                    pb[g] = float(v.sum()) * scale
                    pct[g] = float((v > 0).mean()) * 100.0 if len(cols) else 0.0
                    if g == "IL1B":
                        sc_il1b = np.log2(1.0 + v / np.maximum(c_umi, 1.0) * 10_000.0)
                comp_data[cname] = {
                    "n_cells": len(cols),
                    "total_umi": round(tot),
                    "pb_cp10k": pb,
                    "pct_expr": pct,
                    "sc_il1b_log2": sc_il1b,
                }

            n_qc = int(qc_mask.sum())
            conds[cond] = {
                "condition": cond,
                "n_raw_cells": int(mat.shape[1]),
                "n_qc_cells": n_qc,
                "myeloid_frac": round(comp_data["Myeloid"]["n_cells"] / max(n_qc, 1), 4),
                "t_cell_frac": round(comp_data["T_cells"]["n_cells"] / max(n_qc, 1), 4),
                "compartments": comp_data,
            }
    return conds


def evaluate_gse247694_uvb_sc(conds: dict[str, dict[str, Any]]) -> dict[str, Any]:
    """Arm S: Evaluate myeloid vs T-cell Il1b and niche cytokines in WTctrl, WTUV, and RPUV."""
    wtuv_mye = conds["WTUV"]["compartments"]["Myeloid"]
    wtuv_t = conds["WTUV"]["compartments"]["T_cells"]
    wtctrl_mye = conds["WTctrl"]["compartments"]["Myeloid"]

    mye_il1b_cp = wtuv_mye["pb_cp10k"]["IL1B"]
    t_il1b_cp = wtuv_t["pb_cp10k"]["IL1B"]
    mye_over_t_fold = mye_il1b_cp / max(t_il1b_cp, 1e-9)

    cmp_mye_vs_t = mannwhitneyu(
        wtuv_mye["sc_il1b_log2"],
        wtuv_t["sc_il1b_log2"],
        alternative="greater",
    )
    cmp_uv_vs_ctrl = mannwhitneyu(
        wtuv_mye["sc_il1b_log2"],
        wtctrl_mye["sc_il1b_log2"],
        alternative="greater",
    )

    s1_pass = (
        mye_over_t_fold >= 4.0
        and float(cmp_mye_vs_t.pvalue) < 1e-5
        and float(cmp_uv_vs_ctrl.pvalue) < 1e-3
    )
    s1_verdict = (
        "SC_UVB_MYELOID_IL1B_COMPARTMENT_CONFIRMED"
        if s1_pass
        else "SC_UVB_MYELOID_IL1B_NOT_CONFIRMED"
    )

    summary_by_cond: dict[str, Any] = {}
    for cond in ("WTctrl", "WTUV", "RPUV"):
        c = conds[cond]
        mye = c["compartments"]["Myeloid"]
        tc = c["compartments"]["T_cells"]
        all_qc = c["compartments"]["All_QC"]
        summary_by_cond[cond] = {
            "n_raw_cells": c["n_raw_cells"],
            "n_qc_cells": c["n_qc_cells"],
            "myeloid_n": mye["n_cells"],
            "myeloid_frac": c["myeloid_frac"],
            "t_cell_n": tc["n_cells"],
            "t_cell_frac": c["t_cell_frac"],
            "t_cell_s_trm": _compute_mouse_strm(tc["pb_cp10k"]),
            "myeloid_s_trm": _compute_mouse_strm(mye["pb_cp10k"]),
            "myeloid_cp10k": {
                g: round(mye["pb_cp10k"][g], 3)
                for g in (
                    "IL1B",
                    "CXCL16",
                    "CXCL9",
                    "CXCL10",
                    "IL15",
                    "IL15RA",
                    "IL7",
                    "PDE4B",
                    "S1PR1",
                )
            },
            "t_cell_cp10k": {
                g: round(tc["pb_cp10k"][g], 3)
                for g in (
                    "IL1B",
                    "IL7R",
                    "IL2RB",
                    "IL2RG",
                    "CXCR6",
                    "CD69",
                    "ITGAE",
                    "PDE4B",
                    "S1PR1",
                )
            },
            "all_qc_cp10k": {
                g: round(all_qc["pb_cp10k"][g], 3)
                for g in ("IL1B", "IL15", "IL15RA", "IL7", "IL7R", "IL2RB", "PDE4B", "S1PR1")
            },
        }

    return {
        "accession": "GSE247694",
        "n_libraries": 3,
        "total_qc_cells": sum(c["n_qc_cells"] for c in conds.values()),
        "s1_myeloid_il1b": {
            "wtuv_myeloid_il1b_cp10k": round(mye_il1b_cp, 3),
            "wtuv_tcell_il1b_cp10k": round(t_il1b_cp, 3),
            "wtctrl_myeloid_il1b_cp10k": round(wtctrl_mye["pb_cp10k"]["IL1B"], 3),
            "rpuv_myeloid_il1b_cp10k": round(
                conds["RPUV"]["compartments"]["Myeloid"]["pb_cp10k"]["IL1B"], 3
            ),
            "wtuv_myeloid_over_tcell_fold": round(mye_over_t_fold, 2),
            "p_wtuv_myeloid_gt_tcell": float(cmp_mye_vs_t.pvalue),
            "p_wtuv_myeloid_gt_wtctrl_myeloid": float(cmp_uv_vs_ctrl.pvalue),
            "verdict": s1_verdict,
        },
        "s2_conditions": summary_by_cond,
    }


def load_gse154024_canine_xlsx(xlsx_path: Path) -> dict[str, dict[str, Any]]:
    """Parse GSE154024 canine 156-endogenous-probe NanoString workbook into CP10K & HK-norm log2."""
    headers, rows = load_xlsx_sheet1_rows(xlsx_path)
    sample_cols = [h for h in headers if h.startswith("Skin_biopsy_")]
    if len(sample_cols) != 8:
        raise ValueError(f"Expected 8 canine Skin_biopsy columns, got {len(sample_cols)}")

    endog_raw: dict[str, dict[str, float]] = {c: {} for c in sample_cols}
    hk_raw: dict[str, list[float]] = {c: [] for c in sample_cols}
    totals: dict[str, float] = dict.fromkeys(sample_cols, 0.0)

    for row in rows:
        cls = row.get("Class Name", "").strip()
        sym = row.get("Probe Name", "").strip().upper()
        if not sym:
            continue
        for col in sample_cols:
            raw_v = row.get(col, "").strip()
            val = float(raw_v) if raw_v else 0.0
            if cls == "Endogenous":
                endog_raw[col][sym] = val
                totals[col] += val
            elif cls == "Housekeeping":
                hk_raw[col].append(max(val, 1.0))

    samples: dict[str, dict[str, Any]] = {}
    for col in sample_cols:
        if "VKH" in col:
            subgroup = "VKH"
            group = "Autoimmune"
        elif "Vitiligo" in col:
            subgroup = "Vitiligo"
            group = "Autoimmune"
        elif "Healthy" in col:
            subgroup = "Healthy"
            group = "Healthy"
        else:
            raise ValueError(f"Unexpected canine sample column: {col}")
        scale_cp = 10_000.0 / max(totals[col], 1.0)
        hk_geomean = (
            math.exp(statistics.fmean(math.log(v) for v in hk_raw[col])) if hk_raw[col] else 1.0
        )
        scale_hk = 1_000.0 / max(hk_geomean, 1.0)
        log2_cp = {s: math.log2(1.0 + v * scale_cp) for s, v in endog_raw[col].items()}
        log2_hk = {s: math.log2(1.0 + v * scale_hk) for s, v in endog_raw[col].items()}
        samples[col] = {
            "sample_id": col,
            "group": group,
            "subgroup": subgroup,
            "total_endogenous_counts": round(totals[col]),
            "hk_geomean": round(hk_geomean, 2),
            "log2_cp10k": log2_cp,
            "log2_hk": log2_hk,
        }
    return samples


def evaluate_gse154024_canine(samples: dict[str, dict[str, Any]]) -> dict[str, Any]:
    """Arm C: Evaluate 3rd-species canine VKH (n=2) + Vitiligo (n=1) vs Healthy (n=5) skin."""
    auto = [s for s in samples.values() if s["group"] == "Autoimmune"]
    hc = [s for s in samples.values() if s["group"] == "Healthy"]
    vkh = [s for s in samples.values() if s["subgroup"] == "VKH"]
    vit = [s for s in samples.values() if s["subgroup"] == "Vitiligo"]
    if len(auto) != 3 or len(hc) != 5:
        raise ValueError(
            f"Expected 3 Autoimmune and 5 Healthy canine samples, got {len(auto)} vs {len(hc)}"
        )

    def _mean_probes(s: dict[str, Any], probes: tuple[str, ...], key: str = "log2_cp10k") -> float:
        vals = [s[key][p] for p in probes if p in s[key]]
        return statistics.fmean(vals) if vals else math.nan

    ifn4_cp = _mwu_summary(
        [_mean_probes(s, CANINE_LOCKED_IFN_ISG_4, "log2_cp10k") for s in auto],
        [_mean_probes(s, CANINE_LOCKED_IFN_ISG_4, "log2_cp10k") for s in hc],
        alternative="greater",
    )
    ifn4_hk = _mwu_summary(
        [_mean_probes(s, CANINE_LOCKED_IFN_ISG_4, "log2_hk") for s in auto],
        [_mean_probes(s, CANINE_LOCKED_IFN_ISG_4, "log2_hk") for s in hc],
        alternative="greater",
    )
    cxcl_only = _mwu_summary(
        [_mean_probes(s, ("CXCL10", "CXCL11"), "log2_cp10k") for s in auto],
        [_mean_probes(s, ("CXCL10", "CXCL11"), "log2_cp10k") for s in hc],
        alternative="greater",
    )

    c1_pass = (
        ifn4_cp["delta_mean"] >= 0.50
        and ifn4_cp["auroc"] >= 1.0 - 1e-12
        and ifn4_cp["p_value"] <= 0.018
    )
    c1_verdict = (
        "CANINE_AUTOIMMUNE_IFN_CONSERVATION_CONFIRMED"
        if c1_pass
        else "CANINE_AUTOIMMUNE_IFN_DIVERGENT"
    )

    probe_audit: dict[str, dict[str, Any]] = {}
    for p in CANINE_TRACKED_PROBES:
        if p not in auto[0]["log2_cp10k"]:
            continue
        v_auto = [s["log2_cp10k"][p] for s in auto]
        v_hc = [s["log2_cp10k"][p] for s in hc]
        v_vkh = [s["log2_cp10k"][p] for s in vkh]
        v_vit = [s["log2_cp10k"][p] for s in vit]
        stats_p = _mwu_summary(v_auto, v_hc, alternative="two-sided")
        probe_audit[p] = {
            **stats_p,
            "vkh_mean_log2": round(statistics.fmean(v_vkh), 4),
            "vitiligo_n1_log2": round(v_vit[0], 4),
            "healthy_mean_log2": round(statistics.fmean(v_hc), 4),
            "delta_vit_n1_minus_hc": round(v_vit[0] - statistics.fmean(v_hc), 4),
        }

    per_sample = [
        {
            "sample_id": s["sample_id"],
            "subgroup": s["subgroup"],
            "total_endogenous_counts": s["total_endogenous_counts"],
            "ifn_isg_4_cp10k": round(_mean_probes(s, CANINE_LOCKED_IFN_ISG_4, "log2_cp10k"), 4),
            "ifn_isg_4_hk": round(_mean_probes(s, CANINE_LOCKED_IFN_ISG_4, "log2_hk"), 4),
            "cxcl10_log2": round(s["log2_cp10k"].get("CXCL10", 0.0), 4),
            "cxcl11_log2": round(s["log2_cp10k"].get("CXCL11", 0.0), 4),
            "ifng_log2": round(s["log2_cp10k"].get("IFNG", 0.0), 4),
            "cd8a_log2": round(s["log2_cp10k"].get("CD8A", 0.0), 4),
            "tyr_log2": round(s["log2_cp10k"].get("TYR", 0.0), 4),
            "dct_log2": round(s["log2_cp10k"].get("DCT", 0.0), 4),
        }
        for s in sorted(samples.values(), key=lambda x: x["sample_id"])
    ]

    return {
        "accession": "GSE154024",
        "species": "Canis lupus familiaris",
        "n_samples": len(samples),
        "subgroups": {"VKH": len(vkh), "Vitiligo": len(vit), "Healthy": len(hc)},
        "s1pr1_on_panel": False,
        "c1_ifn_conservation": {
            "IFN_ISG_4_cp10k": ifn4_cp,
            "IFN_ISG_4_hk_sensitivity": ifn4_hk,
            "CXCL10_CXCL11_cp10k": cxcl_only,
            "verdict": c1_verdict,
        },
        "c2_probe_audit": probe_audit,
        "per_sample": per_sample,
    }


def run_pmel_sctrm_tolerance_uvb_canine_validation(
    geo_dir: Path = DEFAULT_GEO_DIR,
    doc_path: Path = DEFAULT_PREREG_DOC,
    seal_path: Path = DEFAULT_PREREG_SEAL,
) -> dict[str, Any]:
    """Verify Seal #23 and execute all four pre-registered validation arms."""
    seal = verify_prereg_seal(doc_path=doc_path, seal_path=seal_path)
    ens_to_sym = _load_mouse_symbol_map(geo_dir)

    arm_p = evaluate_gse171161_pmel_sc(
        load_gse171161_pmel_sc(geo_dir / "GSE171161" / "GSE171161_Pmel_Memory_counts.txt.gz")
    )
    arm_t = evaluate_gse171221_tolerance(
        load_gse171221_bulk(
            geo_dir / "GSE171221" / "GSE171221_experiment_1_bulk_rnaseq_raw_counts.txt.gz",
            ens_to_sym,
        )
    )
    arm_s = evaluate_gse247694_uvb_sc(
        load_gse247694_uvb_sc_tar(geo_dir / "GSE247694" / "GSE247694_RAW.tar")
    )
    arm_c = evaluate_gse154024_canine(
        load_gse154024_canine_xlsx(geo_dir / "GSE154024" / "GSE154024_counts_matrix.xlsx")
    )

    return {
        "generated_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "seal": seal,
        "total_libraries_or_samples": 16
        + arm_t["n_samples"]
        + arm_s["n_libraries"]
        + arm_c["n_samples"],
        "decision": {
            "P1_sc_pmel_strm_s1pr1": arm_p["p1_skin_strm_s1pr1"]["verdict"],
            "T1_splenic_tolerance_distinct": arm_t["t1_tolerance_vs_strm"]["verdict"],
            "S1_sc_uvb_myeloid_il1b": arm_s["s1_myeloid_il1b"]["verdict"],
            "C1_canine_autoimmune_ifn": arm_c["c1_ifn_conservation"]["verdict"],
        },
        "arm_p_gse171161": arm_p,
        "arm_t_gse171221": arm_t,
        "arm_s_gse247694": arm_s,
        "arm_c_gse154024": arm_c,
    }
