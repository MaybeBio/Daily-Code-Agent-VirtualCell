"""
Stage 1B: Dual-Axis Human Single-Cell Pathogenic State Extractor
  Axis 1 (Systemic Immune): GSE167363 Human Bacterial Sepsis PBMC 10x scRNA-seq
    - Isolates CD14+ monocytes across Healthy Controls (HC1, HC2) and Sepsis patients
      (Survivors & Non-Survivors at ICU T0 and T6).
    - Scores monocytes on the canonical Reyes et al. (Nature Medicine 2020, SCP548) MS1 module.
    - Extracts raw-count pseudobulks and Sepsis MS1 vs Healthy CD14+ monocyte DEGs.

  Axis 2 (Renal Parenchyma & Endothelium): GSE210622 Human Severe AKI Stage 2-3 Kidney Biopsies
    (Hinze et al., Genome Medicine 2022; 106,971 annotated nuclei/cells)
    - Streams raw 10x MTX matrices chunk-by-chunk (<300 MB RAM) for Non-COVID Severe AKI
      donors (AKI 5, AKI 6 [confirmed Sepsis-AKI donor P3sepsis], AKI 7, AKI 8) vs
      Healthy Control human kidneys (Control-TN1, Control-TN2, Control-TN3).
    - Extracts exact donor x celltype raw-count pseudobulks and Non-COVID AKI vs Control
      differential signatures in Proximal Tubule (PT) and Renal Endothelium (EC), plus
      P3sepsis SA-AKI biopsy concordance metrics.
"""

from __future__ import annotations

import os

import gzip
import json
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from huggingface_hub import hf_hub_download
from scipy import io as spio
from scipy import sparse, stats

PROJECT_ROOT = Path(os.environ.get("SA_AKI_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
RAW_META_DIR = PROJECT_ROOT / "02_sc_signatures" / "raw_public"
OUT_DIR = PROJECT_ROOT / "02_sc_signatures" / "outputs"
RAW_META_DIR.mkdir(parents=True, exist_ok=True)
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Non-synced SSD cache for multi-hundred-MB raw MTX downloads to protect Google Drive sync
CACHE_DIR = Path(os.environ.get("SA_AKI_CACHE_DIR", PROJECT_ROOT / ".cache")) / "public_scrna_cache"
(CACHE_DIR / "GSE167363").mkdir(parents=True, exist_ok=True)
(CACHE_DIR / "GSE210622").mkdir(parents=True, exist_ok=True)

# Canonical Reyes et al. (Nature Medicine 2020, SCP548) MS1 sepsis monocyte markers
MS1_UP_MARKERS = [
    "S100A8", "S100A9", "S100A12", "RETN", "ALOX5AP", "IL1R2", "CLU",
    "MCEMP1", "PLAC8", "VCAN", "THBS1", "AREG", "NAMPT", "CYP1B1", "CD163", "CEBPB",
]
MS1_DOWN_MHC2_MARKERS = [
    "HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "CD74",
]

GSE167363_SAMPLES = [
    ("GSM5102900", "HC1", "Healthy", "Healthy"),
    ("GSM5102901", "HC2", "Healthy", "Healthy"),
    ("GSM5102902", "P25_T0", "Sepsis", "Survivor_T0"),
    ("GSM5102903", "P25_T6", "Sepsis", "Survivor_T6"),
    ("GSM5102904", "P50_T0", "Sepsis", "NonSurvivor_T0"),
    ("GSM5102905", "P50_T6", "Sepsis", "NonSurvivor_T6"),
    ("GSM5511351", "NSES_T0", "Sepsis", "NonSurvivor_T0"),
    ("GSM5511352", "NSES_T6", "Sepsis", "NonSurvivor_T6"),
    ("GSM5511353", "S2_T0", "Sepsis", "Survivor_T0"),
    ("GSM5511354", "S2_T6", "Sepsis", "Survivor_T6"),
    ("GSM5511355", "S3_T0", "Sepsis", "Survivor_T0"),
    ("GSM5511356", "S3_T6", "Sepsis", "Survivor_T6"),
]

GSE210622_SAMPLES = [
    ("GSM6433700", "Control-TN1", "Control-TN1", "Control"),
    ("GSM6433701", "Control-TN2", "Control-TN2", "Control"),
    ("GSM6433702", "Control-TN3", "Control-TN3", "Control"),
    ("GSM6433710", "AKI5", "AKI 5", "Non-COVID"),
    ("GSM6433711", "AKI6", "AKI 6", "Non-COVID"),  # Confirmed P3sepsis human SA-AKI biopsy
    ("GSM6433712", "AKI7", "AKI 7", "Non-COVID"),
    ("GSM6433713", "AKI8", "AKI 8", "Non-COVID"),
]


def download_if_needed(url: str, dest: Path) -> Path:
    if dest.exists() and dest.stat().st_size > 100:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=120) as resp, open(tmp, "wb") as out:
        while True:
            chunk = resp.read(1024 * 1024)
            if not chunk:
                break
            out.write(chunk)
    tmp.replace(dest)
    return dest


def load_cellgemma_protein_coding_vocab() -> set[str]:
    """Loads the 19,720 protein-coding HGNC gene symbols from CellGemma's tahoe universe."""
    p_ctrl = hf_hub_download("google/cellgemma-e4b", "controls_sample.json")
    with open(p_ctrl, encoding="utf-8") as f:
        ctrl = json.load(f)
    return {g.upper() for g in ctrl["tahoe"]["genes"]}


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    n = len(pvals)
    order = np.argsort(pvals)
    ranked = np.empty(n, dtype=float)
    ranked[order] = np.arange(1, n + 1)
    q = pvals * n / ranked
    # enforce monotonicity
    q_sorted = np.minimum.accumulate(q[order][::-1])[::-1]
    out = np.empty(n, dtype=float)
    out[order] = np.clip(q_sorted, 0.0, 1.0)
    return out


def compute_donor_deg(
    pb_counts: pd.DataFrame,
    case_cols: list[str],
    ctrl_cols: list[str],
    vocab: set[str],
) -> pd.DataFrame:
    """
    Computes log2 fold-change and donor-level Welch t-test on library-size normalized
    CP10K log1p expression across human protein-coding genes in CellGemma vocabulary.
    pb_counts: index = uppercase gene symbol, columns = sample names (raw UMI sums).
    """
    pb = pb_counts[pb_counts.index.isin(vocab)].copy()
    # Collapse duplicate gene symbols if any
    pb = pb.groupby(pb.index).sum()

    # CP10K + log1p per sample
    lib_sizes = pb.sum(axis=0).replace(0, 1.0)
    cp10k = pb.div(lib_sizes, axis=1) * 10000.0
    log_expr = np.log1p(cp10k)

    case_mat = log_expr[case_cols].to_numpy(dtype=float)
    ctrl_mat = log_expr[ctrl_cols].to_numpy(dtype=float)

    mean_case_log = case_mat.mean(axis=1)
    mean_ctrl_log = ctrl_mat.mean(axis=1)

    # Also compute log2FC on pseudobulk CPM/CP10K with pseudocount 0.1
    mean_case_cp10k = cp10k[case_cols].mean(axis=1).to_numpy(dtype=float)
    mean_ctrl_cp10k = cp10k[ctrl_cols].mean(axis=1).to_numpy(dtype=float)
    log2fc = np.log2((mean_case_cp10k + 0.05) / (mean_ctrl_cp10k + 0.05))
    delta_log1p = mean_case_log - mean_ctrl_log

    # Filter to expressed genes (mean CP10K >= 0.02 in either group)
    expressed_mask = (mean_case_cp10k >= 0.02) | (mean_ctrl_cp10k >= 0.02)
    pb_sub = pb.index[expressed_mask]
    case_sub = case_mat[expressed_mask]
    ctrl_sub = ctrl_mat[expressed_mask]

    t_stat, p_val = stats.ttest_ind(case_sub, ctrl_sub, axis=1, equal_var=False, nan_policy="omit")
    p_val = np.nan_to_num(p_val, nan=1.0)
    fdr = bh_fdr(p_val)

    res = pd.DataFrame({
        "gene": pb_sub,
        "mean_case_cp10k": np.round(mean_case_cp10k[expressed_mask], 4),
        "mean_ctrl_cp10k": np.round(mean_ctrl_cp10k[expressed_mask], 4),
        "mean_case_log1p": np.round(mean_case_log[expressed_mask], 4),
        "mean_ctrl_log1p": np.round(mean_ctrl_log[expressed_mask], 4),
        "delta_log1p": np.round(delta_log1p[expressed_mask], 4),
        "log2FC": np.round(log2fc[expressed_mask], 4),
        "t_stat": np.round(np.nan_to_num(t_stat, nan=0.0), 4),
        "p_value": p_val,
        "fdr": fdr,
    }).sort_values("t_stat", ascending=False).reset_index(drop=True)
    return res


def process_axis1_gse167363(vocab: set[str]) -> dict[str, Any]:
    print("=== AXIS 1: Processing GSE167363 Human Bacterial Sepsis PBMC scRNA-seq ===")
    donor_mono_pb: dict[str, pd.Series] = {}
    ms1_high_pb_list: list[pd.Series] = []
    healthy_mono_pb_list: list[pd.Series] = []
    sample_stats: list[dict[str, Any]] = []

    for gsm, tag, status, subgroup in GSE167363_SAMPLES:
        gsm_prefix = gsm[:7] + "nnn"
        base_url = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{gsm_prefix}/{gsm}/suppl"
        sdir = CACHE_DIR / "GSE167363"
        bc_f = download_if_needed(f"{base_url}/{gsm}_{tag}_barcodes.tsv.gz", sdir / f"{gsm}_{tag}_barcodes.tsv.gz")
        ft_f = download_if_needed(f"{base_url}/{gsm}_{tag}_features.tsv.gz", sdir / f"{gsm}_{tag}_features.tsv.gz")
        mx_f = download_if_needed(f"{base_url}/{gsm}_{tag}_matrix.mtx.gz", sdir / f"{gsm}_{tag}_matrix.mtx.gz")

        with gzip.open(ft_f, "rt", encoding="utf-8") as f:
            genes = [ln.strip().split("\t")[1].upper() for ln in f if ln.strip()]
        with gzip.open(mx_f, "rb") as f:
            mat = spio.mmread(f).tocsc()  # shape: (n_genes, n_cells)

        gene_arr = np.array(genes)
        n_umi = np.asarray(mat.sum(axis=0)).ravel()
        n_feat = np.diff(mat.indptr)
        mt_mask = np.char.startswith(gene_arr, "MT-")
        mt_umi = np.asarray(mat[mt_mask, :].sum(axis=0)).ravel()
        pct_mt = np.where(n_umi > 0, mt_umi / n_umi * 100.0, 100.0)

        qc_cells = (n_feat >= 200) & (n_feat <= 6000) & (pct_mt < 20.0) & (n_umi >= 500)
        mat_qc = mat[:, qc_cells]
        umi_qc = n_umi[qc_cells]

        # Normalize QC cells to log1p(CP10K) sparsely for lineage gating & MS1 scoring
        inv_lib = sparse.diags(10000.0 / np.maximum(umi_qc, 1.0))
        norm_qc = (mat_qc @ inv_lib).tocsr()

        def gene_expr(sym_list: list[str]) -> np.ndarray:
            idx = np.where(np.isin(gene_arr, sym_list))[0]
            if len(idx) == 0:
                return np.zeros(mat_qc.shape[1], dtype=float)
            sub = norm_qc[idx, :].toarray()
            return np.log1p(sub).mean(axis=0)

        mono_core = gene_expr(["CD14", "LYZ", "FCN1", "VCAN", "S100A8", "S100A9"])
        lymph_excl = gene_expr(["CD3D", "CD3E", "CD79A", "MS4A1", "NKG7", "PPBP"])
        is_cd14_mono = (mono_core >= 1.0) & (lymph_excl < 0.8)

        ms1_up_score = gene_expr(MS1_UP_MARKERS)
        mhc2_score = gene_expr(MS1_DOWN_MHC2_MARKERS)
        ms1_composite = ms1_up_score - 0.5 * mhc2_score

        mono_indices = np.where(is_cd14_mono)[0]
        raw_mono_sum = np.asarray(mat_qc[:, mono_indices].sum(axis=1)).ravel()
        s_pb = pd.Series(raw_mono_sum, index=gene_arr, dtype=float).groupby(level=0).sum()
        donor_mono_pb[tag] = s_pb

        mean_ms1 = float(ms1_composite[mono_indices].mean()) if len(mono_indices) > 0 else 0.0
        mean_mhc2 = float(mhc2_score[mono_indices].mean()) if len(mono_indices) > 0 else 0.0

        if status == "Sepsis" and len(mono_indices) >= 10:
            # Top 50% MS1-enriched pathogenic CD14+ monocytes within sepsis sample
            thresh = np.quantile(ms1_composite[mono_indices], 0.50)
            ms1_hi_idx = mono_indices[ms1_composite[mono_indices] >= thresh]
            hi_sum = np.asarray(mat_qc[:, ms1_hi_idx].sum(axis=1)).ravel()
            ms1_high_pb_list.append(
                pd.Series(hi_sum, index=gene_arr, dtype=float).groupby(level=0).sum().rename(tag)
            )
        elif status == "Healthy" and len(mono_indices) >= 10:
            healthy_mono_pb_list.append(s_pb.rename(tag))

        sample_stats.append({
            "gsm": gsm,
            "sample": tag,
            "status": status,
            "subgroup": subgroup,
            "qc_cells": int(mat_qc.shape[1]),
            "cd14_monocytes": int(len(mono_indices)),
            "mono_fraction": round(len(mono_indices) / max(1, mat_qc.shape[1]), 4),
            "mean_ms1_score": round(mean_ms1, 4),
            "mean_mhc2_score": round(mean_mhc2, 4),
        })
        print(
            f"  [GSE167363] {tag:10s} ({status:7s}) | QC cells={mat_qc.shape[1]:5d} | "
            f"CD14+ Mono={len(mono_indices):4d} | MS1={mean_ms1:.3f} | MHC-II={mean_mhc2:.3f}"
        )

    stats_df = pd.DataFrame(sample_stats)
    stats_df.to_csv(OUT_DIR / "gse167363_sample_monocyte_stats.csv", index=False)

    pb_all = pd.DataFrame(donor_mono_pb).fillna(0.0)
    pb_all.to_parquet(OUT_DIR / "gse167363_cd14_monocyte_pseudobulk.parquet")

    ms1_hi_df = pd.concat(ms1_high_pb_list, axis=1).fillna(0.0)
    hc_df = pd.concat(healthy_mono_pb_list, axis=1).fillna(0.0)
    comb_pb = pd.concat([ms1_hi_df.add_prefix("MS1_"), hc_df.add_prefix("HC_")], axis=1).fillna(0.0)
    comb_pb.to_parquet(OUT_DIR / "gse167363_ms1_vs_hc_pseudobulk.parquet")

    deg_ms1 = compute_donor_deg(
        comb_pb,
        case_cols=[c for c in comb_pb.columns if c.startswith("MS1_")],
        ctrl_cols=[c for c in comb_pb.columns if c.startswith("HC_")],
        vocab=vocab,
    )
    deg_ms1.to_csv(OUT_DIR / "gse167363_sepsis_ms1_vs_healthy_deg.csv", index=False)
    print(
        f"  -> Immune MS1 DEGs computed: {len(deg_ms1)} genes | "
        f"Top UP: {deg_ms1.head(8)['gene'].tolist()} | "
        f"Top DOWN: {deg_ms1.tail(8)['gene'].tolist()}"
    )
    return {
        "n_samples": len(sample_stats),
        "total_cd14_monocytes": int(stats_df["cd14_monocytes"].sum()),
        "top_up_genes": deg_ms1.head(15)["gene"].tolist(),
        "top_down_genes": deg_ms1.tail(15)["gene"].tolist(),
    }


def process_axis2_gse210622(vocab: set[str]) -> dict[str, Any]:
    print("\n=== AXIS 2: Streaming GSE210622 Human Non-COVID Severe AKI vs Control Kidney Biopsies ===")
    meta_path = RAW_META_DIR / "GSE210622_metadata.txt.gz"
    meta_rows = []
    with gzip.open(meta_path, "rt", encoding="utf-8") as f:
        f.readline()
        for ln in f:
            ps = ln.strip().split()
            if not ps:
                continue
            pfx, raw_bc = ps[0].split("_", 1)
            meta_rows.append((raw_bc, pfx, " ".join(ps[1:-5]), ps[-2], ps[-1]))
    meta_df = pd.DataFrame(meta_rows, columns=["raw_bc", "donor_prefix", "orig_ident", "celltype", "group"])

    pb_records: dict[tuple[str, str, str], np.ndarray] = {}
    master_genes: list[str] | None = None

    for gsm, file_tag, orig_ident, grp in GSE210622_SAMPLES:
        sub_meta = meta_df[meta_df["orig_ident"] == orig_ident]
        bc_to_ct = dict(zip(sub_meta["raw_bc"], sub_meta["celltype"]))
        donor_pfx = sub_meta["donor_prefix"].iloc[0]

        gsm_prefix = gsm[:7] + "nnn"
        base_url = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{gsm_prefix}/{gsm}/suppl"
        sdir = CACHE_DIR / "GSE210622"

        print(f"  Downloading/streaming {gsm}_{file_tag} ({orig_ident}, donor={donor_pfx}, {len(bc_to_ct)} annotated nuclei)...")
        bc_f = download_if_needed(f"{base_url}/{gsm}_{file_tag}.barcodes.tsv.gz", sdir / f"{gsm}_{file_tag}.barcodes.tsv.gz")
        ft_f = download_if_needed(f"{base_url}/{gsm}_{file_tag}.features.tsv.gz", sdir / f"{gsm}_{file_tag}.features.tsv.gz")
        mx_f = download_if_needed(f"{base_url}/{gsm}_{file_tag}.matrix.mtx.gz", sdir / f"{gsm}_{file_tag}.matrix.mtx.gz")

        with gzip.open(ft_f, "rt", encoding="utf-8") as f:
            genes = [ln.strip().split("\t")[1].upper() for ln in f if ln.strip()]
        if master_genes is None:
            master_genes = genes
        n_genes = len(genes)

        # Map 1-based MTX column index -> integer celltype ID for annotated cells only
        unique_cts = sorted(set(bc_to_ct.values()))
        ct_to_id = {ct: idx for idx, ct in enumerate(unique_cts)}
        col_to_ctid: dict[int, int] = {}
        with gzip.open(bc_f, "rt", encoding="utf-8") as f:
            for col_1based, ln in enumerate(f, start=1):
                bc = ln.strip()
                ct = bc_to_ct.get(bc)
                if ct is not None:
                    col_to_ctid[col_1based] = ct_to_id[ct]

        acc = np.zeros((len(unique_cts), n_genes), dtype=np.float64)

        # Find number of header lines starting with '%' plus the dimensions row
        skip_rows = 0
        with gzip.open(mx_f, "rt", encoding="utf-8") as f:
            for ln in f:
                skip_rows += 1
                if not ln.startswith("%"):
                    break  # this non-% line is the (n_rows n_cols nnz) dimension line

        valid_cols_series_keys = set(col_to_ctid.keys())
        for chunk in pd.read_csv(
            mx_f,
            sep=r"\s+",
            skiprows=skip_rows,
            header=None,
            names=["gene_1b", "col_1b", "val"],
            dtype={"gene_1b": np.int32, "col_1b": np.int32, "val": np.float64},
            chunksize=3_000_000,
        ):
            sub = chunk[chunk["col_1b"].isin(valid_cols_series_keys)]
            if sub.empty:
                continue
            ct_ids = sub["col_1b"].map(col_to_ctid).to_numpy(dtype=np.int32)
            g_ids = sub["gene_1b"].to_numpy(dtype=np.int32) - 1
            vals = sub["val"].to_numpy(dtype=np.float64)
            np.add.at(acc, (ct_ids, g_ids), vals)

        sample_label = f"{orig_ident.replace(' ', '')}_{donor_pfx}"
        for ct, ctid in ct_to_id.items():
            pb_records[(sample_label, grp, ct)] = acc[ctid]
        print(f"    -> Accumulated {len(unique_cts)} cell types for {sample_label} (total UMIs={int(acc.sum()):,})")

    assert master_genes is not None
    gene_index = pd.Index(master_genes, name="gene")

    summary_out: dict[str, Any] = {}
    for target_ct, label in [("PT", "Proximal_Tubule"), ("EC", "Renal_Endothelium"), ("TAL", "Thick_Ascending_Limb")]:
        cols_dict = {}
        case_cols, ctrl_cols = [], []
        for (s_lbl, grp, ct), vec in pb_records.items():
            if ct != target_ct:
                continue
            col_name = f"{grp}_{s_lbl}"
            cols_dict[col_name] = vec
            if grp == "Non-COVID":
                case_cols.append(col_name)
            elif grp == "Control":
                ctrl_cols.append(col_name)

        ct_pb = pd.DataFrame(cols_dict, index=gene_index).groupby(level=0).sum()
        ct_pb.to_parquet(OUT_DIR / f"gse210622_{target_ct}_donor_pseudobulk.parquet")

        deg_df = compute_donor_deg(ct_pb, case_cols=case_cols, ctrl_cols=ctrl_cols, vocab=vocab)

        # Explicitly check concordance in confirmed Sepsis-AKI kidney biopsy (AKI6_P3sepsis)
        p3_col = [c for c in case_cols if "P3sepsis" in c][0]
        cp10k = ct_pb[ct_pb.index.isin(vocab)].div(ct_pb[ct_pb.index.isin(vocab)].sum(axis=0), axis=1) * 10000.0
        p3_l2fc = np.log2((cp10k[p3_col] + 0.05) / (cp10k[ctrl_cols].mean(axis=1) + 0.05))
        deg_df["sepsis_aki_P3_log2FC"] = deg_df["gene"].map(p3_l2fc).round(4)

        deg_df.to_csv(OUT_DIR / f"gse210622_aki_vs_ctrl_{target_ct}_deg.csv", index=False)
        r_corr = float(deg_df["log2FC"].corr(deg_df["sepsis_aki_P3_log2FC"]))
        print(
            f"  -> Renal {target_ct} ({label}) DEGs: {len(deg_df)} genes | "
            f"P3sepsis concordance r={r_corr:.3f} | "
            f"Top UP: {deg_df.head(8)['gene'].tolist()} | "
            f"Top DOWN: {deg_df.tail(8)['gene'].tolist()}"
        )
        summary_out[target_ct] = {
            "n_aki_donors": len(case_cols),
            "n_ctrl_donors": len(ctrl_cols),
            "p3sepsis_log2fc_pearson_r": round(r_corr, 4),
            "top_up_genes": deg_df.head(15)["gene"].tolist(),
            "top_down_genes": deg_df.tail(15)["gene"].tolist(),
        }
    return summary_out


def main() -> None:
    vocab = load_cellgemma_protein_coding_vocab()
    print(f"Loaded CellGemma official protein-coding gene vocabulary: {len(vocab):,} genes")
    s1 = process_axis1_gse167363(vocab)
    s2 = process_axis2_gse210622(vocab)

    summary = {"immune_axis_gse167363": s1, "renal_axis_gse210622": s2}
    (OUT_DIR / "dual_axis_disease_signatures_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    print("\nALL DUAL-AXIS SINGLE-CELL SIGNATURES & PSEUDOBULKS SAVED SUCCESSFULLY!")


if __name__ == "__main__":
    main()
