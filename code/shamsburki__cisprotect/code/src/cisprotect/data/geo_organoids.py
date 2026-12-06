"""Download and process open human cisplatin kidney organoid datasets (GSE145085 & GSE164648)."""

from __future__ import annotations

import gzip
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
from scipy import stats
from statsmodels.stats.multitest import multipletests

from cisprotect.prompts.cellgemma_prompt import normalize_pseudobulk


def download_file(url: str, dest: Path, force: bool = False) -> Path:
    """Stream-download a public file to disk."""
    dest = Path(dest)
    if dest.exists() and dest.stat().st_size > 0 and not force:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    with requests.get(url, stream=True, timeout=120) as resp:
        resp.raise_for_status()
        with dest.open("wb") as fh:
            for chunk in resp.iter_content(chunk_size=1024 * 256):
                if chunk:
                    fh.write(chunk)
    return dest


HGNC_COMPLETE_SET_URL = (
    "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
)


def load_hgnc_ensembl_to_protein_coding(raw_dir: Path) -> dict[str, str]:
    """Download official HGNC complete set and return Ensembl ID -> uppercase protein-coding symbol map."""
    hgnc_path = download_file(HGNC_COMPLETE_SET_URL, Path(raw_dir) / "hgnc_complete_set.txt")
    df = pd.read_csv(
        hgnc_path,
        sep="\t",
        usecols=["symbol", "ensembl_gene_id", "locus_group", "status"],
        low_memory=False,
    )
    pc = df[
        (df["locus_group"] == "protein-coding gene")
        & (df["status"] == "Approved")
        & df["ensembl_gene_id"].notna()
        & df["symbol"].notna()
    ]
    return {
        str(ens).split(".")[0].strip().upper(): str(sym).strip().upper()
        for ens, sym in zip(pc["ensembl_gene_id"], pc["symbol"])
    }


def load_gse145085_organoid_benchmark(
    raw_dir: Path,
    processed_dir: Path,
    url: str,
    filename: str = "GSE145085_CountMatrix.txt.gz",
    control_cols: list[str] | None = None,
    cisplatin_cols: list[str] | None = None,
) -> dict[str, Any]:
    """Download and process GSE145085 (human kidney organoids: 4 Control vs 4 Cisplatin).

    Maps Ensembl gene IDs (ENSG...) to official uppercase HGNC protein-coding gene symbols
    per CellGemma's official preprocessing specification.
    """
    raw_path = download_file(url, Path(raw_dir) / filename)

    with gzip.open(raw_path, "rt", encoding="utf-8", errors="replace") as fh:
        raw_df = pd.read_csv(fh, sep="\t")

    # First column or index holds gene IDs/symbols (compatible with pandas 2.x object & pandas 3.x str dtypes)
    gene_col = raw_df.columns[0]
    is_gene_col = (
        str(gene_col).lower().startswith("unnamed")
        or str(gene_col).lower() in {"gene", "geneid", "gene_id", "symbol", "genename"}
        or pd.api.types.is_string_dtype(raw_df[gene_col])
        or raw_df[gene_col].dtype == object
    )
    if is_gene_col:
        raw_df = raw_df.rename(columns={gene_col: "gene"})
        raw_df["gene"] = raw_df["gene"].astype(str).str.strip().str.upper()
        raw_df = raw_df.dropna(subset=["gene"])
        # Drop non-expression annotation columns such as 'Length'
        drop_cols = [c for c in raw_df.columns if c.lower() in {"length", "chr", "start", "end", "strand"}]
        if drop_cols:
            raw_df = raw_df.drop(columns=drop_cols)
        numeric_cols = [c for c in raw_df.columns if c != "gene"]
        for c in numeric_cols:
            raw_df[c] = pd.to_numeric(raw_df[c], errors="coerce").fillna(0.0)
        # Map Ensembl IDs to official HGNC protein-coding gene symbols
        sample_ids = raw_df["gene"].head(20).tolist()
        if any(g.startswith("ENSG") for g in sample_ids):
            ens_map = load_hgnc_ensembl_to_protein_coding(raw_dir)
            raw_df["gene"] = raw_df["gene"].str.split(".").str[0].map(ens_map)
            raw_df = raw_df.dropna(subset=["gene"])
        counts_df = raw_df.groupby("gene", as_index=True)[numeric_cols].sum()
    else:
        counts_df = raw_df.copy()
        counts_df.index = counts_df.index.astype(str).str.strip().str.upper()

    # Auto-detect Control vs Cisplatin columns if exact configured names differ slightly
    avail = list(counts_df.columns)
    ctrl_cols = [c for c in (control_cols or []) if c in avail]
    cisp_cols = [c for c in (cisplatin_cols or []) if c in avail]
    if not ctrl_cols:
        ctrl_cols = [c for c in avail if "ctrl" in c.lower() or "control" in c.lower()]
    if not cisp_cols:
        cisp_cols = [c for c in avail if "cis" in c.lower()]
    if not ctrl_cols or not cisp_cols:
        raise ValueError(f"Could not identify Control/Cisplatin columns in GSE145085: {avail}")

    # Filter out completely unexpressed genes
    keep_mask = (counts_df[ctrl_cols + cisp_cols].sum(axis=1) > 0)
    counts_df = counts_df.loc[keep_mask]
    genes = list(counts_df.index)

    ctrl_norm = {
        c: normalize_pseudobulk(counts_df[c].to_numpy(dtype=np.float32)) for c in ctrl_cols
    }
    cisp_norm = {
        c: normalize_pseudobulk(counts_df[c].to_numpy(dtype=np.float32)) for c in cisp_cols
    }

    ctrl_mat = np.vstack([ctrl_norm[c] for c in ctrl_cols])
    cisp_mat = np.vstack([cisp_norm[c] for c in cisp_cols])

    ctrl_mean = ctrl_mat.mean(axis=0).astype(np.float32)
    cisp_mean = cisp_mat.mean(axis=0).astype(np.float32)
    delta = (cisp_mean - ctrl_mean).astype(np.float32)

    # Also compute pooled pseudobulk counts (exact match to CellGemma pseudobulk recipe)
    ctrl_pooled = normalize_pseudobulk(counts_df[ctrl_cols].sum(axis=1).to_numpy(dtype=np.float32))
    cisp_pooled = normalize_pseudobulk(counts_df[cisp_cols].sum(axis=1).to_numpy(dtype=np.float32))

    t_stat, pvals = stats.ttest_ind(cisp_mat, ctrl_mat, axis=0, equal_var=False)
    pvals = np.nan_to_num(pvals, nan=1.0)
    _, fdr, _, _ = multipletests(pvals, method="fdr_bh")

    deg_df = pd.DataFrame(
        {
            "gene": genes,
            "ctrl_log1p": ctrl_mean,
            "cisplatin_log1p": cisp_mean,
            "delta_log1p": delta,
            "pooled_delta_log1p": (cisp_pooled - ctrl_pooled).astype(np.float32),
            "t_stat": np.nan_to_num(t_stat, nan=0.0),
            "pval": pvals,
            "fdr": fdr,
        }
    ).sort_values(by="delta_log1p", ascending=False)

    processed_dir = Path(processed_dir)
    processed_dir.mkdir(parents=True, exist_ok=True)
    deg_df.to_csv(processed_dir / "gse145085_cisplatin_deg.csv", index=False)

    return {
        "accession": "GSE145085",
        "genes": genes,
        "control_cols": ctrl_cols,
        "cisplatin_cols": cisp_cols,
        "control_samples": ctrl_norm,
        "cisplatin_samples": cisp_norm,
        "control_log1p_mean": ctrl_mean,
        "cisplatin_log1p_mean": cisp_mean,
        "control_pooled_log1p": ctrl_pooled,
        "cisplatin_pooled_log1p": cisp_pooled,
        "deg_table": deg_df,
    }


def download_gse164648_gupta_excel(
    raw_dir: Path,
    url: str,
    filename: str = "GSE164648_Bulk-RNA-seq_processed_data.xlsx",
) -> Path:
    """Download Gupta et al. (Sci Transl Med 2022) processed cisplatin organoid bulk RNA-seq Excel."""
    return download_file(url, Path(raw_dir) / filename)
