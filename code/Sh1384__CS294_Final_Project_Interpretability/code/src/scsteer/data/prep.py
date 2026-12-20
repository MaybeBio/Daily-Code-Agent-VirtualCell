"""Shared helpers for the data-preparation scripts in scripts/data/."""
from __future__ import annotations

import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad

ACTIVATION_SANITY_GENES = ["IL2RA", "CD69", "TNFRSF4", "MKI67", "IL2"]


def to_int_csr(X) -> sp.csr_matrix:
    """Return X as CSR int32 after checking that every stored value is a non-negative integer."""
    X = sp.csr_matrix(X)
    d = X.data
    if not np.all(np.equal(np.mod(d, 1), 0)) or (d.size and d.min() < 0):
        raise ValueError("matrix is not raw non-negative integer counts")
    X = X.astype(np.int32)
    X.eliminate_zeros()
    X.sort_indices()
    return X


def is_integer_counts(X) -> bool:
    d = X.data if sp.issparse(X) else np.asarray(X).ravel()
    return bool(np.issubdtype(d.dtype, np.integer) or np.all(np.equal(np.mod(d, 1), 0)))


def add_qc(adata: ad.AnnData) -> None:
    X = adata.X
    adata.obs["n_counts"] = np.asarray(X.sum(1)).ravel().astype(np.int64)
    adata.obs["n_genes"] = np.asarray((X > 0).sum(1)).ravel().astype(np.int64)
    mt = np.asarray(adata.var_names.str.upper().str.startswith("MT-"))
    adata.var["mt"] = mt
    adata.obs["pct_mito"] = (
        100.0 * np.asarray(X[:, mt].sum(1)).ravel() / np.maximum(adata.obs["n_counts"].values, 1)
        if mt.any() else 0.0
    )


def qc_filter(adata: ad.AnnData, min_genes=200, max_pct_mito=20.0, min_cells=3, log=print) -> ad.AnnData:
    add_qc(adata)
    n0 = adata.n_obs
    keep = (adata.obs["n_genes"] >= min_genes) & (adata.obs["pct_mito"] < max_pct_mito)
    adata = adata[keep.values].copy()
    g0 = adata.n_vars
    gkeep = np.asarray((adata.X > 0).sum(0)).ravel() >= min_cells
    adata = adata[:, gkeep].copy()
    add_qc(adata)
    log(f"QC: cells {n0} -> {adata.n_obs} (min_genes>={min_genes}, pct_mito<{max_pct_mito}; "
        f"n MT genes={int(adata.var['mt'].sum())}); genes {g0} -> {adata.n_vars} (min_cells>={min_cells})")
    return adata


def make_symbols_unique(adata: ad.AnnData) -> None:
    adata.var_names = pd.Index([str(x) for x in adata.var_names])
    adata.var_names_make_unique()
    adata.var.index.name = None


def assign_donor_split(obs: pd.DataFrame, donor_col="donor", fracs=(0.6, 0.2, 0.2), seed=0) -> pd.Series:
    """Assign whole donors to train/val/test (deterministic shuffle)."""
    donors = sorted(obs[donor_col].astype(str).unique())
    rng = np.random.default_rng(seed)
    donors = list(rng.permutation(donors))
    n = len(donors)
    n_test = max(1, int(round(fracs[2] * n)))
    n_val = max(1, int(round(fracs[1] * n))) if n >= 3 else 0
    test, val, train = donors[:n_test], donors[n_test:n_test + n_val], donors[n_test + n_val:]
    m = {**{d: "test" for d in test}, **{d: "val" for d in val}, **{d: "train" for d in train}}
    return obs[donor_col].astype(str).map(m).astype(pd.CategoricalDtype(["train", "val", "test"]))


def finalize(adata: ad.AnnData, obs_first=("condition", "condition_detail", "cell_type", "donor", "split",
                                           "n_counts", "n_genes", "pct_mito")) -> ad.AnnData:
    adata.X = to_int_csr(adata.X)
    for c in adata.obs.columns:
        if adata.obs[c].dtype == object:
            adata.obs[c] = adata.obs[c].astype(str).astype("category")
    cols = [c for c in obs_first if c in adata.obs] + [c for c in adata.obs.columns if c not in obs_first]
    adata.obs = adata.obs[cols]
    return adata


def verify(path, pos="activated", neg="resting", genes=ACTIVATION_SANITY_GENES, log=print) -> None:
    """Reload a processed h5ad and print the verification report."""
    a = ad.read_h5ad(path)
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 60); pd.set_option("display.max_rows", 200)
    log(f"\n===== VERIFY {path} =====")
    log(a)
    log(f"X type={type(a.X).__name__} dtype={a.X.dtype} integer_counts={is_integer_counts(a.X)} "
        f"max={a.X.max()} nnz={a.X.nnz} var_names unique={a.var_names.is_unique}")
    o = a.obs
    log("condition x cell_type x split:\n" + str(pd.crosstab([o["condition"], o["cell_type"]], o["split"], margins=True)))
    if "condition_detail" in o:
        log("condition_detail x condition:\n" + str(pd.crosstab(o["condition_detail"], o["condition"])))
    log("donor x split (cells):\n" + str(pd.crosstab(o["donor"], o["split"])))
    log("donors per split: " + str(o.groupby("split", observed=True)["donor"].nunique().to_dict()))
    log("donor x condition:\n" + str(pd.crosstab(o["donor"], o["condition"])))
    log(o[["n_counts", "n_genes", "pct_mito"]].describe().loc[["min", "50%", "mean", "max"]].round(1))
    if pos in set(o["condition"]) and neg in set(o["condition"]):
        tot = np.asarray(a.X.sum(1)).ravel()
        rows = []
        for g in genes:
            if g not in a.var_names:
                rows.append((g, np.nan, np.nan, np.nan, np.nan, np.nan)); continue
            x = np.asarray(a[:, g].X.todense()).ravel()
            cp10k = x / tot * 1e4
            p, n = (o["condition"] == pos).values, (o["condition"] == neg).values
            rows.append((g, cp10k[n].mean(), cp10k[p].mean(),
                         np.log2((cp10k[p].mean() + 0.01) / (cp10k[n].mean() + 0.01)),
                         (x[n] > 0).mean(), (x[p] > 0).mean()))
        df = pd.DataFrame(rows, columns=["gene", f"meanCP10k_{neg}", f"meanCP10k_{pos}", "log2FC", f"frac_pos_{neg}", f"frac_pos_{pos}"])
        log(f"sanity ({pos} vs {neg}):\n" + str(df.round(3)))


def pseudobulk_logfc(adata: ad.AnnData, group_col="condition", pos="activated", neg="resting",
                     donor_col="donor", min_cells=20) -> pd.DataFrame:
    """Per-donor pseudobulk log2FC (CPM, pseudocount 1) + paired/Welch t-test across donors.

    Returns tidy frame: gene, logFC (mean over donors of log2 CPM difference), per-donor sd,
    n_donors, pval, padj (BH), mean log2CPM in each group.
    """
    from scipy import stats
    from statsmodels.stats.multitest import multipletests

    o = adata.obs
    lp, ln, donors = [], [], []
    for d in sorted(o[donor_col].astype(str).unique()):
        ip = ((o[donor_col].astype(str) == d) & (o[group_col] == pos)).values
        ineg = ((o[donor_col].astype(str) == d) & (o[group_col] == neg)).values
        if ip.sum() < min_cells or ineg.sum() < min_cells:
            continue
        sp_, sn_ = np.asarray(adata.X[ip].sum(0)).ravel(), np.asarray(adata.X[ineg].sum(0)).ravel()
        lp.append(np.log2(sp_ / sp_.sum() * 1e6 + 1)); ln.append(np.log2(sn_ / sn_.sum() * 1e6 + 1)); donors.append(d)
    lp, ln = np.array(lp), np.array(ln)
    diff = lp - ln
    res = pd.DataFrame({"gene": adata.var_names, "logFC": diff.mean(0),
                        "logFC_sd_across_donors": diff.std(0, ddof=1) if len(donors) > 1 else np.nan,
                        "n_donors": len(donors),
                        f"mean_log2cpm_{neg}": ln.mean(0), f"mean_log2cpm_{pos}": lp.mean(0)})
    if len(donors) >= 3:
        t, p = stats.ttest_rel(lp, ln, axis=0)
        res["pval"] = p
        ok = np.isfinite(p)
        padj = np.full(len(p), np.nan); padj[ok] = multipletests(p[ok], method="fdr_bh")[1]
        res["padj"] = padj
    else:
        res["pval"] = np.nan; res["padj"] = np.nan
    return res


def read_gtf_genes(gtf_path, gene_types=("protein_coding",)) -> pd.DataFrame:
    """Gene-level rows (chrom, start, end, strand, gene_name, gene_id) from a GENCODE GTF."""
    import gzip
    rows = []
    with gzip.open(gtf_path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t", 9)
            if p[2] != "gene":
                continue
            attr = dict(kv.strip().split(" ", 1) for kv in p[8].strip().strip(";").split(";") if kv.strip())
            if gene_types and attr.get("gene_type", "").strip('"') not in gene_types:
                continue
            rows.append((p[0], int(p[3]), int(p[4]), p[6], attr["gene_name"].strip('"'),
                         attr["gene_id"].strip('"').split(".")[0]))
    g = pd.DataFrame(rows, columns=["chrom", "start", "end", "strand", "gene_name", "ensembl_id"])
    return g.drop_duplicates("gene_name").reset_index(drop=True)


def peak_gene_overlap(peaks: pd.DataFrame, genes: pd.DataFrame, upstream=2000) -> sp.csr_matrix:
    """Binary (n_peaks x n_genes) matrix: peak overlaps gene body extended `upstream` bp 5' of the TSS."""
    gs = np.where(genes["strand"] == "+", genes["start"] - upstream, genes["start"]).astype(np.int64)
    ge = np.where(genes["strand"] == "+", genes["end"], genes["end"] + upstream).astype(np.int64)
    ri, ci = [], []
    pchrom = peaks["chrom"].values
    for chrom in pd.unique(pchrom):
        pidx = np.where(pchrom == chrom)[0]
        order = np.argsort(peaks["start"].values[pidx], kind="stable")
        pidx = pidx[order]
        ps, pe = peaks["start"].values[pidx], peaks["end"].values[pidx]
        pe_cummax = np.maximum.accumulate(pe)
        for j in np.where(genes["chrom"].values == chrom)[0]:
            lo = np.searchsorted(pe_cummax, gs[j], side="left")
            hi = np.searchsorted(ps, ge[j], side="right")
            if hi > lo:
                sel = np.arange(lo, hi)
                sel = sel[pe[sel] >= gs[j]]
                ri.extend(pidx[sel]); ci.extend([j] * len(sel))
    return sp.csr_matrix((np.ones(len(ri), dtype=np.int32), (ri, ci)), shape=(len(peaks), len(genes)))


def gene_activity(atac_counts: sp.csr_matrix, peaks: pd.DataFrame, genes: pd.DataFrame, upstream=2000):
    """cells x genes matrix = sum of peak counts over peaks overlapping gene body + `upstream` bp promoter."""
    M = peak_gene_overlap(peaks, genes, upstream)
    ga = sp.csr_matrix(atac_counts @ M).astype(np.int32)
    return ga, np.asarray(M.sum(0)).ravel()
