"""Soskic et al. 2022 Nat Genet (doi:10.1038/s41588-022-01066-3): CD4+ T-cell activation time course
(unstimulated 16h; anti-CD3/CD28 16h, 40h, 5d), sorted naive & memory CD4, 106 donors, 713,403 QC'd cells.
Source: Trynka-lab portal https://trynkalab.sanger.ac.uk/ ("raw data": phase2_data_qced_cells_cellCycleScored.mtx.gz +
cell/gene metadata from https://trynkalab.cog.sanger.ac.uk/3obj/).
Outputs: data/processed/tcell_activation_soskic.h5ad (80k-cell stratified subsample) and
data/processed/independent/soskic2022_{16h,40h,5d}_vs_rest[_naive|_memory].csv (pseudobulk over ALL cells)."""
from pathlib import Path
import anndata as ad, numpy as np, pandas as pd, scipy.io, scipy.sparse as sp
from scipy import stats
from statsmodels.stats.multitest import multipletests
from scsteer.data import prep

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data/raw/soskic_2022"
P = "phase2_data_qced_cells_cellCycleScored"
OUT = ROOT / "data/processed"; IND = OUT / "independent"
m = pd.read_csv(RAW / f"{P}_cellMetadata.csv.gz", low_memory=False).set_index("index")
g = pd.read_csv(RAW / f"{P}_geneMetadata.csv.gz")
X = scipy.io.mmread(str(RAW / f"{P}.mtx.gz"))
print("read", X.shape, X.nnz, X.dtype, flush=True)
assert X.shape == (len(m), len(g))
X = X.tocsr()
all_int = bool(np.array_equal(X.data, np.rint(X.data))) and X.data.min() >= 0
assert all_int, "matrix is not integer counts"
X.data = np.rint(X.data).astype(np.int32)
print("csr int32 done; all integer:", all_int, "max", X.data.max(), flush=True)

state = m["Cell_state"].astype(str).values; tp = m["Time_point"].astype(str).values
ct = m["Cell_type"].map({"CD4_Naive": "naive CD4", "CD4_Memory": "memory CD4"}).values
detail = np.where(state == "uns", "resting (unstimulated, " + tp + ")", tp + " anti-CD3/CD28")
donor = m["Donor"].astype(str).values
symbols = pd.Index(g["index"].astype(str)); ens = g["gene_ids"].astype(str).values

# ---------------- pseudobulk over ALL cells: donor x condition_detail x cell_type ----------------
key = pd.Series(donor + "|" + detail + "|" + ct)
codes, uniq = pd.factorize(key)
G = sp.csr_matrix((np.ones(len(codes), dtype=np.int64), (codes, np.arange(len(codes)))), shape=(len(uniq), len(codes)))
PB = np.asarray((G @ X).todense())                     # groups x genes raw count sums
pbm = pd.DataFrame([u.split("|") for u in uniq], columns=["donor", "detail", "cell_type"])
pbm["n_cells"] = np.bincount(codes)
pd.DataFrame(PB, index=uniq, columns=symbols).to_parquet(RAW / "pseudobulk_donor_condition_celltype_counts.parquet")
print("pseudobulk groups", PB.shape, flush=True)
REST = "resting (unstimulated, 16h)"


def signature(tpx, ctx, min_cells=20):
    sel = pbm if ctx == "all" else pbm[pbm.cell_type == ctx]
    def agg(detail_):
        s = sel[(sel.detail == detail_)]
        s = s.groupby("donor").agg(n=("n_cells", "sum"), idx=("n_cells", lambda x: list(x.index)))
        return s[s.n >= min_cells]
    a, r = agg(f"{tpx} anti-CD3/CD28"), agg(REST)
    donors = sorted(set(a.index) & set(r.index))
    la = np.array([np.log2(PB[a.loc[d, "idx"]].sum(0) / PB[a.loc[d, "idx"]].sum() * 1e6 + 1) for d in donors])
    lr = np.array([np.log2(PB[r.loc[d, "idx"]].sum(0) / PB[r.loc[d, "idx"]].sum() * 1e6 + 1) for d in donors])
    diff = la - lr
    t, p = stats.ttest_rel(la, lr, axis=0)
    ok = np.isfinite(p); padj = np.full(len(p), np.nan); padj[ok] = multipletests(p[ok], method="fdr_bh")[1]
    name = f"soskic2022_{tpx}_vs_rest" + ("" if ctx == "all" else "_" + ctx.split()[0])
    df = pd.DataFrame({"gene": symbols, "ensembl_id": ens, "logFC": diff.mean(0), "logFC_sd_across_donors": diff.std(0, ddof=1),
                       "n_donors": len(donors), "mean_log2cpm_resting": lr.mean(0), "mean_log2cpm_activated": la.mean(0),
                       "pval": p, "padj": padj,
                       "source": f"Soskic2022_NatGenet_pseudobulk_stim{tpx}_vs_unstim16h_{ctx.replace(' ', '_')}_paired_ttest_{len(donors)}donors"})
    df.to_csv(IND / f"{name}.csv", index=False)
    s = df.set_index("gene")
    print(f"{name}: donors={len(donors)} n_padj<0.05={int((df.padj < 0.05).sum())} "
          + " ".join(f"{x}={s.loc[x, 'logFC']:.2f}(padj {s.loc[x, 'padj']:.1e})" for x in prep.ACTIVATION_SANITY_GENES if x in s.index), flush=True)


for tpx in ["16h", "40h", "5d"]:
    for ctx in ["all", "naive CD4", "memory CD4"]:
        signature(tpx, ctx)

# ---------------- stratified subsample: 10k per condition_detail x cell_type, round-robin over donors ----------------
rng = np.random.default_rng(0)
df = pd.DataFrame({"i": np.arange(len(m)), "donor": donor, "grp": pd.Series(detail) + "|" + pd.Series(ct)})
df = df.iloc[rng.permutation(len(df))]
df["rank_in_donor"] = df.groupby(["grp", "donor"]).cumcount()
df["tie"] = rng.random(len(df))
df = df.sort_values(["grp", "rank_in_donor", "tie"])
pick = np.sort(df.groupby("grp").head(10000)["i"].values)
print("subsample", len(pick), flush=True)
obs = pd.DataFrame(index=m.index[pick].astype(str))
obs["condition"] = np.where(state[pick] == "uns", "resting", "activated")
obs["condition_detail"] = detail[pick]; obs["timepoint"] = tp[pick]
obs["cell_type"] = ct[pick]; obs["donor"] = donor[pick]; obs["split"] = "test"
mm = m.iloc[pick]
obs["sex"] = mm["Sex"].astype(str).values; obs["age"] = mm["Age"].values
obs["cell_culture_batch"] = mm["Cell_culture_batch"].astype(str).values; obs["sample_id"] = mm["Sample_id"].astype(str).values
obs["author_phase"] = mm["Phase"].astype(str).values
a = ad.AnnData(X=X[pick], obs=obs, var=pd.DataFrame({"ensembl_id": ens, "biotype": g["biotype"].astype(str).values}, index=symbols))
prep.make_symbols_unique(a)
a = prep.qc_filter(a, min_genes=200, max_pct_mito=20.0, min_cells=3)
a.obs["split"] = pd.Categorical(a.obs["split"], categories=["train", "val", "test"])
a.uns["source"] = "Soskic et al. 2022 Nat Genet doi:10.1038/s41588-022-01066-3; https://trynkalab.sanger.ac.uk/ raw-data matrix; 80k stratified subsample of 713,403 cells"
a = prep.finalize(a)
a.write_h5ad(OUT / "tcell_activation_soskic.h5ad", compression="gzip")
prep.verify(OUT / "tcell_activation_soskic.h5ad")
b = ad.read_h5ad(OUT / "tcell_activation_soskic.h5ad")
print(pd.crosstab(b.obs.condition_detail, b.obs.cell_type))
print("donors per condition_detail x cell_type:\n", b.obs.groupby(["condition_detail", "cell_type"], observed=True).donor.nunique())
print("cells per donor: ", b.obs.donor.value_counts().describe()[["count", "min", "50%", "max"]].to_dict())
full = pd.crosstab([pd.Series(detail, name="condition_detail")], pd.Series(ct, name="cell_type"), margins=True); print("FULL dataset:\n", full)
