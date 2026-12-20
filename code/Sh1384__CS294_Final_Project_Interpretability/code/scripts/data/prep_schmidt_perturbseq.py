"""Schmidt et al. 2022 Science CRISPRa Perturb-seq (GEO GSE190604; cellranger aggr of 8 10x lanes, 2 pooled donors).
Outputs:
  data/processed/independent/schmidt2022_perturbseq_{restim,nostim}_lfc.parquet  (target gene x measured gene logFC vs NO-TARGET)
  data/processed/independent/schmidt2022_perturbseq_cellcounts.csv
  data/processed/tcell_activation_schmidt_ntc.h5ad  (NO-TARGET control cells, resting vs restimulated, project schema)

Lane -> condition: GEO lists the libraries as nostim-well1..4 then stim-well1..4 and barcodes carry cellranger-aggr
suffixes -1..-8. The mapping (1-4 = no stim, 5-8 = restim) is ASSUMED from that order and CHECKED here with lane-level
expression of stimulation genes (the script aborts if lanes do not split 4/4 in that order).
Donor identity is not deposited (2 donors pooled per lane) -> `donor` = 10x lane ("well"), not a person."""
from pathlib import Path
import gzip
import anndata as ad, numpy as np, pandas as pd, scipy.io, scipy.sparse as sp
from scsteer.data import prep

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data/raw/schmidt_2022"
OUT = ROOT / "data/processed"; IND = OUT / "independent"
feats = pd.read_csv(RAW / "GSE190604_features.tsv.gz", sep="\t", header=None, names=["id", "name", "type"])
bcs = pd.read_csv(RAW / "GSE190604_barcodes.tsv.gz", header=None)[0].astype(str).values
with gzip.open(RAW / "GSE190604_matrix.mtx.gz", "rb") as f:
    M = scipy.io.mmread(f).tocsr()
assert M.shape == (len(feats), len(bcs))
isg = (feats["type"] == "Gene Expression").values
X = prep.to_int_csr(M[isg].T.tocsr()); del M
var = pd.DataFrame({"ensembl_id": feats.loc[isg, "id"].values}, index=feats.loc[isg, "name"].astype(str).values)
obs = pd.DataFrame(index=bcs)
obs["lane"] = pd.Series(bcs).str.split("-").str[1].astype(int).values
gc = pd.read_csv(RAW / "GSE190604_cellranger-guidecalls-aggregated-unfiltered.txt.gz", sep="\t").set_index("cell_barcode")
obs["n_guides"] = gc["num_features"].reindex(bcs).fillna(0).astype(int).values
obs["guide"] = gc["feature_call"].reindex(bcs).fillna("none").values
obs["guide_umis"] = gc["num_umis"].reindex(bcs).fillna("0").astype(str).values
obs["target"] = np.where(obs["n_guides"] == 1, obs["guide"].str.rsplit("-", n=1).str[0], np.where(obs["n_guides"] == 0, "none", "multiple"))
a = ad.AnnData(X=X, obs=obs, var=var)
prep.make_symbols_unique(a)
print("raw", a.shape)
a = prep.qc_filter(a, min_genes=200, max_pct_mito=20.0, min_cells=3)

# ---- lane -> condition check
tot = np.asarray(a.X.sum(1)).ravel()
chk = ["IL2", "IFNG", "TNF", "CD69", "NR4A1", "EGR1", "IL2RA", "TNFRSF9"]
E_ = pd.DataFrame(a[:, chk].X.toarray() / tot[:, None] * 1e4, columns=chk); E_["lane"] = a.obs["lane"].values
lm = E_.groupby("lane").mean()
print("lane-level mean CP10k of stimulation genes:\n", lm.round(3).to_string())
score = np.log2(lm[["IL2", "IFNG", "TNF", "NR4A1", "EGR1", "TNFRSF9"]] + 0.01).mean(1)
hi = set(score.sort_values().index[-4:])
print("lane stimulation score:", score.round(2).to_dict(), "-> 4 highest lanes:", sorted(hi), "gap:", round(float(score.loc[sorted(hi)].min() - score.drop(sorted(hi)).max()), 2))
assert hi == {5, 6, 7, 8}, "lane order does not match GEO sample order assumption"
a.obs["condition"] = np.where(a.obs["lane"] >= 5, "activated", "resting")
a.obs["condition_detail"] = np.where(a.obs["lane"] >= 5, "restimulated (stim wells)", "no restimulation (nostim wells)")
a.obs["well"] = np.where(a.obs["lane"] >= 5, "stim-well" + (a.obs["lane"] - 4).astype(str), "nostim-well" + a.obs["lane"].astype(str))
a.obs["donor"] = a.obs["well"]            # NOT a person: 10x lane; 2 donors pooled per lane, identity not deposited
a.obs["cell_type"] = "primary T (CRISPRa dCas9-VP64, expanded)"
a.obs["split"] = pd.Categorical(["test"] * a.n_obs, categories=["train", "val", "test"])
print(pd.crosstab(a.obs["n_guides"].clip(upper=3), a.obs["condition"]))

# ---- per-perturbation pseudobulk logFC vs NO-TARGET (single-guide cells), per well then averaged over the 4 wells
single = a[a.obs["n_guides"] == 1]
cnt = pd.crosstab(single.obs["target"], single.obs["condition"]); cnt.to_csv(IND / "schmidt2022_perturbseq_cellcounts.csv")
print("targets:", cnt.shape[0], "cells/target median:", cnt.median().to_dict(), "NO-TARGET:", cnt.loc["NO-TARGET"].to_dict())
for cond, tag in [("activated", "restim"), ("resting", "nostim")]:
    s = single[single.obs["condition"] == cond]
    wells = sorted(s.obs["well"].unique()); targets = sorted(t for t in s.obs["target"].unique() if t != "NO-TARGET")
    per_well = []
    for w in wells:
        sw = s[s.obs["well"] == w]
        codes = pd.Categorical(sw.obs["target"], categories=targets + ["NO-TARGET"]).codes
        G = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(targets) + 1, len(codes)))
        pb = np.asarray((G @ sw.X).todense()); n = np.bincount(codes, minlength=len(targets) + 1)
        l = np.log2(pb / np.maximum(pb.sum(1, keepdims=True), 1) * 1e6 + 1)
        d = l[:-1] - l[-1]
        d[n[:-1] < 10] = np.nan            # need >= 10 cells of that target in the well
        per_well.append(d)
    per_well = np.array(per_well)
    lfc = pd.DataFrame(np.nanmean(per_well, axis=0), index=targets, columns=s.var_names)
    lfc.index.name = "target"
    lfc.to_parquet(IND / f"schmidt2022_perturbseq_{tag}_lfc.parquet")
    nw = (~np.isnan(per_well[:, :, 0])).sum(0)
    print(f"{tag}: lfc matrix {lfc.shape}; wells used per target min/median {nw.min()}/{np.median(nw)}; targets with <4 wells: {[t for t, k in zip(targets, nw) if k < 4]}")
    on = pd.Series({t: lfc.loc[t, t] for t in targets if t in lfc.columns})
    print(f"{tag}: on-target CRISPRa logFC (target gene's own mRNA vs NTC): median {on.median():.2f}, >0 in {int((on > 0).sum())}/{len(on)}; "
          f"top {on.sort_values(ascending=False).head(5).round(2).to_dict()}")
    for t in ["VAV1", "CD28", "LCP2", "ZAP70", "MAP4K1", "IL2", "IFNG"]:
        if t in lfc.index:
            print(f"   {tag} target {t}: " + " ".join(f"{g}={lfc.loc[t, g]:+.2f}" for g in ["IL2", "IFNG", "TNF", "IL2RA", "CD69", t] if g in lfc.columns))

# ---- NTC h5ad
ntc = a[(a.obs["n_guides"] == 1) & (a.obs["target"] == "NO-TARGET")].copy()
gk = np.asarray((ntc.X > 0).sum(0)).ravel() >= 3
ntc = ntc[:, gk].copy(); prep.add_qc(ntc)
ntc.uns["source"] = "Schmidt et al. 2022 Science doi:10.1126/science.abj4008, GEO GSE190604 CRISPRa Perturb-seq; NO-TARGET single-guide cells only"
ntc.uns["caveats"] = "donor = 10x lane (well), 2 human donors pooled per lane and not separable; lane->condition mapping assumed from GEO sample order and verified by lane-level stimulation-gene expression; cells are CRISPRa-engineered, expanded T cells (CD4+CD8 mix), not ex vivo resting cells"
ntc = prep.finalize(ntc)
ntc.write_h5ad(OUT / "tcell_activation_schmidt_ntc.h5ad", compression="gzip")
prep.verify(OUT / "tcell_activation_schmidt_ntc.h5ad")
r = prep.pseudobulk_logfc(ntc, donor_col="lane", min_cells=20) if False else None
# NTC restim-vs-nostim signature: wells are unpaired -> Welch t-test across the 4+4 lane pseudobulks
from scipy import stats
from statsmodels.stats.multitest import multipletests
L = {}
for w in sorted(ntc.obs["well"].unique()):
    v = np.asarray(ntc[ntc.obs["well"] == w].X.sum(0)).ravel(); L[w] = np.log2(v / v.sum() * 1e6 + 1)
la = np.array([L[w] for w in L if w.startswith("stim")]); lr = np.array([L[w] for w in L if w.startswith("nostim")])
t, p = stats.ttest_ind(la, lr, axis=0, equal_var=False); ok = np.isfinite(p); padj = np.full(len(p), np.nan); padj[ok] = multipletests(p[ok], method="fdr_bh")[1]
sig = pd.DataFrame({"gene": ntc.var_names, "ensembl_id": ntc.var["ensembl_id"].values, "logFC": la.mean(0) - lr.mean(0), "n_lanes_per_group": 4,
                    "mean_log2cpm_resting": lr.mean(0), "mean_log2cpm_activated": la.mean(0), "pval": p, "padj": padj,
                    "source": "Schmidt2022_GSE190604_NTC_cells_restim_vs_nostim_lane_pseudobulk_Welch_4v4_lanes(not donors)"})
sig.to_csv(IND / "schmidt2022_ntc_restim_vs_nostim.csv", index=False)
print("NTC signature", sig.shape, sig.set_index("gene").loc[[g for g in prep.ACTIVATION_SANITY_GENES + ["IFNG", "TNF"] if g in set(sig.gene)], ["logFC", "padj"]].round(3).to_dict())
