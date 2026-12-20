"""10x Genomics public Multiome 'PBMC from a healthy donor - granulocytes removed through cell sorting (10k)'
(Cell Ranger ARC 2.0.0) -> data/processed/multiome_rna.h5ad, multiome_atac.h5ad, multiome_pbmc.h5mu

Cell types: marker-based annotation of Leiden clusters (documented in data/README.md).
Gene activity: sum of ATAC peak counts over peaks overlapping gene body + 2 kb upstream of TSS (GENCODE v44 basic,
protein-coding genes). No TF-motif deviations (no chromVAR-style tool / motif scanner installed)."""
from pathlib import Path
import anndata as ad, numpy as np, pandas as pd, scanpy as sc, scipy.sparse as sp
from scsteer.data import prep

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data/raw/multiome_10x"
P = "pbmc_granulocyte_sorted_10k_"
a = sc.read_10x_h5(RAW / f"{P}filtered_feature_bc_matrix.h5", gex_only=False)
print("raw", a.shape)
isg = (a.var["feature_types"] == "Gene Expression").values
rna = a[:, isg].copy(); atac = a[:, ~isg].copy()
rna.var = pd.DataFrame({"ensembl_id": rna.var["gene_ids"].values}, index=rna.var_names.astype(str))
prep.make_symbols_unique(rna)
rna.X = prep.to_int_csr(rna.X)
rna = prep.qc_filter(rna, min_genes=200, max_pct_mito=20.0, min_cells=3)
# ATAC-side QC from 10x per-barcode metrics
pbm = pd.read_csv(RAW / f"{P}per_barcode_metrics.csv", index_col="barcode").loc[rna.obs_names]
rna.obs["atac_fragments"] = pbm["atac_fragments"].values
rna.obs["atac_peak_region_fragments"] = pbm["atac_peak_region_fragments"].values
keep = (rna.obs["atac_peak_region_fragments"] >= 1000).values
print(f"ATAC QC (>=1000 peak-region fragments): {rna.n_obs} -> {keep.sum()}")
rna = rna[keep].copy()

# --- clustering + marker-based annotation
t = rna.copy()
sc.pp.normalize_total(t, target_sum=1e4); sc.pp.log1p(t)
sc.pp.highly_variable_genes(t, n_top_genes=2000, flavor="seurat")
t.raw = t
th = t[:, t.var.highly_variable].copy()
sc.pp.scale(th, max_value=10); sc.tl.pca(th, n_comps=40, random_state=0)
sc.pp.neighbors(th, n_neighbors=15, random_state=0); sc.tl.leiden(th, resolution=1.5, random_state=0, flavor="igraph", n_iterations=2)
sc.tl.umap(th, random_state=0)
MARKERS = {
    "CD4 T naive": ["CD3D", "CD3E", "CD4", "CCR7", "SELL", "LEF1", "TCF7", "IL7R"],
    "CD4 T memory": ["CD3D", "CD3E", "CD4", "IL7R", "S100A4", "ANXA1", "LTB", "MAF", "ICOS"],
    "Treg": ["CD3D", "CD4", "FOXP3", "IL2RA", "CTLA4", "IKZF2", "TIGIT", "RTKN2"],
    "CD8 T naive": ["CD3D", "CD3E", "CD8A", "CD8B", "CCR7", "LEF1", "SELL"],
    "CD8 T effector/memory": ["CD3D", "CD3E", "CD8A", "CD8B", "CCL5", "GZMK", "GZMH", "NKG7"],
    "MAIT": ["CD3D", "SLC4A10", "KLRB1", "TRAV1-2", "RORC", "IL7R"],
    "NK": ["NKG7", "GNLY", "KLRD1", "KLRF1", "NCAM1", "PRF1", "FCGR3A", "TYROBP"],
    "B naive": ["MS4A1", "CD79A", "CD79B", "IGHD", "IGHM", "TCL1A", "FCER2"],
    "B memory": ["MS4A1", "CD79A", "CD79B", "CD27", "TNFRSF13B", "BANK1", "AIM2"],
    "Plasma": ["JCHAIN", "MZB1", "XBP1", "TNFRSF17", "IGHA1", "IGHG1"],
    "CD14 Mono": ["CD14", "LYZ", "S100A8", "S100A9", "VCAN", "FCN1", "CSF3R"],
    "CD16 Mono": ["FCGR3A", "MS4A7", "CDKN1C", "LST1", "TCF7L2", "FCN1", "HES4"],
    "cDC": ["FCER1A", "CLEC10A", "CD1C", "HLA-DQA1", "FLT3", "CLEC9A"],
    "pDC": ["LILRA4", "CLEC4C", "IL3RA", "IRF7", "TCF4", "JCHAIN"],
    "Platelet/HSPC": ["PPBP", "PF4", "CD34", "GATA2", "SPINK2", "GP9"],
}
L = pd.DataFrame(t.X.toarray() if t.n_vars < 5000 else None) if False else None
genes = sorted({g for v in MARKERS.values() for g in v if g in t.var_names})
E_ = pd.DataFrame(t[:, genes].X.toarray(), columns=genes, index=t.obs_names)
cl = th.obs["leiden"].astype(str)
cm = E_.groupby(cl.values).mean()
z = (cm - cm.mean(0)) / (cm.std(0) + 1e-9)          # z-score of cluster means across clusters
score = pd.DataFrame({k: z[[g for g in v if g in z.columns]].mean(1) for k, v in MARKERS.items()})
lab = score.idxmax(1)
print("cluster -> label (n cells, top score, runner-up):")
for c in sorted(lab.index, key=int):
    s = score.loc[c].sort_values(ascending=False)
    print(f"  {c:>3s} n={int((cl == c).sum()):5d}  {s.index[0]} ({s.iloc[0]:.2f}) | {s.index[1]} ({s.iloc[1]:.2f})")
rna.obs["leiden"] = cl.values
rna.obs["cell_type"] = cl.map(lab).values
coarse = {"CD4 T naive": "CD4 T", "CD4 T memory": "CD4 T", "Treg": "CD4 T", "CD8 T naive": "CD8 T",
          "CD8 T effector/memory": "CD8 T", "MAIT": "other T", "NK": "NK", "B naive": "B", "B memory": "B", "Plasma": "B",
          "CD14 Mono": "Monocyte", "CD16 Mono": "Monocyte", "cDC": "DC", "pDC": "DC", "Platelet/HSPC": "other"}
rna.obs["cell_type_coarse"] = rna.obs["cell_type"].map(coarse).values
rna.obs["condition"] = "control"; rna.obs["condition_detail"] = "unstimulated ex vivo PBMC"
rna.obs["donor"] = "10x_pbmc_donor1"; rna.obs["split"] = pd.Categorical(["train"] * rna.n_obs, categories=["train", "val", "test"])
rna.obsm["X_pca"] = th.obsm["X_pca"]; rna.obsm["X_umap"] = th.obsm["X_umap"]
rna.uns["source"] = "10x Genomics pbmc_granulocyte_sorted_10k (Cell Ranger ARC 2.0.0), https://www.10xgenomics.com/datasets/pbmc-from-a-healthy-donor-granulocytes-removed-through-cell-sorting-10-k-1-standard-2-0-0"
rna.uns["cell_type_method"] = "Leiden(res=1.5) on 2000 HVG / 40 PCs; cluster label = argmax of mean z-scored marker expression (see scripts/data/prep_multiome_pbmc.py)"
rna = prep.finalize(rna)
print(pd.crosstab(rna.obs.cell_type, rna.obs.cell_type_coarse))

# --- ATAC
atac = atac[rna.obs_names].copy()
iv = atac.var_names.to_series().str.extract(r"^(.+):(\d+)-(\d+)$")
peaks = pd.DataFrame({"chrom": iv[0].values, "start": iv[1].astype(int).values, "end": iv[2].astype(int).values}, index=atac.var_names)
ann = pd.read_csv(RAW / f"{P}atac_peak_annotation.tsv", sep="\t")
ann["peak"] = ann["chrom"] + ":" + ann["start"].astype(str) + "-" + ann["end"].astype(str)
g = ann.groupby("peak").agg(nearest_genes=("gene", lambda x: ";".join(map(str, x))), peak_types=("peak_type", lambda x: ";".join(map(str, x))))
peaks = peaks.join(g)
atac.var = peaks
atac.X = prep.to_int_csr(atac.X)
std = peaks["chrom"].str.match(r"^chr[0-9XY]+$").values
atac = atac[:, std].copy()
atac.obs = rna.obs[["cell_type", "cell_type_coarse", "condition", "donor", "split", "atac_fragments", "atac_peak_region_fragments"]].copy()
atac.obs["n_peak_counts"] = np.asarray(atac.X.sum(1)).ravel(); atac.obs["n_peaks"] = np.asarray((atac.X > 0).sum(1)).ravel()
genes_df = prep.read_gtf_genes(ROOT / "data/raw/gencode/gencode.v44.basic.annotation.gtf.gz")
ga, npk = prep.gene_activity(atac.X, atac.var[["chrom", "start", "end"]], genes_df, upstream=2000)
keepg = npk > 0
gact = ad.AnnData(X=ga[:, keepg], obs=atac.obs.copy(), var=genes_df.loc[keepg].set_index("gene_name").assign(n_peaks=npk[keepg]))
gact.var.index.name = None
print("atac", atac.shape, "gene activity", gact.shape)
atac.obsm["gene_activity"] = gact.X.copy()
atac.uns["gene_activity_genes"] = gact.var_names.tolist()
atac.uns["gene_activity_method"] = "sum of peak counts for peaks overlapping gene body + 2kb upstream of TSS; GENCODE v44 basic protein-coding genes"
atac.uns["tf_motif_activity"] = "NOT COMPUTED: no chromVAR/motif-scanning tool (pychromvar, snapatac2, pyjaspar, MOODS) or genome FASTA available in the environment"
P_ = ROOT / "data/processed"
rna.write_h5ad(P_ / "multiome_rna.h5ad", compression="gzip")
atac.write_h5ad(P_ / "multiome_atac.h5ad", compression="gzip")
gact.write_h5ad(P_ / "multiome_gene_activity.h5ad", compression="gzip")
import mudata as md
m = md.MuData({"rna": rna, "atac": atac, "gene_activity": gact})
m.write(P_ / "multiome_pbmc.h5mu", compression="gzip")

# --- verify
prep.verify(P_ / "multiome_rna.h5ad")
r = ad.read_h5ad(P_ / "multiome_rna.h5ad"); at = ad.read_h5ad(P_ / "multiome_atac.h5ad"); gg = ad.read_h5ad(P_ / "multiome_gene_activity.h5ad")
print(at); print(gg)
print("same cell order:", (r.obs_names == at.obs_names).all(), (r.obs_names == gg.obs_names).all(), "atac int:", prep.is_integer_counts(at.X))
print(r.obs.cell_type.value_counts())
# sanity: lineage gene activity (per 10k) by coarse type
tot = np.asarray(gg.X.sum(1)).ravel()
chk = [x for x in ["CD3E", "CD4", "CD8A", "MS4A1", "CD79A", "LYZ", "CD14", "NKG7", "GNLY", "SPI1"] if x in gg.var_names]
d = pd.DataFrame(gg[:, chk].X.toarray() / tot[:, None] * 1e4, columns=chk); d["ct"] = r.obs.cell_type_coarse.values
print("gene activity per 10k by coarse cell type:\n", d.groupby("ct").mean().round(2))
d = pd.DataFrame(sc.get.obs_df(t[r.obs_names], chk)); d["ct"] = r.obs.cell_type_coarse.values
print("RNA log1p-CP10k by coarse cell type:\n", d.groupby("ct").mean().round(2))
