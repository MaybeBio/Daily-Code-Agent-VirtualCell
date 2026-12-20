"""Katko et al. 2026 Cell Reports (preprint doi:10.1101/2025.04.06.646912), GEO GSE282266:
10x Multiome (snRNA + snATAC) TCR-activation time course (0 / 2.5 / 5 / 15 h anti-CD3/CD28) of human CD4+ T cells
(naive + memory, partially CD27-depleted), 4 donors ("sets") -> data/processed/multiome_tcell_rna.h5ad,
multiome_tcell_atac.h5ad, independent/katko2026_*.csv

IMPORTANT caveats (also in data/README.md):
 * the authors' per-cell metadata (QC'd cell list, WGS donor demultiplexing, cell-type labels, doublets) only exists in a
   20 GB Seurat RDS (GSE282266_integrated_data.rds.gz) that cannot be read here (no R). Everything below is rebuilt
   from the per-sample Cell Ranger ARC matrices with our own QC.
 * every sample contains a spike-in of RESTING cells from a 5th donor (D0). They cannot be demultiplexed without
   genotypes; in activated samples they carry the sample label "activated". We add an INFERRED flag
   `putative_resting_spikein` (cells of activated samples lying in Leiden clusters dominated by 0 h cells).
 * naive / memory labels are INFERRED from marker scores (not sorted populations).
"""
from pathlib import Path
import gzip
import anndata as ad, numpy as np, pandas as pd, scanpy as sc, scipy.io, scipy.sparse as sp
from scsteer.data import prep

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data/raw/katko_2026"
OUT = ROOT / "data/processed"
TP = {"rest": "0h", "act_2.5": "2.5h", "act_5": "5h", "act_15": "15h"}

# Union peak set: merge overlapping per-sample Cell Ranger ARC peaks across the 16 samples (each sample was peak-called
# separately). NB GSE282266_pooled_peaks.bed.gz was tried first but only ~15% of sample ATAC peaks overlap it (it appears
# to belong to the KLF6 ChIP-seq part of the series), so it is NOT used.
_pk = []
for t in TP:
    for s in (1, 2, 3, 4):
        f = pd.read_csv(RAW / f"GSE282266_{t}_set_{s}_features.tsv.gz", sep="\t", header=None, names=["id", "name", "type", "chrom", "start", "end"])
        f = f[(f["type"] == "Peaks") & f["chrom"].astype(str).str.match(r"^chr[0-9XY]+$")][["chrom", "start", "end"]]
        f["sample"] = f"{t}_{s}"; _pk.append(f)
_pk = pd.concat(_pk, ignore_index=True); _pk["start"] = _pk["start"].astype(int); _pk["end"] = _pk["end"].astype(int)
_pk = _pk.sort_values(["chrom", "start", "end"]).reset_index(drop=True)
_new = (_pk["chrom"] != _pk["chrom"].shift()) | (_pk["start"] > _pk.groupby("chrom")["end"].cummax().shift().fillna(-1))
_pk["grp"] = _new.cumsum()
pooled = _pk.groupby("grp").agg(chrom=("chrom", "first"), start=("start", "min"), end=("end", "max"), n_samples_called=("sample", "nunique")).reset_index(drop=True)
print("union peaks (all):", len(pooled), "width quantiles", (pooled.end - pooled.start).quantile([.05, .5, .95, 1]).tolist())
pooled = pooled[pooled["n_samples_called"] >= 2].reset_index(drop=True)
pooled.index = pooled["chrom"] + ":" + pooled["start"].astype(str) + "-" + pooled["end"].astype(str)
print("union peaks called in >=2 samples:", pooled.shape)
del _pk


def map_to_pooled(sp_peaks: pd.DataFrame) -> np.ndarray:
    """index of the pooled peak with the largest overlap for each sample peak (-1 if none)."""
    out = np.full(len(sp_peaks), -1, dtype=np.int64)
    for chrom in sp_peaks["chrom"].unique():
        qi = np.where(sp_peaks["chrom"].values == chrom)[0]
        ri = np.where(pooled["chrom"].values == chrom)[0]
        if len(ri) == 0:
            continue
        rs, re = pooled["start"].values[ri], pooled["end"].values[ri]
        o = np.argsort(rs); ri, rs, re = ri[o], rs[o], re[o]
        qs, qe = sp_peaks["start"].values[qi], sp_peaks["end"].values[qi]
        best = np.full(len(qi), -1); bov = np.zeros(len(qi))
        j0 = np.searchsorted(rs, qs, side="right") - 1
        for off in (0, 1, 2):          # candidate pooled peaks around the insertion point
            j = np.clip(j0 + off, 0, len(ri) - 1)
            ov = np.minimum(qe, re[j]) - np.maximum(qs, rs[j])
            upd = ov > bov
            best[upd] = ri[j[upd]]; bov[upd] = ov[upd]
        out[qi] = best
    return out


rnas, atacs = [], []
gene_names = None
for t, tp in TP.items():
    for s in (1, 2, 3, 4):
        pre = RAW / f"GSE282266_{t}_set_{s}_"
        feats = pd.read_csv(f"{pre}features.tsv.gz", sep="\t", header=None, names=["id", "name", "type", "chrom", "start", "end"])
        bcs = pd.read_csv(f"{pre}barcodes.tsv.gz", header=None)[0].astype(str).values
        with gzip.open(f"{pre}matrix.mtx.gz", "rb") as f:
            M = scipy.io.mmread(f).tocsr()                 # features x barcodes
        assert M.shape == (len(feats), len(bcs)), (M.shape, len(feats), len(bcs))
        isg = (feats["type"] == "Gene Expression").values
        R = M[isg].T.tocsr(); A = M[~isg].T.tocsr()
        gn = feats.loc[isg, "name"].astype(str).values
        if gene_names is None:
            gene_names = gn
        assert (gn == gene_names).all()
        pk = feats.loc[~isg, ["chrom", "start", "end"]].reset_index(drop=True)
        pk["start"] = pk["start"].astype(int); pk["end"] = pk["end"].astype(int)
        idx = map_to_pooled(pk)
        ok = idx >= 0
        proj = sp.csr_matrix((np.ones(ok.sum(), dtype=np.int32), (np.where(ok)[0], idx[ok])), shape=(len(pk), len(pooled)))
        Ap = (A @ proj).tocsr()
        obs = pd.DataFrame(index=[f"{tp}_D{s}_{b}" for b in bcs])
        obs["sample"] = f"{tp}_D{s}"; obs["timepoint"] = tp; obs["donor"] = f"D{s}"
        obs["atac_counts_sample_peaks"] = np.asarray(A.sum(1)).ravel()
        obs["atac_counts_union_peaks"] = np.asarray(Ap.sum(1)).ravel()
        print(f"{tp} D{s}: barcodes={len(bcs)} genes={isg.sum()} sample_peaks={len(pk)} mapped_to_pooled={ok.mean():.3f} "
              f"ATAC counts retained={Ap.sum() / max(A.sum(), 1):.3f}", flush=True)
        rnas.append(ad.AnnData(X=prep.to_int_csr(R), obs=obs, var=pd.DataFrame(index=gene_names)))
        atacs.append(prep.to_int_csr(Ap))
        del M, R, A

rna = ad.concat(rnas, axis=0, join="inner"); del rnas
A = sp.vstack(atacs).tocsr(); del atacs
prep.make_symbols_unique(rna)
print("concatenated", rna.shape, A.shape)

# ---------------- QC (thresholds follow the GEO processing notes where they can be applied) ----------------
prep.add_qc(rna)
o = rna.obs
keep = ((o["n_genes"] > 400) & (o["n_counts"] > 750) & (o["pct_mito"] < 20) & (o["atac_counts_union_peaks"] >= 1000)).values
print(f"QC (genes>400, UMI>750, mito<20%, ATAC union-peak counts>=1000): {rna.n_obs} -> {keep.sum()}")
print(pd.crosstab(o["sample"], keep))
rna = rna[keep].copy(); A = A[keep]
gk = np.asarray((rna.X > 0).sum(0)).ravel() >= 3
rna = rna[:, gk].copy(); prep.add_qc(rna)

# ---------------- embedding, non-T removal, inferred naive/memory, inferred spike-in flag ----------------
t = rna.copy()
sc.pp.normalize_total(t, target_sum=1e4); sc.pp.log1p(t)
sc.pp.highly_variable_genes(t, n_top_genes=2000, flavor="seurat", batch_key="timepoint")
th = t[:, t.var.highly_variable].copy()
sc.pp.scale(th, max_value=10); sc.tl.pca(th, n_comps=30, random_state=0)
sc.pp.neighbors(th, n_neighbors=15, random_state=0)
sc.tl.leiden(th, resolution=2.0, random_state=0, flavor="igraph", n_iterations=2)
sc.tl.umap(th, random_state=0)
cl = th.obs["leiden"].astype(str).values


def score(genes, name):
    g = [x for x in genes if x in t.var_names]
    sc.tl.score_genes(t, g, score_name=name, random_state=0)
    return g

T_GENES = ["CD3E", "CD3D", "CD3G", "CD2", "CD247", "BCL11B", "CD4", "IL7R", "CD5", "CD6", "TRAC"]
NONT = {"B": ["MS4A1", "CD79A", "BANK1", "PAX5", "IGHM"], "Myeloid": ["LYZ", "CD14", "CSF1R", "SPI1", "FCN1", "CD86"],
        "NK/CD8": ["CD8A", "CD8B", "NKG7", "GNLY", "KLRD1", "KLRF1", "NCAM1"]}
NAIVE = ["CCR7", "SELL", "LEF1", "TCF7", "BACH2", "SATB1", "FOXP1", "NELL2", "PLCL1", "PDE3B", "TXK", "APBA2", "IGF1R", "AIF1"]
MEMORY = ["S100A4", "ANXA1", "KLRB1", "MAF", "PRDM1", "ITGB1", "CCR6", "RORA", "TNFRSF4", "IL2RB", "CCL5", "GZMK", "KLF6",
          "PTGER2", "LGALS1", "CD58", "AHNAK", "DUSP4", "TIGIT", "CTLA4", "IKZF2", "FOXP3", "HOPX", "PDCD1"]
ACT = ["NR4A1", "NR4A2", "NR4A3", "EGR1", "EGR2", "EGR3", "CD69", "IL2RA", "TNFRSF9", "TNFRSF4", "MYC", "IRF4", "NFKBID",
       "REL", "NFKB1", "TNF", "IFNG", "IL2", "TAGAP", "CRTAM", "CD40LG", "BATF", "NFATC1", "RGS16", "ZBED2", "TNFRSF18"]
print("T genes used", score(T_GENES, "T_score"))
for k, v in NONT.items():
    score(v, f"{k}_score")
print("naive genes used", score(NAIVE, "naive_score")); print("memory genes used", score(MEMORY, "memory_score"))
print("activation genes used", score(ACT, "act_score"))
S = t.obs[["T_score", "B_score", "Myeloid_score", "NK/CD8_score", "naive_score", "memory_score", "act_score"]].copy()
S["cl"] = cl; S["timepoint"] = t.obs["timepoint"].values
cm = S.groupby("cl").mean(numeric_only=True); cm["n"] = S.groupby("cl").size()
cm["frac_0h"] = (S["timepoint"] == "0h").groupby(S["cl"]).mean()
nonT = cm[["B_score", "Myeloid_score", "NK/CD8_score"]].max(1)
_ts = cm["T_score"]; _mad = (_ts - _ts.median()).abs().median()
cm["is_nonT"] = (nonT > 0.5) | (_ts < _ts.median() - 5 * 1.4826 * _mad)
print(cm.round(2).to_string())
nonT_cells = pd.Series(cl).map(cm["is_nonT"]).values
print("non-T / contaminant cluster cells removed:", int(nonT_cells.sum()))

# naive vs memory: cluster-level (naive_score - memory_score), z-scored within timepoint to absorb activation shifts
S["nm"] = S["naive_score"] - S["memory_score"]
S["nm_z"] = S.groupby("timepoint")["nm"].transform(lambda x: (x - x.median()) / (x.std() + 1e-9))
cl_nm = S.groupby("cl")["nm_z"].mean()
print("cluster naive-minus-memory z:", cl_nm.round(2).sort_values().to_dict())
cell_type = np.where(pd.Series(cl).map(cl_nm).values > 0, "naive CD4", "memory CD4")

# putative resting spike-in (donor D0) / non-responding cells in activated samples:
# cells of activated samples that fall into Leiden clusters dominated (>=50%) by 0 h cells.
rest_cl = set(cm.index[cm["frac_0h"] >= 0.5])
low = pd.Series(cl).isin(rest_cl).values
print("resting-dominated clusters:", sorted(rest_cl, key=int))
print("fraction of cells in resting-dominated clusters, by sample:\n", pd.Series(low).groupby(t.obs["sample"].values).mean().round(3).to_string())
print("act_score quantiles by timepoint:\n", S.groupby("timepoint")["act_score"].quantile([.01, .05, .25, .5, .75, .95]).unstack().round(2))

rna.obs["condition"] = np.where(rna.obs["timepoint"] == "0h", "resting", "activated")
rna.obs["condition_detail"] = rna.obs["timepoint"].map({"0h": "0h (resting)", "2.5h": "2.5h anti-CD3/CD28", "5h": "5h anti-CD3/CD28", "15h": "15h anti-CD3/CD28"}).values
rna.obs["cell_type"] = cell_type
rna.obs["cell_type_method"] = "inferred: marker score (naive - memory), Leiden-cluster level"
rna.obs["naive_minus_memory_z"] = S["nm_z"].values; rna.obs["naive_score"] = S["naive_score"].values; rna.obs["memory_score"] = S["memory_score"].values
rna.obs["activation_score"] = S["act_score"].values
rna.obs["putative_resting_spikein"] = (low & (rna.obs["timepoint"].values != "0h"))
rna.obs["leiden"] = cl
rna.obsm["X_pca"] = th.obsm["X_pca"]; rna.obsm["X_umap"] = th.obsm["X_umap"]
k2 = ~nonT_cells
rna = rna[k2].copy(); A = A[k2]
rna.obs["split"] = prep.assign_donor_split(rna.obs, seed=0)
rna.uns["source"] = "Katko et al. 2026 Cell Reports; GEO GSE282266 per-sample Cell Ranger ARC matrices"
rna.uns["caveats"] = ("Own QC (author QC/doublet/donor-demux metadata only in unreadable 20GB RDS). donor = sample set D1-D4; each sample also "
                      "contains resting spike-in cells of a 5th donor (D0) that are NOT separable; see putative_resting_spikein (inferred). "
                      "cell_type naive/memory is inferred from markers.")
rna = prep.finalize(rna)

# ---------------- ATAC ----------------
atac = ad.AnnData(X=prep.to_int_csr(A), obs=rna.obs[["condition", "condition_detail", "cell_type", "donor", "split", "sample", "timepoint",
                                                     "putative_resting_spikein", "atac_counts_sample_peaks", "atac_counts_union_peaks"]].copy(),
                  var=pooled.copy())
pk_keep = np.asarray((atac.X > 0).sum(0)).ravel() >= 10
atac = atac[:, pk_keep].copy()
atac.obs["n_peak_counts"] = np.asarray(atac.X.sum(1)).ravel(); atac.obs["n_peaks"] = np.asarray((atac.X > 0).sum(1)).ravel()
genes_df = prep.read_gtf_genes(ROOT / "data/raw/gencode/gencode.v44.basic.annotation.gtf.gz")
ga, npk = prep.gene_activity(atac.X, atac.var[["chrom", "start", "end"]], genes_df, upstream=2000)
kg = npk > 0
atac.obsm["gene_activity"] = ga[:, kg]
atac.uns["gene_activity_genes"] = genes_df.loc[kg, "gene_name"].tolist()
atac.uns["gene_activity_n_peaks"] = npk[kg]
atac.uns["gene_activity_method"] = "sum of union-peak counts for peaks overlapping gene body + 2kb upstream of TSS; GENCODE v44 basic protein-coding genes"
atac.uns["peak_method"] = "per-sample Cell Ranger ARC peak counts summed into a union peak set (overlapping per-sample peaks merged; kept if called in >=2 of 16 samples and detected in >=10 cells)"
atac.uns["tf_motif_activity"] = "NOT COMPUTED: no chromVAR/motif-scanning tool or genome FASTA available in the environment"
print("atac", atac.shape, "gene activity", atac.obsm["gene_activity"].shape)
rna.write_h5ad(OUT / "multiome_tcell_rna.h5ad", compression="gzip")
atac.write_h5ad(OUT / "multiome_tcell_atac.h5ad", compression="gzip")

# ---------------- verify + independent signatures ----------------
prep.verify(OUT / "multiome_tcell_rna.h5ad")
r = ad.read_h5ad(OUT / "multiome_tcell_rna.h5ad"); at = ad.read_h5ad(OUT / "multiome_tcell_atac.h5ad")
print(at); print("same cell order:", (r.obs_names == at.obs_names).all(), "atac int:", prep.is_integer_counts(at.X))
print(pd.crosstab([r.obs.timepoint, r.obs.cell_type], r.obs.donor))
print(pd.crosstab(r.obs["sample"], r.obs.putative_resting_spikein))
ind = OUT / "independent"; ind.mkdir(exist_ok=True)
frames = []
for tp in ["2.5h", "5h", "15h"]:
    for ct in ["all", "naive CD4", "memory CD4"]:
        for excl in [False, True]:
            m = r.obs.timepoint.isin(["0h", tp]).values
            if ct != "all": m &= (r.obs.cell_type == ct).values
            if excl: m &= ~r.obs.putative_resting_spikein.values
            d = prep.pseudobulk_logfc(r[m])
            d["timepoint"] = tp; d["cell_type"] = ct; d["excluded_putative_spikein"] = excl
            d["source"] = f"Katko2026_GSE282266_pseudobulk_{tp}_vs_0h_{ct.replace(' ', '_')}" + ("_exclSpikein" if excl else "")
            d = d.rename(columns={"mean_log2cpm_resting": "mean_log2cpm_resting", "mean_log2cpm_activated": "mean_log2cpm_activated"})
            frames.append(d)
            if ct == "all":
                print(tp, "excl" if excl else "all ", d.set_index("gene").loc[[g for g in prep.ACTIVATION_SANITY_GENES if g in d.gene.values], "logFC"].round(2).to_dict())
full = pd.concat(frames, ignore_index=True)
full.to_csv(ind / "katko2026_timecourse_act_vs_rest_long.csv.gz", index=False)
main = full[(full.timepoint == "15h") & (full.cell_type == "all") & (~full.excluded_putative_spikein)].drop(columns=["timepoint", "cell_type", "excluded_putative_spikein"])
main.to_csv(ind / "katko2026_15h_vs_0h_allCD4.csv", index=False)
print("signatures", full.shape, main.shape, "n sig padj<0.05:", int((main.padj < 0.05).sum()))
# gene-activity sanity
gi = {g: i for i, g in enumerate(at.uns["gene_activity_genes"])}
G = at.obsm["gene_activity"]; tot = np.asarray(G.sum(1)).ravel()
chk = [g for g in ["IL2RA", "CD69", "IL2", "IFNG", "NR4A1", "EGR1", "TNFRSF9", "CD3E", "MS4A1"] if g in gi]
print("gene-activity genes present:", chk)
d = pd.DataFrame(G[:, [gi[g] for g in chk]].toarray() / tot[:, None] * 1e4, columns=chk); d["tp"] = at.obs.timepoint.values
print("ATAC gene activity per 10k by timepoint:\n", d.groupby("tp").mean().round(3))
