"""Cano-Gamez et al. 2020 Nat Commun (doi:10.1038/s41467-020-15543-y) naive & memory CD4+ T cells,
resting vs anti-CD3/CD28 (+/- polarising cytokines), 5 days, 4 donors -> data/processed/tcell_activation.h5ad
Source: BioStudies S-BSST2978 (scRNAseq.zip; linked from https://www.opentargets.org/projects/effectorness)."""
from pathlib import Path
import anndata as ad, numpy as np, pandas as pd, scipy.io, scipy.sparse as sp
from scsteer.data import prep

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data/raw/cano_gamez_2020"
P = "NCOMMS-19-7936188_"
X = scipy.io.mmread(RAW / f"{P}scRNAseq_raw_UMIs.mtx").T.tocsr()   # file is genes x cells
genes = pd.read_csv(RAW / f"{P}scRNAseq_genes.tsv", header=None)[0].astype(str).values
bcs = pd.read_csv(RAW / f"{P}scRNAseq_barcodes.tsv", header=None)[0].astype(str).values
m = pd.read_csv(RAW / f"{P}metadata.txt", sep="\t")
assert X.shape == (len(bcs), len(genes)) and (m.index.values == bcs).all()
print("raw", X.shape)
obs = pd.DataFrame(index=bcs)
cyt = m["cytokine.condition"].astype(str)
obs["condition"] = np.where(cyt == "UNS", "resting", "activated")
obs["condition_detail"] = cyt.map({"UNS": "UNS (resting, no stimulation, 5d)", "Th0": "Th0 (anti-CD3/CD28 only, 5d)",
                                   "Th2": "Th2 (anti-CD3/CD28 + Th2 cytokines, 5d)", "Th17": "Th17 (anti-CD3/CD28 + Th17 cytokines, 5d)",
                                   "iTreg": "iTreg (anti-CD3/CD28 + iTreg cytokines, 5d)"}).values
obs["cytokine_condition"] = cyt.values
obs["cell_type"] = m["cell.type"].map({"Naive": "naive CD4", "Memory": "memory CD4"}).values
obs["donor"] = m["donor.id"].astype(str).values
obs["batch_10x"] = m["batch.10X"].astype(str).values
obs["author_cluster"] = m["cluster.id"].astype(str).values
obs["author_phase"] = m["Phase"].astype(str).values
obs["author_effectorness"] = m["effectorness"].values
a = ad.AnnData(X=prep.to_int_csr(X), obs=obs, var=pd.DataFrame(index=genes))
prep.make_symbols_unique(a)
a = prep.qc_filter(a, min_genes=200, max_pct_mito=20.0, min_cells=3)
a.obs["split"] = prep.assign_donor_split(a.obs, seed=0)
a.uns["source"] = "Cano-Gamez et al. 2020 Nat Commun doi:10.1038/s41467-020-15543-y; BioStudies S-BSST2978 scRNAseq.zip (raw reads: EGAS00001003215)"
a = prep.finalize(a)
out = ROOT / "data/processed/tcell_activation.h5ad"
a.write_h5ad(out, compression="gzip")
prep.verify(out)
b = ad.read_h5ad(out)
print(pd.crosstab([b.obs.cell_type, b.obs.cytokine_condition], b.obs.donor))
print(pd.crosstab([b.obs.cell_type, b.obs.cytokine_condition], b.obs.split))
print(pd.crosstab(b.obs.cytokine_condition, b.obs.batch_10x))
# sanity restricted to the cleanest contrast (Th0 vs UNS), per cell type
for ct in ["naive CD4", "memory CD4"]:
    s = b[(b.obs.cell_type == ct) & b.obs.cytokine_condition.isin(["UNS", "Th0"])]
    tot = np.asarray(s.X.sum(1)).ravel()
    for g in prep.ACTIVATION_SANITY_GENES:
        x = np.asarray(s[:, g].X.todense()).ravel() / tot * 1e4 if g in s.var_names else None
        if x is None: print(ct, g, "absent"); continue
        p, n = (s.obs.condition == "activated").values, (s.obs.condition == "resting").values
        print(f"{ct:11s} Th0 vs UNS {g:8s} CP10k rest={x[n].mean():.3f} act={x[p].mean():.3f} log2FC={np.log2((x[p].mean()+.01)/(x[n].mean()+.01)):.2f}")
