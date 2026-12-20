"""Szabo et al. 2019 Nat Commun (GSE126030) resting vs anti-CD3/CD28 activated T cells from blood + tissues
-> data/processed/tcell_activation_indep.h5ad and independent/szabo2019_*.csv
Source: CELLxGENE collection 24d42e5e-ce6d-45ff-a66b-a3b3b715deaf, dataset 01209dce-3575-4bed-b1df-129f57fbc031."""
from pathlib import Path
import anndata as ad, numpy as np, pandas as pd
from scsteer.data import prep

ROOT = Path(__file__).resolve().parents[2]
a = ad.read_h5ad(ROOT / "data/raw/szabo_2019/szabo_2019_cellxgene.h5ad")
print("raw", a.shape)
X = prep.to_int_csr(a.raw.X)
assert (a.raw.var_names == a.var_names).all()
o = a.obs
tissue = o["tissue"].astype(str).map({"venous blood": "blood", "bronchopulmonary lymph node": "lung lymph node",
                                      "lower lobe of left lung": "lung", "bone marrow": "bone marrow"})
obs = pd.DataFrame(index=a.obs_names.astype(str))
obs["condition"] = o["stimulation_status"].map({"rest": "resting", "act": "activated"}).astype(str).values
obs["condition_detail"] = (tissue + " | " + o["stimulation_status"].astype(str).map(
    {"rest": "resting (culture, no stim)", "act": "anti-CD3/CD28 16h"})).values
obs["cell_type"] = o["cd4cd8_status"].astype(str).map({"CD4": "CD4 T", "CD8": "CD8 T", "unassigned": "T unassigned"}).values
obs["donor"] = o["donor_id"].astype(str).values
obs["tissue"] = tissue.values
obs["split"] = "test"  # whole dataset is an independent evaluation set
var = pd.DataFrame({"ensembl_id": a.var_names.astype(str), "feature_biotype": a.var["feature_type"].astype(str).values},
                   index=a.var["feature_name"].astype(str).values)
b = ad.AnnData(X=X, obs=obs, var=var)
prep.make_symbols_unique(b)
b = prep.qc_filter(b, min_genes=200, max_pct_mito=20.0, min_cells=3)
b.obs["split"] = pd.Categorical(b.obs["split"], categories=["train", "val", "test"])
b.uns["source"] = "Szabo et al. 2019 Nat Commun doi:10.1038/s41467-019-12464-3 (GEO GSE126030); CELLxGENE dataset 01209dce-3575-4bed-b1df-129f57fbc031"
b = prep.finalize(b)
out = ROOT / "data/processed/tcell_activation_indep.h5ad"
b.write_h5ad(out, compression="gzip")
prep.verify(out)

ind = ROOT / "data/processed/independent"; ind.mkdir(exist_ok=True, parents=True)
def sig(sub, name, src):
    r = prep.pseudobulk_logfc(sub)
    r.insert(1, "ensembl_id", sub.var["ensembl_id"].values)
    r["source"] = src
    r.to_csv(ind / name, index=False)
    print(name, r.shape, "n_donors", r.n_donors.iloc[0]); print(r.set_index("gene").loc[[g for g in prep.ACTIVATION_SANITY_GENES if g in r.gene.values], ["logFC", "padj"]])
base = "Szabo2019_GSE126030_pseudobulk_act16h_vs_rest"
sig(b[(b.obs.tissue == "blood")], "szabo2019_blood_T_act_vs_rest.csv", base + "_blood_allT_2donors")
sig(b[(b.obs.tissue == "blood") & (b.obs.cell_type == "CD4 T")], "szabo2019_blood_CD4_act_vs_rest.csv", base + "_blood_CD4_2donors")
b.obs["donor_tissue"] = b.obs["donor"].astype(str) + "_" + b.obs["tissue"].astype(str)
r = prep.pseudobulk_logfc(b, donor_col="donor_tissue")
r.insert(1, "ensembl_id", b.var["ensembl_id"].values); r["source"] = base + "_all_tissues_allT_donorXtissue_pairs(paired t-test over 6-7 donor-tissue samples; not independent donors)"
r.to_csv(ind / "szabo2019_alltissue_T_act_vs_rest.csv", index=False); print(r.shape, r.n_donors.iloc[0])
