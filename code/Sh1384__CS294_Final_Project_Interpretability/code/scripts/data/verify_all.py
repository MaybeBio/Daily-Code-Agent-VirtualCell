"""Reload every processed output through the public loaders and print the verification report."""
import numpy as np, pandas as pd
import scsteer.data as D
from scsteer.data import prep

prep.verify(D.PROCESSED / "tcell_activation.h5ad")
prep.verify(D.PROCESSED / "tcell_activation_indep.h5ad")
prep.verify(D.PROCESSED / "pbmc_diverse.h5ad", pos="stimulated", neg="control", genes=["ISG15", "IFI6", "IFIT1", "MX1", "CXCL10"])
for f in ["tcell_activation_soskic.h5ad", "tcell_activation_schmidt_ntc.h5ad"]:
    if (D.PROCESSED / f).exists():
        prep.verify(D.PROCESSED / f)
    else:
        print("MISSING", f)
rna, atac = D.load_multiome()
print("\n===== PBMC multiome =====\n", rna, "\n", atac)
print("same cells:", (rna.obs_names == atac.obs_names).all(), "| rna int:", prep.is_integer_counts(rna.X), "| atac int:", prep.is_integer_counts(atac.X),
      "| gene activity:", atac.obsm["gene_activity"].shape)
print(rna.obs.cell_type.value_counts().to_dict())
try:
    r, a = D.load_multiome_tcell()
    prep.verify(D.PROCESSED / "multiome_tcell_rna.h5ad")
    print(a); print("same cells:", (r.obs_names == a.obs_names).all(), "| atac int:", prep.is_integer_counts(a.X), "| gene activity:", a.obsm["gene_activity"].shape)
    print(pd.crosstab([r.obs.timepoint, r.obs.cell_type], r.obs.donor))
    print(pd.crosstab(r.obs["sample"], r.obs.putative_resting_spikein))
except FileNotFoundError as e:
    print("T-cell multiome missing:", e)
P = D.load_programs(); H = D.load_hallmark(); C = D.load_collectri()
print("\n===== gene sets =====\nprograms:", {k: len(v) for k, v in P.items()})
print("hallmark sets:", len(H), "| collectri:", C.shape, "TFs:", C.source.nunique())
print(C[C.source.isin(["NFKB1", "RELA", "NFATC1", "JUN", "FOS", "MYC", "STAT5A", "STAT5B"])].source.value_counts().to_dict())
t = D.load_tcell(backed="r")
print("program coverage in primary dataset var_names:", {k: f"{np.isin(v, t.var_names).mean():.2f}" for k, v in P.items()})
print("\n===== independent signatures =====")
for n in D.list_independent_signatures():
    s = D.load_independent_signature(n)
    print(n, s.shape, list(s.columns)[:8], "| sources:", s.source.nunique())
    col = "logFC" if "logFC" in s.columns else "lfc"
    genes = prep.ACTIVATION_SANITY_GENES if col == "logFC" else ["VAV1", "CD28", "LCP2", "ZAP70", "MAP4K1"]
    if s.source.nunique() == 1:
        print("   ", s.drop_duplicates("gene").set_index("gene").loc[[g for g in genes if g in set(s.gene)], col].round(2).to_dict())
for c in ["restim", "nostim"]:
    try:
        L = D.load_schmidt_perturbseq(c); print("perturbseq", c, L.shape, "NaN rows:", int(L.isna().all(1).sum()))
    except FileNotFoundError as e:
        print("MISSING perturbseq", c)
