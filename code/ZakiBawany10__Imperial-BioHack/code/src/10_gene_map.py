"""A2 gene map: the atlas already carries Ensembl IDs, so this only strips version suffixes."""
import anndata as ad
import pandas as pd

var = ad.read_h5ad("data/IBDverse_TI_atlas_300k_cells.h5ad", backed="r").var
gm = pd.DataFrame({"atlas_gene": var.index,
                   "ensembl_id": var["gene_ids"].astype(str).str.split(".").str[0],
                   "symbol": var.index})
assert gm.ensembl_id.str.match(r"^ENSG\d{11}$").all(), "malformed Ensembl IDs"
assert gm.ensembl_id.is_unique, "duplicate Ensembl IDs"
gm.to_csv("data/gene_map.csv", index=False)
print(f"data/gene_map.csv: {len(gm):,} genes, 0 unmapped")
