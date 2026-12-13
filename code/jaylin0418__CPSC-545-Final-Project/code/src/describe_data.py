"""Numbers quoted in the text that describe the data and the stored embeddings rather than come from a probe.

  cells per split, cell types and proteins of both datasets        (Experimental Design, Supplementary B)
  majority-class rate of donor identity on test cells of the training donors              (Supplementary B)
  share of blood cells with at least 4,094 / 2,046 genes in Geneformer's vocabulary         (Supplementary F)
  smallest cosine between a knockout run and the intact model at the layers it shares   (Supplementary C)
Needs data/, ckpt/geneformer, emb/ and emb_ablate/ (no GPU). Writes results/data_summary.csv (one row per number).
"""
import pickle

import numpy as np
import pandas as pd
import scanpy as sc

rows = []
put = lambda dataset, quantity, value: rows.append(dict(dataset=dataset, quantity=quantity, value=value))

for name, path in [("blood", "data/pbmc50k.h5ad"), ("bone marrow", "data/bmmc/bmmc40k.h5ad")]:
    obs = sc.read_h5ad(path, backed="r").obs
    for s, n in obs["split"].value_counts().items():
        put(name, f"cells, {s}", n)
    for level in ["celltype.l1", "celltype.l2", "celltype.l3"]:
        put(name, f"cell types, {level}", obs[level].nunique())
    put(name, "cell types, celltype.l2, held-out cells", obs.loc[obs.split == "test_ood", "celltype.l2"].nunique())
    donor = obs.loc[obs.split == "test_id", "donor"].astype(str)
    put(name, "donor majority-class rate, test_id", donor.value_counts(normalize=True).iloc[0])

# genes per blood cell that Geneformer can read (as in extract_geneformer.py)
ad = sc.read_h5ad("data/pbmc50k.h5ad")
CK = "ckpt/geneformer/geneformer"
tok, med, name2id = (pickle.load(open(f"{CK}/{f}_gc104M.pkl", "rb")) for f in
                     ["token_dictionary", "gene_median_dictionary", "gene_name_id_dict"])
ens = [name2id.get(g) for g in ad.var_names]
keep = np.array([e is not None and e in tok and e in med for e in ens])
n_genes = np.asarray((ad.X[:, keep] > 0).sum(1)).ravel()
put("blood", "share of cells with >= 4094 Geneformer genes", float((n_genes >= 4094).mean()))
put("blood", "share of cells with >= 2046 Geneformer genes", float((n_genes >= 2046).mean()))

# attention knockout: up to block K a knockout run is the intact model
for m, ks in [("scgpt", [2, 4, 8]), ("geneformer", [2, 4, 8]), ("uce33", [4, 11, 22])]:
    intact = np.load(f"emb/{m}_mean.npy", mmap_mode="r")
    for k in [0, *ks]:
        ko = np.load(f"emb_ablate/{m}_{'nocontext' if k == 0 else f'ctx{k}'}_mean.npy", mmap_mode="r")
        cos = []
        for l in range(k + 1):
            a, b = (np.asarray(x[:, l], dtype=np.float32) for x in (intact, ko))
            cos.append((np.sum(a * b, 1) / np.linalg.norm(a, axis=1) / np.linalg.norm(b, axis=1)).min())
        put("blood", f"knockout {m} K={k}: min cosine with intact model, layers 0-{k}", float(min(cos)))

d = pd.DataFrame(rows)
d.to_csv("results/data_summary.csv", index=False)
pd.set_option("display.width", 200); pd.set_option("display.max_colwidth", 90)
print(d.to_string(index=False))
