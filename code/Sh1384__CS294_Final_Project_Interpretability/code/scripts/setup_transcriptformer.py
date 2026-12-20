"""One-off setup for the TranscriptFormer wrapper (login node, CPU): build the gene-symbol -> Ensembl-id table
models/transcriptformer/symbol2ensembl.tsv used by scsteer.models.transcriptformer_wrapper.

Sources, in priority order (first hit wins):
  1. var[feature_name] -> var[ensembl_id] of upstream's own test file (CELLxGENE / GENCODE v44 annotation),
     models/transcriptformer/ref/human_val.h5ad  (copied from czi-ai/transcriptformer test/data)
  2. Geneformer's gene_name_id_dict_gc104M.pkl (models/geneformer), which carries older / alias symbols
  3. HGNC complete set (models/transcriptformer/hgnc/hgnc_complete_set.txt, from
     https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt):
     approved symbol, then PREVIOUS symbols, then alias symbols -- previous / alias symbols only when they
     point to exactly one in-vocabulary gene (older datasets use e.g. GNB2L1 for RACK1)
Only ids that are in the tf-sapiens vocabulary (vocabs/homo_sapiens_gene.h5 keys) are kept.
"""
import pickle
from pathlib import Path

import anndata
import h5py
import pandas as pd

R = Path(__file__).resolve().parents[1] / "models"
with h5py.File(R / "transcriptformer/tf_sapiens/vocabs/homo_sapiens_gene.h5", "r") as f:
    vocab = {k.decode() for k in f["keys"][:]}
rows = {}
v = anndata.read_h5ad(R / "transcriptformer/ref/human_val.h5ad", backed="r").var
for sym, ens in zip(v["feature_name"].astype(str), v["ensembl_id"].astype(str)):
    ens = ens.split(".")[0]
    if ens in vocab:
        rows.setdefault(sym, (ens, "cellxgene"))
n1 = len(rows)


class _Safe(pickle.Unpickler):
    def find_class(self, module, name):
        raise pickle.UnpicklingError(f"blocked global {module}.{name}")


gf = R / "geneformer/gene_name_id_dict_gc104M.pkl"
if gf.exists():
    with open(gf, "rb") as f:
        for sym, ens in _Safe(f).load().items():
            if ens in vocab:
                rows.setdefault(str(sym), (ens, "geneformer"))
hg = R / "transcriptformer/hgnc/hgnc_complete_set.txt"
if hg.exists():
    h = pd.read_csv(hg, sep="\t", dtype=str, usecols=["symbol", "prev_symbol", "alias_symbol", "ensembl_gene_id"])
    h = h[h["ensembl_gene_id"].isin(vocab)]
    for sym, ens in zip(h["symbol"], h["ensembl_gene_id"]):
        rows.setdefault(sym, (ens, "hgnc"))
    for col in ("prev_symbol", "alias_symbol"):
        cand = {}
        for names, ens in zip(h[col].fillna(""), h["ensembl_gene_id"]):
            for sym in filter(None, names.split("|")):
                cand.setdefault(sym, set()).add(ens)
        for sym, e in cand.items():
            if len(e) == 1:
                rows.setdefault(sym, (next(iter(e)), f"hgnc_{col}"))
df = pd.DataFrame([(s, e, src) for s, (e, src) in rows.items()], columns=["symbol", "ensembl_id", "source"])
df.to_csv(R / "transcriptformer/symbol2ensembl.tsv", sep="\t", index=False)
print(f"vocab genes {len(vocab)}; symbols mapped {len(df)}; distinct ensembl ids covered {df['ensembl_id'].nunique()}")
print(df["source"].value_counts().to_string())
