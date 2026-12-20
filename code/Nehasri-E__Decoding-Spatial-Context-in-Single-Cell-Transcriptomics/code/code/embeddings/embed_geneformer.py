"""
Zero-shot Geneformer-V2-104M embedding extraction for CosMx, Xenium, and MERFISH.
Inputs:  Raw count .h5ad files in DATA_DIR (RNA-only; no spatial coordinates).
Outputs: Geneformer_<dataset>.npy and Geneformer_<dataset>_obs.npy in OUT_DIR.
"""

import io
import os
import pickle
import sys

import anndata as ad
import mygene
import numpy as np
import pandas as pd
import requests
import scipy.sparse as sp
from huggingface_hub import snapshot_download

if hasattr(ad, "settings") and hasattr(ad.settings, "allow_write_nullable_strings"):
    ad.settings.allow_write_nullable_strings = True

DATA_DIR = os.environ.get("DATA_DIR", "/content/drive/MyDrive/geneformer_project/data")
OUT_DIR = os.environ.get("OUT_DIR", "/content/drive/MyDrive/geneformer_project/outputs")
GF_DIR = "/content/Geneformer"
PREP_DIR = "/content/prep_h5ad"
TOK_DIR = "/content/tokenized"
TMP_DIR = "/content/tmp_embs"

for d in (OUT_DIR, PREP_DIR, TOK_DIR, TMP_DIR):
    os.makedirs(d, exist_ok=True)

# 1. Download Geneformer V2-104M weights & dictionaries
if not os.path.exists(f"{GF_DIR}/Geneformer-V2-104M"):
    snapshot_download(
        repo_id="ctheodoris/Geneformer",
        local_dir=GF_DIR,
        allow_patterns=["Geneformer-V2-104M/*", "geneformer/*", "pyproject.toml", "setup.py", "*.txt"],
    )

sys.path.insert(0, GF_DIR)
from geneformer import EmbExtractor, TranscriptomeTokenizer  # noqa: E402

with open(f"{GF_DIR}/geneformer/gene_name_id_dict_gc104M.pkl", "rb") as f:
    gf_name_to_id = pickle.load(f)
with open(f"{GF_DIR}/geneformer/token_dictionary_gc104M.pkl", "rb") as f:
    gf_token_dict = pickle.load(f)


def map_human_symbols(symbols):
    mapping = {}
    missing = []
    for s in symbols:
        if s in gf_name_to_id:
            mapping[s] = gf_name_to_id[s]
        else:
            missing.append(s)
    if missing:
        mg = mygene.MyGeneInfo()
        res = mg.querymany(missing, scopes="symbol,alias", fields="ensembl.gene", species="human", verbose=False)
        for r in res:
            q = r.get("query")
            if q in mapping or "ensembl" not in r:
                continue
            ens = r["ensembl"][0] if isinstance(r["ensembl"], list) else r["ensembl"]
            gid = ens.get("gene")
            if gid in gf_token_dict:
                mapping[q] = gid
    return mapping


def get_mouse_to_human_1to1():
    xml = """<?xml version="1.0" encoding="UTF-8"?>
    <!DOCTYPE Query>
    <Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" count="" datasetConfigVersion="0.6">
      <Dataset name="mmusculus_gene_ensembl" interface="default">
        <Attribute name="ensembl_gene_id"/>
        <Attribute name="hsapiens_homolog_ensembl_gene"/>
        <Attribute name="hsapiens_homolog_orthology_type"/>
      </Dataset>
    </Query>"""
    r = requests.get("https://www.ensembl.org/biomart/martservice", params={"query": xml}, timeout=60)
    r.raise_for_status()
    df = pd.read_csv(io.StringIO(r.text), sep="\t")
    df = df[df["Human homology type"] == "ortholog_one2one"].dropna()
    return dict(zip(df.iloc[:, 0], df.iloc[:, 1]))


DATASETS = [
    ("CosMx_Lung9Rep1", f"{DATA_DIR}/CosMx_Lung9Rep1_counts.h5ad", "human"),
    ("Xenium_BreastCancer_Rep1", f"{DATA_DIR}/Xenium_BreastCancer_Rep1_counts.h5ad", "human"),
    ("merfish_Zhuang-ABCA-4", f"{DATA_DIR}/merfish_Zhuang-ABCA-4.h5ad", "mouse"),
]

# 2. Prepare RNA-only .h5ad files with human Ensembl IDs
mouse_map = None
for name, path, species in DATASETS:
    adata = ad.read_h5ad(path)
    if species == "human":
        sym_map = map_human_symbols(list(adata.var_names))
        adata.var["ensembl_id"] = [sym_map.get(g, None) for g in adata.var_names]
    else:
        if mouse_map is None:
            mouse_map = get_mouse_to_human_1to1()
        adata.var["ensembl_id"] = [mouse_map.get(g, None) for g in adata.var["gene_identifier"]]

    valid_genes = adata.var["ensembl_id"].isin(gf_token_dict)
    print(f"{name}: {valid_genes.sum()} / {adata.n_vars} genes matched to Geneformer vocabulary")
    adata = adata[:, valid_genes].copy()
    adata.X = sp.csr_matrix(adata.X) if not sp.issparse(adata.X) else adata.X.tocsr()
    adata.obs = pd.DataFrame({"cell_id": adata.obs_names.astype(str)}, index=adata.obs_names)
    adata.obs["n_counts"] = np.asarray(adata.X.sum(axis=1)).ravel()
    adata = adata[adata.obs["n_counts"] > 0].copy()

    out_dir = f"{PREP_DIR}/{name}"
    os.makedirs(out_dir, exist_ok=True)
    adata.write_h5ad(f"{out_dir}/{name}.h5ad")

# 3. Tokenize
tk = TranscriptomeTokenizer(custom_attr_name_dict={"cell_id": "cell_id"}, nproc=2, model_version="V2")
for name, _, _ in DATASETS:
    tk.tokenize_data(
        data_directory=f"{PREP_DIR}/{name}",
        output_directory=TOK_DIR,
        output_prefix=name,
        file_format="h5ad",
    )

# 4. Extract zero-shot <cls> embeddings
embex = EmbExtractor(
    model_type="Pretrained",
    num_classes=0,
    emb_mode="cls",
    emb_layer=-1,
    max_ncells=None,
    emb_label=["cell_id"],
    forward_batch_size=128,
    nproc=2,
    model_version="V2",
)

for name, _, _ in DATASETS:
    embs_df = embex.extract_embs(
        model_directory=f"{GF_DIR}/Geneformer-V2-104M",
        input_data_file=f"{TOK_DIR}/{name}.dataset",
        output_directory=TMP_DIR,
        output_prefix=name,
    )
    obs_ids = embs_df["cell_id"].to_numpy(dtype=str)
    emb_mat = embs_df.drop(columns=["cell_id"]).to_numpy(dtype=np.float32)
    assert len(obs_ids) == len(emb_mat) and np.isfinite(emb_mat).all()

    np.save(f"{OUT_DIR}/Geneformer_{name}.npy", emb_mat)
    np.save(f"{OUT_DIR}/Geneformer_{name}_obs.npy", obs_ids)
    print(f"Saved {name}: emb={emb_mat.shape}, obs={obs_ids.shape}")