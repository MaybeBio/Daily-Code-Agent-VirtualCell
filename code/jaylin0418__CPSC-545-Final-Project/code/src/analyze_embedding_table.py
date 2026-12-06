"""Is the pretrained gene-embedding table more than a good linear projection of expression?

Model-free "bag of gene embeddings": every cell is the unweighted mean of E[g] over its detected genes, i.e. a linear
projection of the binarised expression profile. Only the table E changes:
  pretrained   the model's own gene embeddings (Geneformer word embeddings, d = 768; scGPT gene encoder, d = 512)
  pca          loadings of a PCA with d components fitted on the training cells' log-normalised expression of the
               same genes (a table that needs no foundation model, but does see this dataset's training donors)
  random       Gaussian table of the same shape (three seeds)
The model's real layer 0 (which also has rank / value information) and PCA of cells at the same width are printed
for reference; UCE, whose tokens are frozen ESM-2 embeddings, contributes its learned projection of that table and the
raw ESM-2 table. Probes: cell type (l2) macro-F1, within-type protein r, library-size R^2 on held-out donors, with the
penalty chosen on validation cells. Writes results/embedding_table.csv.
"""
import json
import pickle

import numpy as np
import pandas as pd
import torch
from sklearn.decomposition import PCA
from transformers import BertModel

from common import DEV as dev, fit_cls, load, macro_f1, pearson_cols, ridge, standardise

D = load()
ad, obs, y = D.ad, D.obs, D.y
tr, va, te = D.S["train"], D.S["val"], D.S["test_ood"]
P = torch.as_tensor(D.Pr, device=dev)
depth = torch.as_tensor(obs["log_ncounts"].values.astype(np.float32)[:, None], device=dev)
lib = np.asarray(ad.X.sum(1)).ravel()


def evaluate(x):
    X = standardise(x, tr)
    W, b, _, _ = fit_cls(X, y, D.n_cls, tr, va)
    with torch.no_grad():
        f1 = macro_f1(y[te], (X[te] @ W + b).argmax(1))
    pred = {}
    for name, Y in [("protein", P), ("depth", depth)]:
        Wr, ymu, _ = ridge(X, Y, tr, va)
        pred[name] = X[te] @ Wr + ymu
    pd_ = pred["depth"]
    return dict(celltype_f1=f1, protein_resid_r=pearson_cols(pred["protein"], P[te]).mean().item(),
                depth_r2=(1 - ((pd_ - depth[te]) ** 2).sum() / ((depth[te] - depth[te].mean()) ** 2).sum()).item())


def tables(model):
    if model == "geneformer":
        CK = "ckpt/geneformer"
        tok = pickle.load(open(f"{CK}/geneformer/token_dictionary_gc104M.pkl", "rb"))
        name2id = pickle.load(open(f"{CK}/geneformer/gene_name_id_dict_gc104M.pkl", "rb"))
        ids = np.array([tok.get(name2id.get(g), -1) for g in ad.var_names])
        W = BertModel.from_pretrained(f"{CK}/Geneformer-V2-104M", add_pooling_layer=False).embeddings.word_embeddings.weight.detach().numpy()
    elif model == "uce33":
        # UCE has no learned table: gene tokens are frozen ESM-2 protein embeddings (5120-d) that a learned layer projects
        # to 1280-d. "pretrained" is that projection of the ESM-2 table; the raw ESM-2 table is returned as an extra.
        CK = "ckpt/uce"
        pe = torch.load(f"{CK}/pe/protein_embeddings/Homo_sapiens.GRCh38.gene_symbol_to_embedding_ESM2.pt", weights_only=True)
        idx = {g.upper(): i for i, g in enumerate(pe.keys())}
        del pe
        ids = np.array([idx.get(g.upper(), -1) for g in ad.var_names])
        sd = torch.load(f"{CK}/33l_8ep_1024t_1280.torch", map_location="cpu", weights_only=True)
        raw = torch.nn.functional.normalize(sd["pe_embedding.weight"][ids[ids >= 0] + 13466].float(), dim=1)
        h = torch.nn.functional.gelu(raw @ sd["encoder.0.weight"].float().T + sd["encoder.0.bias"].float())
        W = torch.nn.functional.layer_norm(h, (h.shape[1],), sd["encoder.2.weight"].float(), sd["encoder.2.bias"].float()).numpy()
        EXTRA["ESM-2 table (frozen input)"] = raw.numpy()
        return ids >= 0, W.astype(np.float32)
    else:
        vocab = json.load(open("ckpt/scgpt_human/vocab.json"))
        ids = np.array([vocab.get(g, -1) for g in ad.var_names])
        W = torch.load("ckpt/scgpt_human/best_model.pt", map_location="cpu")["encoder.embedding.weight"].numpy()
    keep = ids >= 0
    return keep, W[ids[keep]].astype(np.float32)


rows = []
EXTRA = {}
for model in ["geneformer", "scgpt", "uce33"]:
    EXTRA.clear()
    keep, E_pre = tables(model)
    d = E_pre.shape[1]
    X = ad.X[:, keep].tocsr()
    B = (X > 0).astype(np.float32)
    n = np.asarray(B.sum(1))
    bag = lambda E: np.asarray(B @ E) / n
    ln = np.log1p(X[tr].multiply(1e4 / lib[tr][:, None]).toarray()).astype(np.float32)
    E_pca = PCA(n_components=d, svd_solver="randomized", random_state=0).fit(ln - ln.mean(0)).components_.T.astype(np.float32)
    del ln
    res = {"pretrained table": evaluate(bag(E_pre)), "PCA-loading table": evaluate(bag(E_pca))}
    for k, E in EXTRA.items():
        res[k] = evaluate(bag(E))
    rnd = [evaluate(bag(np.random.default_rng(s).standard_normal(E_pre.shape).astype(np.float32))) for s in range(3)]
    res["random table (mean of 3)"] = {k: float(np.mean([r[k] for r in rnd])) for k in rnd[0]}
    res["random table (sd of 3)"] = {k: float(np.std([r[k] for r in rnd], ddof=1)) for k in rnd[0]}  # sample s.d.
    res["model layer 0"] = evaluate(np.load(f"emb/{model}_mean.npy", mmap_mode="r")[:, 0])
    res["model last layer"] = evaluate(np.load(f"emb/{model}_mean.npy", mmap_mode="r")[:, -1])
    res["PCA-50 of cells"] = evaluate(np.load("emb/base_pca50.npy"))
    width = {k: E.shape[1] for k, E in EXTRA.items()} | {"PCA-50 of cells": 50}  # every other row has the table width d
    rows += [dict(model=model, genes=int(keep.sum()), dim=width.get(k, d), features=k, **v) for k, v in res.items()]
    print("done", model, flush=True)
df = pd.DataFrame(rows); df.to_csv("results/embedding_table.csv", index=False)
pd.set_option("display.width", 200); print(df.round(3).to_string(index=False))
