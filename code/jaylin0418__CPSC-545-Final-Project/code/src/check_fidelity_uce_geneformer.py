"""How faithful are the re-implemented pipelines to the released code?

  UCE         the forward pass of this repository's re-implementation (src/extract_uce.py) is compared numerically
              with the reference TransformerModel (ckpt/uce_repo/model.py) on identical token batches.
  Geneformer  the model is the released Hugging Face BertModel; the rank tokenisation is compared with the functions
              `rank_genes` and the normalisation lines of the released geneformer/tokenizer.py, on 500 cells.
Writes results/fidelity.csv.
"""
import ast
import importlib.util
import math
import pickle

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import torch
import torch.nn as nn

rows = []
torch.manual_seed(0)

# ---------------- UCE forward ----------------
spec = importlib.util.spec_from_file_location("uce_ref_model", "ckpt/uce_repo/model.py")
ref_mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(ref_mod)
src = open("src/extract_uce.py").read()
ns = {"nn": nn, "torch": torch, "math": math, "D": 1280, "NHEAD": 20, "DHID": 5120, "TOKEN_DIM": 5120, "OUT": 1280}
tree = ast.parse(src)
for node in tree.body:  # take only the model definitions from the extraction script
    if isinstance(node, (ast.FunctionDef, ast.ClassDef)) and node.name in ("full_block", "PositionalEncoding", "UCE"):
        exec(compile(ast.Module([node], []), "extract_uce", "exec"), ns)
for nl, ck in [(4, "ckpt/uce/4layer_model.torch"), (33, "ckpt/uce/33l_8ep_1024t_1280.torch")]:
    sd = torch.load(ck, map_location="cpu", weights_only=True)
    n_tok = sd["pe_embedding.weight"].shape[0]
    ref = ref_mod.TransformerModel(token_dim=5120, d_model=1280, nhead=20, d_hid=5120, nlayers=nl, dropout=0.05, output_dim=1280)
    ref.pe_embedding = nn.Embedding(n_tok, 5120)
    ref.load_state_dict(sd, strict=True)
    mine = ns["UCE"](nl, n_tok); mine.load_state_dict(sd, strict=True)
    ref.eval().cuda(); mine.eval().cuda()
    B, L = 8, 600
    tok = torch.randint(13466 + 4, 13466 + 19000, (B, L))
    tok[:, 0] = 3
    for j in range(B):
        tok[j, L - 40 * j:] = 0  # different amounts of padding
    tok = tok.cuda(); mask = (tok != 0).float()
    with torch.no_grad():
        x = nn.functional.normalize(ref.pe_embedding(tok.t()), dim=2)  # as in the reference eval_data.py
        _, emb_ref = ref(x, mask=mask)
        hidden, emb_mine, _ = mine(tok.t(), mask)
    cos = nn.functional.cosine_similarity(emb_ref, emb_mine, dim=1)
    rows.append(dict(check=f"UCE {nl}-layer forward vs reference model.py", n=B, max_abs_diff=(emb_ref - emb_mine).abs().max().item(),
                     min_cosine=cos.min().item(), exact_match_fraction=np.nan))
    del ref, mine, sd
    torch.cuda.empty_cache()

# ---------------- Geneformer tokenisation ----------------
CK = "ckpt/geneformer/geneformer"
tsrc = ast.parse(open(f"{CK}/tokenizer.py").read())
off = {"np": np}
for node in tsrc.body:
    if isinstance(node, ast.FunctionDef) and node.name == "rank_genes":
        exec(compile(ast.Module([node], []), "geneformer_tokenizer", "exec"), off)
tok = pickle.load(open(f"{CK}/token_dictionary_gc104M.pkl", "rb"))
med = pickle.load(open(f"{CK}/gene_median_dictionary_gc104M.pkl", "rb"))
name2id = pickle.load(open(f"{CK}/gene_name_id_dict_gc104M.pkl", "rb"))
ad = sc.read_h5ad("data/pbmc50k.h5ad")[:500].copy()
ens = [name2id.get(g) for g in ad.var_names]
keep = np.array([e is not None and e in tok and e in med for e in ens])
kept = [e for e, k in zip(ens, keep) if k]
gene_tok = np.array([tok[e] for e in kept]); gene_med = np.array([med[e] for e in kept])
n_counts = np.asarray(ad.X.sum(1)).ravel()
X = ad.X[:, keep].tocsr()
# released code path (tokenize_anndata): X / n_counts * target_sum / norm_factor -> csr -> rank_genes(data, tokens[indices])
Xn = sp.csr_matrix(X.toarray() / n_counts[:, None] * 10_000 / gene_med)
same, overlap, tie_only = [], [], []
for i in range(X.shape[0]):
    official = off["rank_genes"](Xn[i].data, gene_tok[Xn[i].indices])[:4094]
    row = X[i]
    v = row.data / n_counts[i] * 1e4 / gene_med[row.indices]
    mine_ = gene_tok[row.indices][np.argsort(-v, kind="stable")[:4094]]
    same.append(np.array_equal(official, mine_))
    overlap.append(len(set(official) & set(mine_)) / len(official))
    vo = dict(zip(gene_tok[Xn[i].indices], Xn[i].data))
    d = np.where(official != mine_)[0]
    tie_only.append(all(np.isclose(vo[official[j]], vo[mine_[j]], rtol=1e-6) for j in d))
rows.append(dict(check="Geneformer rank tokens vs released rank_genes (500 cells)", n=500, max_abs_diff=np.nan, min_cosine=np.nan,
                 exact_match_fraction=float(np.mean(same)), same_gene_set_fraction=float(np.mean(np.array(overlap) == 1)),
                 differences_are_ties_only=bool(all(tie_only))))
rows.append(dict(check="Geneformer: data genes mapped to a duplicated Ensembl id (released code sums them, ours keeps both)",
                 n=int(len(kept) - len(set(kept))), max_abs_diff=np.nan, min_cosine=np.nan, exact_match_fraction=np.nan))
df = pd.DataFrame(rows); df.to_csv("results/fidelity.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 110); print(df.to_string(index=False))
