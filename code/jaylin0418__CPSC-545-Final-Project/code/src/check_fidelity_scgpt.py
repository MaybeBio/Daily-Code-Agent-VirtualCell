"""scGPT: is the re-implemented encoder (src/extract_scgpt.py) faithful to the released package (scGPT 0.2.4)?

usage: python -I src/check_fidelity_scgpt.py ckpt/scgpt_release/scgpt   (the unpacked scGPT 0.2.4 wheel, see reproduce.sh)
  1. forward pass: the released TransformerModel._encode against our encoder on identical (gene, value) batches;
  2. input pipeline: the released collator bins expression over all detected genes and then samples 1,199 of them (1,200 tokens with <cls>),
     our script samples first and bins the sample. Both orders are run on 500 cells and the resulting cell embeddings
     compared; the similarity between two random samplings under the same order gives the scale of sampling noise.
Appends to results/fidelity.csv.
"""
import ast
import importlib.util
import json
import sys
import types

import numpy as np
import pandas as pd
import scanpy as sc
import torch
import torch.nn as nn

PKG = sys.argv[1]
CK = "ckpt/scgpt_human"
D, NHEAD, DHID, NLAYERS, NBINS, PAD_VALUE = 512, 8, 512, 12, 51, -2
vocab = json.load(open(f"{CK}/vocab.json"))
pad_id, cls_id = vocab["<pad>"], vocab["<cls>"]

# ---- released model class, loaded without the package __init__ (which needs torchtext / flash-attn) ----
pkg = types.ModuleType("scgpt_released"); pkg.__path__ = [f"{PKG}/model"]; sys.modules["scgpt_released"] = pkg
for name in ["dsbn", "grad_reverse", "model"]:
    spec = importlib.util.spec_from_file_location(f"scgpt_released.{name}", f"{PKG}/model/{name}.py")
    mod = importlib.util.module_from_spec(spec); sys.modules[f"scgpt_released.{name}"] = mod; spec.loader.exec_module(mod)
released = sys.modules["scgpt_released.model"].TransformerModel(
    ntoken=len(vocab), d_model=D, nhead=NHEAD, d_hid=DHID, nlayers=NLAYERS, nlayers_cls=3, n_cls=1, vocab=vocab, dropout=0.2,
    pad_token="<pad>", pad_value=PAD_VALUE, do_mvc=True, do_dab=False, use_batch_labels=False, domain_spec_batchnorm=False,
    input_emb_style="continuous", n_input_bins=NBINS, explicit_zero_prob=False, use_fast_transformer=False, pre_norm=False)
sd = torch.load(f"{CK}/best_model.pt", map_location="cpu")
sd = {k.replace("Wqkv.", "in_proj_"): v for k, v in sd.items()}  # as scgpt.utils.load_pretrained does without flash-attn
missing, unexpected = released.load_state_dict(sd, strict=False)
enc_missing = [k for k in missing if k.startswith(("encoder.", "value_encoder.", "transformer_encoder."))]
released.eval().cuda()

# ---- our encoder ----
src = ast.parse(open("src/extract_scgpt.py").read())
ns = {"nn": nn, "torch": torch, "D": D, "NHEAD": NHEAD, "DHID": DHID, "NLAYERS": NLAYERS, "CKPT": CK, "print": lambda *a: None}
for node in src.body:
    if isinstance(node, (ast.ClassDef, ast.FunctionDef)) and node.name in ("ScGPTEncoder", "load_state"):
        exec(compile(ast.Module([node], []), "extract_scgpt", "exec"), ns)
mine = ns["ScGPTEncoder"](len(vocab), pad_id); ns["load_state"](mine); mine.eval().cuda()

# released binning function
psrc = ast.parse(open(f"{PKG}/preprocess.py").read())
off = {"np": np, "torch": torch, "Union": __import__("typing").Union, "logger": types.SimpleNamespace(warning=lambda *a: None)}
for node in psrc.body:
    if isinstance(node, ast.FunctionDef) and node.name in ("_digitize", "binning"):
        exec(compile(ast.Module([node], []), "scgpt_preprocess", "exec"), off)

ad = sc.read_h5ad("data/pbmc50k.h5ad")
ad = ad[np.random.default_rng(0).choice(ad.n_obs, 500, replace=False)].copy()
gid = np.array([vocab.get(g, -1) for g in ad.var_names])
X = ad.X[:, gid >= 0].tocsr(); gid = gid[gid >= 0]


def our_bin(x, rng):
    bins = np.quantile(x, np.linspace(0, 1, NBINS - 1))
    left, right = np.digitize(x, bins), np.digitize(x, bins, right=True)
    return np.ceil(rng.random(len(x)) * (right - left) + left).astype(np.float32)


def tokens(order, seed, max_len=1200):
    rng = np.random.default_rng(seed); np.random.seed(seed)
    out = []
    for i in range(X.shape[0]):
        g, v = gid[X[i].indices], X[i].data
        if order == "released":  # bin over all detected genes, then sample
            v = off["binning"](v.astype(np.float32), NBINS).astype(np.float32)
            if len(g) > max_len - 1:
                sel = rng.choice(len(g), max_len - 1, replace=False); g, v = g[sel], v[sel]
        else:  # ours: sample, then bin the sample
            if len(g) > max_len - 1:
                sel = rng.choice(len(g), max_len - 1, replace=False); g, v = g[sel], v[sel]
            v = our_bin(v, rng)
        out.append((np.concatenate([[cls_id], g]), np.concatenate([[PAD_VALUE], v]).astype(np.float32)))
    return out


def embed(toks, model_kind):
    cls, mean = [], []
    with torch.no_grad():
        for s in range(0, len(toks), 64):
            b = toks[s:s + 64]; L = max(len(t[0]) for t in b)
            genes = torch.full((len(b), L), pad_id, dtype=torch.long); vals = torch.full((len(b), L), float(PAD_VALUE))
            for j, (g, v) in enumerate(b):
                genes[j, :len(g)] = torch.from_numpy(g); vals[j, :len(v)] = torch.from_numpy(v)
            genes, vals = genes.cuda(), vals.cuda(); pad = genes == pad_id
            h = released._encode(genes, vals, src_key_padding_mask=pad) if model_kind == "released" else mine(genes, vals, pad)[-1]
            m = (~pad).float(); m[:, 0] = 0; m = (m / m.sum(1, keepdim=True)).unsqueeze(-1)
            cls.append(h[:, 0].float().cpu()); mean.append((h.float() * m).sum(1).cpu())
    return torch.cat(cls), torch.cat(mean)


cos = lambda a, b: nn.functional.cosine_similarity(a - a.mean(0), b - b.mean(0), dim=1)  # centred: removes the shared offset
t_ours = tokens("ours", 0)
c_rel, m_rel = embed(t_ours, "released"); c_my, m_my = embed(t_ours, "ours")
rows = [dict(check="scGPT forward: released TransformerModel._encode vs ours, same tokens (500 cells)", n=500,
             max_abs_diff=max((c_rel - c_my).abs().max().item(), (m_rel - m_my).abs().max().item()), min_cosine=cos(c_rel, c_my).min().item(),
             note=f"encoder tensors missing when loading the checkpoint into the released class: {len(enc_missing)}")]
c_o1, m_o1 = embed(tokens("ours", 1), "ours")
c_r0, m_r0 = embed(tokens("released", 0), "ours"); c_r1, m_r1 = embed(tokens("released", 1), "ours")
for name, a, b in [("mean-pooled, ours vs released order", m_my, m_r0), ("mean-pooled, two samplings, our order", m_my, m_o1),
                   ("mean-pooled, two samplings, released order", m_r0, m_r1), ("cls, ours vs released order", c_my, c_r0),
                   ("cls, two samplings, our order", c_my, c_o1)]:
    c = cos(a, b)
    rows.append(dict(check=f"scGPT input pipeline: {name}", n=500, mean_centred_cosine=c.mean().item(), min_cosine=c.min().item()))
df = pd.concat([pd.read_csv("results/fidelity.csv"), pd.DataFrame(rows)]); df = df[~df.check.duplicated(keep="last")]
df.to_csv("results/fidelity.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 90); print(pd.DataFrame(rows).to_string(index=False))
