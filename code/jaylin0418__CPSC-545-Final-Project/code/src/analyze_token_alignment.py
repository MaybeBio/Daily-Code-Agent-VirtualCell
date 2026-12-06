"""In-network alignment of token statistics in frozen Geneformer (LayerAlign for cells).

Port of closed-form whitening-and-recolouring with a source prior to a single-cell model. After block k
(k = 0 is the embedding layer) every gene token is mapped
    h' = (h - mu_t) Sigma_t^{-1/2} Sigma_s^{1/2} + mu_s,     Sigma_t <- 0.9 Sigma_t + 0.1 Sigma_s,
where (mu_s, Sigma_s) are token statistics of 3000 training-donor cells at full depth and (mu_t, Sigma_t)
those of the unlabeled target set; the remaining blocks then run on the aligned tokens. No labels, no gradients.
Targets: the 3000 unseen-donor cells at 100 / 25 / 10 % sequencing depth.

Evaluation: frozen cell-type (l2) probe trained on full-depth training embeddings of the last layer.
"Entropy decides where to align": does the mean prediction entropy of a placement rank placements by accuracy?
Writes results/token_alignment.csv.
"""
import pickle

import numpy as np
import pandas as pd
import scanpy as sc
import torch
from scipy.stats import spearmanr
from sklearn.metrics import f1_score
from transformers import BertModel

from common import fit_logreg, load

dev, SHRINK, BUDGET = "cuda", 0.1, 60_000_000
PLACEMENTS = [0, 1, 2, 4, 6, 8, 10, 12]
CK = "ckpt/geneformer"
tok = pickle.load(open(f"{CK}/geneformer/token_dictionary_gc104M.pkl", "rb"))
med = pickle.load(open(f"{CK}/geneformer/gene_median_dictionary_gc104M.pkl", "rb"))
name2id = pickle.load(open(f"{CK}/geneformer/gene_name_id_dict_gc104M.pkl", "rb"))
model = BertModel.from_pretrained(f"{CK}/Geneformer-V2-104M", add_pooling_layer=False).eval().to(dev)
D, NL = model.config.hidden_size, model.config.num_hidden_layers


def tokenise(ad):
    ens = [name2id.get(g) for g in ad.var_names]
    keep = np.array([e is not None and e in tok and e in med for e in ens])
    gt = np.array([tok[e] for e, k in zip(ens, keep) if k])
    gm = np.array([med[e] for e, k in zip(ens, keep) if k], dtype=np.float32)
    n = np.asarray(ad.X.sum(1)).ravel()
    X = ad.X[:, keep].tocsr()
    out = []
    for i in range(X.shape[0]):
        r = X[i]
        o = np.argsort(-(r.data / n[i] * 1e4 / gm[r.indices]), kind="stable")[:4094]
        out.append(np.concatenate([[tok["<cls>"]], gt[r.indices][o], [tok["<eos>"]]]))
    return out


def batches(tokens):
    lengths = np.array([len(t) for t in tokens])
    order, s = np.argsort(lengths), 0
    while s < len(order):
        bs = int(max(1, min(48, BUDGET // int(lengths[order[s]]) ** 2)))
        while bs > 1 and bs * int(lengths[order[min(s + bs, len(order)) - 1]]) ** 2 > BUDGET:
            bs -= 1
        idx = order[s:s + bs]; s += bs
        ids = torch.zeros((len(idx), lengths[idx].max()), dtype=torch.long)
        for j, i in enumerate(idx):
            ids[j, :lengths[i]] = torch.from_numpy(tokens[i])
        ids = ids.to(dev)
        gene = ids > 3  # not pad / mask / cls / eos
        yield idx, ids, gene


@torch.no_grad()
def run(tokens, align=None, collect=False):
    """align = (k, A, mu_t, mu_s): map gene tokens after block k. collect: token mean/cov after every placement."""
    N = len(tokens)
    pooled = np.zeros((N, D), dtype=np.float32)
    s1 = {k: torch.zeros(D, dtype=torch.float64, device=dev) for k in PLACEMENTS}
    s2 = {k: torch.zeros(D, D, dtype=torch.float64, device=dev) for k in PLACEMENTS}
    cnt = 0
    for idx, ids, gene in batches(tokens):
        ext = ((ids == 0).float() * -1e9)[:, None, None, :]  # additive padding mask
        with torch.autocast("cuda", dtype=torch.bfloat16):
            h = model.embeddings(input_ids=ids)
            for k in range(NL + 1):
                if k > 0:
                    o = model.encoder.layer[k - 1](h, attention_mask=ext)
                    h = o if torch.is_tensor(o) else o[0]
                if collect and k in s1:
                    t = h[gene].double()
                    s1[k] += t.sum(0); s2[k] += t.T @ t
                if align is not None and align[0] == k:
                    _, A, mu_t, mu_s = align
                    h = torch.where(gene.unsqueeze(-1), ((h.float() - mu_t) @ A + mu_s).to(h.dtype), h)
        cnt += int(gene.sum())
        w = gene.float(); w = (w / w.sum(1, keepdim=True)).unsqueeze(-1)
        pooled[idx] = (h.float() * w).sum(1).cpu().numpy()
    stats = {k: (s1[k] / cnt, s2[k] / cnt - torch.outer(s1[k] / cnt, s1[k] / cnt)) for k in PLACEMENTS} if collect else None
    return pooled, stats


def msqrt(C, inv=False):
    w, V = torch.linalg.eigh(C)
    w = w.clamp(min=1e-6 * w.max())
    return (V * (w.rsqrt() if inv else w.sqrt())) @ V.T


# ---- probe on the stored full-depth last-layer embeddings (penalty chosen by probe.py) ----
data = load()
ad, y = data.ad, data.y
tr = data.S["train"]
E = np.load("emb/geneformer_mean.npy", mmap_mode="r")
F = torch.as_tensor(np.asarray(E[tr, NL], dtype=np.float32), device=dev)
mu, sd = F.mean(0), F.std(0) + 1e-6
old = pd.read_csv("results/probe_results.csv")
l2 = float(old[(old.task == "celltype_l2") & (old.metric == "best_l2") & (old.rep == f"geneformer_mean_L{NL}")].value.iloc[0])
W, b = fit_logreg((F - mu) / sd, y[tr], data.n_cls, l2, tolerance_grad=1e-7)  # PyTorch's default tolerance, as in the reported run

# ---- source token statistics ----
rng = np.random.default_rng(0)
src = np.sort(rng.choice(tr, 3000, replace=False))
_, S = run(tokenise(ad[src].copy()), collect=True)
print("source statistics done", flush=True)

cells = np.load("data/thin/cell_index.npy")
yt = y[cells]
ok = yt >= 0
rows = []


def evaluate(pooled, target, placement):
    logits = (torch.as_tensor(pooled, device=dev) - mu) / sd @ W + b
    p = torch.softmax(logits, 1)
    ph = logits.argmax(1).cpu().numpy()
    rows.append(dict(target=target, placement=placement, accuracy=(ph == yt)[ok].mean(),
                     macro_f1=f1_score(yt[ok], ph[ok], average="macro"),
                     entropy=-(p * torch.log(p.clamp(min=1e-12))).sum(1).mean().item()))
    print(rows[-1], flush=True)


for f in ["100", "025", "010"]:
    toks = tokenise(sc.read_h5ad(f"data/thin/pbmc_thin_{f}.h5ad"))
    base, Tt = run(toks, collect=True)
    evaluate(base, f"depth_{f}", "none")
    for k in PLACEMENTS:
        (ms, Cs), (mt, Ct) = S[k], Tt[k]
        A = (msqrt((1 - SHRINK) * Ct + SHRINK * Cs, inv=True) @ msqrt(Cs)).float()
        pooled, _ = run(toks, align=(k, A, mt.float(), ms.float()))
        evaluate(pooled, f"depth_{f}", k)

df = pd.DataFrame(rows)
df.to_csv("results/token_alignment.csv", index=False)
pd.set_option("display.width", 200)
print(df.round(3).to_string(index=False))
for t, g in df[df.placement != "none"].groupby("target"):
    print(t, "Spearman(entropy, accuracy) across placements:", round(spearmanr(g.entropy, g.accuracy)[0], 3),
          "| entropy picks block", g.placement.values[g.entropy.values.argmin()], "acc", round(g.accuracy.values[g.entropy.values.argmin()], 3),
          "| best", round(g.accuracy.max(), 3))
