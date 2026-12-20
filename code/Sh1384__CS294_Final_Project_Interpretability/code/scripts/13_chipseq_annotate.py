"""ChIP-seq reference, step A2 (CPU): annotate every dictionary feature with ChIP-seq target sets.

Same gene-loading logic as scripts/03_select_annotate.py (TRAIN cells only): per-cell feature activity (mean token
encoding) -> Pearson r with log-normalised expression of genes detected in >= 1 % of train cells -> oriented towards
the activated state (sign from <dict>.features.parquet) -> top-100 genes (`up` side, as 03) and bottom-100 genes
(`dn` side = genes that go with the resting-oriented end of the feature) -> hypergeometric enrichment for each
ChIP-seq target set (D.load_chipseq_targets), BH-FDR over alive features x TFs within a dictionary and side.
Dictionaries: pca, ica, sae_s0..4, random, random_cov (16 each, as fitted) plus two larger nulls generated here,
random256 / random_cov256 (256 unit directions, isotropic / drawn from the train token covariance; linear encode).
Writes results/chipseq/annot_L<layer>/<dict>.parquet (one row per feature); for any --run other than tcell_scgpt
results/chipseq/<run>/annot_L<layer>/ (--out_tag overrides the sub-directory).
    sbatch --job-name=cs_chipA2 scripts/slurm/cpu.sbatch scripts/13_chipseq_annotate.py --layer 7
"""
import argparse
import os

import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch
from scipy import stats

from scsteer import data as D
from scsteer.common import load_dataset
from scsteer.dictionaries import Dictionary
from scsteer.metrics import auroc_features

p = argparse.ArgumentParser()
p.add_argument("--run", default="tcell_scgpt")
p.add_argument("--dataset", default="tcell")
p.add_argument("--layer", type=int, required=True)
p.add_argument("--top_genes", type=int, default=100)
p.add_argument("--n_null", type=int, default=256)
p.add_argument("--root", default="results")
p.add_argument("--out_tag", default=None, help="output dir = results/chipseq/<out_tag>/annot_L<layer>; default: "
               "results/chipseq/annot_L<layer> for --run tcell_scgpt (original paths), <run> for any other run")
a = p.parse_args()
torch.set_num_threads(16)

src = f"{a.root}/acts/{a.run}"
ddir = f"{a.root}/dicts/{a.run}/L{a.layer}_token"
otag = a.out_tag if a.out_tag is not None else ("" if a.run == "tcell_scgpt" else a.run)
out = f"{a.root}/chipseq/" + (f"{otag}/" if otag else "") + f"annot_L{a.layer}"
os.makedirs(out, exist_ok=True)
meta = pd.read_parquet(f"{src}/meta.parquet")
N = len(meta)
tr = (meta["split"] == "train").values
y = meta["y"].values

ad = load_dataset(a.dataset)
X = ad.X[meta["adata_idx"].values].tocsr().astype(np.float32)
lib = np.asarray(X.sum(1)).ravel()
X = sp.diags(1e4 / np.maximum(lib, 1)) @ X
X.data = np.log1p(X.data)
genes = np.array(ad.var_names)
det = np.asarray((X[tr] > 0).mean(0)).ravel()
gk = det >= 0.01
gsel = genes[gk]
G = len(gsel)

T = np.load(f"{src}/tok_L{a.layer}.npy", mmap_mode="r")
tc = np.load(f"{src}/tok_cell.npy")
cnt = np.bincount(tc, minlength=N).astype(np.float32)
M = sp.csr_matrix((1.0 / np.maximum(cnt[tc], 1), (tc, np.arange(len(tc)))), shape=(N, len(tc)))
has = cnt > 0
t = tr & has
Xz = X[t][:, gk].toarray()
Xz = (Xz - Xz.mean(0)) / (Xz.std(0) + 1e-6)
print("expr (train cells x genes)", Xz.shape, flush=True)

sets, cmeta = D.load_chipseq_targets(with_meta=True)
gi = {g: i for i, g in enumerate(gsel)}
set_idx = {k: np.array([gi[g] for g in v if g in gi]) for k, v in sets.items()}
tfs = list(set_idx)
print("ChIP sets, genes in the expressed universe (G=%d):" % G, {k: len(v) for k, v in set_idx.items()}, flush=True)


def bh(pv):
    pv = np.asarray(pv, float).ravel()
    o = np.argsort(pv)
    r = pv[o] * len(pv) / (np.arange(len(pv)) + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]
    q = np.empty(len(pv))
    q[o] = np.minimum(r, 1)
    return q


# cell-mean token residual and token covariance (for the generated null dictionaries)
Dm = T.shape[1]
Cm = np.zeros((N, Dm), np.float32)
S2, s1, n_tr_tok = np.zeros((Dm, Dm)), np.zeros(Dm), 0
ch = 100000
for i in range(0, T.shape[0], ch):
    x = np.asarray(T[i:i + ch], dtype=np.float32)
    Cm += M[:, i:i + ch] @ x
    m = tr[tc[i:i + ch]]
    xt = x[m].astype(np.float64)
    S2 += xt.T @ xt
    s1 += xt.sum(0)
    n_tr_tok += len(xt)
cov = S2 / n_tr_tok - np.outer(s1 / n_tr_tok, s1 / n_tr_tok)
w, V = np.linalg.eigh(cov)
cov_sqrt = (V * np.sqrt(np.maximum(w, 0))).astype(np.float32)


def cell_activity(d: Dictionary) -> np.ndarray:
    o = np.zeros((N, d.n_features), np.float32)
    for i in range(0, T.shape[0], ch):
        o += M[:, i:i + ch] @ d.encode(np.asarray(T[i:i + ch], dtype=np.float32))
    return o


names = ["pca", "ica"] + [f"sae_s{i}" for i in range(5)] + ["random", "random_cov", f"random{a.n_null}", f"random_cov{a.n_null}"]
for name in names:
    if name in (f"random{a.n_null}", f"random_cov{a.n_null}"):
        rng = np.random.default_rng(100 + ("cov" in name))
        W = rng.standard_normal((a.n_null, Dm)).astype(np.float32)
        if "cov" in name:
            W = W @ cov_sqrt.T
        W /= np.linalg.norm(W, axis=1, keepdims=True)
        A = Cm @ W.T
        au = auroc_features(A[t], y[t])
        sign = np.where(au >= 0.5, 1, -1)
        alive = np.ones(a.n_null, bool)
    else:
        d = Dictionary.from_state(torch.load(f"{ddir}/{name}.pt", weights_only=False))
        A = cell_activity(d)
        fp = pd.read_parquet(f"{ddir}/{name}.features.parquet").set_index("feature")
        au = fp["auroc_train"].values
        sign = fp["sign"].values
        alive = fp["alive"].values.astype(bool)
    K = A.shape[1]
    Az = (A[t] - A[t].mean(0)) / (A[t].std(0) + 1e-9)
    L = (Az.T @ Xz) / t.sum()
    L = L * sign[:, None]
    order = np.argsort(-L, 1)
    df = pd.DataFrame(dict(dict=name, feature=np.arange(K), sign=sign, auroc_train=au, alive=alive,
                           auroc_eff=np.maximum(au, 1 - au)))
    for side, top in (("up", order[:, : a.top_genes]), ("dn", order[:, -a.top_genes:])):
        hit = np.zeros((K, G), bool)
        np.put_along_axis(hit, top, True, 1)
        P = np.ones((K, len(tfs)))
        Kov = np.zeros((K, len(tfs)), int)
        for j, tf in enumerate(tfs):
            k = hit[:, set_idx[tf]].sum(1)
            Kov[:, j] = k
            P[:, j] = stats.hypergeom.sf(k - 1, G, len(set_idx[tf]), a.top_genes)
        Q = np.ones_like(P)
        Q[alive] = bh(P[alive]).reshape(int(alive.sum()), -1)
        for j, tf in enumerate(tfs):
            df[f"k_{side}_{tf}"] = Kov[:, j]
            df[f"p_{side}_{tf}"] = P[:, j]
            df[f"q_{side}_{tf}"] = Q[:, j]
        b = P.argmin(1)
        df[f"best_tf_{side}"] = [tfs[j] for j in b]
        df[f"mlog10p_best_{side}"] = -np.log10(np.maximum(P.min(1), 1e-300))
        df[f"n_tf_sig_{side}"] = (Q < 0.05).sum(1)
        df[f"top_genes_{side}"] = [",".join(gsel[r[:15]] if side == "up" else gsel[r[::-1][:15]]) for r in top]
    df.to_parquet(f"{out}/{name}.parquet")
    al = df[df.alive]
    print(f"{name}: K={K} alive={len(al)} frac>=1 ChIP TF (up) {(al.n_tf_sig_up > 0).mean():.3f} (dn) {(al.n_tf_sig_dn > 0).mean():.3f} "
          f"median n TFs among linked (up) {al.n_tf_sig_up[al.n_tf_sig_up > 0].median()}", flush=True)
pd.Series({k: len(v) for k, v in set_idx.items()}).rename("n_in_universe").to_csv(f"{out}/set_sizes.csv")
print("DONE", out, "G", G, flush=True)
