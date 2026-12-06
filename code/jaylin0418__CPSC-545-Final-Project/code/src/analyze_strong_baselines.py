"""Stronger references for the two main claims: is the scFM advantage only gene coverage, width, or probe capacity?

The main harness compares 512-1280-d embeddings of all expressed genes with linear probes on 50 PCs of 2,000 HVGs.
This script adds, on the same split and with the same probes and penalty grids:
  allgenes        log-normalised expression of every gene detected in >= 0.5 % of training cells (linear probe)
  pca768_all      768 PCs of those genes, fitted on training cells (same width as Geneformer)
  pca768_all+D    the same plus log total RNA counts and log genes detected (PCA-768+D, as in analyze_protein_lodo.py)
and a non-linear probe (one hidden layer of 1024 units, early stopping on validation cells) on every representation,
so that "a linear probe on PCA" is not the only alternative to the foundation models.

Targets: cell type (l2) macro-F1 and within-type protein mean Pearson r, on held-out donors / site, and for the linear
probe also sequencing depth (log total RNA count, R^2, as in probe.py).
Writes <out>.csv (scores with bootstrap intervals) and <out>_diffs.csv (paired differences to each scFM last layer).
"""
import argparse

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from sklearn.metrics import f1_score

from common import DEV as dev, MODELS, fit_cls, load, pearson_cols, r2_cols, ridge, standardise

p = argparse.ArgumentParser()
p.add_argument("--data", default="data/pbmc50k.h5ad")
p.add_argument("--emb", default="emb")
p.add_argument("--out", default="results/strong_baselines")
args = p.parse_args()
torch.manual_seed(0)

D = load(args.data)
obs, S, y, n_cls = D.obs, D.S, D.y, D.n_cls
Pr_t = torch.as_tensor(D.Pr, device=dev)
Dp_t = torch.as_tensor(obs["log_ncounts"].values.astype(np.float32)[:, None], device=dev)

# ---- representations ----
FEATS = {}
for m, L in MODELS.items():
    FEATS[m] = np.asarray(np.load(f"{args.emb}/{m}_mean.npy", mmap_mode="r")[:, L], dtype=np.float32)
for b in ["pca50", "hvg2000"]:
    FEATS[b] = np.load(f"{args.emb}/base_{b}.npy").astype(np.float32)
X = D.ad.X.tocsr()
lib = np.asarray(X.sum(1)).ravel()
keep = np.asarray((X[S["train"]] > 0).mean(0)).ravel() >= 0.005
A = np.log1p(X[:, keep].multiply(1e4 / lib[:, None]).toarray()).astype(np.float32)
print("all-gene matrix:", A.shape, flush=True)
FEATS["allgenes"] = A
At = torch.as_tensor(A, device=dev)
mu, sd = At[S["train"]].mean(0), At[S["train"]].std(0) + 1e-6
Z = ((At - mu) / sd).clamp(-10, 10)
_, _, V = torch.pca_lowrank(Z[S["train"]], q=768, center=True, niter=4)
FEATS["pca768_all"] = ((Z - Z[S["train"]].mean(0)) @ V).cpu().numpy()
FEATS["pca768_all+D"] = np.hstack([FEATS["pca768_all"], obs[["log_ncounts", "log_ngenes"]].values.astype(np.float32)])
del At, Z, V
torch.cuda.empty_cache()


def linear_cls(Xs):
    W, b, _, _ = fit_cls(Xs, y, n_cls, S["train"], S["val"])
    with torch.no_grad():
        return (Xs[S["test_ood"]] @ W + b).argmax(1).cpu().numpy()


def linear_reg(Xs, Y):
    W, ymu, _ = ridge(Xs, Y, S["train"], S["val"])
    return Xs[S["test_ood"]] @ W + ymu


def mlp(Xs, task):
    tr = S["train"][y[S["train"]] >= 0] if task == "cls" else S["train"]
    va = S["val"][y[S["val"]] >= 0] if task == "cls" else S["val"]
    out_dim = n_cls if task == "cls" else Pr_t.shape[1]
    Y = torch.as_tensor(y, device=dev) if task == "cls" else Pr_t
    ymu = 0 if task == "cls" else Pr_t[tr].mean(0)
    best = None
    for wd in [1e-4, 1e-2]:
        torch.manual_seed(0)
        net = nn.Sequential(nn.Dropout(0.1), nn.Linear(Xs.shape[1], 1024), nn.GELU(), nn.Dropout(0.1), nn.Linear(1024, out_dim)).to(dev)
        opt = torch.optim.AdamW(net.parameters(), lr=5e-4, weight_decay=wd)
        EP = 30
        sched = torch.optim.lr_scheduler.OneCycleLR(opt, max_lr=5e-4, total_steps=EP * (len(tr) // 256 + 1))
        trt = torch.as_tensor(tr, device=dev)
        for ep in range(EP):
            net.train()
            for idx in trt[torch.randperm(len(trt), device=dev)].split(256):
                opt.zero_grad()
                o = net(Xs[idx])
                loss = nn.functional.cross_entropy(o, Y[idx]) if task == "cls" else ((o - (Y[idx] - ymu)) ** 2).mean()
                loss.backward(); opt.step(); sched.step()
            net.eval()
            with torch.no_grad():
                ov = net(Xs[va])
                if task == "cls":
                    v = f1_score(y[va], ov.argmax(1).cpu().numpy(), average="macro")
                    te = net(Xs[S["test_ood"]]).argmax(1).cpu().numpy()
                else:
                    yv = Y[va]
                    v = -((ov + ymu - yv) ** 2).sum(0).div(((yv - yv.mean(0)) ** 2).sum(0)).mean().item()
                    te = net(Xs[S["test_ood"]]) + ymu
            if best is None or v > best[0]:
                best = (v, te)
    return best[1]


te = S["test_ood"]
g = torch.Generator().manual_seed(0)
BOOT = torch.randint(len(te), (200, len(te)), generator=g)
yte = y[te]
Pte = Pr_t[te]
Dte = Dp_t[te]


def score_cls(pred, idx=None):
    yt, yp = (yte, pred) if idx is None else (yte[idx], pred[idx])
    ok = yt >= 0
    return f1_score(yt[ok], yp[ok], average="macro")


def score_reg(pred, idx=None):
    return pearson_cols(pred, Pte).mean().item() if idx is None else pearson_cols(pred[idx], Pte[idx]).mean().item()


def score_r2(pred, idx=None):
    yh, yt = (pred, Dte) if idx is None else (pred[idx], Dte[idx])
    return r2_cols(yh, yt).mean().item()


SCORE = {"celltype_f1": score_cls, "protein_resid_r": score_reg, "depth_r2": score_r2}


PRED = {}
for name, x in FEATS.items():
    Xs = standardise(x, S["train"])
    PRED[(name, "linear", "celltype_f1")] = linear_cls(Xs)
    PRED[(name, "linear", "protein_resid_r")] = linear_reg(Xs, Pr_t)
    PRED[(name, "linear", "depth_r2")] = linear_reg(Xs, Dp_t)
    PRED[(name, "mlp", "celltype_f1")] = mlp(Xs, "cls")
    PRED[(name, "mlp", "protein_resid_r")] = mlp(Xs, "reg")
    print("done", name, {k[1] + "/" + k[2]: round(SCORE[k[2]](v), 4) for k, v in PRED.items() if k[0] == name}, flush=True)
    del Xs
    torch.cuda.empty_cache()

bo = {}
for k, v in PRED.items():
    bo[k] = np.array([SCORE[k[2]](v, i.numpy() if k[2] == "celltype_f1" else i.to(dev)) for i in BOOT])
rows = [dict(rep=k[0], probe=k[1], metric=k[2], dim=FEATS[k[0]].shape[1],
             value=SCORE[k[2]](v),
             ci_lo=np.percentile(bo[k], 2.5), ci_hi=np.percentile(bo[k], 97.5)) for k, v in PRED.items()]
diffs = []
for m in MODELS:
    for k in PRED:
        if k[0] in MODELS and not (k[0] == m and k[1] == "mlp"):
            continue
        d = bo[(m, "linear", k[2])] - bo[k]
        diffs.append(dict(model=m, versus=f"{k[0]} ({k[1]})", metric=k[2], diff=d.mean(), ci_lo=np.percentile(d, 2.5), ci_hi=np.percentile(d, 97.5)))
rows, diffs = pd.DataFrame(rows), pd.DataFrame(diffs)
rows.to_csv(args.out + ".csv", index=False)
diffs.to_csv(args.out + "_diffs.csv", index=False)
pd.set_option("display.width", 200)
print(rows.pivot_table(index=["rep", "dim"], columns=["metric", "probe"], values="value").round(3).to_string())
print(diffs.round(3).to_string(index=False))
