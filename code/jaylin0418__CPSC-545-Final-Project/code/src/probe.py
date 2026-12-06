"""Linear probing harness: the same probe family on every representation.

For each representation (a baseline matrix, or one layer + pooling of a model) we
standardise features with training-split statistics and fit
  * multinomial logistic regression (L-BFGS) for categorical targets,
  * closed-form ridge regression for continuous targets,
choosing the L2 strength on the validation split from one fixed grid shared by all
representations. Scores are reported on test_id (unseen cells, seen donors) and
test_ood (unseen donors).

Targets
  celltype_l2 / celltype_l3   biological identity (macro-F1, accuracy)
  donor                        technical / individual variation (accuracy; seen donors only)
  protein                      224 surface proteins from the paired ADT modality (mean Pearson r)
  protein_resid                protein after removing the celltype_l2 mean, i.e. within-type variation
  log_ncounts / log_ngenes     sequencing-depth nuisance (R^2)
  celltype_l2_shuffled         control task: labels permuted, measures probe memorisation

Results are appended to results/probe_results.csv; finished representations are skipped.
For every test score, 200 bootstrap resamples of the test cells (identical resamples for all
representations, so differences can be tested pairwise) are stored in results/boot/<rep>.npz.
"""
import argparse
import glob
import os

import numpy as np
import pandas as pd
import torch
from sklearn.metrics import f1_score

from common import DEV as dev, CLS_L2, fit_logreg, labels, load, pearson_cols, r2_cols, ridge, standardise

p = argparse.ArgumentParser()
p.add_argument("--data", default="data/pbmc50k.h5ad")
p.add_argument("--out", default="results/probe_results.csv")
p.add_argument("--only", default=None, help="substring filter on embedding file names")
p.add_argument("--exclude", default=None, help="skip embedding files whose name contains this substring")
p.add_argument("--emb_dir", default="emb")
p.add_argument("--boot_dir", default="results/boot")
p.add_argument("--layers", default=None, help="comma-separated layer indices to probe (default: all)")
p.add_argument("--pooling", default=None, help="probe only this pooling (mean or cls)")
p.add_argument("--skip_tasks", default="", help="comma-separated task names to leave out")
args = p.parse_args()

SEED = 0
D = load(args.data, backed="r")
obs, S = D.obs, D.S
rng = np.random.default_rng(SEED)

N_BOOT = 200
g = torch.Generator().manual_seed(SEED)
BOOT = {s: torch.randint(len(S[s]), (N_BOOT, len(S[s])), generator=g).to(dev) for s in ["test_id", "test_ood"]}


def boot_macro_f1_acc(y, yhat, split):
    """Bootstrap macro-F1 / accuracy over test cells; y < 0 marks cells whose class is absent from training."""
    y, yhat = torch.as_tensor(y, device=dev), torch.as_tensor(yhat, device=dev)
    C = int(max(y.max(), yhat.max())) + 1
    f1s, accs = [], []
    for idx in BOOT[split]:
        yt, yp = y[idx], yhat[idx]
        ok = yt >= 0
        yt, yp = yt[ok], yp[ok]
        conf = torch.bincount(yt * C + yp, minlength=C * C).view(C, C).float()
        tp, support, predicted = conf.diag(), conf.sum(1), conf.sum(0)
        present = (support + predicted) > 0
        f1 = 2 * tp / (support + predicted).clamp(min=1)
        f1s.append(f1[present].mean().item()); accs.append((tp.sum() / conf.sum()).item())
    return np.array(f1s), np.array(accs)


cat_targets = {name: labels(obs[col], S["train"])[0]
               for name, col in [("celltype_l2", "celltype.l2"), ("celltype_l3", "celltype.l3"), ("donor", "donor")]}
shuf = cat_targets["celltype_l2"].copy()
for s in S.values():  # permute labels within each split: class frequencies preserved, signal removed
    shuf[s] = rng.permutation(shuf[s])
cat_targets["celltype_l2_shuffled"] = shuf

reg_targets = {
    "protein": D.P,
    "protein_resid": D.Pr,
    "log_ncounts": obs["log_ncounts"].values.astype(np.float32)[:, None],
    "log_ngenes": obs["log_ngenes"].values.astype(np.float32)[:, None],
}


for t in filter(None, args.skip_tasks.split(",")):
    cat_targets.pop(t, None); reg_targets.pop(t, None)


def probe_cat(X, y, name, boot):
    rows = []
    ok = {s: i[y[i] >= 0] for s, i in S.items()}
    if name == "donor":  # held-out donors have no label among the training classes
        ok["test_ood"] = ok["test_ood"][:0]
    n_cls = int(y.max()) + 1
    best = None
    for l2 in CLS_L2:  # kept explicit (rather than common.fit_cls) because the predictions of every split are stored
        W, b = fit_logreg(X[ok["train"]], y[ok["train"]], n_cls, l2)
        pred = lambda s: (X[ok[s]] @ W + b).argmax(1).cpu().numpy()
        val = f1_score(y[ok["val"]], pred("val"), average="macro")
        if best is None or val > best[0]:
            best = (val, l2, {s: pred(s) for s in ok if len(ok[s])}, (W, b))
    _, l2, preds, (W, b) = best
    for s in BOOT:
        if len(ok[s]):
            f1s, accs = boot_macro_f1_acc(y[S[s]], (X[S[s]] @ W + b).argmax(1), s)
            boot[f"{name}|{s}|macro_f1"], boot[f"{name}|{s}|accuracy"] = f1s, accs
    for s, yh in preds.items():
        rows.append((name, s, "macro_f1", f1_score(y[ok[s]], yh, average="macro")))
        rows.append((name, s, "accuracy", float((yh == y[ok[s]]).mean())))
    rows.append((name, "val", "best_l2", l2))
    return rows


def probe_reg(X, Y, name, boot):
    Y = torch.as_tensor(Y, device=dev)
    W, ymu, lam = ridge(X, Y, S["train"], S["val"])
    rows = [(name, "val", "best_l2", lam)]
    for s in ["train", "val", "test_id", "test_ood"]:
        yh, yt = X[S[s]] @ W + ymu, Y[S[s]]
        rows.append((name, s, "pearson", pearson_cols(yh, yt).mean().item()))
        rows.append((name, s, "r2", r2_cols(yh, yt).mean().item()))
        if s in BOOT:
            pe, rr = [], []
            for idx in BOOT[s]:
                a, b_ = yh[idx], yt[idx]
                pe.append(pearson_cols(a, b_).mean().item())
                rr.append(r2_cols(a, b_).mean().item())
            boot[f"{name}|{s}|pearson"], boot[f"{name}|{s}|r2"] = np.array(pe), np.array(rr)
    return rows


def run_rep(x, rep):
    X = standardise(x, S["train"])
    rows, boot = [], {}
    for name, y in cat_targets.items():
        rows += probe_cat(X, y, name, boot)
    for name, Y in reg_targets.items():
        rows += probe_reg(X, Y, name, boot)
    os.makedirs(args.boot_dir, exist_ok=True)
    np.savez_compressed(f"{args.boot_dir}/{rep}.npz", **boot)
    return rows


done = set()
if os.path.exists(args.out):
    done = set(pd.read_csv(args.out)["rep"].unique())


def save(rep, model, pooling, layer, dim, rows):
    df = pd.DataFrame(rows, columns=["task", "split", "metric", "value"])
    df.insert(0, "dim", dim); df.insert(0, "layer", layer); df.insert(0, "pooling", pooling)
    df.insert(0, "model", model); df.insert(0, "rep", rep)
    df.to_csv(args.out, mode="a", header=not os.path.exists(args.out), index=False)


LAYERS = None if args.layers is None else {int(x) for x in args.layers.split(",")}
for f in sorted(glob.glob(f"{args.emb_dir}/*.npy")):
    base = os.path.basename(f)[:-4]
    if args.only and args.only not in base:
        continue
    if args.exclude and args.exclude in base:
        continue
    E = np.load(f, mmap_mode="r")
    if E.ndim == 2:
        if base in done:
            continue
        save(base, base.replace("base_", ""), "none", -1, E.shape[1], run_rep(E, base))
        print("done", base, flush=True)
    else:
        model, pooling = base.rsplit("_", 1)
        if args.pooling and pooling != args.pooling:
            continue
        for l in range(E.shape[1]):
            rep = f"{base}_L{l}"
            if rep in done or (LAYERS is not None and l not in LAYERS):
                continue
            save(rep, model, pooling, l, E.shape[2], run_rep(E[:, l], rep))
            print("done", rep, flush=True)
