"""Per-cell early exit on frozen scFMs (Supplementary Figure S4, Table S6).

Per-layer cell-type (l2) linear probes are trained on the training split (mean pooling). Two exit rules are swept
to trace compute against accuracy on unseen donors:

  fixed        every cell leaves at layer k
  confidence   first layer whose probe max-probability >= tau

Risk control (in the spirit of Jazbec et al. 2024 "Fast yet Safe" / SAFE-KD 2026): on the validation split
(seen donors) we pick the most aggressive confidence threshold whose 90 % upper confidence bound on the
disagreement with the full-depth prediction is <= EPS. Disagreement needs no labels. The calibrated threshold
is then applied unchanged to exchangeable cells (test_id), unseen donors (test_ood) and the same cells at
50 / 25 / 10 % sequencing depth, where exchangeability is broken by construction.

Writes results/exit_policy_curves.csv and results/exit_risk_control.csv.
"""
import numpy as np
import pandas as pd
import torch
from scipy.stats import beta
from sklearn.metrics import f1_score

from common import DEV as dev, FRACS, MODELS, fit_logreg, load

EPS, DELTA = 0.02, 0.10
D = load(backed="r")
S, y = D.S, D.y
thin_cells = np.load("data/thin/cell_index.npy")
old = pd.read_csv("results/probe_results.csv")
best_l2 = old[(old.task == "celltype_l2") & (old.metric == "best_l2")].drop_duplicates("rep").set_index("rep").value


def first_true(ok):
    """ok: (L, n) bool; index of the first True per column, last layer if none."""
    ok = ok.copy()
    ok[-1] = True
    return ok.argmax(0)


def score(ex, pred, yt):
    ar = np.arange(pred.shape[1])
    ph, v = pred[ex, ar], yt >= 0
    return dict(mean_exit_layer=ex.mean(), accuracy=(ph == yt)[v].mean(), macro_f1=f1_score(yt[v], ph[v], average="macro"),
                disagree_with_full=(ph != pred[-1]).mean())


def ucb(k, n):  # Clopper-Pearson upper bound
    return 1.0 if k >= n else beta.ppf(1 - DELTA, k + 1, n - k)


curves, risk = [], []
for m in MODELS:
    E = np.load(f"emb/{m}_mean.npy", mmap_mode="r")
    T = {f: np.load(f"emb_thin/{m}_thin{f}_mean.npy", mmap_mode="r") for f in FRACS}
    L = E.shape[1]
    sets = {"val": (S["val"], None), "test_id": (S["test_id"], None), "test_ood": (S["test_ood"], None)}
    sets.update({f"depth_{f}": (thin_cells, f) for f in FRACS})
    conf = {k: np.zeros((L, len(v[0])), np.float32) for k, v in sets.items()}  # per-layer probe confidence
    pred = {k: np.zeros((L, len(v[0])), np.int64) for k, v in sets.items()}   # and prediction
    for l in range(L):
        F = torch.as_tensor(np.asarray(E[:, l], dtype=np.float32), device=dev)
        mu, sd = F[S["train"]].mean(0), F[S["train"]].std(0) + 1e-6
        Z = (F - mu) / sd
        # the penalty chosen by probe.py for this layer; PyTorch's default gradient tolerance, as in the reported run
        W, b = fit_logreg(Z[S["train"]], y[S["train"]], D.n_cls, float(best_l2[f"{m}_mean_L{l}"]), tolerance_grad=1e-7)
        for k, (idx, f) in sets.items():
            Zk = Z[idx] if f is None else (torch.as_tensor(np.asarray(T[f][:, l], dtype=np.float32), device=dev) - mu) / sd
            c, p = torch.softmax(Zk @ W + b, 1).max(1)
            conf[k][l], pred[k][l] = c.cpu().numpy(), p.cpu().numpy()
        del F, Z
        print(m, l, flush=True)
    yt = {k: y[idx] for k, (idx, f) in sets.items()}

    # ---- policy curves on unseen donors ----
    k = "test_ood"
    for l in range(L):
        curves.append(dict(model=m, rule="fixed", param=l, **score(np.full(len(yt[k]), l), pred[k], yt[k])))
    for tau in [0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.98, 0.99, 0.995, 0.999]:
        curves.append(dict(model=m, rule="confidence", param=tau, **score(first_true(conf[k] >= tau), pred[k], yt[k])))

    # ---- risk-controlled threshold, calibrated on seen donors ----
    taus = np.concatenate([np.linspace(0.5, 0.99, 50), [0.995, 0.998, 0.999, 0.9995, 0.9999]])
    dis = lambda k_, t: (pred[k_][first_true(conf[k_] >= t), np.arange(pred[k_].shape[1])] != pred[k_][-1])
    tau_star = 2.0  # never exit early unless some threshold passes
    for t in taus[::-1]:  # fixed-sequence testing from the safest threshold downwards
        d = dis("val", t)
        if ucb(int(d.sum()), len(d)) > EPS:
            break
        tau_star = t
    for k in ["val", "test_id", "test_ood"] + [f"depth_{f}" for f in FRACS]:
        ex = first_true(conf[k] >= tau_star)
        r = score(ex, pred[k], yt[k])
        vv = yt[k] >= 0
        risk.append(dict(model=m, eval_set=k, n_cells=len(yt[k]), tau=tau_star, target_risk=EPS, realised_risk=r["disagree_with_full"],
                         mean_exit_layer=r["mean_exit_layer"], accuracy=r["accuracy"],
                         accuracy_full_depth=(pred[k][-1] == yt[k])[vv].mean()))

pd.set_option("display.width", 250)
c = pd.DataFrame(curves); c.to_csv("results/exit_policy_curves.csv", index=False)
r = pd.DataFrame(risk); r.to_csv("results/exit_risk_control.csv", index=False)
print(c.round(3).to_string(index=False)); print(r.round(3).to_string(index=False))
