"""Which of our predicted genes are we actually right about?

`fid` is k / max(n_pred, n_real): a submission is paid for the share of the
genes it calls that move the right way, and charged for calling fewer than the
reference found. Our raw `fid` on the leaderboard is 0.498 -- a coin flip --
because we call thousands of genes at chance precision. The fix is selection:
call about as many genes as the reference does, and choose the ones we are
right about.

This fits that chooser. For every (target, gene) pair the label is whether the
transferred K562 sign matches the line's measured sign; the features are things
we know WITHOUT the answer, so the model can be applied to the challenge. It is
trained on one line and tested on the other, because that is how it will be
used.
"""
import sys
import numpy as np
import pandas as pd
import polars as pl
import anndata as ad
import scipy.sparse as sp

TRAIN, TEST = (sys.argv[1], sys.argv[2]) if len(sys.argv) > 2 else ("hepg2", "jurkat")

z = np.load("data/proc/bulk_profiles_gwps.npz", allow_pickle=True)
kp = {p: i for i, p in enumerate(z["perts"].astype(str))}
kg = z["genes"].astype(str)
kgi = {g: i for i, g in enumerate(kg)}
KL = z["logfc"].astype(np.float32)
kabs = np.abs(KL).mean(0)                       # how loud a gene is across all K562 perturbations
kvar = KL.std(0)


def table(line):
    run = f"data/proc/ce2/{line}_run_ce2_s1.0"
    R = pl.read_parquet(f"{run}/de_real.parquet").filter(pl.col("p_adj") < 0.05)
    A = ad.read_h5ad(f"data/proc/submission/real_{line}_k100_ce2_s1.0.h5ad")
    genes = A.var_names.astype(str).to_numpy()
    ctrl = sp.csr_matrix(A[A.obs.target_gene == "non-targeting"].X).toarray().astype(np.float32)
    cpm = ctrl * (1e6 / np.maximum(ctrl.sum(1, keepdims=True), 1))
    expr = np.log10(cpm.mean(0) + 1)
    cv = cpm.std(0) / (cpm.mean(0) + 1e-9)
    epos = {g: i for i, g in enumerate(genes)}
    rows = []
    for t, f, v in R.select(["target", "feature", "log2_fold_change"]).iter_rows():
        if t not in kp or f not in kgi or f not in epos or v == 0:
            continue
        p = KL[kp[t], kgi[f]]
        if p == 0:
            continue
        j = epos[f]
        rows.append((t, f, abs(p), np.sign(p) == np.sign(v), expr[j], cv[j],
                     kabs[kgi[f]], kvar[kgi[f]], abs(v)))
    d = pd.DataFrame(rows, columns=["target", "gene", "apred", "ok", "expr", "cv",
                                    "kabs", "kvar", "areal"])
    d["expr_pct"] = d["expr"].rank(pct=True)
    d["apred_pct"] = d["apred"].rank(pct=True)
    d["spec"] = d["apred"] / (d["kabs"] + 1e-9)     # loud FOR THIS TARGET, not loud in general
    d["spec_pct"] = d["spec"].rank(pct=True)
    return d


tr, te = table(TRAIN), table(TEST)
print(f"train {TRAIN}: {len(tr):,} pairs, base accuracy {tr.ok.mean():.4f}")
print(f"test  {TEST}: {len(te):,} pairs, base accuracy {te.ok.mean():.4f}")

from sklearn.linear_model import LogisticRegression
F = ["expr_pct", "apred_pct", "spec_pct", "cv", "kvar"]
m = LogisticRegression(max_iter=2000).fit(tr[F], tr.ok)
te = te.assign(p_ok=m.predict_proba(te[F])[:, 1])
print("  coefficients:", dict(zip(F, np.round(m.coef_[0], 3))))

print(f"\nprecision of the top-K genes per target, {TEST}, chooser trained on {TRAIN}")
print(f"{'K':>6}{'by |pred lfc|':>16}{'by expression':>16}{'by the model':>15}")
for K in (20, 50, 100, 200, 500):
    a = b = c = n = 0
    for t, g in te.groupby("target"):
        if len(g) < K:
            continue
        a += g.nlargest(K, "apred").ok.mean()
        b += g.nlargest(K, "expr").ok.mean()
        c += g.nlargest(K, "p_ok").ok.mean()
        n += 1
    if n:
        print(f"{K:6d}{a/n:16.4f}{b/n:16.4f}{c/n:15.4f}   ({n} targets)")
