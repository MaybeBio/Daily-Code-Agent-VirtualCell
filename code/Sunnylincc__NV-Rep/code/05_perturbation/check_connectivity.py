# -*- coding: utf-8 -*-
r"""
check_connectivity.py  ->  connectivity_check.csv

The knockdown is propagated to every gene co-varying with the target at |r| >= 0.2,
so a gene with many co-varying partners moves more of the transcriptome and can shift
the axis further for that reason alone. The null genes are matched on mean expression
and detection, not on how many partners they have. This asks whether the large
predicted shift of the focus gene is explained by its connectivity.

Three questions.
  1. How many partners does each candidate have, against its own 100 null genes.
  2. Among those null genes, does the shift track the partner count.
  3. Once that relationship is taken out, is the candidate still an outlier.

The null genes are redrawn with the same generator and the same loop order as the
run, so they are the identical genes, and their shifts are read back from the saved
null file in the same order.

"""
import os, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))   # repository root
os.environ.setdefault("NVREP_UPLOADS", os.path.join(ROOT, "data"))
os.environ.setdefault("NTHREADS", "4")
sys.path.insert(0, HERE)
sys.path.insert(0, ROOT)

import numpy as np, pandas as pd

_argv = sys.argv; sys.argv = [sys.argv[0]]
exec(open(os.path.join(HERE, "perturb.py")).read().split("# models")[0])
sys.argv = _argv
print(f"loaded, {Ld.shape[0]} cells x {Ld.shape[1]} genes, {len(tgt)} target cells\n", flush=True)

CANDS = [g.upper() for g in CFG["candidates"]]
N_NULL_G = 100
RESC = np.where(~is_sus)[0]
q90_res = np.quantile(Ld[RESC], 0.9, axis=0)

def n_partners(j):
    return len(propagate(j)[0])

def perturb_cells(j, target_value=None):
    P = Ld[tgt].copy()
    d = (-P[:, j]) if target_value is None else np.clip(target_value - P[:, j], 0, None)
    if not np.any(d):
        return None
    return P   # only used here to reproduce which nulls were skipped

mu = Ld[tgt].mean(0); det = (Ld[tgt] > 0).mean(0)
dec = pd.qcut(pd.Series(mu).rank(method="first"), 10, labels=False).values
qui = pd.qcut(pd.Series(det).rank(method="first"), 5, labels=False).values

def pool(j):
    p = np.where((dec == dec[j]) & (qui == qui[j]) & (np.arange(len(mu)) != j))[0]
    if len(p) < N_NULL_G:
        allg = np.arange(len(mu)); allg = allg[allg != j]
        p = allg[np.argsort(np.abs(mu[allg] - mu[j]))[:200]]
    return p

nullshift = pd.read_csv(os.path.join(HERE, "cand_ko_oe_null_50seeds.csv"))
main = pd.read_csv(os.path.join(HERE, "cand_ko_oe_50seeds.csv"))

rng = np.random.default_rng(7)          # same generator and order as the run
rows, t0 = [], time.time()
for g in CANDS:
    j = gi[g]
    kc = n_partners(j)
    for mode, tv in [("KO", None), ("OE", q90_res[j])]:
        drawn = rng.choice(pool(j), N_NULL_G, replace=False)
        kept = [int(x) for x in drawn if perturb_cells(int(x), q90_res[int(x)] if mode == "OE" else None) is not None]
        sh = nullshift[(nullshift.gene == g) & (nullshift["mode"] == mode)]["shift"].to_numpy()
        obs = float(main[(main.gene == g) & (main["mode"] == mode)]["shift"].iloc[0])
        if len(kept) != len(sh):
            print(f"  {g} {mode}: redrawn {len(kept)} nulls but file has {len(sh)}, skipping alignment")
            continue
        nk = np.array([n_partners(x) for x in kept], float)
        # where the candidate sits among its nulls, by partner count and by shift
        pct_k = float((nk >= kc).mean())
        pct_s = float((sh >= obs).mean())
        # take out the partner-count trend measured on the nulls themselves
        A = np.c_[np.ones(len(nk)), nk]
        b, *_ = np.linalg.lstsq(A, sh, rcond=None)
        pred = b[0] + b[1]*kc
        resid_null = sh - (A @ b)
        resid_obs = obs - pred
        r = float(np.corrcoef(nk, sh)[0, 1]) if nk.std() > 0 else float("nan")
        pct_resid = float((resid_null >= resid_obs).mean())
        rows.append(dict(gene=g, mode=mode, partners=kc,
                         null_partners_median=float(np.median(nk)),
                         null_partners_max=float(nk.max()),
                         pct_nulls_with_more_partners=pct_k,
                         shift=obs, null_pct_shift=pct_s,
                         r_partners_vs_shift=r,
                         shift_expected_from_partners=float(pred),
                         null_pct_after_partners=pct_resid))
        print(f"  {g:9s} {mode}  partners {kc:5d} (null median {np.median(nk):6.0f}, "
              f"max {nk.max():6.0f})   r(partners,shift) {r:+.2f}   "
              f"null_pct {pct_s:.3f} -> after partners {pct_resid:.3f}", flush=True)

out = pd.DataFrame(rows)
out.to_csv(os.path.join(HERE, "connectivity_check.csv"), index=False)
print(f"\ndone in {(time.time()-t0)/60:.1f} min -> connectivity_check.csv")
print("\nnull_pct_after_partners is the fraction of null genes whose shift exceeds the\n"
      "candidate's once the partner-count trend fitted on those same nulls is removed.\n"
      "If it stays low for the focus gene, connectivity does not explain the result.")
