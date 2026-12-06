"""Pseudobulk bench in the scorer's own space, against a cell-level truth.

The lfc-space bench (stage57/69) scores pools against a screen's log-fold-change
profile on expressed genes; it rated panel whitening +0.023 pds, and the H1 cell
harness then read it as a loss. This scores what cell-eval2 reads instead:
truth b_q = log1p(TS * P_q / sum P_q) - b_ctrl from the real cells' summed counts
(all genes, panel targets removed for pds), and our exact-bulk pseudobulk
computed analytically, b_p = log1p(TS * cm * 2^(1.3 s L_p) / sum) - b_ctrl, cm the
reference control composition. Reported per pool: pds, the stacked cosine
cos = sum<d,delta> / (|D| |Delta|) (what the mse member is linear in below the
credit cap, Part 15.3) and the spread B at scale s (what sets the cap).

    python -m src.stage78_scorer_bench REAL_H5AD SCALE POOL[@KAPPA] [POOL ...]
"""
import sys
import collections
import numpy as np
import anndata as ad
import scipy.sparse as sp
from src.stage57_h1_bench import pds

TS = 5e4


def truth(real):
    a = ad.read_h5ad(real, backed="r")
    col = [c for c in a.obs.columns if "target" in c][0]
    lab = a.obs[col].astype(str).values
    G = np.asarray(a.var_names).astype(str)
    idx = collections.defaultdict(list)
    for i, l in enumerate(lab):
        idx[l].append(i)

    def gsum(ix):
        ix = np.array(ix); out = np.zeros(len(G))
        for lo in range(0, len(ix), 2000):
            out += np.asarray(sp.csr_matrix(a.X[ix[lo:lo + 2000]]).sum(0)).ravel()
        return out
    ctrl = gsum(idx["non-targeting"])
    bc = np.log1p(TS * ctrl / ctrl.sum())
    targets = sorted(t for t in idx if t != "non-targeting")
    T = np.array([np.log1p(TS * (s := gsum(idx[t])) / s.sum()) - bc for t in targets])
    return G, targets, T, ctrl / ctrl.sum(), bc


def predict(pool, G, targets, cm, bc, scale, ps=1.3, kappa=0.0):
    d = np.load(f"data/proc/bulk_profiles_{pool}.npz", allow_pickle=True)
    BL = d["logfc"]
    bpos = {p: i for i, p in enumerate(d["perts"].astype(str))}
    gi = {g: i for i, g in enumerate(d["genes"].astype(str))}
    c = np.array([gi.get(g, -1) for g in G]); ok = c >= 0
    L = np.zeros((len(targets), len(G)))
    for i, t in enumerate(targets):
        if t in bpos:
            L[i, ok] = np.nan_to_num(BL[bpos[t]][c[ok]])
    if kappa > 0:                      # down-weight genes the truth measures noisily (low TS * cm)
        x = TS * cm
        L = L * (x / (x + kappa))[None, :]
    P = cm[None, :] * np.exp2(np.clip(L * ps * scale, -6, 6))
    return np.log1p(TS * P / P.sum(1, keepdims=True)) - bc


if __name__ == "__main__":
    real, scale, pools = sys.argv[1], float(sys.argv[2]), sys.argv[3:]
    G, targets, T, cm, bc = truth(real)
    keep = np.array([g not in set(targets) for g in G])
    print(f"{real}: {len(targets)} targets, {len(G)} genes, scale {scale}")
    base = None
    for pn in pools:
        kappa, gam = 0.0, None
        if "^" in pn:                  # POOL^GAMMA: rows rescaled by |row|^(gamma-1), total energy kept
            pn, gam = pn.split("^"); gam = float(gam)
        if "@" in pn:                  # POOL@KAPPA: expression weighting (see predict)
            pn, kappa = pn.split("@"); kappa = float(kappa)
        B = predict(pn, G, targets, cm, bc, scale, kappa=kappa)
        if gam is not None:
            nr = np.linalg.norm(B, axis=1)
            if gam == 0:               # oracle: amplitude proportional to <u_p, truth_p>
                w = np.maximum((B * T).sum(1) / np.maximum(nr, 1e-12), 0) / np.maximum(nr, 1e-12)
            else:
                w = np.maximum(nr, 1e-12) ** (gam - 1)
            w *= np.sqrt((nr ** 2).sum() / max(((w * nr) ** 2).sum(), 1e-12))
            B = B * w[:, None]
            pn = f"{pn}^{gam:g}"
        X, Y = B[:, keep], T[:, keep]
        cos = (B * T).sum() / np.sqrt((B * B).sum() * (T * T).sum())
        v = pds(X, Y)
        spread = ((B - B.mean(0)) ** 2).sum() / len(G)
        if base is None:
            base = (v, cos)
        print(f"  {pn + (f'@{kappa:g}' if kappa else ''):14s} pds {v.mean():.4f} (Δ {v.mean() - base[0].mean():+.4f})  cos {cos:.4f} "
              f"({(cos / base[1] - 1) * 100:+.1f}%)  B/G {spread:.4f}")
