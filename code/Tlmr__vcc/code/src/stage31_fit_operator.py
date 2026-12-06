"""Fit and store the low-rank K562 -> line transfer operator.

    lfc_line  ~  lfc_K562 . T,    T = X'(XX' + lam I)^-1 Y  truncated to rank r

Stored as the two factors of the truncated map, so applying it is two small
matrix products. Stage 30 measured what this buys, on the genes the target
line's own reference calls significant:

    fitted on K562->HepG2, applied to Jurkat : 0.762 -> 0.794  (with the raw value)
    fitted on K562->Jurkat, applied to HepG2 : 0.734 -> 0.776
    fitted on K562->Jurkat, applied to Jurkat: 0.757 -> 0.864   (same line)

so context A, which we identified as Jurkat, can use the same-line operator
while B and C use the pooled cross-line one.
"""
import sys
import numpy as np
from pathlib import Path

PROC = Path("data/proc")
RANK = 64
LAM = 1e-2


def fit(lines, out, exclude=()):
    k = np.load(PROC / "bulk_profiles_gwps.npz", allow_pickle=True)
    kp = {p: i for i, p in enumerate(k["perts"].astype(str))}
    kg = k["genes"].astype(str)
    kgi = {g: i for i, g in enumerate(kg)}
    KL = k["logfc"].astype(np.float32)

    Xs, Ys, genes = [], [], None
    for line in lines:
        f = np.load(PROC / f"bulk_profiles_{line}.npz", allow_pickle=True)
        fp = {p: i for i, p in enumerate(f["perts"].astype(str))}
        fgi = {g: i for i, g in enumerate(f["genes"].astype(str))}
        sh = [g for g in kg if g in fgi] if genes is None else [g for g in genes if g in fgi]
        if genes is None:
            genes = sh
        else:
            genes = sh
        perts = sorted((set(kp) & set(fp)) - set(exclude))
        Xs.append((line, perts, f, fp, fgi))
    # second pass on the final shared gene set
    gi_k = np.array([kgi[g] for g in genes])
    X, Y = [], []
    for line, perts, f, fp, fgi in Xs:
        gi_f = np.array([fgi[g] for g in genes])
        X.append(KL[[kp[p] for p in perts]][:, gi_k].astype(np.float64))
        Y.append(f["logfc"][[fp[p] for p in perts]][:, gi_f].astype(np.float64))
    X = np.vstack(X); Y = np.vstack(Y)
    print(f"{out}: lines {lines}, {X.shape[0]} perturbations, {len(genes)} genes")

    KK = X @ X.T
    lam = LAM * np.trace(KK) / len(X)
    B = np.linalg.solve(KK + lam * np.eye(len(X)), Y)
    P = KK @ B
    U, S, Vt = np.linalg.svd(P, full_matrices=False)
    Vr = Vt[:RANK]
    A1 = (X.T @ (B @ Vr.T)).astype(np.float32)          # genes x r
    A2 = Vr.astype(np.float32)                          # r x genes
    r2 = 1 - ((Y - (X @ X.T) @ B @ Vr.T @ Vr) ** 2).sum() / (Y ** 2).sum()
    print(f"  rank {RANK}, in-sample R2 {r2:.4f}, factors {A1.shape} x {A2.shape}")
    np.savez(PROC / out, genes=np.array(genes), A1=A1, A2=A2, rank=RANK, lines=np.array(lines))


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    ex = set()
    if len(sys.argv) > 2:
        ex = set(open(sys.argv[2]).read().split())
        print(f"excluding {len(ex)} evaluated perturbations from the fit")
        if which in ("all", "jurkat"):
            fit(["jurkat"], "transfer_op_jurkat_heldout.npz", exclude=ex)
        if which in ("all", "pooled"):
            fit(["jurkat", "hepg2"], "transfer_op_pooled_heldout.npz", exclude=ex)
        sys.exit(0)
    if which in ("all", "jurkat"):
        fit(["jurkat"], "transfer_op_jurkat.npz")
    if which in ("all", "hepg2"):
        fit(["hepg2"], "transfer_op_hepg2.npz")
    if which in ("all", "pooled"):
        fit(["jurkat", "hepg2"], "transfer_op_pooled.npz")
