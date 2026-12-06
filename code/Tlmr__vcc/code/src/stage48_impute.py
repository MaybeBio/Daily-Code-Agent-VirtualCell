"""Fill the genes the primary screen never reads, L1000-style.

The K562 screen reports 7,093 of the 9,923 genes the scorer can call in
context A. The remaining 2,830 are pinned at "no change" for every target. Two
ways to give them a value, and they use different information:

  copy    take that target's measured value from a genome-wide screen
  impute  learn, from a genome-wide screen, how the unread genes follow the
          read ones, then apply that map to the K562 profile -- so the value
          still comes from the line closest to our contexts

The second is what L1000 does with its landmark genes, and what any "more genes
from other data" argument reduces to. It can be fitted on knockdowns, on drugs,
or on anything else where both halves are measured together.
"""
import argparse
import numpy as np
from pathlib import Path

PROC = Path("data/proc")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--source", default="hct116", help="pool that reads all genes")
    ap.add_argument("--primary", default="gwps", help="pool with the gene gap")
    ap.add_argument("--rank", type=int, default=128)
    ap.add_argument("--lam", type=float, default=1e-1)
    ap.add_argument("--out", default="gwps_imputed")
    a = ap.parse_args()

    P = np.load(PROC / f"bulk_profiles_{a.primary}.npz", allow_pickle=True)
    S = np.load(PROC / f"bulk_profiles_{a.source}.npz", allow_pickle=True)
    pg = P["genes"].astype(str); sg = S["genes"].astype(str)
    sgi = {g: i for i, g in enumerate(sg)}
    read = [g for g in pg if g in sgi]                 # genes both pools carry
    unread = [g for g in sg if g not in set(pg)]       # genes only the source reads
    print(f"{a.primary}: {len(pg)} genes | {a.source}: {len(sg)} | "
          f"shared {len(read)} | source-only {len(unread)}")

    xi = np.array([sgi[g] for g in read]); yi = np.array([sgi[g] for g in unread])
    L = S["logfc"]
    X = L[:, xi].astype(np.float64)
    Y = L[:, yi].astype(np.float64)
    n = len(X)
    rng = np.random.default_rng(0)
    perm = rng.permutation(n)
    tr, te = perm[: int(0.8 * n)], perm[int(0.8 * n):]
    Xc = X[tr] - X[tr].mean(0)
    Yc = Y[tr] - Y[tr].mean(0)
    K = Xc @ Xc.T
    lam = a.lam * np.trace(K) / len(Xc)
    B = np.linalg.solve(K + lam * np.eye(len(Xc)), Yc)
    U, sv, Vt = np.linalg.svd(K @ B, full_matrices=False)
    r = min(a.rank, len(sv))
    Vr = Vt[:r]
    print(f"  fitted on {len(tr)} perturbations, rank {r}")

    def predict(Xnew):
        Z = (Xnew - X[tr].mean(0)) @ Xc.T
        return ((Z @ B) @ Vr.T) @ Vr + Y[tr].mean(0)

    pred = predict(X[te])
    ss = 1 - ((Y[te] - pred) ** 2).sum() / ((Y[te] - Y[tr].mean(0)) ** 2).sum()
    zero = 1 - ((Y[te] - Y[tr].mean(0)) ** 2).sum() / ((Y[te] - Y[tr].mean(0)) ** 2).sum()
    sign = (np.sign(pred) == np.sign(Y[te])).mean()
    print(f"  held-out perturbations: R2 {ss:+.4f} (mean profile = {zero:+.4f}), "
          f"sign agreement {sign:.4f}")

    # now apply the map to the primary pool's own profiles
    ppos = {g: i for i, g in enumerate(pg)}
    xcol = np.array([ppos[g] for g in read])
    Xp = P["logfc"][:, xcol].astype(np.float64)
    Yp = predict(Xp)
    genes = list(pg) + unread
    out = np.concatenate([P["logfc"], Yp.astype(np.float32)], axis=1)
    np.savez(PROC / f"bulk_profiles_{a.out}.npz", perts=P["perts"], genes=np.array(genes),
             logfc=out)
    print(f"  wrote bulk_profiles_{a.out}.npz: {out.shape[0]} targets x {out.shape[1]} genes")


if __name__ == "__main__":
    main()
