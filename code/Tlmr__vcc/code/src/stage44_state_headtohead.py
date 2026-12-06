"""Head to head: Arc's zero-shot STATE model against our lookup.

`arcinstitute/ST-SE-Replogle` ships a STATE checkpoint trained on Replogle
WITHOUT Jurkat, together with its predictions for 1,537 held-out Jurkat
perturbations -- which is exactly our setting, on the line behind context A.
This scores that prediction and ours on the same cells, the same genes and the
same metric.

The released tensors are log-normalised over 2,000 HVGs; the competition preset
scores counts, so both sides are converted the same way (expm1, scaled to a
common depth, rounded), which leaves the comparison fair whatever the
conversion does to the absolute numbers.
"""
import argparse
import numpy as np
import anndata as ad
import pandas as pd
import scipy.sparse as sp
from pathlib import Path

SRC = Path("data/raw/state_zs/jurkat/eval_best.ckpt")
OUT = Path("data/proc/submission")
CONTROL = "non-targeting"
DEPTH = 5000.0          # pseudo-count depth per cell after expm1


def to_counts(X: np.ndarray, rng) -> sp.csr_matrix:
    lin = np.expm1(np.maximum(X, 0))
    lin = lin * (DEPTH / np.maximum(lin.sum(1, keepdims=True), 1e-9))
    return sp.csr_matrix(rng.poisson(lin).astype(np.float32))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-perts", type=int, default=300)
    ap.add_argument("--cells", type=int, default=120)
    ap.add_argument("--tag", default="stz")
    a = ap.parse_args()
    rng = np.random.default_rng(0)

    genes = np.load("data/proc/state_zs_gene_names.npy", allow_pickle=True).astype(str)
    R = ad.read_h5ad(SRC / "adata_real.h5ad")
    P = ad.read_h5ad(SRC / "adata_pred.h5ad")
    lab = R.obs["gene"].astype(str).to_numpy()
    perts = [p for p in pd.unique(lab) if p != CONTROL]
    rng.shuffle(perts)
    chosen = perts[:a.n_perts]
    print(f"{R.shape[0]} cells, {len(perts)} perturbations; evaluating {len(chosen)}")

    rows, ctrl_rows = [], np.where(lab == CONTROL)[0]
    for p in chosen:
        idx = np.where(lab == p)[0]
        if len(idx) >= 20:
            rows.append(rng.choice(idx, min(a.cells, len(idx)), replace=False))
    sel = np.sort(np.concatenate(rows))
    cs = rng.choice(ctrl_rows, min(2000, len(ctrl_rows)), replace=False)
    keep = np.sort(np.concatenate([sel, cs]))
    labels = lab[keep]
    print(f"  {len(sel)} perturbed cells over {len(rows)} perturbations, {len(cs)} controls")

    Xr = np.asarray(R[keep].X, dtype=np.float32)
    Xp = np.asarray(P[keep].X, dtype=np.float32)
    # our own prediction, on the SAME basal cells: the control cells of this very
    # matrix, pushed by the K562 profile of each target
    z = np.load("data/proc/bulk_profiles_gwps.npz", allow_pickle=True)
    zp = {x: i for i, x in enumerate(z["perts"].astype(str))}
    zg = {x: i for i, x in enumerate(z["genes"].astype(str))}
    col = np.array([zg.get(g, -1) for g in genes])
    ok = col >= 0
    print(f"  {ok.sum()}/{len(genes)} of the model's genes are in the K562 readout")
    ctrl_lin = np.expm1(np.maximum(Xr[np.isin(keep, cs)], 0))
    ctrl_mean = ctrl_lin.mean(0)
    ctrl_mean = ctrl_mean / max(ctrl_mean.sum(), 1e-9)
    Xo = np.zeros_like(Xr)
    for i, p in enumerate(pd.unique(labels)):
        m = labels == p
        if p == CONTROL:
            Xo[m] = Xr[m]
            continue
        lfc = np.zeros(len(genes))
        if p in zp:
            lfc[ok] = z["logfc"][zp[p]][col[ok]]
        ratio = np.exp2(np.clip(lfc, -6, 6))
        lib = np.expm1(np.maximum(Xr[m], 0)).sum(1, keepdims=True)
        mu = (ctrl_mean[None, :] * lib) * ratio[None, :]
        Xo[m] = np.log1p(mu)

    var = pd.DataFrame(index=pd.Index(genes).astype(str))
    obs = pd.DataFrame({"target_gene": labels})
    for nm, X in (("real", Xr), ("state", Xp), ("lookup", Xo)):
        A = ad.AnnData(to_counts(X, np.random.default_rng(1)), obs=obs.copy(), var=var.copy())
        A.var_names_make_unique()
        A.obs_names = [f"c{i}" for i in range(A.n_obs)]
        f = OUT / f"{nm}_{a.tag}.h5ad"
        A.write_h5ad(f)
        print(f"  wrote {f} {A.shape}")


if __name__ == "__main__":
    main()
