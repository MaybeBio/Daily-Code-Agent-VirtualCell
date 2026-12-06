"""
Stage 15 -- pseudobulk profiles from the Replogle BULK files, as a lookup pool.

The Stage 14 review found that a kNN over measured profiles beats the model.
This asks the sharper question: for a challenge target, is the gene ITSELF
already measured in a public screen? Counting against `pert_counts.csv`:

    K562 gwps (genome-wide)   9,866 genes   covers 272 / 300 targets
    K562 essential            2,057 genes   covers   0 / 300
    RPE1 essential            2,393 genes   covers   0 / 300

So the challenge deliberately picked genes the ESSENTIAL screens do not carry,
and this whole track has been training on the wrong gene population -- 2,057
essential genes to predict 300 mostly non-essential ones. The genome-wide
screen carries 272 of them directly.

That makes the strongest available predictor a lookup, not a model: take the
gene's own measured response in K562 gwps and transfer it to the target
context. This module builds those profiles. Each bulk file is already
pseudobulk per perturbation; the profile is log2((x + eps) / (mean of that
file's own non-targeting rows + eps)), in the file's own gene space.

Run: python -m src.stage15_bulk_profiles
"""
import json
from pathlib import Path

import anndata as ad
import h5py
import numpy as np

RAW = Path("data/raw/replogle2022")
PROC = Path("data/proc")
REPORTS = Path("reports")
EPS = 0.1
FILES = {"gwps": "K562_gwps_raw_bulk_01", "rpe1": "rpe1_raw_bulk_01",
         "k562e": "K562_essential_raw_bulk_01"}
MIN_CELLS = 20


def build(tag: str, stem: str) -> dict:
    with h5py.File(RAW / f"{stem}.h5ad", "r") as h:
        obs = ad.io.read_elem(h["obs"])
        var = ad.io.read_elem(h["var"])
        X = np.asarray(h["X"][:], dtype=np.float64)
    genes = np.asarray(var["gene_name"].astype(str))
    tgt = np.array([str(i).split("_")[1] if "_" in str(i) else str(i) for i in obs.index])
    n_cells = obs["num_cells_filtered"].to_numpy() if "num_cells_filtered" in obs else \
        np.full(len(tgt), np.nan)
    is_ntc = tgt == "non-targeting"
    ntc = X[is_ntc].mean(0)
    keep = (~is_ntc) & (np.nan_to_num(n_cells, nan=MIN_CELLS) >= MIN_CELLS)
    L = np.log2((X[keep] + EPS) / (ntc + EPS)).astype(np.float32)
    perts = tgt[keep]
    # several guides per gene in some files: average them into one profile
    uniq = np.array(sorted(set(perts)))
    pos = {g: i for i, g in enumerate(uniq)}
    out = np.zeros((len(uniq), L.shape[1]), dtype=np.float32)
    cnt = np.zeros(len(uniq))
    w = np.nan_to_num(n_cells[keep], nan=1.0)
    for i, p in enumerate(perts):
        out[pos[p]] += L[i] * w[i]
        cnt[pos[p]] += w[i]
    out /= np.maximum(cnt, 1e-9)[:, None]
    np.savez_compressed(PROC / f"bulk_profiles_{tag}.npz", perts=uniq, genes=genes,
                        logfc=out, n_cells=cnt)
    return {"tag": tag, "perturbed_genes": int(len(uniq)), "genes": int(len(genes)),
            "ntc_rows": int(is_ntc.sum()),
            "median_abs_logfc": round(float(np.median(np.abs(out))), 4),
            "rms_logfc": round(float(np.sqrt((out ** 2).mean())), 4)}


def main():
    import pandas as pd
    targets = set(pd.read_csv("data/raw/pert_counts.csv")["target_gene"].astype(str))
    rows = []
    for tag, stem in FILES.items():
        r = build(tag, stem)
        z = np.load(PROC / f"bulk_profiles_{tag}.npz", allow_pickle=True)
        r["covers_challenge_targets"] = int(len(targets & set(z["perts"].astype(str))))
        rows.append(r)
        print(r, flush=True)
    with open(REPORTS / "stage15_bulk_profiles.json", "w") as fh:
        json.dump(rows, fh, indent=1)
    print("wrote reports/stage15_bulk_profiles.json")


if __name__ == "__main__":
    main()
