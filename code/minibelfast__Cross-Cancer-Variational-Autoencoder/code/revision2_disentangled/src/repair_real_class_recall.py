"""Recompute only class-recall columns after the string/integer confusion-matrix fix."""
import argparse
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled")
sys.path.insert(0, str(BASE / "src"))
from real_common import real_input
from evaluate_real_hd import class_recall


def update(metrics_path, z, meta, method, seed, out_path):
    frame = pd.read_csv(metrics_path)
    labels = meta["Reference_CellType"].astype(str).values
    recalls = class_recall(z, labels, seed)
    prevalence = pd.Series(labels).value_counts(normalize=True)
    rare = [x for x in recalls if prevalence[x] < 0.05]
    mask = frame["method"] == method
    if not mask.any():
        raise ValueError(f"Missing metric row: {method}")
    frame.loc[mask, "macro_class_recall"] = np.mean(list(recalls.values()))
    frame.loc[mask, "min_class_recall"] = np.min(list(recalls.values()))
    frame.loc[mask, "rare_recall"] = np.mean([recalls[x] for x in rare]) if rare else np.nan
    frame.to_csv(metrics_path, index=False)
    pd.DataFrame([{"method": method, "Reference_CellType": k, "recall": v,
                   "prevalence": prevalence[k]} for k, v in recalls.items()]).to_csv(out_path, index=False)
    print(method, recalls, flush=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("cohort", choices=["validation", "discovery"])
    p.add_argument("root")
    p.add_argument("--mode", choices=["transductive", "grouped"], default="transductive")
    p.add_argument("--split-dir", default="")
    p.add_argument("--seed", type=int, default=0)
    args = p.parse_args()
    root = Path(args.root)
    a = ad.read_h5ad(real_input(args.cohort), backed="r")
    meta = a.obs.copy()
    if args.mode == "grouped":
        split = Path(args.split_dir) if args.split_dir else BASE / "real" / args.cohort / "donor_split_seed_0"
        idx = np.load(split / "test_indices.npy")
        meta = meta.iloc[idx].copy()
    else:
        idx = np.arange(a.n_obs)
    metrics_path = root / ("metrics_grouped.csv" if args.mode == "grouped" else "metrics_transductive.csv")
    if (root / "metrics_transductive.csv").exists() and args.mode == "transductive":
        for path in sorted(root.glob("emb_*.npy")):
            update(metrics_path, np.load(path), meta, path.stem[4:], args.seed,
                   root / f"class_recall_{path.stem[4:]}.csv")
        seurat = BASE / "real" / args.cohort / "seurat_input" / "seurat_rpca_embedding.csv"
        if seurat.exists():
            z = pd.read_csv(seurat, index_col=0).loc[a.obs_names].values
            update(metrics_path, z, meta, "Seurat-RPCA", args.seed, root / "class_recall_Seurat-RPCA.csv")
        combined = [pd.read_csv(x) for x in root.glob("class_recall_*.csv")]
        if combined:
            pd.concat(combined, ignore_index=True).to_csv(root / "class_recall.csv", index=False)
    else:
        for run in sorted(root.iterdir()):
            if run.is_dir() and (run / "shared.npy").exists():
                update(metrics_path, np.load(run / "shared.npy")[idx], meta, run.name, args.seed,
                       run / f"class_recall_{args.mode}.csv")


if __name__ == "__main__":
    main()
