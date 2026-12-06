"""Evaluate transductive baseline embeddings on identical revision-2 cells."""
import argparse
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch")
sys.path.insert(0, str(BASE / "revision1_final" / "scripts"))
sys.path.insert(0, str(BASE / "revision2_disentangled" / "src"))
from rigorous_common import evaluate_embedding
from real_common import real_input
from evaluate_real_hd import class_recall


def main():
    p = argparse.ArgumentParser()
    p.add_argument("cohort", choices=["validation", "discovery"])
    p.add_argument("--seed", type=int, default=0)
    args = p.parse_args()
    root = BASE / "revision2_disentangled" / "real" / args.cohort / "baselines"
    a = ad.read_h5ad(real_input(args.cohort), backed="r")
    meta = a.obs.to_memory() if hasattr(a.obs, "to_memory") else a.obs.copy()
    meta["Batch"] = meta["Batch"].astype(str)
    meta["Cancer_Type"] = meta["Cancer_Type"].astype(str)
    rows, recalls = [], []
    files = sorted(root.glob("emb_*.npy"))
    seurat = BASE / "revision2_disentangled" / "real" / args.cohort / "seurat_input" / "seurat_rpca_embedding.csv"
    if seurat.exists():
        files.append(seurat)
    for path in files:
        method = "Seurat-RPCA" if path == seurat else path.stem[4:]
        z = pd.read_csv(path, index_col=0).loc[meta.index].values if path == seurat else np.load(path)
        if z.shape[0] != a.n_obs:
            raise ValueError(f"Cell mismatch for {method}: {z.shape}")
        result, per = evaluate_embedding(z, meta, args.cohort, method, k=15)
        values = class_recall(z, meta["Reference_CellType"].astype(str).values, args.seed)
        result["macro_class_recall"] = float(np.mean(list(values.values())))
        result["min_class_recall"] = float(np.min(list(values.values())))
        prevalence = meta["Reference_CellType"].value_counts(normalize=True)
        rare = [x for x in values if prevalence[x] < 0.05]
        result["rare_recall"] = float(np.mean([values[x] for x in rare])) if rare else np.nan
        rows.append(result)
        recalls += [{"method": method, "Reference_CellType": k, "recall": v} for k, v in values.items()]
        per.to_csv(root / f"batch_metrics_{method}.csv", index=False)
        pd.DataFrame(rows).to_csv(root / "metrics_transductive.csv", index=False)
        print(method, json_safe(result), flush=True)
    pd.DataFrame(recalls).to_csv(root / "class_recall.csv", index=False)


def json_safe(record):
    import json
    return json.dumps(record, default=lambda x: float(x) if isinstance(x, np.number) else str(x))


if __name__ == "__main__":
    main()
