"""Add the complete scIB metric suite to all saved baseline and ablation embeddings."""
import json
import sys
from pathlib import Path

import numpy as np
import scanpy as sc

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled")
sys.path.insert(0, str(BASE.parent / "revision1_final" / "scripts"))
from rigorous_common import evaluate_embedding


def main():
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument("--folder", choices=["baseline", "ablation", "both"], default="both")
    p.add_argument("--variant", default="")
    args = p.parse_args()
    lock_handles = []
    folders = ["original_figure2_baseline", "original_figure2_ablation4"] if args.folder == "both" else [
        "original_figure2_baseline" if args.folder == "baseline" else "original_figure2_ablation4"]
    import fcntl
    for folder in folders:
        lock_handle = (BASE / f".evaluate_scib_{folder}.lock").open("w")
        fcntl.flock(lock_handle, fcntl.LOCK_EX)
        lock_handles.append(lock_handle)
        root = BASE / folder / "runs"
        for metric_path in root.rglob("metrics.json"):
            record = json.loads(metric_path.read_text())
            if args.variant and record["variant"] != args.variant:
                continue
            if "scib_kBET" in record:
                continue
            embedding_path = metric_path.parent / "biological_embedding.npy"
            if not embedding_path.exists():
                raise FileNotFoundError(embedding_path)
            a = sc.read_h5ad(BASE / "original_figure2_grid" / "data" /
                             f"organs_{record['organs']}_fc_{record['fc']}_rep_{record['replicate']}.h5ad")
            z = np.load(embedding_path)
            result, per = evaluate_embedding(z, a.obs, "original_simulation", record["variant"], k=15)
            record.update({f"scib_{k}": v for k, v in result.items() if k not in ["cohort", "method", "n_cells", "dim"]})
            per.to_csv(metric_path.parent / "scib_stratified_metrics.csv", index=False)
            metric_path.write_text(json.dumps(record, indent=2))
            print(metric_path.parent.name, record["fc"], record["replicate"], flush=True)


if __name__ == "__main__":
    main()
