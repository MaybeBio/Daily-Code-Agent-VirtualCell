"""Evaluate saved real-data embeddings, optionally补算 selected methods and merge."""
import sys
import json
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from rigorous_common import evaluate_embedding

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision1_final/real50k")


def main(cohort, selected=None, append=False):
    root = BASE / cohort
    meta = pd.read_csv(root / "evaluation_meta.csv", index_col=0)
    metrics_path = root / "metrics.csv"
    strata_path = root / "stratified_batch_metrics.csv"
    if append and metrics_path.exists():
        rows = pd.read_csv(metrics_path).to_dict("records")
        strata = [pd.read_csv(strata_path)] if strata_path.exists() else []
    else:
        rows, strata = [], []
    files = sorted((root / "runs").glob("emb_*.npy"))
    seurat = root / "seurat_input" / "seurat_rpca_embedding.csv"
    if seurat.exists():
        files.append(seurat)
    if selected:
        selected = set(selected)
        files = [p for p in files if ("Seurat-RPCA" if p == seurat else p.stem[4:]) in selected]
    print("Methods in this run:", [("Seurat-RPCA" if p == seurat else p.stem[4:]) for p in files], flush=True)
    for path in files:
        method = "Seurat-RPCA" if path == seurat else path.stem[4:]
        try:
            start = time.time()
            if path == seurat:
                emb = pd.read_csv(path, index_col=0).loc[meta.index].values
            else:
                emb = np.load(path)
            if emb.shape[0] != len(meta):
                raise ValueError(f"Cell mismatch: {emb.shape} vs {len(meta)}")
            result, per = evaluate_embedding(emb, meta, cohort, method)
            result["metric_seconds"] = time.time() - start
            rows = [r for r in rows if r.get("method") != method]
            rows.append(result)
            if strata:
                strata = [x.loc[~((x["cohort"] == cohort) & (x["method"] == method))]
                          for x in strata]
            strata.append(per)
            pd.DataFrame(rows).to_csv(metrics_path, index=False)
            pd.concat(strata, ignore_index=True).to_csv(strata_path, index=False)
            print(json.dumps(result, indent=2), flush=True)
        except Exception:
            print(f"FAILED {cohort} {method}", flush=True)
            traceback.print_exc()
            raise
    print("EVALUATION DONE", cohort, "methods:", len(rows), flush=True)


if __name__ == "__main__":
    cohort = sys.argv[1] if len(sys.argv) > 1 else "validation"
    selected = sys.argv[2].split(",") if len(sys.argv) > 2 and sys.argv[2] else None
    append = "--append" in sys.argv
    main(cohort, selected, append)
