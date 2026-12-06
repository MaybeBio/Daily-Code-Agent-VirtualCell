"""Evaluate target-only spatial transfer, domains, and corrected-expression autocorrelation."""
import argparse
import json
import sys
import zlib
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.metrics import balanced_accuracy_score, silhouette_score
from sklearn.neighbors import KNeighborsClassifier
from statsmodels.stats.multitest import multipletests

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch")
INPUT = BASE / "revision1_final" / "spatial" / "spatial_adata.h5ad"
ROOT = BASE / "revision2_disentangled" / "spatial" / "leave_one_out"
sys.path.insert(0, str(BASE / "revision1_final" / "scripts"))
sys.path.insert(0, str(BASE / "revision2_disentangled" / "src"))
from rigorous_common import leiden_labels
from evaluate_spatial import morans_i, spatial_coherence
from prepare_spatial import PROGRAMS
from evaluate_real_hd import class_recall


def main():
    p = argparse.ArgumentParser()
    p.add_argument("family", choices=["hd", "scvi"])
    p.add_argument("--permutations", type=int, default=199)
    args = p.parse_args()
    a = ad.read_h5ad(INPUT)
    coords = np.asarray(a.obsm["spatial_raw"])
    slides = a.obs["slide"].astype(str)
    labels = a.obs["Marker_Compartment"].astype(str).values
    rows, moran_rows, coherence_rows, recall_rows = [], [], [], []
    for run in sorted((ROOT / args.family).iterdir()):
        if not run.is_dir() or not (run / "shared.npy").exists():
            continue
        split = json.loads((run / "split.json").read_text())
        target, source = split["target"], split["paired_training_slide"]
        test = np.flatnonzero(slides.values == target)
        src = np.flatnonzero(slides.values == source)
        z = np.load(run / "shared.npy")
        clf = KNeighborsClassifier(n_neighbors=15, weights="distance")
        clf.fit(z[src], labels[src])
        pred = clf.predict(z[test])
        transfer = balanced_accuracy_score(labels[test], pred)
        domains = leiden_labels(z[test], resolution=1.0, k=15)
        coherence = spatial_coherence(domains, a.obs.iloc[test], coords[test], k=6)
        coherence["target"] = target
        coherence_rows.append(coherence)
        recalls = class_recall(z[test], labels[test], seed=split["seed"])
        for label, value in recalls.items():
            recall_rows.append({"target": target, "Reference_CellType": label, "recall": value,
                                "n_cells": int(np.sum(labels[test] == label)),
                                "target_only": label not in set(labels[src])})
        row = {"target": target, "source": source, "validation_slide": split["validation_slide"],
               "n_train": split["n_train"], "n_test": len(test),
               "cross_slide_balanced_accuracy": float(transfer),
               "target_ASW_label": float(silhouette_score(z[test], labels[test])),
               "spatial_coherence": float(coherence["coherence"].iloc[0]),
               "macro_class_recall": float(np.mean(list(recalls.values()))),
               "target_only_recall": float(np.mean([v for k, v in recalls.items()
                                                     if k not in set(labels[src])])) if any(
                   k not in set(labels[src]) for k in recalls) else np.nan}
        corrected_path = run / "corrected_expression.npy"
        if corrected_path.exists():
            corrected = np.load(corrected_path, mmap_mode="r")[test]
            tmp = ad.AnnData(np.asarray(corrected, dtype=np.float32), var=a.var.copy())
            sc.pp.normalize_total(tmp, target_sum=1e4)
            sc.pp.log1p(tmp)
            for program, genes in PROGRAMS.items():
                valid = [g for g in genes if g in tmp.var_names]
                if len(valid) < 2:
                    continue
                sc.tl.score_genes(tmp, valid, score_name="corrected", ctrl_size=50,
                                  random_state=split["seed"])
                seed = zlib.crc32(f"{target}|{program}".encode())
                raw_i, raw_p = morans_i(a.obs[program].values[test], coords[test],
                                        permutations=args.permutations, seed=seed)
                cor_i, cor_p = morans_i(tmp.obs["corrected"].values, coords[test],
                                        permutations=args.permutations, seed=seed)
                moran_rows.append({"target": target, "program": program, "genes_used": len(valid),
                                   "raw_Morans_I": raw_i, "raw_p": raw_p,
                                   "corrected_Morans_I": cor_i, "corrected_p": cor_p,
                                   "n_permutations": args.permutations})
            row["corrected_program_mean_Morans_I"] = float(np.mean(
                [x["corrected_Morans_I"] for x in moran_rows if x["target"] == target]))
        rows.append(row)
        pd.DataFrame(rows).to_csv(ROOT / args.family / "metrics_leave_one_out.csv", index=False)
        print(json.dumps(row, indent=2), flush=True)
    if moran_rows:
        moran = pd.DataFrame(moran_rows)
        moran["corrected_BH_q"] = multipletests(moran["corrected_p"], method="fdr_bh")[1]
        moran.to_csv(ROOT / args.family / "corrected_morans_i.csv", index=False)
    pd.concat(coherence_rows, ignore_index=True).to_csv(ROOT / args.family / "coherence_per_target.csv", index=False)
    pd.DataFrame(recall_rows).to_csv(ROOT / args.family / "target_class_recall.csv", index=False)


if __name__ == "__main__":
    main()
