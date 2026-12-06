"""Evaluate HD-CC-VAE branches on transductive or donor-held-out real cells."""
import argparse
import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.stats import pearsonr
from sklearn.cluster import KMeans
from sklearn.metrics import confusion_matrix, balanced_accuracy_score
from sklearn.neighbors import KNeighborsClassifier

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch")
OLD = BASE / "revision1_final" / "real50k"
sys.path.insert(0, str(BASE / "revision1_final" / "scripts"))
sys.path.insert(0, str(BASE / "revision2_disentangled" / "src"))
from rigorous_common import evaluate_embedding
from run_identifiability import probe
from real_common import real_input


def class_recall(z, labels, seed=0):
    labels = np.asarray(labels).astype(str)
    classes = np.unique(labels)
    label_codes = np.searchsorted(classes, labels)
    clusters = KMeans(n_clusters=len(classes), random_state=seed, n_init=10).fit_predict(z)
    cm = confusion_matrix(label_codes, clusters)
    _, assigned = linear_sum_assignment(-cm)
    values = {}
    for i, label in enumerate(classes):
        values[label] = float(cm[i, assigned[i]] / max(cm[i].sum(), 1))
    return values


def within_sample_logfc(a, corrected, indices):
    counts = a.layers["counts"][indices]
    counts = counts.toarray() if hasattr(counts, "toarray") else np.asarray(counts)
    corrected = np.asarray(corrected[indices])
    raw = counts / np.maximum(counts.sum(1, keepdims=True), 1) * 1e4
    cor = corrected / np.maximum(corrected.sum(1, keepdims=True), 1) * 1e4
    raw, cor = np.log1p(raw), np.log1p(cor)
    obs = a.obs.iloc[indices]
    labels = obs["Reference_CellType"].astype(str).values
    batches = obs["Batch"].astype(str).values
    correlations, records = [], []
    for batch in np.unique(batches):
        bm = batches == batch
        for label in np.unique(labels[bm]):
            lm = bm & (labels == label)
            other = bm & (labels != label)
            if lm.sum() < 5 or other.sum() < 5:
                continue
            x = raw[lm].mean(0) - raw[other].mean(0)
            y = cor[lm].mean(0) - cor[other].mean(0)
            if np.std(x) == 0 or np.std(y) == 0:
                continue
            r = float(pearsonr(x, y)[0])
            rmse = float(np.sqrt(np.mean((x - y) ** 2)))
            correlations.append(r)
            records.append({"Batch": batch, "Reference_CellType": label,
                            "n_cells": int(lm.sum()), "logfc_pearson": r, "logfc_rmse": rmse})
    return (float(np.mean(correlations)) if correlations else np.nan,
            pd.DataFrame(records))


def evaluate_run(a, run, cohort, method, mode, indices, seed, train_indices=None, embedding="shared"):
    if embedding == "shared_cancer":
        z_all = np.concatenate([np.load(run / "shared.npy"), np.load(run / "cancer.npy")], axis=1)
    elif embedding == "all":
        z_all = np.concatenate([np.load(run / "shared.npy"), np.load(run / "cancer.npy"),
                                np.load(run / "sample.npy")], axis=1)
    else:
        z_all = np.load(run / "shared.npy")
    z = z_all[indices]
    meta = a.obs.iloc[indices].copy()
    meta["Batch"] = meta["Batch"].astype(str)
    meta["Cancer_Type"] = meta["Cancer_Type"].astype(str)
    result, per_batch = evaluate_embedding(z, meta, f"{cohort}_{mode}", method, k=15)
    labels = meta["Reference_CellType"].astype(str).values
    recalls = class_recall(z, labels, seed)
    prevalence = pd.Series(labels).value_counts(normalize=True)
    rare = [label for label in recalls if prevalence[label] < 0.05 and (labels == label).sum() >= 10]
    result["macro_class_recall"] = float(np.mean(list(recalls.values())))
    result["min_class_recall"] = float(np.min(list(recalls.values())))
    result["rare_recall"] = float(np.mean([recalls[x] for x in rare])) if rare else np.nan
    if train_indices is not None:
        train_labels = a.obs["Reference_CellType"].astype(str).values[train_indices]
        clf = KNeighborsClassifier(n_neighbors=15, weights="distance")
        clf.fit(z_all[train_indices], train_labels)
        predicted = clf.predict(z)
        result["donor_transfer_balanced_accuracy"] = balanced_accuracy_score(labels, predicted)
        transfer_recall = pd.DataFrame({"Reference_CellType": labels, "predicted": predicted})
        transfer_recall.to_csv(run / f"donor_transfer_predictions_{mode}_{embedding}.csv", index=False)
    for branch in ["shared", "cancer", "sample"]:
        path = run / f"{branch}.npy"
        if not path.exists():
            continue
        bz = np.load(path)[indices]
        for target, suffix, within in [("Batch", "sample", True),
                                       ("Cancer_Type", "cancer", False),
                                       ("Reference_CellType", "broad", False)]:
            acc, baseline = probe(bz, meta[target].values, meta["Cancer_Type"].values,
                                  within_cancer=within)
            result[f"{branch}_{suffix}_probe"] = acc
            result[f"{branch}_{suffix}_baseline"] = baseline
    corrected_path = run / "corrected_expression.npy"
    if corrected_path.exists():
        corrected = np.load(corrected_path, mmap_mode="r")
        r, per_logfc = within_sample_logfc(a, corrected, indices)
        result["within_sample_logfc_pearson"] = r
        result["within_sample_logfc_comparisons"] = len(per_logfc)
        per_logfc.to_csv(run / f"logfc_{mode}.csv", index=False)
    metadata = json.loads((run / "run_metadata.json").read_text())
    result.update({"cohort": cohort, "method": method, "mode": mode,
                   "seed": metadata.get("seed", seed), "seconds": metadata.get("seconds", np.nan),
                   "best_epoch": metadata.get("best", {}).get("epoch", np.nan),
                   "n_eval_cells": len(indices)})
    pd.DataFrame([{"Reference_CellType": k, "recall": v, "prevalence": prevalence[k],
                   "cohort": cohort, "method": method, "mode": mode,
                   "seed": result["seed"]} for k, v in recalls.items()]).to_csv(
        run / f"class_recall_{mode}_{embedding}.csv", index=False)
    per_batch.to_csv(run / f"batch_metrics_{mode}_{embedding}.csv", index=False)
    return result


def main():
    p = argparse.ArgumentParser()
    p.add_argument("cohort", choices=["validation", "discovery"])
    p.add_argument("runs_root")
    p.add_argument("--mode", choices=["grouped", "transductive"], default="grouped")
    p.add_argument("--split-dir", default="")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--embedding", choices=["shared", "shared_cancer", "all"], default="shared")
    args = p.parse_args()
    a = ad.read_h5ad(real_input(args.cohort))
    if args.mode == "grouped":
        split = Path(args.split_dir) if args.split_dir else (
            BASE / "revision2_disentangled" / "real" / args.cohort / "donor_split_seed_0")
        indices = np.load(split / "test_indices.npy")
        train_indices = np.load(split / "train_indices.npy")
    else:
        indices = np.arange(a.n_obs)
        train_indices = None
    rows = []
    for run in sorted(Path(args.runs_root).iterdir()):
        if not run.is_dir() or not (run / "shared.npy").exists():
            continue
        if args.embedding != "shared" and not (run / "cancer.npy").exists():
            continue
        print(f"Evaluating {run.name}", flush=True)
        rows.append(evaluate_run(a, run, args.cohort, run.name, args.mode, indices, args.seed,
                                 train_indices, args.embedding))
        suffix = f"metrics_{args.mode}.csv" if args.embedding == "shared" else f"metrics_{args.mode}_{args.embedding}.csv"
        pd.DataFrame(rows).to_csv(Path(args.runs_root) / suffix, index=False)
    print(pd.DataFrame(rows).to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
