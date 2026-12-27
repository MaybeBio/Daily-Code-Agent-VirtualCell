"""Incrementally evaluate and append a new embedding model to existing benchmark & Harmony results.

Updates:
  - work/{tag}_comprehensive_results.json
  - work/{tag}_supervised_summary.csv
  - work/{tag}_unsupervised_bio_summary.csv
  - work/{tag}_oof_probs.npz
  - work/{tag}_harmony_study.json
  - work/{tag}_harmony_comparison.csv
Then regenerates ROC and Harmony plots cleanly.
"""

import argparse
import json
import sys
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from sklearn.model_selection import LeaveOneGroupOut

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "work"))

from evaluate_benchmark import evaluate_classification, evaluate_unsupervised_and_bio, set_all_seeds  # noqa: E402
from run_harmony_study import apply_harmony, plot_harmony_impact  # noqa: E402


def append_model(
    input_path: Path,
    tag: str,
    model_name: str,
    emb_path: Path,
    label_key: str,
    batch_key: str,
    condition_key: str,
    seed: int = 42,
):
    set_all_seeds(seed)
    adata = ad.read_h5ad(input_path)
    embedded = ad.read_h5ad(emb_path)
    if not embedded.obs_names.equals(adata.obs_names) or not np.isfinite(embedded.X).all():
        raise ValueError(f"Alignment/value error for {model_name} on {tag}")

    labels = adata.obs[label_key].astype(str).to_numpy()
    batches = adata.obs[batch_key].astype(str).to_numpy()
    condition = adata.obs[condition_key].astype(str).to_numpy() if condition_key in adata.obs else None
    folds = list(LeaveOneGroupOut().split(np.zeros(len(labels)), labels, batches))
    classifiers = ["kNN-5", "LogReg", "SVM-RBF", "MLP"]
    mat = np.asarray(embedded.X, dtype=np.float32)

    print(f"[Append {model_name}] Evaluating on {tag} ({mat.shape})...", flush=True)
    clf_metrics, _, probs_by_clf, elapsed = evaluate_classification(
        model_name, mat, labels, folds, classifiers, seed=seed
    )
    unsup_metrics = evaluate_unsupervised_and_bio(mat, labels, batches, condition=condition, seed=seed)

    # 1. Update comprehensive JSON
    comp_path = ROOT / "work" / f"{tag}_comprehensive_results.json"
    report = json.loads(comp_path.read_text(encoding="utf-8"))
    report["supervised_metrics"][model_name] = {
        "eval_seconds": elapsed,
        "classifiers": clf_metrics,
    }
    report["unsupervised_and_bio_metrics"][model_name] = unsup_metrics
    comp_path.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")

    # 2. Rebuild supervised & unsupervised summary CSVs
    sup_rows = []
    for method, res in report["supervised_metrics"].items():
        for clf_name, m in res["classifiers"].items():
            sup_rows.append({
                "method": method,
                "classifier": clf_name,
                "accuracy": m["accuracy"],
                "macro_f1": m["macro_f1"],
                "balanced_accuracy": m["balanced_accuracy"],
                "rare_class_mean_f1": m["rare_class_mean_f1"],
                "roc_auc_macro_ovr": m.get("roc_auc_macro_ovr"),
                "roc_auc_weighted_ovr": m.get("roc_auc_weighted_ovr"),
            })
    pd.DataFrame(sup_rows).to_csv(ROOT / "work" / f"{tag}_supervised_summary.csv", index=False)

    unsup_rows = [{"method": m, **vals} for m, vals in report["unsupervised_and_bio_metrics"].items()]
    pd.DataFrame(unsup_rows).to_csv(ROOT / "work" / f"{tag}_unsupervised_bio_summary.csv", index=False)

    # 3. Update OOF probs npz
    probs_path = ROOT / "work" / f"{tag}_oof_probs.npz"
    if probs_path.exists():
        old_npz = np.load(probs_path, allow_pickle=False)
        payload = {k: old_npz[k] for k in old_npz.files}
        key_map = json.loads(str(payload["key_map_json"][0]))
        key_map[model_name] = {}
        for clf_name, p_mat in probs_by_clf.items():
            k = f"prob__{len(payload)}"
            payload[k] = p_mat.astype(np.float32)
            key_map[model_name][clf_name] = k
        payload["key_map_json"] = np.array([json.dumps(key_map, ensure_ascii=False)])
        np.savez_compressed(probs_path, **payload)

    # 4. Run Harmony on this model and append to Harmony study JSON/CSV
    t_h = time.perf_counter()
    z_harm, prep_note = apply_harmony(mat, batches, batch_key, seed=seed)
    harm_sec = round(time.perf_counter() - t_h, 2)
    h_clf, _, _, h_eval_sec = evaluate_classification(
        f"{model_name} + Harmony", z_harm, labels, folds, classifiers, seed=seed
    )
    h_unsup = evaluate_unsupervised_and_bio(z_harm, labels, batches, condition=condition, seed=seed)

    h_json_path = ROOT / "work" / f"{tag}_harmony_study.json"
    if h_json_path.exists():
        h_study = json.loads(h_json_path.read_text(encoding="utf-8"))
        h_study["methods"][model_name] = {
            "harmony_prep": prep_note,
            "harmony_seconds": harm_sec,
            "eval_seconds": h_eval_sec,
            "before_supervised": clf_metrics,
            "after_supervised": h_clf,
            "before_unsupervised": unsup_metrics,
            "after_unsupervised": h_unsup,
        }
        h_json_path.write_text(json.dumps(h_study, indent=2, ensure_ascii=False), encoding="utf-8")

        # Rebuild Harmony CSV
        rows = []
        for m_name, entry in h_study["methods"].items():
            b_clf = entry["before_supervised"]
            a_clf = entry["after_supervised"]
            b_u = entry["before_unsupervised"]
            a_u = entry["after_unsupervised"]
            bf1 = max(x["macro_f1"] for x in b_clf.values())
            af1 = max(x["macro_f1"] for x in a_clf.values())
            bauc = max(x["roc_auc_macro_ovr"] for x in b_clf.values() if x.get("roc_auc_macro_ovr") is not None)
            aauc = max(x["roc_auc_macro_ovr"] for x in a_clf.values() if x.get("roc_auc_macro_ovr") is not None)
            rows.append({
                "method": m_name,
                "harmony_prep": entry["harmony_prep"],
                "best_macro_f1_before": round(bf1, 4),
                "best_macro_f1_after": round(af1, 4),
                "delta_best_macro_f1": round(af1 - bf1, 4),
                "logreg_f1_before": round(b_clf["LogReg"]["macro_f1"], 4),
                "logreg_f1_after": round(a_clf["LogReg"]["macro_f1"], 4),
                "delta_logreg_f1": round(a_clf["LogReg"]["macro_f1"] - b_clf["LogReg"]["macro_f1"], 4),
                "knn_f1_before": round(b_clf["kNN-5"]["macro_f1"], 4),
                "knn_f1_after": round(a_clf["kNN-5"]["macro_f1"], 4),
                "delta_knn_f1": round(a_clf["kNN-5"]["macro_f1"] - b_clf["kNN-5"]["macro_f1"], 4),
                "best_auc_before": round(bauc, 4),
                "best_auc_after": round(aauc, 4),
                "delta_best_auc": round(aauc - bauc, 4),
                "avg_bio_before": b_u["avg_bio"],
                "avg_bio_after": a_u["avg_bio"],
                "delta_avg_bio": round(a_u["avg_bio"] - b_u["avg_bio"], 4),
                "avg_batch_before": b_u["avg_batch"],
                "avg_batch_after": a_u["avg_batch"],
                "delta_avg_batch": round(a_u["avg_batch"] - b_u["avg_batch"], 4),
                "overall_scib_before": b_u["overall_scib"],
                "overall_scib_after": a_u["overall_scib"],
                "delta_overall_scib": round(a_u["overall_scib"] - b_u["overall_scib"], 4),
                "ilisi_before": b_u["ilisi_norm"],
                "ilisi_after": a_u["ilisi_norm"],
                "delta_ilisi": round(a_u["ilisi_norm"] - b_u["ilisi_norm"], 4),
            })
        h_df = pd.DataFrame(rows)
        h_df.to_csv(ROOT / "work" / f"{tag}_harmony_comparison.csv", index=False)
        plot_harmony_impact(tag, h_df, ROOT / "work" / "figures" / "harmony")

    best_f1 = max(m["macro_f1"] for m in clf_metrics.values())
    best_auc = max(m["roc_auc_macro_ovr"] for m in clf_metrics.values())
    best_h_f1 = max(m["macro_f1"] for m in h_clf.values())
    print(
        f"  DONE {tag} | {model_name}: Best F1={best_f1:.4f} (AUC={best_auc:.4f}), "
        f"After Harmony F1={best_h_f1:.4f}, scIB={unsup_metrics['overall_scib']:.4f} -> {h_unsup['overall_scib']:.4f}",
        flush=True,
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--tag", required=True)
    parser.add_argument("--model-name", required=True)
    parser.add_argument("--emb", required=True)
    parser.add_argument("--label-key", default="cell_type")
    parser.add_argument("--batch-key", default="batch")
    parser.add_argument("--condition-key", default="none")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    append_model(
        Path(args.input), args.tag, args.model_name, Path(args.emb),
        args.label_key, args.batch_key, args.condition_key, args.seed,
    )


if __name__ == "__main__":
    main()
