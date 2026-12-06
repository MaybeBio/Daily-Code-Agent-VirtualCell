"""Evaluation metrics with explicit ground-truth use and absent-class handling."""
from __future__ import annotations
import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import jensenshannon
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score, f1_score


def align_labels(y_true: np.ndarray, y_pred: np.ndarray) -> tuple[np.ndarray, dict]:
    """Oracle one-to-one mapping solely for descriptive benchmark evaluation."""
    a, ia = np.unique(y_true, return_inverse=True)
    b, ib = np.unique(y_pred, return_inverse=True)
    contingency = np.zeros((len(a), len(b)), dtype=np.int64)
    np.add.at(contingency, (ia, ib), 1)
    rows, cols = linear_sum_assignment(-contingency)
    mapping = {int(b[j]): int(a[i]) for i,j in zip(rows,cols)}
    aligned = np.array([mapping.get(int(v), -1) for v in y_pred])
    return aligned, mapping


def clustering_metrics(y, pred, slide, edge_index, rare_label=3, boundary=None) -> dict:
    y, pred, slide = map(np.asarray, (y, pred, slide))
    aligned, _ = align_labels(y, pred)
    r = {"ari": float(adjusted_rand_score(y, pred)), "nmi": float(normalized_mutual_info_score(y, pred)),
         "accuracy_oracle_mapping": float(np.mean(y == aligned)),
         "macro_f1_oracle_mapping": float(f1_score(y, aligned, average="macro", zero_division=0)),
         "n_clusters_used": int(len(np.unique(pred)))}
    y_rare, p_rare = y == rare_label, aligned == rare_label
    r["rare_f1_oracle_mapping"] = float(f1_score(y_rare, p_rare, zero_division=0)) if y_rare.any() else None
    # This deliberately optimistic score asks whether *any* individual cluster
    # isolates the rare domain. It is not a deployable label assignment rule.
    r["rare_best_cluster_f1"] = max(float(f1_score(y_rare, pred==k, zero_division=0)) for k in np.unique(pred)) if y_rare.any() else None
    absent = np.concatenate([np.flatnonzero(slide == s) for s in np.unique(slide) if not y_rare[slide==s].any()]) if any(not y_rare[slide==s].any() for s in np.unique(slide)) else np.array([],dtype=int)
    # If the rare class is absent everywhere, a truth-based Hungarian mapping
    # cannot identify its predicted label. Reporting zero would be vacuous.
    r["absent_slide_false_positive_rate"] = float(np.mean(p_rare[absent])) if len(absent) and y_rare.any() else None
    r["rare_proportion_absolute_error"] = float(np.mean([abs(np.mean(p_rare[slide==s])-np.mean(y_rare[slide==s])) for s in np.unique(slide)])) if y_rare.any() else None
    a,b = edge_index
    r["edge_agreement"] = float(np.mean(pred[a] == pred[b])) if len(a) else None
    r["truth_edge_agreement"] = float(np.mean(y[a] == y[b])) if len(a) else None
    if boundary is not None:
        boundary = np.asarray(boundary, dtype=bool)
        r["boundary_accuracy_oracle_mapping"] = float(np.mean(y[boundary] == aligned[boundary])) if boundary.any() else None
        r["interior_accuracy_oracle_mapping"] = float(np.mean(y[~boundary] == aligned[~boundary])) if (~boundary).any() else None
    # Condition on truth domain to avoid conflating biological compositions
    # with alignment. This is descriptive, label-informed evaluation only.
    js = []
    domains = [k for k in np.unique(y) if all(np.any((y==k)&(slide==s)) for s in np.unique(slide))]
    classes = np.unique(pred)
    for k in domains:
        hist=[]
        for s in np.unique(slide):
            vals=pred[(y==k)&(slide==s)]
            h=np.array([np.sum(vals==j) for j in classes],dtype=float)+1e-12
            hist.append(h/h.sum())
        for i in range(len(hist)):
            for j in range(i+1,len(hist)):
                js.append(float(jensenshannon(hist[i],hist[j],base=2)**2))
    r["shared_domain_conditional_jsd"] = float(np.mean(js)) if js else None
    return r

