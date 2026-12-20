"""3-step LODO re-eval: shared vs disjoint control reference.

Motivation (Nicol, Shivakumar & Irizarry 2026, "Spurious correlation inflates
performance in single-cell perturbation prediction"): when the SAME control
estimate builds both the answer key and something the method saw, shared noise
correlates prediction and key and inflates scores — worst for methods that
predict close to the control level.  In LODO the fold's train-split controls
build (a) the training targets, (b) the decoder's ``ctrl_matrix`` input, and
(c) the held-out answer key.  The gate x c decoder now reads that reference
directly, so the channel is first-order.

This script quantifies the inflation without retraining anything:

  Step 1 — build the held-out answer key twice per fold:
      shared:   referenced to fold-train controls (status quo; identical to
                compare_lodo_baselines.run_fold / run_lodo.py)
      disjoint: referenced to the fold's val+test-split controls — cells never
                used in fit targets, never in ``ctrl_matrix``, never trained on.
  Step 2 — compute each method's predictions ONCE per fold (they do not depend
      on the answer key): no_change, context_mean, scgpt_knn, pca_knn,
      random_knn, string_gnn, and EPPT (phase-2 checkpoint + train-side
      ``ctrl_matrix`` — the model is evaluated exactly as trained).
  Step 3 — score every method under BOTH keys and report per-fold gaps.

Reading the output:

  * Raw gaps mix two effects: shared-noise inflation and the disjoint key being
    noisier (fewer reference plates).  The disjoint key attenuates correlation
    metrics for everyone (paper, Proposition 2) — that is conservatism, not
    bias.
  * The bias estimate is the paper's own null check: ``context_mean`` (the
    "perturbed mean" baseline) has no drug-specific skill, so any positive
    Pearson/Spearman/deg_pearson it shows under ``shared`` that vanishes under
    ``disjoint`` is pure spurious correlation.
  * The headline number is the EPPT margin over each null, per key.  Margin
    differences-in-differences cancel the common key-noise level shift, so
    ``margin_shared - margin_disjoint`` is method-specific inflation.  The
    equivalence check (``--equiv-tol``) turns "not inflated" into a pass/fail
    claim rather than an impression.

Caveats: val-split controls are weakly "seen" through checkpoint selection, so
``--ref-pool test`` gives the strictest (smallest) disjoint pool; per-cell-line
coverage of the disjoint pool is checked and uncovered cell lines are dropped
from BOTH keys so the comparison stays paired.

    python scripts/model_result_comparison/lodo_ctrl_ref_reeval.py

    python scripts/model_result_comparison/lodo_ctrl_ref_reeval.py \
        --ref-pool test --methods eppt,no_change,context_mean
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import torch

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR.parent.parent / "src"))
sys.path.insert(0, str(SCRIPT_DIR.parent.parent))

try:
    from ..compare_loso_baselines import (
        compute_baseline_predictions,
        evaluate_predictions,
    )
    from ..compare_lodo_baselines import (
        GENELIST_DIR,
        H5AD_PATH,
        LODO_DIR,
        SPLIT_JSON,
        STRING_NPZ,
        TRRUST_NPZ,
        SCGPT_EMBEDDINGS_PATH,
        build_string_gnn_embeddings,
        discover_folds,
        evaluate_checkpoint,
        fit_fold_pca,
        load_drug_split,
        make_gnn_inputs,
        safe_name,
    )
except ImportError:
    from scripts.model_result_comparison.compare_loso_baselines import (
        compute_baseline_predictions,
        evaluate_predictions,
    )
    from scripts.model_result_comparison.compare_lodo_baselines import (
        BULKFORMER_PATHS,
        GENELIST_DIR,
        H5AD_PATH,
        LODO_DIR,
        SPLIT_JSON,
        STRING_NPZ,
        TRRUST_NPZ,
        SCGPT_EMBEDDINGS_PATH,
        build_string_gnn_embeddings,
        discover_folds,
        evaluate_checkpoint,
        fit_fold_pca,
        load_drug_split,
        make_gnn_inputs,
        safe_name,
    )
from eppt.utils import compute_split_lfc_targets, load_scgpt_embeddings  # noqa: E402

METHODS = (
    "eppt",
    "no_change",
    "context_mean",
    "scgpt_knn",
    "pca_knn",
    "random_knn",
    "string_gnn",
)
REFS = ("shared", "disjoint")
# Lower is better → advantage over baseline = baseline - eppt.
LOWER_BETTER = ("mse", "huber")
# Higher is better → advantage over baseline = eppt - baseline.
HIGHER_BETTER = ("pearson", "spearman", "deg_pearson", "deg_f1")
ALL_METRICS = LOWER_BETTER + HIGHER_BETTER


# ── Step 1: two answer keys per fold ────────────────────────────────────
def read_fold_split_indices(assignments_path, perturbations, heldout_drug, all_drugs):
    """Return train/val/test global indices of the fold's training cells plus
    the held-out drug's global indices.

    Mirrors ``compare_lodo_baselines.read_fold_masks`` but keeps all three
    splits: the shared reference comes from the train split, the disjoint
    reference from the val/test splits.
    """
    training_mask = (perturbations == "control") | np.isin(
        perturbations, [drug for drug in all_drugs if drug != heldout_drug]
    )
    training_indices = np.flatnonzero(training_mask)
    heldout_indices = np.flatnonzero(perturbations == heldout_drug)

    assignments = pd.read_csv(assignments_path)
    if len(assignments) != len(training_indices):
        raise ValueError(
            f"{assignments_path} has {len(assignments):,} rows, but the reconstructed "
            f"training fold has {len(training_indices):,} cells"
        )
    if "split" not in assignments:
        raise ValueError(f"Missing 'split' column in {assignments_path}")
    if "perturbation" in assignments:
        expected = perturbations[training_indices].astype(str)
        actual = assignments["perturbation"].astype(str).to_numpy()
        if not np.array_equal(actual, expected):
            raise ValueError(
                f"{assignments_path} does not match the current dataset ordering"
            )

    split = assignments["split"].astype(str).to_numpy()
    by_split = {
        name: training_indices[split == name] for name in ("train", "val", "test")
    }
    if len(by_split["train"]) == 0:
        raise ValueError(f"No train rows found in {assignments_path}")
    if len(heldout_indices) == 0:
        raise ValueError(f"No cells found for held-out drug {heldout_drug!r}")
    return by_split, heldout_indices


def compute_heldout_targets(adata, ref_indices, heldout_indices, heldout_drug):
    """Held-out drug LFC targets referenced to ``ref_indices`` control cells.

    Same two-block trick as run_lodo.py / compare_lodo_baselines.run_fold: the
    reference block occupies the ``"train"`` slot of ``compute_split_lfc_targets``
    (which is where the control reference is drawn from) and the held-out cells
    the ``"heldout"`` slot, so only the reference changes between keys — the
    held-out pseudobulk means are identical.
    """
    eval_indices = np.concatenate([ref_indices, heldout_indices])
    eval_adata = adata[eval_indices].copy()
    n_ref = len(ref_indices)
    split_masks = {
        "train": np.arange(len(eval_indices)) < n_ref,
        "heldout": np.arange(len(eval_indices)) >= n_ref,
    }
    targets = compute_split_lfc_targets(
        adata=eval_adata,
        condition_col="perturbation",
        control_value="control",
        perturbed_value=[heldout_drug],
        sample_col="plate",
        celltype_col="cell_line",
        split_masks=split_masks,
    )
    return targets[n_ref:].numpy()


def covered_heldout_mask(cell_lines, ref_indices, heldout_indices):
    """Boolean mask of held-out cells whose cell line has reference controls.

    ``compute_split_lfc_targets`` raises when a perturbed cell's cell line has
    no reference; dropping uncovered cells from BOTH keys keeps the comparison
    paired (and is a no-op when the pool covers every cell line).
    """
    cell_lines = np.asarray(cell_lines)
    ref_lines = set(cell_lines[ref_indices])
    return np.isin(cell_lines[heldout_indices], sorted(ref_lines))


# ── Step 2: predictions, computed once per fold ─────────────────────────
def compute_fold_predictions(
    args,
    adata,
    perturbations,
    fold_train_indices,
    heldout_indices,
    train_y,
    sc_embeddings,
    raw_x,
    random_embeddings,
    string_gnn_embeddings,
    checkpoint_path,
    ctrl_matrix,
    compound_mask,
    control_idx,
    perturb_name_to_idx,
    base_gnn_x,
    gnn_x,
    cell_line_to_idx,
    idx_to_tissue,
    device,
):
    """Predictions for every requested method on the held-out cells.

    None of these depend on the eval answer key, so they are computed once and
    scored twice (Step 3).  Cached to ``--pred-cache`` so re-scoring runs are
    cheap.
    """
    fold_name = safe_name(str(args._heldout_drug))
    cache_path = Path(args.pred_cache) / f"{fold_name}__preds.npz"
    if args.reuse_preds and cache_path.exists():
        cached = np.load(cache_path)
        if str(cached["heldout_drug"]) == str(args._heldout_drug) and np.array_equal(
            cached["heldout_indices"], heldout_indices
        ):
            print(f"    Reusing cached predictions: {cache_path}")
            return {m: cached[m] for m in cached.files if m in args.methods}
        print(f"    Cache mismatch ({cache_path}); recomputing predictions")

    preds = {}
    train_emb = sc_embeddings[fold_train_indices]
    test_emb = sc_embeddings[heldout_indices]
    pca_train_emb, pca_test_emb = fit_fold_pca(
        raw_x,
        fold_train_indices,
        heldout_indices,
        seed=args.seed,
        max_fit_cells=args.pca_fit_cells,
    )
    baseline_inputs = {
        "no_change": (train_emb, test_emb, "no_change"),
        "context_mean": (train_emb, test_emb, "context_mean"),
        "scgpt_knn": (train_emb, test_emb, "knn"),
        "pca_knn": (pca_train_emb, pca_test_emb, "knn"),
        "random_knn": (
            random_embeddings[fold_train_indices],
            random_embeddings[heldout_indices],
            "knn",
        ),
        "string_gnn": (
            string_gnn_embeddings[fold_train_indices],
            string_gnn_embeddings[heldout_indices],
            "knn",
        ),
    }
    for method in args.methods:
        if method == "eppt":
            continue
        fit_emb, eval_emb, estimator = baseline_inputs[method]
        print(f"    Predicting {method}...")
        preds[method] = compute_baseline_predictions(
            estimator, fit_emb, train_y, eval_emb, n_jobs=args.n_jobs
        ).astype(np.float32)

    if "eppt" in args.methods:
        print("    Predicting eppt...")
        heldout_x = torch.as_tensor(test_emb, dtype=torch.float32)
        # Placeholder targets: evaluate_eppt_on_loader scores its own batch
        # metrics, but we only keep 'preds' and re-score under each key.
        dummy_y = torch.zeros(len(heldout_indices), train_y.shape[1])
        heldout_perturb_idx = torch.as_tensor(
            [
                perturb_name_to_idx.get(perturbations[index], control_idx)
                for index in heldout_indices
            ],
            dtype=torch.long,
        )
        heldout_cell_line_idx = torch.as_tensor(
            [cell_line_to_idx[cell] for cell in args.cell_lines[heldout_indices]],
            dtype=torch.long,
        )
        eppt_raw = evaluate_checkpoint(
            checkpoint_path=checkpoint_path,
            heldout_indices=heldout_indices,
            heldout_x=heldout_x,
            heldout_y=dummy_y,
            heldout_perturb_idx=heldout_perturb_idx,
            heldout_cell_line_idx=heldout_cell_line_idx,
            embedding_dim=sc_embeddings.shape[1],
            n_genes=adata.n_vars,
            compound_mask=compound_mask,
            base_gnn_x=base_gnn_x,
            gnn_x=gnn_x,
            idx_to_tissue=idx_to_tissue,
            ctrl_matrix=ctrl_matrix,
            device=device,
            batch_size=args.batch_size,
            collect_preds=True,
        )
        preds["eppt"] = eppt_raw.pop("preds").astype(np.float32)

    cache_path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        cache_path,
        heldout_drug=str(args._heldout_drug),
        heldout_indices=heldout_indices,
        **preds,
    )
    print(f"    Cached predictions: {cache_path}")
    return preds


# ── Step 3: score under both keys, report gaps ──────────────────────────
def score_method(preds, keys, heldout_groups, args):
    """Score one method's predictions under every key.

    Returns ({ref: flat summary row}, {ref: metrics dict}).
    """
    flat_rows, metrics_by_ref = {}, {}
    for ref_name, key in keys.items():
        metrics = evaluate_predictions(
            preds,
            key,
            heldout_groups,
            deg_mode=args.deg_mode,
            deg_topk=args.deg_topk,
            deg_lfc_thresh=args.deg_lfc_thresh,
        )
        drug_row = next(
            (r for r in metrics["drug_rows"] if r["drug"] == args._heldout_drug), None
        )
        row = {}
        for metric in ("mse", "huber", "pearson", "spearman"):
            values = np.asarray(metrics[metric])
            row[f"{metric}_mean"] = float(values.mean())
            row[f"{metric}_std"] = float(values.std())
        if drug_row is not None:
            for metric in ("deg_pearson", "deg_f1", "true_response", "pred_response"):
                row[metric] = float(drug_row[metric])
            row["n_true_deg"] = int(drug_row["n_true_deg"])
            row["n_pred_deg"] = int(drug_row["n_pred_deg"])
        flat_rows[ref_name] = row
        metrics_by_ref[ref_name] = metrics
    return flat_rows, metrics_by_ref


def _metric_mean(flat_row, metric):
    """Mean value of one metric from a flat summary row (flat rows carry
    ``{metric}_mean`` for per-sample metrics and a bare key for DEG metrics)."""
    if f"{metric}_mean" in flat_row:
        return flat_row[f"{metric}_mean"]
    return flat_row.get(metric)


def gap_row(heldout_drug, method, flat_rows, n_cells, n_dropped):
    """One wide row: shared/disjoint values and the shared-minus-disjoint gap."""
    row = {
        "heldout_drug": heldout_drug,
        "method": method,
        "n_heldout_cells": n_cells,
        "n_dropped_cells": n_dropped,
    }
    for ref_name in REFS:
        for key, value in flat_rows[ref_name].items():
            row[f"{key}_{ref_name}"] = value
    for metric in ALL_METRICS:
        s = _metric_mean(flat_rows["shared"], metric)
        d = _metric_mean(flat_rows["disjoint"], metric)
        if s is None or d is None:
            continue
        # Uniform {metric}_{ref} names (in addition to the raw flat columns
        # above) so advantage()/build_verdict can address every metric alike.
        row[f"{metric}_shared"] = float(s)
        row[f"{metric}_disjoint"] = float(d)
        row[f"{metric}_gap"] = float(s) - float(d)
    return row


def advantage(deltas_df, metric, baseline_method):
    """Per-fold EPPT advantage over one baseline, per ref, and its gap.

    Positive = EPPT better.  The gap (shared minus disjoint) cancels the key's
    common noise level shift, so it isolates shared-reference inflation.
    """
    out = {}
    for ref in REFS:
        col_eppt = f"{metric}_{ref}"
        eppt = deltas_df.loc[deltas_df["method"] == "eppt", ["heldout_drug", col_eppt]]
        base = deltas_df.loc[
            deltas_df["method"] == baseline_method, ["heldout_drug", col_eppt]
        ]
        merged = eppt.merge(base, on="heldout_drug", suffixes=("_eppt", "_base"))
        if merged.empty:
            continue
        if metric in LOWER_BETTER:
            adv = merged[f"{col_eppt}_base"] - merged[f"{col_eppt}_eppt"]
        else:
            adv = merged[f"{col_eppt}_eppt"] - merged[f"{col_eppt}_base"]
        out[ref] = adv
    if len(out) == 2:
        aligned = np.asarray(out["shared"]) - np.asarray(out["disjoint"])
        out["gap"] = pd.Series(aligned)
    return out


def build_verdict(deltas_df, args):
    """Aggregate gaps, null check, EPPT margins, equivalence decision."""
    aggregate = deltas_df.groupby("method").agg(
        {
            **{
                f"{m}_gap": ["mean", "std"]
                for m in ALL_METRICS
                if f"{m}_gap" in deltas_df.columns
            }
        }
    )
    aggregate.columns = ["_".join(col) for col in aggregate.columns]
    aggregate = aggregate.reset_index()

    verdict = {
        "ref_pool": args.ref_pool,
        "n_folds": int(deltas_df["heldout_drug"].nunique()),
        "equiv_tol": args.equiv_tol,
        "null_check": {},
        "eppt_margins": {},
    }

    for method in ("context_mean", "no_change"):
        block = deltas_df[deltas_df["method"] == method]
        if block.empty:
            continue
        verdict["null_check"][method] = {
            metric: {
                "shared": float(block[f"{metric}_shared"].mean()),
                "disjoint": float(block[f"{metric}_disjoint"].mean()),
                "bias_estimate": float(block[f"{metric}_gap"].mean()),
            }
            for metric in ("pearson", "spearman", "deg_pearson")
            if f"{metric}_shared" in block.columns
        }

    for baseline in ("no_change", "context_mean", "scgpt_knn"):
        if baseline not in set(deltas_df["method"]):
            continue
        margins = {}
        for metric in ALL_METRICS:
            adv = advantage(deltas_df, metric, baseline)
            if "gap" not in adv:
                continue
            shared = float(np.mean(adv["shared"]))
            disjoint = float(np.mean(adv["disjoint"]))
            gap = float(np.mean(adv["gap"]))
            tol = args.equiv_tol * max(abs(shared), 1e-12)
            margins[metric] = {
                "shared": shared,
                "disjoint": disjoint,
                "gap": gap,
                "inflated": bool(gap > tol),
            }
        verdict["eppt_margins"][f"vs_{baseline}"] = margins

    inflated = [
        f"{baseline}:{metric}"
        for baseline, margins in verdict["eppt_margins"].items()
        for metric, values in margins.items()
        if values["inflated"]
    ]
    verdict["verdict"] = (
        "INFLATED: " + ", ".join(inflated)
        if inflated
        else f"NOT INFLATED at equiv_tol={args.equiv_tol} (all EPPT margins stable)"
    )
    return aggregate, verdict


def print_verdict(verdict, aggregate):
    print("\n" + "=" * 78)
    print("LODO CONTROL-REFERENCE GAP DIAGNOSIS")
    print("=" * 78)
    print(f"Disjoint reference pool: {verdict['ref_pool']} split controls")
    print(
        f"Folds: {verdict['n_folds']} | equivalence tolerance: {verdict['equiv_tol']}"
    )

    print("\nPaper null check (methods with no drug-specific skill):")
    for method, metrics in verdict["null_check"].items():
        for metric, values in metrics.items():
            print(
                f"  {method:>13} {metric:>11}: shared={values['shared']:+.4f} "
                f"disjoint={values['disjoint']:+.4f}  bias≈{values['bias_estimate']:+.4f}"
            )

    print("\nEPPT margins (positive = EPPT better; gap = shared − disjoint):")
    for baseline, margins in verdict["eppt_margins"].items():
        for metric, values in margins.items():
            flag = "  <-- INFLATED" if values["inflated"] else ""
            print(
                f"  vs {baseline:>13} {metric:>11}: shared={values['shared']:+.4f} "
                f"disjoint={values['disjoint']:+.4f} gap={values['gap']:+.4f}{flag}"
            )

    print("\nMean raw gaps (shared − disjoint) per method:")
    if not aggregate.empty:
        cols = ["method"] + [c for c in aggregate.columns if c.endswith("_gap_mean")]
        print(aggregate[cols].to_string(index=False))

    print(f"\nVERDICT: {verdict['verdict']}")


def run_fold(
    heldout_drug,
    checkpoint_path,
    assignments_path,
    args,
    adata,
    perturbations,
    cell_lines,
    sc_embeddings,
    raw_x,
    random_embeddings,
    string_gnn_embeddings,
    compound_mask,
    control_idx,
    perturb_name_to_idx,
    base_gnn_x,
    gnn_x,
    cell_line_to_idx,
    idx_to_tissue,
    device,
):
    args._heldout_drug = heldout_drug
    by_split, heldout_indices = read_fold_split_indices(
        assignments_path, perturbations, heldout_drug, args.all_drugs
    )
    fold_train_indices = by_split["train"]
    train_control_indices = fold_train_indices[
        perturbations[fold_train_indices] == "control"
    ]
    if args.ref_pool == "valtest":
        disjoint_pool = np.concatenate([by_split["val"], by_split["test"]])
    else:
        disjoint_pool = by_split["test"]
    disjoint_control_indices = disjoint_pool[perturbations[disjoint_pool] == "control"]
    if len(disjoint_control_indices) == 0:
        raise ValueError(
            f"Fold {heldout_drug!r}: no control cells in the {args.ref_pool} pool"
        )

    # Coverage: keep held-out cells whose cell line is covered by BOTH pools so
    # the two keys stay paired (no-op when the disjoint pool covers all lines).
    keep_mask = covered_heldout_mask(
        cell_lines, disjoint_control_indices, heldout_indices
    ) & covered_heldout_mask(cell_lines, train_control_indices, heldout_indices)
    n_dropped = int((~keep_mask).sum())
    if n_dropped:
        missing = sorted(set(cell_lines[heldout_indices][~keep_mask]))
        print(
            f"    WARNING: dropping {n_dropped} held-out cells in cell line(s) "
            f"{missing} — no {args.ref_pool} reference controls"
        )
        heldout_indices = heldout_indices[keep_mask]

    # Step 1a — fit targets + train-side reference (exact run_fold reproduction).
    train_y_tensor, ctrl_ref = compute_split_lfc_targets(
        adata=adata[fold_train_indices],
        condition_col="perturbation",
        control_value="control",
        perturbed_value=[drug for drug in args.all_drugs if drug != heldout_drug],
        sample_col="plate",
        celltype_col="cell_line",
        split_masks={"train": np.ones(len(fold_train_indices), dtype=bool)},
        return_control=True,
    )
    train_y = train_y_tensor.numpy()
    ctrl_matrix = torch.stack(
        [
            torch.as_tensor(ctrl_ref[name], dtype=torch.float32)
            for name in sorted(cell_line_to_idx, key=cell_line_to_idx.get)
        ]
    )

    # Step 1b — the two answer keys; only the reference differs.
    keys = {
        "shared": compute_heldout_targets(
            adata, train_control_indices, heldout_indices, heldout_drug
        ),
        "disjoint": compute_heldout_targets(
            adata, disjoint_control_indices, heldout_indices, heldout_drug
        ),
    }
    print(
        f"    Keys: shared ref = {len(train_control_indices):,} train controls; "
        f"disjoint ref = {len(disjoint_control_indices):,} {args.ref_pool} controls"
    )

    # Step 2 — predictions once.
    preds_by_method = compute_fold_predictions(
        args=args,
        adata=adata,
        perturbations=perturbations,
        fold_train_indices=fold_train_indices,
        heldout_indices=heldout_indices,
        train_y=train_y,
        sc_embeddings=sc_embeddings,
        raw_x=raw_x,
        random_embeddings=random_embeddings,
        string_gnn_embeddings=string_gnn_embeddings,
        checkpoint_path=checkpoint_path,
        ctrl_matrix=ctrl_matrix,
        compound_mask=compound_mask,
        control_idx=control_idx,
        perturb_name_to_idx=perturb_name_to_idx,
        base_gnn_x=base_gnn_x,
        gnn_x=gnn_x,
        cell_line_to_idx=cell_line_to_idx,
        idx_to_tissue=idx_to_tissue,
        device=device,
    )

    # Step 3 — score under both keys.
    heldout_groups = perturbations[heldout_indices]
    long_rows, gap_rows = [], []
    for method, predictions in preds_by_method.items():
        flat_rows, _ = score_method(predictions, keys, heldout_groups, args)
        for ref_name in REFS:
            long_rows.append(
                {
                    "heldout_drug": heldout_drug,
                    "method": method,
                    "ref": ref_name,
                    "n_heldout_cells": len(heldout_indices),
                    "n_dropped_cells": n_dropped,
                    **flat_rows[ref_name],
                }
            )
        gap_rows.append(
            gap_row(
                heldout_drug,
                method,
                flat_rows,
                n_cells=len(heldout_indices),
                n_dropped=n_dropped,
            )
        )
    return long_rows, gap_rows


def parse_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--h5ad", default=H5AD_PATH)
    parser.add_argument("--genelist-dir", default=GENELIST_DIR)
    parser.add_argument("--split-json", default=SPLIT_JSON)
    parser.add_argument("--lodo-dir", default=LODO_DIR)
    parser.add_argument("--scgpt-embeddings", default=SCGPT_EMBEDDINGS_PATH)
    parser.add_argument("--string-npz", default=STRING_NPZ)
    parser.add_argument("--trrust-npz", default=TRRUST_NPZ)
    parser.add_argument(
        "--bulkformer-path",
        action="append",
        dest="bulkformer_paths",
        metavar="CELL_LINE=PATH",
        help="BulkFormer embedding path; may be repeated (default: A549/K562/MCF7)",
    )
    parser.add_argument(
        "--output-dir",
        default="model_output/baseline_comparison/lodo_ctrl_ref_gap",
        help="Directory for lodo_ref_gap_{summary,deltas,aggregate}.csv and "
        "lodo_ref_gap_verdict.json",
    )
    parser.add_argument(
        "--ref-pool",
        choices=["valtest", "test"],
        default="valtest",
        help="Disjoint reference pool: fold val+test control cells (default) or "
        "test-only controls (strictest — val is weakly 'seen' via checkpoint "
        "selection, but the pool is roughly halved)",
    )
    parser.add_argument(
        "--methods",
        default=",".join(METHODS),
        help=f"Comma-separated subset of {list(METHODS)}",
    )
    parser.add_argument(
        "--folds",
        default=None,
        help="Comma-separated held-out drug names to run (default: all folds)",
    )
    parser.add_argument(
        "--pred-cache",
        default=None,
        help="Prediction cache directory (default: <output-dir>/pred_cache)",
    )
    parser.add_argument(
        "--no-reuse-preds",
        action="store_false",
        dest="reuse_preds",
        help="Recompute predictions even when a cache exists",
    )
    parser.add_argument(
        "--equiv-tol",
        type=float,
        default=0.05,
        help="Equivalence tolerance: margin_shared - margin_disjoint above this "
        "fraction of |margin_shared| is reported as INFLATED (default 0.05)",
    )
    parser.add_argument(
        "--deg-mode", choices=["topk", "threshold"], default="threshold"
    )
    parser.add_argument("--deg-topk", type=int, default=500)
    parser.add_argument("--deg-lfc-thresh", type=float, default=1)
    parser.add_argument("--n-jobs", type=int, default=1)
    parser.add_argument("--batch-size", type=int, default=1024)
    parser.add_argument("--pca-fit-cells", type=int, default=30000)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    args.methods = [m.strip() for m in args.methods.split(",") if m.strip()]
    unknown = sorted(set(args.methods) - set(METHODS))
    if unknown:
        raise ValueError(f"Unknown methods: {unknown}; choose from {list(METHODS)}")
    if args.folds:
        args.folds = [f.strip() for f in args.folds.split(",") if f.strip()]
    return args


def main():
    args = parse_args()
    args.all_drugs = load_drug_split(args.split_json)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    if args.pred_cache is None:
        args.pred_cache = str(out_dir / "pred_cache")
    if args.bulkformer_paths is None:
        args.bulkformer_paths = BULKFORMER_PATHS
    else:
        parsed = {}
        for value in args.bulkformer_paths:
            cell_line, path = value.split("=", 1)
            parsed[cell_line] = path
        args.bulkformer_paths = parsed

    folds = discover_folds(args.lodo_dir, args.all_drugs)
    if args.folds:
        wanted = set(args.folds)
        folds = [f for f in folds if f[0] in wanted]
        missing = wanted - {f[0] for f in folds}
        if missing:
            raise ValueError(f"No LODO fold(s) found for: {sorted(missing)}")
    print(f"Found {len(folds)} completed Phase 2 LODO folds")
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Device: {device} | methods: {args.methods} | ref pool: {args.ref_pool}")

    print("Loading dataset...")
    adata = sc.read_h5ad(args.h5ad)
    perturbations = np.asarray(adata.obs["perturbation"], dtype=str)
    cell_lines = np.asarray(adata.obs["cell_line"], dtype=str)
    args.cell_lines = cell_lines

    print("Loading scGPT embeddings...")
    sc_embeddings_tensor, embedding_dim, _ = load_scgpt_embeddings(
        h5ad_path=args.h5ad, cache_path=args.scgpt_embeddings
    )
    sc_embeddings = sc_embeddings_tensor.cpu().numpy()
    if len(sc_embeddings) != len(adata):
        raise ValueError("scGPT embeddings do not match the dataset rows")

    print("Loading raw expression and building auxiliary embeddings...")
    raw_x = adata.X.toarray() if hasattr(adata.X, "toarray") else np.asarray(adata.X)
    random_embeddings = (
        np.random.default_rng(args.seed)
        .standard_normal((len(adata), 100))
        .astype(np.float32)
    )
    string_gnn_embeddings = build_string_gnn_embeddings(
        raw_x, adata.var_names, args.string_npz
    )

    print("Loading GNN and BulkFormer embeddings...")
    (
        _gnn_bundle,
        compound_mask,
        control_idx,
        perturb_name_to_idx,
        base_gnn_x,
        gnn_x,
    ) = make_gnn_inputs(args.all_drugs, args)
    cell_line_to_idx = {
        cell_line: index for index, cell_line in enumerate(sorted(set(cell_lines)))
    }
    idx_to_tissue = {
        index: cell_line
        for cell_line, index in cell_line_to_idx.items()
        if not isinstance(gnn_x, dict) or cell_line in gnn_x
    }

    all_long_rows, all_gap_rows = [], []
    for fold_number, (heldout_drug, checkpoint_path, assignments_path) in enumerate(
        folds, 1
    ):
        print(f"\n[{fold_number}/{len(folds)}] Held out: {heldout_drug}")
        long_rows, gap_rows = run_fold(
            heldout_drug=heldout_drug,
            checkpoint_path=checkpoint_path,
            assignments_path=assignments_path,
            args=args,
            adata=adata,
            perturbations=perturbations,
            cell_lines=cell_lines,
            sc_embeddings=sc_embeddings,
            raw_x=raw_x,
            random_embeddings=random_embeddings,
            string_gnn_embeddings=string_gnn_embeddings,
            compound_mask=compound_mask,
            control_idx=control_idx,
            perturb_name_to_idx=perturb_name_to_idx,
            base_gnn_x=base_gnn_x,
            gnn_x=gnn_x,
            cell_line_to_idx=cell_line_to_idx,
            idx_to_tissue=idx_to_tissue,
            device=device,
        )
        all_long_rows.extend(long_rows)
        all_gap_rows.extend(gap_rows)
        # Incremental writes: a crash mid-run still leaves usable data.
        pd.DataFrame(all_long_rows).to_csv(
            out_dir / "lodo_ref_gap_summary.csv", index=False
        )
        deltas = pd.DataFrame(all_gap_rows)
        deltas.to_csv(out_dir / "lodo_ref_gap_deltas.csv", index=False)
        aggregate, verdict = build_verdict(deltas, args)
        aggregate.to_csv(out_dir / "lodo_ref_gap_aggregate.csv", index=False)
        with open(out_dir / "lodo_ref_gap_verdict.json", "w") as handle:
            json.dump(verdict, handle, indent=2)

    deltas = pd.DataFrame(all_gap_rows)
    aggregate, verdict = build_verdict(deltas, args)
    aggregate.to_csv(out_dir / "lodo_ref_gap_aggregate.csv", index=False)
    with open(out_dir / "lodo_ref_gap_verdict.json", "w") as handle:
        json.dump(verdict, handle, indent=2)
    print_verdict(verdict, aggregate)
    print(f"\nSaved {len(all_gap_rows)} fold x method rows to {out_dir}")


if __name__ == "__main__":
    main()
