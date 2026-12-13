#!/usr/bin/env python3
"""Prepare common expression-direction targets and re-score saved forecasts.

Inputs are explicit local files; no model inference or network access is used.
See docs/reviewer_evaluation_protocols.md for the JSON manifest and CSV schemas.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from direction_metrics import direction_scores, direction_signs

FORMATS = {
    "scgpt": ("delta_pred", "delta_true", "is_mapped", "in_eval"),
    "token": ("pred_dir_from_rank", "true_delta", "is_mapped", "in_top_eval"),
    "scfoundation": ("pred_delta", "true_delta", "mapped", "in_eval_set"),
    "scprint": ("pred_delta", "true_delta", "is_mapped", "in_top_eval"),
}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def clean(value):
    if isinstance(value, dict):
        return {str(k): clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean(v) for v in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.bool_,)):
        return bool(value)
    if isinstance(value, (float, np.floating)):
        return float(value) if np.isfinite(value) else None
    return value


def boolean(series):
    """Reject ambiguous CSV booleans instead of treating the string False as True."""
    s = series.astype(str).str.strip().str.lower()
    valid = s.isin(["true", "false", "1", "0", "1.0", "0.0"])
    if not valid.all():
        raise ValueError("Boolean columns require True/False or 1/0")
    return s.isin(["true", "1", "1.0"]).to_numpy()


def canonical(values):
    result = pd.Index([str(x).strip().upper() for x in values])
    if result.isin(["", "NAN", "NONE"]).any() or result.duplicated().any():
        raise ValueError("Gene IDs must be nonempty and unique after case normalization")
    return result


def resolve_path(base, value):
    p = Path(value)
    return p if p.is_absolute() else base / p


def read_public_expression(expression, pseudotime, quantile=.2):
    expr = pd.read_csv(expression, index_col=0)
    expr.index = canonical(expr.index)
    if expr.columns.duplicated().any():
        raise ValueError("Expression cell IDs must be unique")
    pt = pd.read_csv(pseudotime, keep_default_na=False).iloc[:, :2].copy()
    if pt.shape[1] != 2:
        raise ValueError("Pseudotime CSV needs cell and pseudotime columns")
    pt.columns = ["cell", "pt"]
    pt["cell"] = pt.cell.astype(str)
    expr.columns = expr.columns.astype(str)
    if pt.cell.eq("").any() or pt.cell.duplicated().any():
        raise ValueError("Pseudotime cell IDs must be nonempty and unique")
    pt = pt.set_index("cell")
    cells = expr.columns.intersection(pt.index)
    times = pd.to_numeric(pt.loc[cells, "pt"], errors="coerce").to_numpy(float)
    valid = np.isfinite(times)
    cells, times = cells[valid], times[valid]
    x = expr.loc[:, cells].T.to_numpy(float)
    if not len(times) or not np.isfinite(x).all() or (x < 0).any():
        raise ValueError("Need finite pseudotime and finite nonnegative processed expression")
    if not np.isfinite(quantile) or not 0 < quantile < .5:
        raise ValueError("Quantile must be between zero and 0.5")
    lo, hi = np.quantile(times, [quantile, 1 - quantile])
    early, late = times <= lo, times >= hi
    if not early.any() or not late.any() or (early & late).any():
        raise ValueError("Need nonempty disjoint early/late groups")
    public = pd.DataFrame({"gene": expr.index, "public_early_mean": x[early].mean(0),
                           "public_late_mean": x[late].mean(0)}).set_index("gene")
    public["delta_public"] = public.public_late_mean - public.public_early_mean
    logged = np.log1p(x)
    public["delta_log1p_sensitivity"] = logged[late].mean(0) - logged[early].mean(0)
    groups = pd.DataFrame({"cell": cells, "pseudotime": times,
                           "group": np.where(early, "early", np.where(late, "late", "middle"))})
    metadata = {"n_input_genes": len(expr), "n_cells": len(cells), "n_early": int(early.sum()),
                "n_late": int(late.sum()), "early_threshold": lo, "late_threshold": hi,
                "invalid_matched_pseudotime_removed": int((~valid).sum())}
    return public, groups, x, early, late, metadata


def read_prediction(descriptor, base):
    fmt = descriptor["format"]
    if fmt not in FORMATS:
        raise ValueError("Unknown prediction format: " + fmt)
    pred, truth, mapped, top = FORMATS[fmt]
    path = resolve_path(base, descriptor["path"])
    raw = pd.read_csv(path)
    required = {"gene", pred, truth, mapped, top}
    if not required.issubset(raw):
        raise ValueError(f"{path}: missing columns {sorted(required - set(raw))}")
    genes = raw.gene.astype(str)
    sources = [{"path": str(path), "sha256": sha(path)}]
    if descriptor.get("gene_map_csv"):
        map_path = resolve_path(base, descriptor["gene_map_csv"])
        mapping = pd.read_csv(map_path, dtype=str)
        if not {"native_gene", "input_gene"}.issubset(mapping):
            raise ValueError("gene_map_csv requires native_gene,input_gene")
        if mapping.native_gene.duplicated().any():
            raise ValueError("Native-to-input mapping must be unambiguous")
        genes = genes.map(mapping.set_index("native_gene").input_gene)
        if genes.isna().any():
            raise ValueError("Every prediction gene needs an explicit input-gene mapping")
        sources.append({"path": str(map_path), "sha256": sha(map_path)})
    d = pd.DataFrame({"gene": canonical(genes), "mapped": boolean(raw[mapped]),
                      "native_prediction": pd.to_numeric(raw[pred], errors="coerce"),
                      "native_observed_delta": pd.to_numeric(raw[truth], errors="coerce"),
                      "old_in_top": boolean(raw[top])}).set_index("gene")
    iterations = descriptor["iterations"]
    if not isinstance(iterations, int) or isinstance(iterations, bool) or iterations < 1:
        raise ValueError("iterations must be an explicit positive integer")
    if fmt == "token":
        if "token_id" not in raw or not descriptor.get("rank_array"):
            raise ValueError("Token predictions need token_id and rank_array for verification")
        d["token_id"] = pd.to_numeric(raw.token_id, errors="raise").to_numpy(int)
        arr_path = resolve_path(base, descriptor["rank_array"])
        arr = np.load(arr_path, allow_pickle=False)
        if arr.shape != (iterations, len(raw)):
            raise ValueError("Declared iteration budget differs from saved rank-array shape")
        finite = d.mapped.to_numpy() & np.isfinite(d.native_prediction.to_numpy())
        if not np.allclose(-arr[-1, finite], d.native_prediction.to_numpy()[finite], atol=1e-6):
            raise ValueError("Saved token prediction is not negative final rank displacement")
        sources.append({"path": str(arr_path), "sha256": sha(arr_path)})
    return d, sources


def observed_rank_delta(x, mapped, token_ids, early, late, max_length):
    """Reproduce native sorting before OOV removal, including tied zero values."""
    positions = np.full(x.shape, np.nan)
    values = np.log1p(x.astype(np.float32))
    pool = np.flatnonzero(mapped)
    if max_length < 1:
        raise ValueError("max_length must be positive")
    for ci in range(len(x)):
        order = np.argsort(-values[ci])
        order = order[mapped[order]][:max_length]
        first = {}
        for position, gi in enumerate(order):
            first.setdefault(int(token_ids[gi]), position)
        positions[ci, pool] = [first.get(int(token_ids[g]), len(order)) for g in pool]
    result = np.full(x.shape[1], np.nan)
    result[pool] = positions[early][:, pool].mean(0) - positions[late][:, pool].mean(0)
    coverage = np.zeros(x.shape[1])
    coverage[pool] = (positions[early][:, pool] < min(len(pool), max_length)).mean(0)
    return result, coverage


def prepare(manifest_path, outdir, fraction=.3, eps=.001, quantile=.2, allow_mixed=False):
    if not np.isfinite(fraction) or not 0 < fraction <= 1:
        raise ValueError("top fraction must be in (0,1]")
    direction_signs([], eps)
    if outdir.exists():
        raise FileExistsError("Use a new output directory")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if not manifest.get("datasets"):
        raise ValueError("Manifest needs at least one dataset")
    base = manifest_path.parent
    public_rows, native_rows, cell_rows, cohorts, coverage_rows, inputs = [], [], [], [], [], []
    expected_models = None
    for dataset, config in manifest["datasets"].items():
        specs = config["predictions"]
        models = [s["model"] for s in specs]
        if not models or len(set(models)) != len(models):
            raise ValueError("Require distinct explicitly supplied models")
        if expected_models is None:
            expected_models = set(models)
        if set(models) != expected_models:
            raise ValueError("Use the same declared model set in every dataset")
        budgets = {s["iterations"] for s in specs}
        if len(budgets) > 1 and not allow_mixed:
            raise ValueError("Mixed iteration budgets require --allow-mixed-iterations")
        expr_path = resolve_path(base, config["expression_csv"])
        pt_path = resolve_path(base, config["pseudotime_csv"])
        public, cells, x, early, late, meta = read_public_expression(expr_path, pt_path, quantile)
        genes = public.index
        records, supports = {}, []
        for spec in specs:
            d, source = read_prediction(spec, base)
            d = d.reindex(genes)
            mapped = d.mapped.eq(True).to_numpy(bool)
            eligible = mapped & np.isfinite(d.native_prediction.to_numpy(float))
            rank_delta = np.full(len(genes), np.nan)
            sequence_coverage = eligible.astype(float)
            if spec["format"] == "token":
                ids = d.token_id.fillna(0).to_numpy(int)
                ambiguous = pd.Series(ids[mapped]).duplicated(keep=False).to_numpy()
                eligible[np.flatnonzero(mapped)[ambiguous]] = False
                rank_delta, sequence_coverage = observed_rank_delta(
                    x, mapped, ids, early, late, int(spec.get("max_length", 1024)))
                eligible &= sequence_coverage > 0
            d["available_native_prediction"] = eligible
            d["native_observed_rank_delta"] = rank_delta
            d["native_observed_rank_direction"] = direction_signs(rank_delta, eps)
            d["initial_sequence_coverage_fraction"] = sequence_coverage
            d["mapped"] = mapped
            d["old_in_top"] = d.old_in_top.eq(True)
            d["saved_iterations"] = spec["iterations"]
            supports.append(eligible)
            records[spec["model"]] = d
            coverage_rows.append({"dataset": dataset, "model": spec["model"],
                                  "input_gene_count": len(genes), "mapped_gene_count": int(mapped.sum()),
                                  "available_gene_count": int(eligible.sum()),
                                  "available_fraction": float(eligible.mean()),
                                  "saved_iterations": spec["iterations"]})
            inputs.append({"dataset": dataset, "model": spec["model"], "files": source})
        common = np.logical_and.reduce(supports)
        if not common.any():
            raise ValueError("No common supported genes: " + dataset)
        count = max(int(fraction * common.sum()), 1)
        ordered = sorted(np.flatnonzero(common), key=lambda i: (-abs(public.delta_public.iloc[i]), genes[i]))
        top = np.zeros(len(genes), bool)
        top[ordered[:count]] = True
        public["in_common"], public["in_common_top30"] = common, top
        public["dir_public"] = direction_signs(public.delta_public, eps)
        public["dir_log1p_sensitivity"] = direction_signs(public.delta_log1p_sensitivity, eps)
        public["eligible_public_direction"] = public.dir_public != 0
        ranks = pd.DataFrame(x[:, common]).rank(axis=1, ascending=False, method="average").to_numpy()
        shared_rank = np.full(len(genes), np.nan)
        shared_rank[common] = ranks[early].mean(0) - ranks[late].mean(0)
        public["observed_shared_rank_delta"] = shared_rank
        public["observed_shared_rank_direction"] = direction_signs(shared_rank, eps)
        public["dataset"] = dataset
        public_rows.append(public.reset_index())
        cells["dataset"] = dataset
        cell_rows.append(cells)
        for model, d in records.items():
            d["dataset"], d["model"] = dataset, model
            d["in_common"], d["in_common_top30"] = common, top
            d["delta_public"], d["dir_public"] = public.delta_public, public.dir_public
            native_rows.append(d.reset_index())
        cohorts.append({"dataset": dataset, **meta, "models": models,
                        "common_gene_count": int(common.sum()), "common_coverage": float(common.mean()),
                        "top_gene_count": int(top.sum()), "n_up": int((top & (public.dir_public == 1)).sum()),
                        "n_down": int((top & (public.dir_public == -1)).sum()),
                        "iteration_budgets_matched": len(budgets) == 1})
        inputs.append({"dataset": dataset, "expression_sha256": sha(expr_path), "expression_path": str(expr_path),
                       "pseudotime_sha256": sha(pt_path), "pseudotime_path": str(pt_path)})
    outdir.mkdir(parents=True)
    for name, rows in [("public_genes", public_rows), ("native_gene_features", native_rows), ("cell_groups", cell_rows)]:
        pd.concat(rows, ignore_index=True).to_csv(outdir / (name + ".csv"), index=False)
    pd.DataFrame(cohorts).to_csv(outdir / "cohort_summary.csv", index=False)
    pd.DataFrame(coverage_rows).to_csv(outdir / "coverage.csv", index=False)
    protocol = {"manifest_sha256": sha(manifest_path), "models": sorted(expected_models),
                "top_fraction": fraction, "epsilon": eps, "pseudotime_quantile": quantile,
                "public_truth": "late minus early mean of as-provided processed continuous expression",
                "input_transform": "identity; one common log1p contrast saved as sensitivity only",
                "allow_mixed_iterations": allow_mixed, "inputs": inputs,
                "excluded_models": manifest.get("excluded_models", {}),
                "interpretation": "retrospective conditional evaluation on observed high-change genes",
                "gene_identity": "explicit input symbols; uppercase is not an orthology mapping",
                "top_flag_column": "in_common_top30; top_fraction recorded separately"}
    (outdir / "protocol.json").write_text(json.dumps(clean(protocol), indent=2), encoding="utf-8")


def strict_scores(pred, truth, eps=.001):
    original = direction_scores(pred, truth, np.arange(len(truth)), eps)
    ps, ts = direction_signs(pred, eps), direction_signs(truth, eps)
    valid = ts != 0
    up, down = ts == 1, ts == -1
    n_up, n_down = int(up.sum()), int(down.sum())
    return {"n_selected": len(truth), "n_scored": int(valid.sum()), "n_up": n_up, "n_down": n_down,
            "recall_up": float((ps[up] == 1).mean()) if n_up else None,
            "recall_down": float((ps[down] == -1).mean()) if n_down else None,
            "balanced_accuracy": original["balanced_accuracy"] if n_up and n_down else None,
            "macro_recall_present_classes": original["balanced_accuracy"],
            "ordinary_accuracy": original["ordinary_accuracy"],
            "n_predictions_neutral": int((valid & (ps == 0) & np.isfinite(pred)).sum()),
            "n_predictions_missing": int((valid & ~np.isfinite(pred)).sum()),
            "direction_prediction_coverage": float((ps[valid] != 0).mean()) if valid.any() else None,
            "metric_label": "balanced_accuracy_Up_Down" if n_up and n_down else
                            ("Down_recall_only" if n_down else ("Up_recall_only" if n_up else "undefined"))}


def score_frozen(public_path, predictions_path, outdir, eps=.001):
    direction_signs([], eps)
    if outdir.exists():
        raise FileExistsError("Use a new output directory")
    public = pd.read_csv(public_path)
    native = pd.read_csv(predictions_path)
    required_public = {"dataset", "gene", "delta_public", "in_common", "in_common_top30"}
    required_native = {"dataset", "model", "gene", "native_prediction", "native_observed_delta", "saved_iterations"}
    if not required_public.issubset(public) or not required_native.issubset(native):
        raise ValueError("Input tables lack required public-target or native-prediction columns")
    if public.empty or native.empty:
        raise ValueError("Public-target and forecast tables must be nonempty")
    if public.duplicated(["dataset", "gene"]).any() or native.duplicated(["dataset", "model", "gene"]).any():
        raise ValueError("Duplicate public or prediction gene rows")
    summary, details, agreement = [], [], []
    for dataset, g in public.groupby("dataset", sort=False):
        g = g.set_index("gene")
        common, top = boolean(g.in_common), boolean(g.in_common_top30)
        if (top & ~common).any() or not top.any():
            raise ValueError("Invalid or empty frozen top-gene selection")
        observed = native[native.dataset == dataset]
        if observed.empty:
            raise ValueError("No forecasts for dataset " + dataset)
        if set(observed.model) != set(native.model):
            raise ValueError("The frozen evaluation requires all declared models in every dataset")
        for model, z in observed.groupby("model", sort=False):
            z = z.set_index("gene")
            if not set(g.index[common]).issubset(z.index):
                raise ValueError("Forecast table lacks frozen shared targets for " + model)
            budgets = z.saved_iterations.dropna().unique()
            if len(budgets) != 1 or float(budgets[0]) < 1 or not float(budgets[0]).is_integer():
                raise ValueError("Each model/dataset needs one explicit saved iteration budget")
            cases = [("common_top30_native_labels", g.index[top], False),
                     ("common_top30_public_labels", g.index[top], True),
                     ("all_common_public_labels", g.index[common], True)]
            if "old_in_top" in z and boolean(z.old_in_top).any():
                cases.insert(0, ("archived_top_flags_native_labels", z.index[boolean(z.old_in_top)], False))
            for case, ids, use_public in cases:
                pred = pd.to_numeric(z.loc[ids, "native_prediction"], errors="coerce").to_numpy(float)
                truth = pd.to_numeric(g.loc[ids, "delta_public"] if use_public else
                                      z.loc[ids, "native_observed_delta"], errors="coerce").to_numpy(float)
                result = strict_scores(pred, truth, eps)
                summary.append({"dataset": dataset, "model": model, "scenario": case,
                                "saved_iterations": int(budgets[0]), **result})
                ps, ts = direction_signs(pred, eps), direction_signs(truth, eps)
                for i, gene in enumerate(ids):
                    details.append({"dataset": dataset, "model": model, "scenario": case, "gene": gene,
                                    "prediction_delta_native": pred[i], "prediction_direction": ps[i],
                                    "true_delta": truth[i], "true_direction": ts[i],
                                    "correct_direction": bool(ts[i] != 0 and ps[i] == ts[i])})
            for scope, ids in [("common_top30", g.index[top]), ("all_common", g.index[common])]:
                public_labels = direction_signs(g.loc[ids, "delta_public"], eps)
                proxies = {"native_observed_label": z.loc[ids, "native_observed_delta"]}
                if "native_observed_rank_delta" in z and z.loc[ids, "native_observed_rank_delta"].notna().any():
                    proxies["native_observed_rank"] = z.loc[ids, "native_observed_rank_delta"]
                if "observed_shared_rank_delta" in g:
                    proxies["shared_tie_averaged_rank"] = g.loc[ids, "observed_shared_rank_delta"]
                if "delta_log1p_sensitivity" in g:
                    proxies["log1p_continuous_sensitivity"] = g.loc[ids, "delta_log1p_sensitivity"]
                for representation, values in proxies.items():
                    labels = direction_signs(values, eps)
                    valid = public_labels != 0
                    agreement.append({"dataset": dataset, "model": model, "scope": scope,
                                      "representation": representation,
                                      "n_public_directional": int(valid.sum()),
                                      "n_same": int(((labels == public_labels) & valid).sum()),
                                      "n_opposite": int(((labels * public_labels == -1) & valid).sum()),
                                      "n_native_neutral": int(((labels == 0) & valid).sum()),
                                      "agreement": float((labels[valid] == public_labels[valid]).mean()) if valid.any() else None})
    frame = pd.DataFrame(summary)
    outdir.mkdir(parents=True)
    frame.to_csv(outdir / "scores.csv", index=False)
    pd.DataFrame(details).to_csv(outdir / "per_gene_scoring.csv", index=False)
    pd.DataFrame(agreement).to_csv(outdir / "observed_label_agreement.csv", index=False)
    (outdir / "protocol.json").write_text(json.dumps(clean({
        "epsilon": eps, "public_sha256": sha(public_path), "predictions_sha256": sha(predictions_path),
        "single_class": "reported as present-class recall, not two-class balanced accuracy",
        "near_zero_or_missing_prediction": "incorrect for eligible Up/Down truth",
        "budget_policy": "actual saved iteration count retained; no pooling across budgets",
        "archived_top_caveat": "baseline covers only rows provided; filtered inputs cannot recover omitted OOV genes",
        "no_inference": True}), indent=2), encoding="utf-8")
    return frame


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("prepare", help="Freeze common targets from raw expression and saved predictions")
    p.add_argument("--manifest", type=Path, required=True)
    p.add_argument("--outdir", type=Path, required=True)
    p.add_argument("--top-fraction", type=float, default=.3)
    p.add_argument("--epsilon", type=float, default=.001)
    p.add_argument("--pt-quantile", type=float, default=.2)
    p.add_argument("--allow-mixed-iterations", action="store_true")
    p = sub.add_parser("score", help="Score existing frozen public-target and native-prediction tables")
    p.add_argument("--public-genes", type=Path, required=True)
    p.add_argument("--native-predictions", type=Path, required=True)
    p.add_argument("--outdir", type=Path, required=True)
    p.add_argument("--epsilon", type=float, default=.001)
    args = parser.parse_args()
    if args.command == "prepare":
        prepare(args.manifest, args.outdir, args.top_fraction, args.epsilon, args.pt_quantile,
                args.allow_mixed_iterations)
    else:
        frame = score_frozen(args.public_genes, args.native_predictions, args.outdir, args.epsilon)
        print(frame[frame.scenario == "common_top30_public_labels"].to_string(index=False))


if __name__ == "__main__":
    main()
