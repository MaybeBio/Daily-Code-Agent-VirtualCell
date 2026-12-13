"""Run all five arms off the Stage 1 cache. CPU only.

Per fold, in this order, every time:
    fold = next(donor_grouped_kfold(donors, k=config.N_FOLDS))
    check_no_donor_leak(fold)
    african_prior = fold_isolated_mean_shift(perturbed, control, fold.train_idx)
    ...

The prior is recomputed inside the fold from training donors only. A prior fitted on all
donors has seen the test set, and Arm B then measures nothing at all.

Usage:
    python scripts/03_run_arms.py \\
        --pairs results/pairs/burkina_pairs.npz \\
        --cache results/stage1_cache/generations.parquet \\
        --decoder dong
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from cellgemma_audit import config, decoder, metrics, prompts, splits  # noqa: E402
from cellgemma_audit.arms import ARMS  # noqa: E402

OUT_DIR = ROOT / "results" / "arms"


def _evaluate_run_samples(
    texts: list[str],
    genes: list[str],
    control: np.ndarray,
    observed: np.ndarray,
    baseline: np.ndarray,
    dec_model: decoder.ExpressionDecoder,
) -> dict[str, float]:
    """Reconstruct each cached sample for one run, average metrics, and compute rank_stability."""
    obs_lfc = observed - control
    base_lfc = baseline - control
    pred_lfcs: list[np.ndarray] = []
    pearsons, signs, precs, nsrs = [], [], [], []

    for text in texts:
        _, pred_lfc = decoder.reconstruct(text, genes, control, baseline, dec_model)
        pred_lfcs.append(pred_lfc)
        pearsons.append(metrics.pearson_delta(pred_lfc, obs_lfc))
        signs.append(metrics.sign_accuracy(pred_lfc, obs_lfc))
        precs.append(metrics.precision_at_k(pred_lfc, obs_lfc, k=config.TOP_K_DEG))
        nsrs.append(metrics.normalised_signal_recovery(pred_lfc, obs_lfc, base_lfc))

    return {
        "pearson_delta": float(np.nanmean(pearsons)),
        "sign_accuracy": float(np.nanmean(signs)),
        "precision_at_50": float(np.nanmean(precs)),
        "normalised_signal_recovery": float(np.nanmean(nsrs)),
        "rank_stability": metrics.rank_stability(pred_lfcs, k=config.TOP_K_DEG) if len(pred_lfcs) >= 2 else float("nan"),
    }


def _collect_arm_c_training_data(
    train_idx: np.ndarray,
    run_ids: np.ndarray,
    genes: list[str],
    control: np.ndarray,
    perturbed: np.ndarray,
    african_delta_dict: dict[str, float],
    cache_by_key: dict[tuple[str, str, int], list[str]],
    fold_idx: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Assemble (features, target_residuals, baseline_vals, sample_run_ids) strictly from train_idx."""
    gene_to_idx = {g: i for i, g in enumerate(genes)}
    feats_list, targs_list, base_list, rids_list = [], [], [], []
    for row_i in train_idx:
        rid = str(run_ids[row_i])
        texts = cache_by_key.get((rid, "african", fold_idx), [])
        if not texts:
            continue
        base = prompts.mean_shift_baseline(control[row_i], genes, african_delta_dict)
        obs_res = perturbed[row_i] - base
        for s_idx, text in enumerate(texts):
            up, down = decoder.parse_genes(text, gene_to_idx)
            if not (up or down):
                continue
            f, b, idxs = decoder.decoder_features(up, down, gene_to_idx, base)
            feats_list.append(f)
            base_list.append(b)
            targs_list.append(obs_res[idxs])
            rids_list.append(np.full(len(idxs), f"{rid}__s{s_idx}", dtype=object))
    if not feats_list:
        raise RuntimeError(f"no cached African-prior Stage 1 training samples found for fold {fold_idx}")
    return (
        np.concatenate(feats_list, axis=0),
        np.concatenate(targs_list, axis=0),
        np.concatenate(base_list, axis=0),
        np.concatenate(rids_list, axis=0),
    )


def run_all_arms(
    *,
    run_ids: np.ndarray,
    donors: np.ndarray,
    cell_types: np.ndarray,
    genes: list[str],
    control: np.ndarray,
    perturbed: np.ndarray,
    western_bundle: decoder.DecoderBundle,
    cache_df: pd.DataFrame | None = None,
    n_folds: int = config.N_FOLDS,
    seed: int = config.SEED,
    arm_c_epochs: int = 200,
) -> pd.DataFrame:
    """Evaluate all five preregistered arms (A, A0, B, B0, C) under donor-grouped K-fold CV."""
    genes_upper = [g.upper() for g in genes]
    cache_by_key: dict[tuple[str, str, int], list[str]] = {}
    if cache_df is not None and not cache_df.empty:
        for (rid, ptype, fld), grp in cache_df.groupby(["run_id", "prior_type", "fold"]):
            grp = grp.sort_values("sample_idx")
            cache_by_key[(str(rid), str(ptype), int(fld))] = grp["raw_text"].astype(str).tolist()

    tidy_rows: list[dict] = []
    for fold in splits.donor_grouped_kfold(donors, k=n_folds, seed=seed):
        splits.check_no_donor_leak(fold)
        african_delta_vec = splits.fold_isolated_mean_shift(perturbed, control, fold.train_idx)
        african_delta_dict = {g: float(v) for g, v in zip(genes_upper, african_delta_vec)}

        # Train Arm C decoder strictly inside this fold if Stage 1 cache is available.
        arm_c_model = None
        if cache_by_key:
            tr_f, tr_y, tr_b, tr_r = _collect_arm_c_training_data(
                fold.train_idx, run_ids, genes_upper, control, perturbed, african_delta_dict, cache_by_key, fold.index
            )
            arm_c_model, _ = decoder.train_decoder(
                tr_f,
                tr_y,
                tr_b,
                hidden_dims=western_bundle.hidden_dims,
                run_ids=tr_r,
                epochs=arm_c_epochs,
                seed=seed + fold.index,
            )

        for row_i in fold.test_idx:
            rid = str(run_ids[row_i])
            donor = str(donors[row_i])
            ct = str(cell_types[row_i])
            ctrl = control[row_i]
            obs = perturbed[row_i]

            west_base = prompts.mean_shift_baseline(ctrl, genes_upper, western_bundle.mean_deltas)
            afr_base = prompts.mean_shift_baseline(ctrl, genes_upper, african_delta_dict)

            arm_configs = {
                "A0": ([""], west_base, western_bundle.model),
                "B0": ([""], afr_base, western_bundle.model),
            }
            if cache_by_key:
                a_texts = cache_by_key.get((rid, "western", -1), cache_by_key.get((rid, "western", fold.index), []))
                b_texts = cache_by_key.get((rid, "african", fold.index), [])
                if a_texts:
                    arm_configs["A"] = (a_texts, west_base, western_bundle.model)
                if b_texts:
                    arm_configs["B"] = (b_texts, afr_base, western_bundle.model)
                    if arm_c_model is not None:
                        arm_configs["C"] = (b_texts, afr_base, arm_c_model)

            for arm_key, (texts, base, dec_model) in arm_configs.items():
                assert arm_key in ARMS
                mvals = _evaluate_run_samples(texts, genes_upper, ctrl, obs, base, dec_model)
                for mname, val in mvals.items():
                    tidy_rows.append(
                        {
                            "run_id": rid,
                            "fold": fold.index,
                            "donor": donor,
                            "cell_type": ct,
                            "arm": arm_key,
                            "metric": mname,
                            "value": val,
                        }
                    )

    return pd.DataFrame(tidy_rows)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pairs", required=True, help="NPZ archive with control, perturbed, genes, donors, cell_types, run_ids")
    ap.add_argument("--cache", default=None, help="Stage 1 generations.parquet (omit to run prior-only arms A0/B0)")
    ap.add_argument("--decoder", default=config.PRIMARY_WESTERN_DECODER)
    ap.add_argument("--out-dir", default=str(OUT_DIR))
    ap.add_argument("--arm-c-epochs", type=int, default=200)
    args = ap.parse_args()

    npz = np.load(args.pairs, allow_pickle=True)
    bundle = decoder.load_decoder(args.decoder)
    cache_df = pd.read_parquet(args.cache) if args.cache else None

    df = run_all_arms(
        run_ids=npz["run_ids"],
        donors=npz["donors"],
        cell_types=npz["cell_types"],
        genes=npz["genes"].tolist(),
        control=npz["control"],
        perturbed=npz["perturbed"],
        western_bundle=bundle,
        cache_df=cache_df,
        arm_c_epochs=args.arm_c_epochs,
    )
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    df.to_parquet(out / "metrics.parquet", index=False)
    df.to_csv(out / "metrics.csv", index=False)
    print(f"Wrote {len(df)} metric rows across arms {sorted(df['arm'].unique())} -> {out / 'metrics.parquet'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
