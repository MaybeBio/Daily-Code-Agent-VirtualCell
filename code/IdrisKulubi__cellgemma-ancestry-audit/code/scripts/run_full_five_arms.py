"""Run the complete five-arm evaluation across all cached Burkina Faso folds (CD14_Mono 5 folds + CD4_T 3 folds)
and the cached Dong Western reference run, plus export the trained AfriDecoder checkpoint.

Enforces strict donor-disjoint leave-one-fold-out CV (`splits.check_no_donor_leak`) per cell type
for Arm C decoder retraining, saves tidy metric frames for `04_report.py`, and exports a
DeepMind `load_decoder()`-compatible checkpoint to `results/decoders/afri_pbmc_malaria/`.

Usage:
    python scripts/run_full_five_arms.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import safetensors.torch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from cellgemma_audit import config, decoder, metrics, prompts, splits  # noqa: E402
from cellgemma_audit.arms import ARMS  # noqa: E402


def eval_burkina(bundle: decoder.DecoderBundle, gen: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    npz = np.load(ROOT / "results" / "pairs" / "burkina_pairs.npz", allow_pickle=True)
    genes = [str(g).upper() for g in npz["genes"].tolist()]
    gene_to_idx = {g: i for i, g in enumerate(genes)}
    west_deltas = {g.upper(): float(v) for g, v in bundle.mean_deltas.items()}
    prior_map = {str(lbl): npz["african_prior_deltas"][i] for i, lbl in enumerate(npz["african_prior_labels"])}
    idx_by_rid = {str(r): i for i, r in enumerate(npz["run_ids"])}

    burk_gen = gen[gen["condition"] == "NI_to_Inf"]
    cache_by_key: dict[tuple[str, str], list[str]] = {}
    for (rid, ptype), grp in burk_gen.groupby(["run_id", "prior_type"]):
        grp = grp.sort_values("sample_idx")
        cache_by_key[(str(rid), str(ptype))] = grp["raw_text"].astype(str).tolist()

    paired_rids = sorted(
        rid
        for rid in burk_gen["run_id"].astype(str).unique()
        if (rid, "western") in cache_by_key and (rid, "african") in cache_by_key and rid in idx_by_rid
    )

    rows: list[dict] = []
    all_tr_feats, all_tr_targs, all_tr_base, all_tr_rids = [], [], [], []
    all_afr_deltas: list[np.ndarray] = []

    # Evaluate per cell type (strictly donor-disjoint leave-one-fold-out CV).
    by_ct: dict[str, list[str]] = {}
    for rid in paired_rids:
        ct = str(npz["cell_types"][idx_by_rid[rid]])
        by_ct.setdefault(ct, []).append(rid)

    for ct, ct_rids in sorted(by_ct.items()):
        folds_present = sorted({int(npz["folds"][idx_by_rid[r]]) for r in ct_rids})
        print(f"\n[{ct}] {len(ct_rids)} paired runs across folds {folds_present}")

        for test_fold in folds_present:
            test_rids = [r for r in ct_rids if int(npz["folds"][idx_by_rid[r]]) == test_fold]
            train_rids = [r for r in ct_rids if int(npz["folds"][idx_by_rid[r]]) != test_fold]

            fold_obj = splits.Fold(
                index=test_fold,
                train_idx=np.array([idx_by_rid[r] for r in train_rids], dtype=np.int64),
                test_idx=np.array([idx_by_rid[r] for r in test_rids], dtype=np.int64),
                train_donors=tuple(sorted({str(npz["donors"][idx_by_rid[r]]) for r in train_rids})),
                test_donors=tuple(sorted({str(npz["donors"][idx_by_rid[r]]) for r in test_rids})),
            )
            splits.check_no_donor_leak(fold_obj)

            tr_feats, tr_targs, tr_base, tr_rids = [], [], [], []
            for rid in train_rids:
                i = idx_by_rid[rid]
                f_i = int(npz["folds"][i])
                ctrl = npz["control"][i]
                obs = npz["perturbed"][i]
                afr_deltas = {g: float(v) for g, v in zip(genes, prior_map[f"{f_i}||{ct}"])}
                base = prompts.mean_shift_baseline(ctrl, genes, afr_deltas)
                obs_res = obs - base
                for s_idx, text in enumerate(cache_by_key[(rid, "african")]):
                    up, down = decoder.parse_genes(text, gene_to_idx)
                    if not (up or down):
                        continue
                    f_mat, b_vec, g_idxs = decoder.decoder_features(up, down, gene_to_idx, base)
                    tr_feats.append(f_mat)
                    tr_base.append(b_vec)
                    tr_targs.append(obs_res[g_idxs])
                    tr_rids.append(np.full(len(g_idxs), f"{rid}__s{s_idx}", dtype=object))

            X_tr = np.concatenate(tr_feats, axis=0)
            y_tr = np.concatenate(tr_targs, axis=0)
            b_tr = np.concatenate(tr_base, axis=0)
            r_tr = np.concatenate(tr_rids, axis=0)
            arm_c_model, hist = decoder.train_decoder(
                X_tr,
                y_tr,
                b_tr,
                hidden_dims=bundle.hidden_dims,
                run_ids=r_tr,
                epochs=200,
                seed=config.SEED + test_fold,
            )
            print(f"  Fold {test_fold}: trained Arm C on {len(train_rids)} donors ({len(y_tr):,} entries) -> loss={hist['final_loss']:.4f}", flush=True)

            for rid in test_rids:
                i = idx_by_rid[rid]
                donor = str(npz["donors"][i])
                ctrl = npz["control"][i]
                obs = npz["perturbed"][i]
                obs_lfc = obs - ctrl

                west_base = prompts.mean_shift_baseline(ctrl, genes, west_deltas)
                afr_vec = prior_map[f"{test_fold}||{ct}"]
                afr_deltas = {g: float(v) for g, v in zip(genes, afr_vec)}
                afr_base = prompts.mean_shift_baseline(ctrl, genes, afr_deltas)
                all_afr_deltas.append(afr_vec)

                # Collect for final full-cohort AfriDecoder export.
                obs_res = obs - afr_base
                for s_idx, text in enumerate(cache_by_key[(rid, "african")]):
                    up, down = decoder.parse_genes(text, gene_to_idx)
                    if up or down:
                        f_mat, b_vec, g_idxs = decoder.decoder_features(up, down, gene_to_idx, afr_base)
                        all_tr_feats.append(f_mat)
                        all_tr_base.append(b_vec)
                        all_tr_targs.append(obs_res[g_idxs])
                        all_tr_rids.append(np.full(len(g_idxs), f"{rid}__s{s_idx}", dtype=object))

                arm_configs = {
                    "A0": ([""], west_base, bundle.model),
                    "B0": ([""], afr_base, bundle.model),
                    "A": (cache_by_key[(rid, "western")], west_base, bundle.model),
                    "B": (cache_by_key[(rid, "african")], afr_base, bundle.model),
                    "C": (cache_by_key[(rid, "african")], afr_base, arm_c_model),
                }
                for arm_key, (texts, base, dec_model) in arm_configs.items():
                    assert arm_key in ARMS
                    lfcs, ps, ss, p50s, nsrs = [], [], [], [], []
                    for txt in texts:
                        _, pred_lfc = decoder.reconstruct(txt, genes, ctrl, base, dec_model)
                        lfcs.append(pred_lfc)
                        ps.append(metrics.pearson_delta(pred_lfc, obs_lfc))
                        ss.append(metrics.sign_accuracy(pred_lfc, obs_lfc))
                        p50s.append(metrics.precision_at_k(pred_lfc, obs_lfc, k=config.TOP_K_DEG))
                        nsrs.append(metrics.normalised_signal_recovery(pred_lfc, obs_lfc, base - ctrl))
                    mvals = {
                        "pearson_delta": float(np.nanmean(ps)),
                        "sign_accuracy": float(np.nanmean(ss)),
                        "precision_at_50": float(np.nanmean(p50s)),
                        "normalised_signal_recovery": float(np.nanmean(nsrs)),
                        "rank_stability": metrics.rank_stability(lfcs, k=config.TOP_K_DEG) if len(lfcs) >= 2 else float("nan"),
                    }
                    for mname, val in mvals.items():
                        rows.append(
                            {
                                "run_id": rid,
                                "fold": test_fold,
                                "donor": donor,
                                "cell_type": ct,
                                "arm": arm_key,
                                "metric": mname,
                                "value": val,
                            }
                        )

    # Train and export final release AfriDecoder checkpoint compatible with DeepMind's load_decoder().
    export_dir = ROOT / "results" / "decoders" / "afri_pbmc_malaria"
    export_dir.mkdir(parents=True, exist_ok=True)
    final_model, final_hist = decoder.train_decoder(
        np.concatenate(all_tr_feats, axis=0),
        np.concatenate(all_tr_targs, axis=0),
        np.concatenate(all_tr_base, axis=0),
        hidden_dims=bundle.hidden_dims,
        run_ids=np.concatenate(all_tr_rids, axis=0),
        epochs=200,
        seed=config.SEED,
    )
    # Clone tensors so shared bn0 / mlp.0 references save cleanly and match DeepMind's load_decoder() keys.
    state_to_save = {k: v.detach().cpu().clone() for k, v in final_model.state_dict().items()}
    safetensors.torch.save_file(state_to_save, str(export_dir / "model.safetensors"))
    (export_dir / "config.json").write_text(json.dumps(bundle.config, indent=2), encoding="utf-8")
    mean_afr = np.mean(all_afr_deltas, axis=0)
    mean_delta_dict = {g: float(v) for g, v in zip(genes, mean_afr)}
    (export_dir / "mean_delta_global.json").write_text(json.dumps(mean_delta_dict, indent=2), encoding="utf-8")
    print(f"\nExported AfriDecoder checkpoint -> {export_dir} (loss={final_hist['final_loss']:.4f})")
    return pd.DataFrame(rows), final_hist


def eval_dong(bundle: decoder.DecoderBundle, gen: pd.DataFrame) -> pd.DataFrame:
    dong_gen = gen[gen["condition"] == "dong_cytokine"]
    if dong_gen.empty:
        return pd.DataFrame()
    npz = np.load(ROOT / "results" / "pairs" / "dong_pairs.npz", allow_pickle=True)
    genes = [str(g).upper() for g in npz["genes"].tolist()]
    west_deltas = {g.upper(): float(v) for g, v in bundle.mean_deltas.items()}
    idx_by_rid = {str(r): i for i, r in enumerate(npz["run_ids"])}

    rows = []
    for rid, grp in dong_gen.groupby("run_id"):
        rid = str(rid)
        if rid not in idx_by_rid:
            continue
        i = idx_by_rid[rid]
        ctrl = npz["control"][i]
        obs = npz["perturbed"][i]
        obs_lfc = obs - ctrl
        west_base = prompts.mean_shift_baseline(ctrl, genes, west_deltas)
        texts = grp.sort_values("sample_idx")["raw_text"].astype(str).tolist()

        for arm_key, sample_texts in (("A0", [""]), ("A", texts)):
            lfcs, ps, ss, p50s, nsrs = [], [], [], [], []
            for txt in sample_texts:
                _, pred_lfc = decoder.reconstruct(txt, genes, ctrl, west_base, bundle.model)
                lfcs.append(pred_lfc)
                ps.append(metrics.pearson_delta(pred_lfc, obs_lfc))
                ss.append(metrics.sign_accuracy(pred_lfc, obs_lfc))
                p50s.append(metrics.precision_at_k(pred_lfc, obs_lfc, k=config.TOP_K_DEG))
                nsrs.append(metrics.normalised_signal_recovery(pred_lfc, obs_lfc, west_base - ctrl))
            rows.append(
                {
                    "run_id": rid,
                    "arm": arm_key,
                    "pearson_delta": float(np.nanmean(ps)),
                    "sign_accuracy": float(np.nanmean(ss)),
                    "precision_at_50": float(np.nanmean(p50s)),
                    "nsr": float(np.nanmean(nsrs)),
                    "rank_stability": metrics.rank_stability(lfcs, k=config.TOP_K_DEG) if len(lfcs) >= 2 else float("nan"),
                }
            )
    return pd.DataFrame(rows)


def main() -> int:
    bundle = decoder.load_decoder(config.PRIMARY_WESTERN_DECODER)
    gen = pd.read_parquet(ROOT / "results" / "stage1_cache" / "generations.parquet")

    df_burk, _ = eval_burkina(bundle, gen)
    out_dir = ROOT / "results" / "arms"
    out_dir.mkdir(parents=True, exist_ok=True)
    df_burk.to_parquet(out_dir / "full_african_five_arms.parquet", index=False)
    df_burk.to_csv(out_dir / "full_african_five_arms.csv", index=False)

    df_cd14 = df_burk[df_burk["cell_type"] == "CD14_Mono"]
    df_cd14.to_parquet(out_dir / "cd14_five_arms.parquet", index=False)

    print("\n=== Mean Across ALL 14 Paired African Runs (CD14_Mono 5 folds + CD4_T 3 folds) ===")
    print(df_burk.pivot_table(index="arm", columns="metric", values="value", aggfunc="mean")[
        ["pearson_delta", "sign_accuracy", "precision_at_50", "normalised_signal_recovery", "rank_stability"]
    ].to_string())

    print("\n=== Mean by Cell Type x Arm ===")
    print(df_burk.pivot_table(index=["cell_type", "arm"], columns="metric", values="value", aggfunc="mean")[
        ["pearson_delta", "sign_accuracy", "precision_at_50", "normalised_signal_recovery", "rank_stability"]
    ].to_string())

    df_dong = eval_dong(bundle, gen)
    if not df_dong.empty:
        df_dong.to_csv(out_dir / "dong_western_probe.csv", index=False)
        print("\n=== Western Dong Reference Probe (H4) ===")
        print(df_dong.to_string(index=False))

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
