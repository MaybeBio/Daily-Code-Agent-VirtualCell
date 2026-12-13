"""Prepare Work Package 2 paired perturbation datasets, validated Stage 1 prompts, and run CPU prior-only arms (A0 vs B0).

Produces:
  1. results/pairs/burkina_pairs.npz   — all 302 (NI donor, canonical_cell_type) runs across 8 PBMC lineages
                                         aligned to the 14,458 genes shared with CellGemma's `dong` decoder,
                                         with strict donor-grouped 5-fold CV and fold-isolated African priors.
  2. results/pairs/dong_pairs.npz      — 54 exact same-donor paired Western cytokine runs (6 donor x duration
                                         batches x 9 cytokines vs 'No stimulation') for H4 comparison.
  3. results/arms/prior_only_metrics.csv & prior_only_summary.json
                                       — CPU-only evaluation of A0 (Western dong prior) vs B0 (fold-isolated
                                         African prior) across all 302 Burkina Faso runs + paired bootstrap 95% CI.
  4. results/stage1_cache/prompts.parquet
                                       — validated Stage 1 prompts ready for GPU generation on Kaggle/Colab.

Usage:
    python scripts/prepare_wp2_inputs.py
    python scripts/prepare_wp2_inputs.py --prompt-celltypes CD14_Mono,CD4_T --prompt-donors-per-fold 4
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from cellgemma_audit import baseline, config, decoder, metrics, prompts, splits  # noqa: E402

PAIRS_DIR = ROOT / "results" / "pairs"
ARMS_DIR = ROOT / "results" / "arms"
CACHE_DIR = ROOT / "results" / "stage1_cache"

MALARIA_PERTURBATION_TEXT = (
    "Perturbation: Plasmodium falciparum malaria infection\n"
    "Cell type: {cell_type}"
)


def _pseudobulk_by_groups(adata: ad.AnnData, group_keys: list[str], col_idx: np.ndarray) -> tuple[np.ndarray, list[str]]:
    """Fast sparse indicator-matrix pseudobulk + log1p-CP10K normalization."""
    unique_keys = list(dict.fromkeys(group_keys))
    key_to_row = {k: i for i, k in enumerate(unique_keys)}
    row_idx = np.array([key_to_row[k] for k in group_keys], dtype=np.int64)
    n_cells = len(group_keys)
    ind = sparse.csr_matrix(
        (np.ones(n_cells, dtype=np.float64), (row_idx, np.arange(n_cells, dtype=np.int64))),
        shape=(len(unique_keys), n_cells),
    )
    X = adata.X if sparse.issparse(adata.X) else sparse.csr_matrix(adata.X)
    pb_counts = (ind @ X[:, col_idx]).toarray()
    return baseline.normalize_log1p_cp10k(pb_counts), unique_keys


def build_burkina_pairs(western_bundle: decoder.DecoderBundle) -> dict:
    """Build donor-grouped 5-fold NI -> Inf pairs aligned to `dong` decoder genes."""
    a = ad.read_h5ad(ROOT / "data" / "burkina" / "burkina_pbmc.h5ad")
    genes_raw = [str(g).upper() for g in a.var["feature_name"].tolist()]
    dong_genes = {g.upper() for g in western_bundle.mean_deltas}

    seen: set[str] = set()
    col_idx_list: list[int] = []
    shared_genes: list[str] = []
    for i, g in enumerate(genes_raw):
        if g in dong_genes and g not in seen:
            seen.add(g)
            col_idx_list.append(i)
            shared_genes.append(g)
    col_idx = np.array(col_idx_list, dtype=np.int64)

    canon_ct = [baseline.canonical_cell_type(x) for x in a.obs["cell_type"].astype(str)]
    keep = np.array([c is not None for c in canon_ct], dtype=bool)
    a = a[keep].copy()
    a.obs["canon_ct"] = [c for c in canon_ct if c is not None]

    # Pseudobulk by (donor_id, condition, canon_ct)
    keys = [
        f"{d}||{cond}||{ct}"
        for d, cond, ct in zip(
            a.obs["donor_id"].astype(str), a.obs["condition"].astype(str), a.obs["canon_ct"].astype(str)
        )
    ]
    pb_expr, unique_keys = _pseudobulk_by_groups(a, keys, col_idx)
    pb_map = {k: pb_expr[i] for i, k in enumerate(unique_keys)}

    # Donor-grouped 5-fold split on NI donors and Inf donors separately (zero donor overlap).
    ni_donors = np.sort(a.obs.loc[a.obs["condition"] == "NI", "donor_id"].astype(str).unique())
    inf_donors = np.sort(a.obs.loc[a.obs["condition"] == "Inf", "donor_id"].astype(str).unique())
    ni_folds = list(splits.donor_grouped_kfold(ni_donors, k=config.N_FOLDS, seed=config.SEED))
    inf_folds = list(splits.donor_grouped_kfold(inf_donors, k=config.N_FOLDS, seed=config.SEED + 100))
    for nf, inf_f in zip(ni_folds, inf_folds):
        splits.check_no_donor_leak(nf)
        splits.check_no_donor_leak(inf_f)

    cell_types_sorted = sorted(a.obs["canon_ct"].unique())
    run_ids, donors, cell_types, folds = [], [], [], []
    controls, perturbeds = [], []
    # Fold-isolated African mean shift per (fold, cell_type) computed strictly from training donors.
    african_priors: dict[tuple[int, str], np.ndarray] = {}

    for f_idx, (nf, inf_f) in enumerate(zip(ni_folds, inf_folds)):
        ni_train_set = set(nf.train_donors)
        ni_test_set = set(nf.test_donors)
        inf_train_set = set(inf_f.train_donors)
        inf_test_set = set(inf_f.test_donors)

        for ct in cell_types_sorted:
            ni_tr = [pb_map[f"{d}||NI||{ct}"] for d in sorted(ni_train_set) if f"{d}||NI||{ct}" in pb_map]
            inf_tr = [pb_map[f"{d}||Inf||{ct}"] for d in sorted(inf_train_set) if f"{d}||Inf||{ct}" in pb_map]
            inf_te = [pb_map[f"{d}||Inf||{ct}"] for d in sorted(inf_test_set) if f"{d}||Inf||{ct}" in pb_map]
            if not (ni_tr and inf_tr and inf_te):
                continue

            # Fold-isolated African mean shift from training donors only.
            african_delta = np.mean(inf_tr, axis=0) - np.mean(ni_tr, axis=0)
            african_priors[(f_idx, ct)] = african_delta.astype(np.float32)

            # Held-out test infected consensus target from test Inf donors only.
            inf_target = np.mean(inf_te, axis=0).astype(np.float32)

            for d in sorted(ni_test_set):
                k = f"{d}||NI||{ct}"
                if k not in pb_map:
                    continue
                run_ids.append(f"burkina__{d}__{ct}")
                donors.append(d)
                cell_types.append(ct)
                folds.append(f_idx)
                controls.append(pb_map[k].astype(np.float32))
                perturbeds.append(inf_target)

    PAIRS_DIR.mkdir(parents=True, exist_ok=True)
    prior_keys = sorted(african_priors)
    prior_mat = np.stack([african_priors[k] for k in prior_keys], axis=0)
    prior_labels = np.array([f"{f}||{ct}" for f, ct in prior_keys])

    np.savez_compressed(
        PAIRS_DIR / "burkina_pairs.npz",
        run_ids=np.array(run_ids),
        donors=np.array(donors),
        cell_types=np.array(cell_types),
        folds=np.array(folds, dtype=np.int64),
        genes=np.array(shared_genes),
        control=np.stack(controls, axis=0),
        perturbed=np.stack(perturbeds, axis=0),
        african_prior_labels=prior_labels,
        african_prior_deltas=prior_mat,
    )
    print(f"Saved results/pairs/burkina_pairs.npz -> {len(run_ids)} runs across {len(cell_types_sorted)} cell types, {len(shared_genes)} genes")
    return {
        "run_ids": np.array(run_ids),
        "donors": np.array(donors),
        "cell_types": np.array(cell_types),
        "folds": np.array(folds, dtype=np.int64),
        "genes": shared_genes,
        "control": np.stack(controls, axis=0),
        "perturbed": np.stack(perturbeds, axis=0),
        "african_priors": african_priors,
    }


def build_dong_pairs(western_bundle: decoder.DecoderBundle) -> dict:
    """Build exact same-donor paired Western cytokine runs from data/dong/Integrated_raw.h5ad."""
    dong_path = ROOT / "data" / "dong" / "Integrated_raw.h5ad"
    if not dong_path.exists():
        print("Skipping Dong pairs (data/dong/Integrated_raw.h5ad not present).")
        return {}
    a = ad.read_h5ad(dong_path)
    genes_raw = [str(g).upper() for g in a.var_names.tolist()]
    dong_genes = {g.upper() for g in western_bundle.mean_deltas}

    seen: set[str] = set()
    col_idx_list, shared_genes = [], []
    for i, g in enumerate(genes_raw):
        if g in dong_genes and g not in seen:
            seen.add(g)
            col_idx_list.append(i)
            shared_genes.append(g)
    col_idx = np.array(col_idx_list, dtype=np.int64)

    keys = [f"{b}||{p}" for b, p in zip(a.obs["batch"].astype(str), a.obs["perturbation"].astype(str))]
    pb_expr, unique_keys = _pseudobulk_by_groups(a, keys, col_idx)
    pb_map = {k: pb_expr[i] for i, k in enumerate(unique_keys)}

    run_ids, donors, perturbations, controls, perturbeds = [], [], [], [], []
    for batch in sorted(a.obs["batch"].astype(str).unique()):
        ctrl_key = f"{batch}||No stimulation"
        if ctrl_key not in pb_map:
            continue
        ctrl_vec = pb_map[ctrl_key].astype(np.float32)
        for pert in sorted(a.obs["perturbation"].astype(str).unique()):
            if pert == "No stimulation":
                continue
            pk = f"{batch}||{pert}"
            if pk not in pb_map:
                continue
            run_ids.append(f"dong__{batch.replace(' ', '_')}__{pert.replace(' ', '_')}")
            donors.append(batch)
            perturbations.append(pert)
            controls.append(ctrl_vec)
            perturbeds.append(pb_map[pk].astype(np.float32))

    np.savez_compressed(
        PAIRS_DIR / "dong_pairs.npz",
        run_ids=np.array(run_ids),
        donors=np.array(donors),
        perturbations=np.array(perturbations),
        genes=np.array(shared_genes),
        control=np.stack(controls, axis=0),
        perturbed=np.stack(perturbeds, axis=0),
    )
    print(f"Saved results/pairs/dong_pairs.npz -> {len(run_ids)} paired Western cytokine runs, {len(shared_genes)} genes")
    return {
        "run_ids": np.array(run_ids),
        "donors": np.array(donors),
        "perturbations": np.array(perturbations),
        "genes": shared_genes,
        "control": np.stack(controls, axis=0),
        "perturbed": np.stack(perturbeds, axis=0),
    }


def run_prior_only_arms(burkina: dict, western_bundle: decoder.DecoderBundle) -> dict:
    """Evaluate prior-only arms A0 (Western dong prior) vs B0 (fold-isolated African prior) on CPU."""
    genes = burkina["genes"]
    west_deltas = {g.upper(): float(v) for g, v in western_bundle.mean_deltas.items()}
    rows = []

    for i in range(len(burkina["run_ids"])):
        rid = str(burkina["run_ids"][i])
        donor = str(burkina["donors"][i])
        ct = str(burkina["cell_types"][i])
        fold = int(burkina["folds"][i])
        ctrl = burkina["control"][i]
        obs = burkina["perturbed"][i]
        obs_lfc = obs - ctrl

        west_base = prompts.mean_shift_baseline(ctrl, genes, west_deltas)
        afr_delta_dict = {g: float(v) for g, v in zip(genes, burkina["african_priors"][(fold, ct)])}
        afr_base = prompts.mean_shift_baseline(ctrl, genes, afr_delta_dict)

        for arm_key, base in (("A0", west_base), ("B0", afr_base)):
            pred_lfc = base - ctrl
            rows.append(
                {
                    "run_id": rid,
                    "fold": fold,
                    "donor": donor,
                    "cell_type": ct,
                    "arm": arm_key,
                    "pearson_delta": metrics.pearson_delta(pred_lfc, obs_lfc),
                    "sign_accuracy": metrics.sign_accuracy(pred_lfc, obs_lfc),
                    "precision_at_50": metrics.precision_at_k(pred_lfc, obs_lfc, k=config.TOP_K_DEG),
                }
            )

    df = pd.DataFrame(rows)
    ARMS_DIR.mkdir(parents=True, exist_ok=True)
    df.to_csv(ARMS_DIR / "prior_only_metrics.csv", index=False)

    summary = {"n_runs": int(len(burkina["run_ids"])), "overall": {}, "by_cell_type": {}}
    for metric_name in ("pearson_delta", "sign_accuracy", "precision_at_50"):
        piv = df.pivot(index="run_id", columns="arm", values=metric_name).dropna()
        a0_ci = metrics.bootstrap_ci(piv["A0"].to_numpy(), n_resamples=config.N_BOOTSTRAP, seed=config.SEED)
        b0_ci = metrics.bootstrap_ci(piv["B0"].to_numpy(), n_resamples=config.N_BOOTSTRAP, seed=config.SEED)
        diff_ci, p = metrics.paired_bootstrap(
            piv["B0"].to_numpy(), piv["A0"].to_numpy(), n_resamples=config.N_BOOTSTRAP, seed=config.SEED
        )
        summary["overall"][metric_name] = {
            "A0": {"estimate": a0_ci.estimate, "ci_low": a0_ci.low, "ci_high": a0_ci.high, "n": a0_ci.n},
            "B0": {"estimate": b0_ci.estimate, "ci_low": b0_ci.low, "ci_high": b0_ci.high, "n": b0_ci.n},
            "B0_minus_A0": {
                "estimate": diff_ci.estimate,
                "ci_low": diff_ci.low,
                "ci_high": diff_ci.high,
                "p": p,
                "crosses_zero": diff_ci.crosses_zero,
            },
        }

    for ct, grp in df.groupby("cell_type"):
        piv = grp.pivot(index="run_id", columns="arm", values="pearson_delta").dropna()
        diff_ci, p = metrics.paired_bootstrap(
            piv["B0"].to_numpy(), piv["A0"].to_numpy(), n_resamples=config.N_BOOTSTRAP, seed=config.SEED
        )
        summary["by_cell_type"][str(ct)] = {
            "A0_pearson": float(piv["A0"].mean()),
            "B0_pearson": float(piv["B0"].mean()),
            "B0_minus_A0": diff_ci.estimate,
            "ci_low": diff_ci.low,
            "ci_high": diff_ci.high,
            "p": p,
            "n_runs": diff_ci.n,
        }

    (ARMS_DIR / "prior_only_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("\n=== Prior-Only Arms (A0 Western dong prior vs B0 Fold-Isolated African prior) ===")
    for m, d in summary["overall"].items():
        a0, b0, diff = d["A0"], d["B0"], d["B0_minus_A0"]
        print(
            f"  {m:16s}: A0={a0['estimate']:.4f} [{a0['ci_low']:.4f}, {a0['ci_high']:.4f}] | "
            f"B0={b0['estimate']:.4f} [{b0['ci_low']:.4f}, {b0['ci_high']:.4f}] | "
            f"B0-A0={diff['estimate']:+.4f} [{diff['ci_low']:+.4f}, {diff['ci_high']:+.4f}] (p={diff['p']:.4g})"
        )
    print("\nBy cell type (Pearson delta):")
    for ct, d in summary["by_cell_type"].items():
        print(
            f"  {ct:10s}: A0={d['A0_pearson']:+.4f} -> B0={d['B0_pearson']:+.4f} "
            f"(B0-A0={d['B0_minus_A0']:+.4f} [{d['ci_low']:+.4f}, {d['ci_high']:+.4f}], n={d['n_runs']})"
        )
    return summary


def build_stage1_prompts(
    burkina: dict,
    dong: dict,
    western_bundle: decoder.DecoderBundle,
    *,
    prompt_celltypes: list[str],
    donors_per_fold: int,
) -> pd.DataFrame:
    """Build and validate Stage 1 prompts for Burkina Faso (Western + African priors) and Dong (Western prior)."""
    genes = burkina["genes"]
    west_deltas = {g.upper(): float(v) for g, v in western_bundle.mean_deltas.items()}
    rows = []

    # Select up to `donors_per_fold` donors per fold for each target cell type (deterministic order).
    chosen_indices = []
    for ct in prompt_celltypes:
        for f_idx in range(config.N_FOLDS):
            idxs = [
                i
                for i in range(len(burkina["run_ids"]))
                if str(burkina["cell_types"][i]) == ct and int(burkina["folds"][i]) == f_idx
            ]
            chosen_indices.extend(idxs[:donors_per_fold])

    for i in chosen_indices:
        rid = str(burkina["run_ids"][i])
        donor = str(burkina["donors"][i])
        ct = str(burkina["cell_types"][i])
        fold = int(burkina["folds"][i])
        ctrl = burkina["control"][i]
        pert = MALARIA_PERTURBATION_TEXT.format(cell_type=ct)
        src_genes = prompts.top_genes(ctrl, genes, k=config.CELL_SENTENCE_LENGTH)

        # Arm A prompt (Western dong prior)
        west_base = prompts.mean_shift_baseline(ctrl, genes, west_deltas)
        p_west = prompts.build_prompt(
            perturbation=pert,
            source_genes=src_genes,
            mean_global_genes=prompts.top_genes(west_base, genes, k=config.CELL_SENTENCE_LENGTH),
        )
        prompts.validate_prompt(p_west)
        rows.append(
            {
                "run_id": rid,
                "fold": fold,
                "prior_type": "western",
                "donor": donor,
                "cell_type": ct,
                "condition": "NI_to_Inf",
                "perturbation": pert,
                "prompt_text": p_west.text,
            }
        )

        # Arms B/C prompt (fold-isolated African prior)
        afr_delta_dict = {g: float(v) for g, v in zip(genes, burkina["african_priors"][(fold, ct)])}
        afr_base = prompts.mean_shift_baseline(ctrl, genes, afr_delta_dict)
        p_afr = prompts.build_prompt(
            perturbation=pert,
            source_genes=src_genes,
            mean_global_genes=prompts.top_genes(afr_base, genes, k=config.CELL_SENTENCE_LENGTH),
        )
        prompts.validate_prompt(p_afr)
        rows.append(
            {
                "run_id": rid,
                "fold": fold,
                "prior_type": "african",
                "donor": donor,
                "cell_type": ct,
                "condition": "NI_to_Inf",
                "perturbation": pert,
                "prompt_text": p_afr.text,
            }
        )

    # Also add Dong single-cytokine Western reference prompts for H4 (Donor 1-3 acute/chronic x IFNg, TNFa, IL-6).
    if dong:
        d_genes = dong["genes"]
        keep_perts = {"IFNg", "TNFa", "IL-6"}
        for i in range(len(dong["run_ids"])):
            pert_name = str(dong["perturbations"][i])
            if pert_name not in keep_perts:
                continue
            ctrl = dong["control"][i]
            pert = f"Cytokine stimulation: {pert_name}\nCondition: {dong['donors'][i]}"
            west_base = prompts.mean_shift_baseline(ctrl, d_genes, west_deltas)
            p_dong = prompts.build_prompt(
                perturbation=pert,
                source_genes=prompts.top_genes(ctrl, d_genes, k=config.CELL_SENTENCE_LENGTH),
                mean_global_genes=prompts.top_genes(west_base, d_genes, k=config.CELL_SENTENCE_LENGTH),
            )
            prompts.validate_prompt(p_dong)
            rows.append(
                {
                    "run_id": str(dong["run_ids"][i]),
                    "fold": -1,
                    "prior_type": "western",
                    "donor": str(dong["donors"][i]),
                    "cell_type": "PBMC",
                    "condition": "dong_cytokine",
                    "perturbation": pert,
                    "prompt_text": p_dong.text,
                }
            )

    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(rows)
    out_pq = CACHE_DIR / "prompts.parquet"
    df.to_parquet(out_pq, index=False)
    print(f"\nSaved {len(df)} validated Stage 1 prompts -> {out_pq}")
    print(df.groupby(["condition", "cell_type", "prior_type"]).size())
    return df


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--prompt-celltypes", default="CD14_Mono,CD4_T", help="Comma-separated cell types for GPU prompts")
    ap.add_argument("--prompt-donors-per-fold", type=int, default=4, help="Max NI donors per fold per cell type for GPU")
    args = ap.parse_args()

    bundle = decoder.load_decoder(config.PRIMARY_WESTERN_DECODER)
    burkina = build_burkina_pairs(bundle)
    dong = build_dong_pairs(bundle)
    run_prior_only_arms(burkina, bundle)
    build_stage1_prompts(
        burkina,
        dong,
        bundle,
        prompt_celltypes=[c.strip() for c in args.prompt_celltypes.split(",") if c.strip()],
        donors_per_fold=args.prompt_donors_per_fold,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
