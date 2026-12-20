"""Compare EPPT LODO checkpoints against SOTA unseen-drug models (scBalFlow & chemCPA).

Randomly selects 3 held-out drugs from the 33-fold Sci-Plex-3 LODO benchmark
and 3 held-out drugs from the 33-fold D-SPIN LODO benchmark (6 drugs total,
seeded for reproducibility; overridable via CLI), and evaluates:
  - ``eppt``      : pre-trained V5 LODO fold checkpoint
  - ``scbalflow`` : scBalFlow (Stage 1 ResidualMLP+GAI + Stage 2 FM Denoiser),
                    trained strictly on each fold's ``train`` split
  - ``chemcpa``   : chemCPA (ComPert + RDKit descriptors + amortized doser),
                    trained strictly on each fold's ``train`` split

Following ``compare_lodo_baselines.py`` as the evaluation standard:
  - Fold masks come from each fold's ``split_assignments.csv`` (``split == 'train'``).
  - Ground-truth LFC targets come from ``eppt.utils.compute_split_lfc_targets``
    (train-only control reference, tail-compressed pseudobulk log2FC).
  - Top ``--n-hvgs`` (default 2,000) HVGs are selected strictly on each fold's
    training cells so EPPT, scBalFlow, and chemCPA are scored on the exact same
    gene panel and target matrix via ``evaluate_predictions``.
  - Reports per-drug **Huber loss**, **Spearman rho**, and **Pearson r** (plus
    MSE and changed-gene Huber), and macro mean ± std per method across all 6
    drugs as well as per dataset.

Run from the EPPT root::

    python scripts/model_result_comparison/compare_lodo_sota_models.py

Fast local smoke test (1 drug per dataset, 2 epochs, subsampled training)::

    python scripts/model_result_comparison/compare_lodo_sota_models.py --smoke-test
"""

from __future__ import annotations

import argparse
import gc
import json
import re
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import torch

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parent.parent
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from eppt.context_models.load_gnn_bulk import GNNBulkConfig, GNNBulkEmbedding  # noqa: E402
from eppt.utils import compute_split_lfc_targets, load_scgpt_embeddings  # noqa: E402
from scripts.model_result_comparison.compare_lodo_baselines import (  # noqa: E402
    REPORT_TO_DATASET_DRUG,
    STRING_NPZ,
    TRRUST_NPZ,
    _legacy_safe_name,
    evaluate_checkpoint,
    safe_name as dspin_safe_name,
)
from scripts.model_result_comparison.compare_loso_baselines import (  # noqa: E402
    evaluate_predictions,
)
from scripts.model_result_comparison.helpers.sota_model_wrappers import (  # noqa: E402
    ChemCPAConfig,
    ScBalFlowConfig,
    build_chemcpa_drug_embeddings,
    build_scbalflow_drug_embeddings,
    predicted_expr_to_split_lfc,
    train_and_predict_chemcpa,
    train_and_predict_scbalflow,
)

METHODS = ("eppt", "scbalflow", "chemcpa")

# ── Dataset defaults ───────────────────────────────────────────────────

SCIPLEX_DEFAULTS = {
    "h5ad": "path/to/sciplex3_processed.h5ad",
    "genelist_dir": "path/to/ctd_genelists_renamed",
    "split_json": "path/to/sciplex_drug_split.json",
    "smiles_json": "path/to/sciplex3_drug_smiles.json",
    "scgpt_embeddings": "path/to/scgpt_embeddings.npz",
    "lodo_dir": "path/to/lodo",
    "bulkformer_paths": {
        cl: f"path/to/{cl}_gene_embeddings.npz" for cl in ("A549", "K562", "MCF7")
    },
    "signif_csv": "path/to/per_drug_metrics.csv",
    "lfc_params_json": "path/to/sciplex-3_lfc_compression_params.json",
    "default_floor": 0.032449818511361424,
    "default_cap": 2.588653005383749,
}

DSPIN_DEFAULTS = {
    "h5ad": "path/to/d-spin_processed.h5ad",
    "genelist_dir": "path/to/filtered_exact_synon_collated",
    "split_json": "path/to/d-spin_drug_split.json",
    "smiles_json": "path/to/dspin_drug_smiles.json",
    "scgpt_embeddings": "path/to/dspin_scgpt_embeddings.npz",
    "lodo_dir": "path/to/lodo",
    "bulkformer_paths": {
        "CD8T": "path/to/CD8T_gene_embeddings.npz",
        "CD4T": "path/to/CD4T_gene_embeddings.npz",
        "Myeloid": "path/to/Myeloid_gene_embeddings.npz",
        "B_cell": "path/to/BCell_gene_embeddings.npz",
    },
    "signif_csv": "path/to/validated_group_metrics.csv",
    "lfc_params_json": "path/to/d-spin_lfc_compression_params.json",
    "default_floor": 0.0313999124019684,
    "default_cap": 2.0,
}


@dataclass
class DatasetSpec:
    name: str
    h5ad_path: str
    genelist_dir: str
    split_json: str
    smiles_json: str
    scgpt_embeddings: str
    lodo_dir: str
    bulkformer_paths: dict[str, str]
    condition_col: str
    control_value: str
    sample_col: str
    celltype_col: str
    checkpoint_filename: str
    signif_csv: str
    lfc_params_json: str
    default_floor: float
    default_cap: float


def load_lfc_compression_params(spec: DatasetSpec) -> tuple[float, float]:
    """Load dataset-specific ``(floor, cap)`` for ``compress_lfc_tail``."""
    p = Path(spec.lfc_params_json)
    try:
        if p.is_file():
            with open(p) as f:
                params = json.load(f)
            floor = float(params["floor"])
            cap = float(params["cap"])
            print(
                f"  Loaded LFC compression params from {p.name}: "
                f"floor={floor:.6f}, cap={cap:.6f}"
            )
            return floor, cap
    except OSError:
        pass
    print(
        f"  LFC params JSON not accessible ({p}); using calibrated {spec.name} defaults: "
        f"floor={spec.default_floor:.6f}, cap={spec.default_cap:.6f}"
    )
    return spec.default_floor, spec.default_cap


# ── Helpers for drug lists, folds, and CTD mappings ────────────────────


def load_smiles_map(smiles_json: str) -> dict[str, str]:
    path = Path(smiles_json)
    if not path.is_file():
        raise FileNotFoundError(
            f"SMILES cache not found at {path}. Run:\n"
            f"  python scripts/model_result_comparison/helpers/build_drug_smiles_cache.py"
        )
    with open(path) as f:
        raw = json.load(f)
    return {
        k.strip(): v
        for k, v in raw.items()
        if not k.startswith("_") and isinstance(v, str) and v.strip()
    }


def load_dataset_drugs(spec: DatasetSpec) -> tuple[list[str], list[str]]:
    """Return (all_drugs, 33_fold_pool) for the dataset."""
    with open(spec.split_json) as f:
        split = json.load(f)
    if spec.name == "sciplex3":
        all_drugs = [d.strip() for d in split["all_active_drugs"]]
        fold_pool = [d.strip() for d in split["high_data_drugs"]]
        return all_drugs, fold_pool

    all_drugs = [d.strip() for d in split["drugs"]]
    signif_path = Path(spec.signif_csv)
    if signif_path.is_file():
        df = pd.read_csv(signif_path)
        col = "heldout_drug" if "heldout_drug" in df.columns else "fold"
        pool = sorted(
            {
                REPORT_TO_DATASET_DRUG.get(str(d).strip(), str(d).strip())
                for d in df[col].dropna().unique()
            }
        )
        return all_drugs, pool
    return all_drugs, all_drugs


def discover_dataset_folds(
    spec: DatasetSpec, all_drugs: list[str]
) -> dict[str, tuple[Path, Path]]:
    """Map canonical drug name -> (checkpoint_path, split_assignments_path)."""
    lodo_root = Path(spec.lodo_dir)
    if not lodo_root.is_dir():
        raise FileNotFoundError(f"LODO checkpoint directory not found: {lodo_root}")

    safe_to_drug: dict[str, str] = {}
    for drug in all_drugs:
        keys = {_legacy_safe_name(drug)}
        if spec.name == "dspin":
            keys.add(dspin_safe_name(drug))
        for k in keys:
            safe_to_drug[k] = drug

    found: dict[str, tuple[Path, Path]] = {}
    for fold_dir in sorted(lodo_root.iterdir()):
        if not fold_dir.is_dir():
            continue
        ckpt = fold_dir / spec.checkpoint_filename
        assignments = fold_dir / "split_assignments.csv"
        if not ckpt.is_file() or not assignments.is_file():
            continue

        heldout_drug = None
        result_path = fold_dir / "fold_result.json"
        if result_path.is_file():
            with open(result_path) as f:
                heldout_drug = json.load(f).get("held_out_drug")
            if heldout_drug is not None:
                heldout_drug = str(heldout_drug).strip()
                if spec.name == "dspin":
                    heldout_drug = REPORT_TO_DATASET_DRUG.get(
                        heldout_drug, heldout_drug
                    )
        if heldout_drug is None:
            heldout_drug = safe_to_drug.get(fold_dir.name)
        if heldout_drug is not None:
            found[heldout_drug] = (ckpt, assignments)

    if not found:
        raise FileNotFoundError(
            f"No {spec.checkpoint_filename} checkpoints found under {lodo_root}"
        )
    return found


def select_fold_drugs(
    spec: DatasetSpec,
    fold_pool_33: list[str],
    available_folds: dict[str, tuple[Path, Path]],
    smiles_map: dict[str, str],
    n_select: int,
    seed: int,
    explicit_drugs: list[str] | None,
) -> list[str]:
    """Select ``n_select`` drugs from the 33-fold pool (or validate explicit list)."""
    if explicit_drugs:
        chosen = [d.strip() for d in explicit_drugs if d.strip()]
        missing_ckpt = [d for d in chosen if d not in available_folds]
        if missing_ckpt:
            raise SystemExit(
                f"[{spec.name}] Requested drugs have no checkpoint in {spec.lodo_dir}: "
                f"{missing_ckpt}\nAvailable: {sorted(available_folds)}"
            )
        missing_smi = [d for d in chosen if d not in smiles_map]
        if missing_smi:
            raise SystemExit(
                f"[{spec.name}] Requested drugs have no SMILES in {spec.smiles_json}: "
                f"{missing_smi}"
            )
        return chosen

    eligible = sorted(
        d for d in fold_pool_33 if d in available_folds and d in smiles_map
    )
    if len(eligible) < n_select:
        raise ValueError(
            f"[{spec.name}] Only {len(eligible)} eligible drugs in 33-fold pool "
            f"(need {n_select})."
        )
    # Dataset-specific salt on seed so Sci-Plex-3 and D-SPIN draws are independent
    salt = 101 if spec.name == "sciplex3" else 202
    rng = np.random.default_rng(seed + salt)
    chosen_idx = sorted(rng.choice(len(eligible), size=n_select, replace=False))
    return [eligible[i] for i in chosen_idx]


def build_ctd_dict(spec: DatasetSpec, all_drugs: list[str]) -> dict[str, str]:
    """Build CTD exposure dictionary matching each dataset's training script."""
    result: dict[str, str] = {}
    if spec.name == "sciplex3":
        for drug in all_drugs:
            stem = re.sub(r"_CD3$", "", drug).strip().replace("/", "_").replace("?", "")
            p = Path(spec.genelist_dir) / f"{stem}_genelist.csv"
            if p.is_file():
                result[drug] = str(p)
            else:
                print(f"  WARNING [sciplex3]: missing CTD file {p}")
        return result

    dataset_to_report = {v: k for k, v in REPORT_TO_DATASET_DRUG.items()}
    for drug in all_drugs:
        candidates = []
        for label in (drug, dataset_to_report.get(drug, drug)):
            stem = label.strip().replace("/", "_").replace("?", "")
            if stem.endswith("_CD3"):
                stem = stem[:-4]
            candidates.extend((stem, dspin_safe_name(label)))
        for stem in dict.fromkeys(candidates):
            p = Path(spec.genelist_dir) / f"{stem}.csv"
            if p.is_file():
                result[drug] = str(p)
                break
        else:
            print(
                f"  WARNING [dspin]: missing CTD file for {drug!r} in {spec.genelist_dir}"
            )
    return result


def make_gnn_inputs(
    spec: DatasetSpec, all_drugs: list[str], string_npz: str, trrust_npz: str
):
    composite_dict = build_ctd_dict(spec, all_drugs)
    gnn_config = GNNBulkConfig(
        main_gnn_embeddings_paths={"STRING GNN": string_npz, "TRRUST GNN": trrust_npz},
        composite_exposure_dictionary=composite_dict,
        bulkformer_embeddings_paths=spec.bulkformer_paths,
    )
    gnn_bundle = GNNBulkEmbedding(gnn_config).load_filter_gnn()
    compound_mask = torch.cat(
        [gnn_bundle.compound_mask, torch.zeros(gnn_bundle.compound_mask.shape[0], 1)],
        dim=1,
    )
    control_idx = compound_mask.shape[1] - 1
    perturb_name_to_idx = {
        name.strip(): idx for idx, name in enumerate(gnn_bundle.compound_names)
    }
    if gnn_bundle.bulkformer_embeddings:
        gnn_x = {
            tissue: torch.cat([gnn_bundle.embeddings, emb], dim=-1)
            for tissue, emb in gnn_bundle.bulkformer_embeddings.items()
        }
    else:
        gnn_x = gnn_bundle.embeddings
    return (
        compound_mask,
        control_idx,
        perturb_name_to_idx,
        gnn_bundle.embeddings,
        gnn_x,
    )


def read_fold_indices(
    spec: DatasetSpec,
    assignments_path: Path,
    perturbations: np.ndarray,
    heldout_drug: str,
    all_drugs: list[str],
    cell_types: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Reconstruct exact EPPT train, val, and held-out indices from split_assignments.csv."""
    heldout_indices = np.flatnonzero(perturbations == heldout_drug)
    if spec.name == "sciplex3":
        # Sci-Plex-3 V5 LODO trained on all cells in sciplex3_processed.h5ad except heldout_drug
        training_indices = np.flatnonzero(perturbations != heldout_drug)
    else:
        training_mask = (perturbations == spec.control_value) | np.isin(
            perturbations, [d for d in all_drugs if d != heldout_drug]
        )
        training_indices = np.flatnonzero(training_mask)

    assignments = pd.read_csv(assignments_path)
    if len(assignments) != len(training_indices):
        raise ValueError(
            f"{assignments_path} has {len(assignments):,} rows, expected "
            f"{len(training_indices):,} for {spec.name}/{heldout_drug}"
        )
    if "perturbation" in assignments:
        expected = np.char.strip(perturbations[training_indices])
        actual_series = assignments["perturbation"].astype(str).str.strip()
        if spec.name == "dspin":
            actual_series = actual_series.replace(REPORT_TO_DATASET_DRUG)
        if not np.array_equal(actual_series.to_numpy(), expected):
            raise ValueError(
                f"{assignments_path} perturbation ordering mismatch for {spec.name}/{heldout_drug}"
            )
    if spec.celltype_col in assignments:
        expected_ct = cell_types[training_indices]
        actual_ct = assignments[spec.celltype_col].astype(str).str.strip().to_numpy()
        if not np.array_equal(actual_ct, expected_ct):
            raise ValueError(
                f"{assignments_path} cell-type ordering mismatch for {spec.name}/{heldout_drug}"
            )

    splits = assignments["split"].astype(str).to_numpy()
    fold_train_indices = training_indices[splits == "train"]
    fold_val_indices = training_indices[splits == "val"]
    if (
        len(fold_train_indices) == 0
        or len(fold_val_indices) == 0
        or len(heldout_indices) == 0
    ):
        raise ValueError(
            f"Empty split for {spec.name}/{heldout_drug}: "
            f"train={len(fold_train_indices)}, val={len(fold_val_indices)}, "
            f"heldout={len(heldout_indices)}"
        )
    return fold_train_indices, fold_val_indices, heldout_indices


def select_fold_hvgs(
    adata,
    fold_train_indices: np.ndarray,
    n_hvgs: int,
    ctrl_ref: dict[str, np.ndarray],
    lfc_floor: float,
) -> np.ndarray:
    """Select top ``n_hvgs`` genes strictly from fold-train cells, excluding floor-noise genes.

    Pre-filters candidate genes so only non-censored genes (``ctrl_ref[ct] >= lfc_floor``
    across all cell types AND fold-train mean expression ``>= lfc_floor``) can be
    selected as HVGs — preventing Seurat's binned dispersion from picking low-UMI
    floor/cap noise genes.
    """
    ctrl_stack = np.stack(
        [np.asarray(v, dtype=np.float32) for v in ctrl_ref.values()], axis=0
    )
    above_ctrl_all = (ctrl_stack >= lfc_floor).all(axis=0)

    train_sub = adata[fold_train_indices]
    x_tr = train_sub.X
    if hasattr(x_tr, "toarray"):
        train_mean = np.asarray(x_tr.mean(axis=0)).ravel()
    else:
        train_mean = np.asarray(x_tr, dtype=np.float32).mean(axis=0)
    eligible_mask = above_ctrl_all & (train_mean >= lfc_floor)

    # Graceful fallback if an unusually small synthetic dataset has fewer than n_hvgs
    if int(eligible_mask.sum()) < n_hvgs:
        above_ctrl_any = (ctrl_stack >= lfc_floor).any(axis=0)
        eligible_mask = above_ctrl_any & (train_mean >= lfc_floor)
    eligible_idx = np.flatnonzero(eligible_mask)
    print(
        f"  Non-floor HVG candidate pool (ctrl_ref >= {lfc_floor:.5f} in all cell types): "
        f"{len(eligible_idx):,} / {adata.n_vars:,} genes"
    )

    if n_hvgs <= 0 or n_hvgs >= len(eligible_idx):
        return eligible_idx.astype(np.int64)

    cand_sub = adata[fold_train_indices, eligible_idx].copy()
    try:
        sc.pp.highly_variable_genes(
            cand_sub, n_top_genes=n_hvgs, flavor="seurat", inplace=True
        )
        hvg_local = np.flatnonzero(
            np.asarray(cand_sub.var["highly_variable"], dtype=bool)
        )
        if len(hvg_local) == n_hvgs:
            return eligible_idx[hvg_local].astype(np.int64)
    except Exception as exc:
        print(f"    WARNING: scanpy HVG selection fell back to variance ({exc})")

    # Deterministic fallback: top-variance genes among eligible non-floor genes
    xc = cand_sub.X
    if hasattr(xc, "toarray"):
        mean = np.asarray(xc.mean(axis=0)).ravel()
        sq_mean = np.asarray(xc.power(2).mean(axis=0)).ravel()
        var = sq_mean - mean**2
    else:
        var = np.asarray(xc, dtype=np.float32).var(axis=0)
    local_top = np.sort(np.argsort(var)[-n_hvgs:])
    return eligible_idx[local_top].astype(np.int64)


def _slice_dense(adata, row_indices: np.ndarray, col_indices: np.ndarray) -> np.ndarray:
    sub = adata.X[row_indices][:, col_indices]
    if hasattr(sub, "toarray"):
        return sub.toarray().astype(np.float32)
    return np.asarray(sub, dtype=np.float32)


# ── Reporting helpers (mirrors compare_lodo_baselines.py) ──────────────


def _per_sample_frame(dataset_name, method, heldout_drug, metrics, groups, cell_types):
    return pd.DataFrame(
        {
            "dataset": dataset_name,
            "method": method,
            "heldout_drug": heldout_drug,
            "perturbation": groups,
            "cell_line": cell_types,
            "mse": metrics["mse"],
            "huber": metrics["huber"],
            "pearson": metrics["pearson"],
            "spearman": metrics["spearman"],
            "changed_n": metrics["changed_n"],
            "changed_huber": metrics["changed_huber"],
            "changed_spearman": metrics["changed_spearman"],
        }
    )


def _per_drug_row(dataset_name, method, heldout_drug, n_genes_eval, metrics, elapsed_s):
    return {
        "dataset": dataset_name,
        "heldout_drug": heldout_drug,
        "method": method,
        "n_cells": int(len(np.asarray(metrics["huber"]))),
        "n_genes_eval": int(n_genes_eval),
        "huber": float(np.asarray(metrics["huber"]).mean()),
        "spearman": float(np.asarray(metrics["spearman"]).mean()),
        "pearson": float(np.asarray(metrics["pearson"]).mean()),
        "mse": float(np.asarray(metrics["mse"]).mean()),
        "changed_huber": float(np.nanmean(metrics["changed_huber"])),
        "elapsed_seconds": float(elapsed_s),
    }


def _summarize_into_wide_row(row: dict, method: str, metrics: dict):
    for metric in ("huber", "spearman", "pearson", "mse"):
        vals = np.asarray(metrics[metric])
        row[f"{method}_{metric}_mean"] = float(vals.mean())
        row[f"{method}_{metric}_std"] = float(vals.std())


def build_macro_summary(per_drug_rows: list[dict]) -> list[dict]:
    """Macro mean ± std of Huber, Spearman, Pearson per method (overall + per dataset)."""
    df = pd.DataFrame(per_drug_rows)
    if df.empty:
        return []

    scopes = [("all_drugs", df)]
    for ds_name in ("sciplex3", "dspin"):
        sub = df[df["dataset"] == ds_name]
        if not sub.empty:
            scopes.append((ds_name, sub))

    summary_rows = []
    for scope_name, scope_df in scopes:
        for method in METHODS:
            m_df = scope_df[scope_df["method"] == method]
            if m_df.empty:
                continue
            entry = {
                "scope": scope_name,
                "method": method,
                "n_drugs": int(len(m_df)),
            }
            for metric in ("huber", "spearman", "pearson", "mse", "changed_huber"):
                vals = m_df[metric].dropna().to_numpy(dtype=np.float64)
                entry[f"{metric}_mean"] = (
                    float(np.mean(vals)) if len(vals) else float("nan")
                )
                entry[f"{metric}_std"] = (
                    float(np.std(vals)) if len(vals) else float("nan")
                )
            summary_rows.append(entry)
    return summary_rows


# ── Per-dataset runner ─────────────────────────────────────────────────


def run_dataset_comparison(
    spec: DatasetSpec,
    chosen_drugs: list[str],
    all_drugs: list[str],
    available_folds: dict[str, tuple[Path, Path]],
    smiles_map: dict[str, str],
    args,
    device: torch.device,
    out_dir: Path,
    wide_rows: list[dict],
    per_drug_rows: list[dict],
    per_sample_frames: list[pd.DataFrame],
):
    print(f"\n{'#' * 78}")
    print(
        f"DATASET: {spec.name.upper()} — {len(chosen_drugs)} held-out drugs: {chosen_drugs}"
    )
    print(f"{'#' * 78}")

    lfc_floor, lfc_cap = load_lfc_compression_params(spec)

    print(f"Loading {spec.h5ad_path} and scGPT embeddings...")
    sc_emb_tensor, embedding_dim, adata = load_scgpt_embeddings(
        h5ad_path=spec.h5ad_path,
        cache_path=spec.scgpt_embeddings,
    )
    sc_embeddings = sc_emb_tensor.cpu().numpy()
    adata.obs[spec.condition_col] = (
        adata.obs[spec.condition_col].astype(str).str.strip()
    )
    adata.obs[spec.celltype_col] = adata.obs[spec.celltype_col].astype(str).str.strip()
    perturbations = np.asarray(adata.obs[spec.condition_col], dtype=str)
    cell_types = np.asarray(adata.obs[spec.celltype_col], dtype=str)

    cell_types_sorted = sorted(set(cell_types))
    cell_line_to_idx = {ct: i for i, ct in enumerate(cell_types_sorted)}

    gnn_ready = None
    if not args.skip_eppt:
        print("Loading EPPT GNN + BulkFormer inputs...")
        compound_mask, control_idx, perturb_name_to_idx, base_gnn_x, gnn_x = (
            make_gnn_inputs(spec, all_drugs, args.string_npz, args.trrust_npz)
        )
        idx_to_tissue = {
            i: ct
            for ct, i in cell_line_to_idx.items()
            if not isinstance(gnn_x, dict) or ct in gnn_x
        }
        gnn_ready = (
            compound_mask,
            control_idx,
            perturb_name_to_idx,
            base_gnn_x,
            gnn_x,
            idx_to_tissue,
        )

    # Canonical drug index for RDKit embedding tables (strictly active drugs,
    # avoiding spurious missing-SMILES warnings for excluded h5ad conditions).
    dataset_drugs_all = sorted(set(all_drugs))
    drug_to_idx = {d: i for i, d in enumerate(dataset_drugs_all)}

    completed_pairs = {(r["dataset"], r["heldout_drug"]) for r in wide_rows}

    for fold_num, heldout_drug in enumerate(chosen_drugs, 1):
        if (spec.name, heldout_drug) in completed_pairs:
            print(
                f"\n[{spec.name} {fold_num}/{len(chosen_drugs)}] "
                f"Skipping already-completed fold: {heldout_drug}"
            )
            continue
        ckpt_path, assignments_path = available_folds[heldout_drug]
        print(
            f"\n[{spec.name} {fold_num}/{len(chosen_drugs)}] Held-out drug: {heldout_drug}"
        )

        fold_train_indices, fold_val_indices, heldout_indices = read_fold_indices(
            spec,
            assignments_path,
            perturbations,
            heldout_drug,
            all_drugs,
            cell_types,
        )
        train_control_indices = fold_train_indices[
            perturbations[fold_train_indices] == spec.control_value
        ]

        # Build leakage-free train-only control ref + held-out LFC targets
        eval_indices = np.concatenate([train_control_indices, heldout_indices])
        n_ctrl = len(train_control_indices)
        eval_split_masks = {
            "train": np.arange(len(eval_indices)) < n_ctrl,
            "heldout": np.arange(len(eval_indices)) >= n_ctrl,
        }
        eval_adata = adata[eval_indices].copy()
        heldout_targets, ctrl_ref = compute_split_lfc_targets(
            adata=eval_adata,
            condition_col=spec.condition_col,
            control_value=spec.control_value,
            perturbed_value=[heldout_drug],
            sample_col=spec.sample_col,
            celltype_col=spec.celltype_col,
            split_masks=eval_split_masks,
            return_control=True,
            floor=lfc_floor,
            cap=lfc_cap,
        )
        test_y_full = heldout_targets[n_ctrl:].numpy()
        heldout_groups = perturbations[heldout_indices]
        heldout_cts = cell_types[heldout_indices]

        # Leakage-free HVG selection on fold-train cells only, excluding floor-noise genes
        hvg_idx = select_fold_hvgs(
            adata,
            fold_train_indices,
            args.n_hvgs,
            ctrl_ref=ctrl_ref,
            lfc_floor=lfc_floor,
        )
        eval_adata_hvg = eval_adata[:, hvg_idx].copy()
        test_y_hvg = test_y_full[:, hvg_idx]
        print(
            f"  Train cells: {len(fold_train_indices):,} | Val cells: {len(fold_val_indices):,} | "
            f"Held-out cells: {len(heldout_indices):,} | "
            f"Eval genes (fold-train HVGs): {len(hvg_idx):,} / {adata.n_vars:,}"
        )

        wide_row = {
            "dataset": spec.name,
            "heldout_drug": heldout_drug,
            "checkpoint": str(ckpt_path),
            "n_fold_training_cells": int(len(fold_train_indices)),
            "n_fold_val_cells": int(len(fold_val_indices)),
            "n_heldout_cells": int(len(heldout_indices)),
            "n_genes_eval": int(len(hvg_idx)),
        }

        # ── 1. EPPT ───────────────────────────────────────────────────
        if not args.skip_eppt and gnn_ready is not None:
            t0 = time.time()
            (
                compound_mask,
                control_idx,
                perturb_name_to_idx,
                base_gnn_x,
                gnn_x,
                idx_to_tissue,
            ) = gnn_ready
            ctrl_matrix = torch.stack(
                [
                    torch.as_tensor(ctrl_ref[ct], dtype=torch.float32)
                    for ct in sorted(cell_line_to_idx, key=cell_line_to_idx.get)
                ]
            )
            heldout_x = torch.as_tensor(
                sc_embeddings[heldout_indices], dtype=torch.float32
            )
            heldout_y_t = torch.as_tensor(test_y_full, dtype=torch.float32)
            heldout_pidx = torch.as_tensor(
                [perturb_name_to_idx.get(d, control_idx) for d in heldout_groups],
                dtype=torch.long,
            )
            heldout_cl_idx = torch.as_tensor(
                [cell_line_to_idx[ct] for ct in heldout_cts], dtype=torch.long
            )
            eppt_bsz = (
                min(args.batch_size, 256) if device.type == "mps" else args.batch_size
            )
            eppt_raw = evaluate_checkpoint(
                checkpoint_path=ckpt_path,
                heldout_indices=heldout_indices,
                heldout_x=heldout_x,
                heldout_y=heldout_y_t,
                heldout_perturb_idx=heldout_pidx,
                heldout_cell_line_idx=heldout_cl_idx,
                embedding_dim=embedding_dim,
                n_genes=adata.n_vars,
                compound_mask=compound_mask,
                base_gnn_x=base_gnn_x,
                gnn_x=gnn_x,
                idx_to_tissue=idx_to_tissue,
                ctrl_matrix=ctrl_matrix,
                device=device,
                batch_size=eppt_bsz,
                collect_preds=True,
            )
            eppt_preds_full = eppt_raw.pop("preds")
            eppt_preds_hvg = eppt_preds_full[:, hvg_idx]
            eppt_metrics = evaluate_predictions(
                eppt_preds_hvg, test_y_hvg, heldout_groups
            )
            elapsed = time.time() - t0
            _summarize_into_wide_row(wide_row, "eppt", eppt_metrics)
            # Also log full-gene EPPT metrics for sanity cross-check
            eppt_full_m = evaluate_predictions(
                eppt_preds_full, test_y_full, heldout_groups
            )
            wide_row["eppt_full_genes_huber_mean"] = float(
                np.mean(eppt_full_m["huber"])
            )
            wide_row["eppt_full_genes_spearman_mean"] = float(
                np.mean(eppt_full_m["spearman"])
            )
            wide_row["eppt_full_genes_pearson_mean"] = float(
                np.mean(eppt_full_m["pearson"])
            )
            per_drug_rows.append(
                _per_drug_row(
                    spec.name, "eppt", heldout_drug, len(hvg_idx), eppt_metrics, elapsed
                )
            )
            per_sample_frames.append(
                _per_sample_frame(
                    spec.name,
                    "eppt",
                    heldout_drug,
                    eppt_metrics,
                    heldout_groups,
                    heldout_cts,
                )
            )
            print(
                f"    [EPPT]      Huber={wide_row['eppt_huber_mean']:.4f}  "
                f"Spearman={wide_row['eppt_spearman_mean']:.4f}  "
                f"Pearson={wide_row['eppt_pearson_mean']:.4f}  ({elapsed:.1f}s)"
            )

        # Shared fold-train and fold-val HVG expression matrices (EPPT's exact split)
        if not args.skip_scbalflow or not args.skip_chemcpa:
            train_expr_hvg = _slice_dense(adata, fold_train_indices, hvg_idx)
            train_drugs = perturbations[fold_train_indices]
            train_cts = cell_types[fold_train_indices]
            val_expr_hvg = _slice_dense(adata, fold_val_indices, hvg_idx)
            val_drugs = perturbations[fold_val_indices]
            val_cts = cell_types[fold_val_indices]
            fold_train_drug_names = sorted(
                {d for d in train_drugs if d != spec.control_value}
            )

        # ── 2. scBalFlow ──────────────────────────────────────────────
        if not args.skip_scbalflow:
            t0 = time.time()
            print("    Training scBalFlow (Stage 1 ResidualMLP+GAI + Stage 2 FM)...")
            sbf_drug_emb = build_scbalflow_drug_embeddings(
                all_drugs=dataset_drugs_all,
                train_drugs=fold_train_drug_names,
                smiles_map=smiles_map,
            )
            sbf_cfg = ScBalFlowConfig(
                stage1_epochs=args.scbalflow_stage1_epochs,
                stage2_epochs=args.scbalflow_stage2_epochs,
                stage2_batch_size=args.scbalflow_batch_size,
                stage2_sampling_steps=args.scbalflow_sampling_steps,
                stage2_max_train_cells=args.scbalflow_max_train_cells,
                r2_threshold=args.scbalflow_r2_threshold,
                seed=args.seed,
            )
            sbf_pred_expr, sbf_info = train_and_predict_scbalflow(
                train_expr=train_expr_hvg,
                train_drugs=train_drugs,
                train_cell_types=train_cts,
                val_expr=val_expr_hvg,
                val_drugs=val_drugs,
                val_cell_types=val_cts,
                control_value=spec.control_value,
                heldout_drug=heldout_drug,
                heldout_cell_types=heldout_cts,
                drug_to_idx=drug_to_idx,
                drug_emb_matrix=sbf_drug_emb,
                device=device,
                cfg=sbf_cfg,
            )
            sbf_pred_lfc = predicted_expr_to_split_lfc(
                pred_expr=sbf_pred_expr,
                eval_adata_hvg=eval_adata_hvg,
                n_train_controls=n_ctrl,
                condition_col=spec.condition_col,
                control_value=spec.control_value,
                heldout_drug=heldout_drug,
                sample_col=spec.sample_col,
                celltype_col=spec.celltype_col,
                floor=lfc_floor,
                cap=lfc_cap,
            )
            sbf_metrics = evaluate_predictions(sbf_pred_lfc, test_y_hvg, heldout_groups)
            elapsed = time.time() - t0
            _summarize_into_wide_row(wide_row, "scbalflow", sbf_metrics)
            wide_row["scbalflow_effective_r2_th"] = sbf_info["effective_r2_threshold"]
            per_drug_rows.append(
                _per_drug_row(
                    spec.name,
                    "scbalflow",
                    heldout_drug,
                    len(hvg_idx),
                    sbf_metrics,
                    elapsed,
                )
            )
            per_sample_frames.append(
                _per_sample_frame(
                    spec.name,
                    "scbalflow",
                    heldout_drug,
                    sbf_metrics,
                    heldout_groups,
                    heldout_cts,
                )
            )
            print(
                f"    [scBalFlow] Huber={wide_row['scbalflow_huber_mean']:.4f}  "
                f"Spearman={wide_row['scbalflow_spearman_mean']:.4f}  "
                f"Pearson={wide_row['scbalflow_pearson_mean']:.4f}  ({elapsed:.1f}s)"
            )

        # ── 3. chemCPA ────────────────────────────────────────────────
        if not args.skip_chemcpa:
            t0 = time.time()
            print("    Training chemCPA (ComPert + RDKit2D + amortized doser)...")
            cpa_drug_emb = build_chemcpa_drug_embeddings(
                all_drugs=dataset_drugs_all,
                train_drugs=fold_train_drug_names,
                smiles_map=smiles_map,
            )
            cpa_cfg = ChemCPAConfig(
                epochs=args.chemcpa_epochs,
                patience=args.chemcpa_patience,
                batch_size=args.chemcpa_batch_size,
                max_train_cells=args.chemcpa_max_train_cells,
                seed=args.seed,
            )
            cpa_pred_expr, _ = train_and_predict_chemcpa(
                train_expr=train_expr_hvg,
                train_drugs=train_drugs,
                train_cell_types=train_cts,
                val_expr=val_expr_hvg,
                val_drugs=val_drugs,
                val_cell_types=val_cts,
                control_value=spec.control_value,
                heldout_drug=heldout_drug,
                heldout_cell_types=heldout_cts,
                drug_to_idx=drug_to_idx,
                drug_emb_matrix=cpa_drug_emb,
                device=device,
                cfg=cpa_cfg,
            )
            cpa_pred_lfc = predicted_expr_to_split_lfc(
                pred_expr=cpa_pred_expr,
                eval_adata_hvg=eval_adata_hvg,
                n_train_controls=n_ctrl,
                condition_col=spec.condition_col,
                control_value=spec.control_value,
                heldout_drug=heldout_drug,
                sample_col=spec.sample_col,
                celltype_col=spec.celltype_col,
                floor=lfc_floor,
                cap=lfc_cap,
            )
            cpa_metrics = evaluate_predictions(cpa_pred_lfc, test_y_hvg, heldout_groups)
            elapsed = time.time() - t0
            _summarize_into_wide_row(wide_row, "chemcpa", cpa_metrics)
            per_drug_rows.append(
                _per_drug_row(
                    spec.name,
                    "chemcpa",
                    heldout_drug,
                    len(hvg_idx),
                    cpa_metrics,
                    elapsed,
                )
            )
            per_sample_frames.append(
                _per_sample_frame(
                    spec.name,
                    "chemcpa",
                    heldout_drug,
                    cpa_metrics,
                    heldout_groups,
                    heldout_cts,
                )
            )
            print(
                f"    [chemCPA]   Huber={wide_row['chemcpa_huber_mean']:.4f}  "
                f"Spearman={wide_row['chemcpa_spearman_mean']:.4f}  "
                f"Pearson={wide_row['chemcpa_pearson_mean']:.4f}  ({elapsed:.1f}s)"
            )

        # Pairwise deltas vs EPPT (mirrors compare_lodo_baselines.py)
        for comp in ("scbalflow", "chemcpa"):
            for metric in ("huber", "spearman", "pearson", "mse"):
                ek, ck = f"eppt_{metric}_mean", f"{comp}_{metric}_mean"
                if ek in wide_row and ck in wide_row:
                    wide_row[f"eppt_minus_{comp}_{metric}"] = (
                        wide_row[ek] - wide_row[ck]
                    )

        wide_rows.append(wide_row)

        # Crash-safe incremental CSV writes after every fold
        write_outputs(out_dir, wide_rows, per_drug_rows, per_sample_frames)

        # Release per-fold dense matrices & MPS/CUDA allocator cache between folds
        gc.collect()
        if device.type == "cuda":
            torch.cuda.empty_cache()
        elif device.type == "mps":
            torch.mps.empty_cache()


def write_outputs(
    out_dir: Path,
    wide_rows: list[dict],
    per_drug_rows: list[dict],
    per_sample_frames: list[pd.DataFrame],
):
    out_dir.mkdir(parents=True, exist_ok=True)
    if wide_rows:
        pd.DataFrame(wide_rows).to_csv(out_dir / "sota_lodo_summary.csv", index=False)
    if per_drug_rows:
        pd.DataFrame(per_drug_rows)[
            [
                "dataset",
                "heldout_drug",
                "method",
                "n_cells",
                "n_genes_eval",
                "huber",
                "spearman",
                "pearson",
                "mse",
                "changed_huber",
                "elapsed_seconds",
            ]
        ].to_csv(out_dir / "sota_lodo_per_drug_metrics.csv", index=False)
        pd.DataFrame(build_macro_summary(per_drug_rows)).to_csv(
            out_dir / "sota_lodo_macro_summary.csv", index=False
        )
    if per_sample_frames:
        pd.concat(per_sample_frames, ignore_index=True).to_csv(
            out_dir / "sota_lodo_per_sample_metrics.csv", index=False
        )


def print_final_tables(per_drug_rows: list[dict]):
    if not per_drug_rows:
        return

    print("\n" + "=" * 92)
    print("PER-DRUG METRICS (EPPT vs scBalFlow vs chemCPA)")
    print("=" * 92)
    df_drug = pd.DataFrame(per_drug_rows)[
        ["dataset", "heldout_drug", "method", "n_cells", "huber", "spearman", "pearson"]
    ]
    print(df_drug.to_string(index=False, float_format=lambda v: f"{v:.4f}"))

    macro = build_macro_summary(per_drug_rows)
    print("\n" + "=" * 92)
    print("MACRO STATS PER METHOD (mean ± std across held-out drugs)")
    print("=" * 92)
    print(
        f"  {'Scope':12s}  {'Method':12s}  {'N':>2s}  "
        f"{'Huber':>15s}  {'Spearman rho':>15s}  {'Pearson r':>15s}"
    )
    print(f"  {'-' * 12}  {'-' * 12}  {'-' * 2}  {'-' * 15}  {'-' * 15}  {'-' * 15}")
    for entry in macro:
        hub = f"{entry['huber_mean']:.4f}±{entry['huber_std']:.4f}"
        rho = f"{entry['spearman_mean']:.4f}±{entry['spearman_std']:.4f}"
        pr = f"{entry['pearson_mean']:.4f}±{entry['pearson_std']:.4f}"
        print(
            f"  {entry['scope']:12s}  {entry['method']:12s}  {entry['n_drugs']:>2d}  "
            f"{hub:>15s}  {rho:>15s}  {pr:>15s}"
        )


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--datasets",
        nargs="+",
        choices=["sciplex3", "dspin"],
        default=["sciplex3", "dspin"],
    )
    parser.add_argument(
        "--n-per-dataset",
        type=int,
        default=3,
        help="Number of random drugs sampled per dataset from each 33-fold pool (default: 3)",
    )
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--sciplex-drugs", nargs="*", default=None)
    parser.add_argument("--dspin-drugs", nargs="*", default=None)
    parser.add_argument(
        "--sciplex-phase",
        choices=["1", "2"],
        default="1",
        help="Sci-Plex-3 checkpoint phase (default: 1 -> phase1.pt)",
    )

    # Path overrides
    parser.add_argument("--sciplex-h5ad", default=SCIPLEX_DEFAULTS["h5ad"])
    parser.add_argument("--sciplex-lodo-dir", default=SCIPLEX_DEFAULTS["lodo_dir"])
    parser.add_argument(
        "--sciplex-genelist-dir", default=SCIPLEX_DEFAULTS["genelist_dir"]
    )
    parser.add_argument("--sciplex-split-json", default=SCIPLEX_DEFAULTS["split_json"])
    parser.add_argument(
        "--sciplex-smiles-json", default=SCIPLEX_DEFAULTS["smiles_json"]
    )
    parser.add_argument("--sciplex-scgpt", default=SCIPLEX_DEFAULTS["scgpt_embeddings"])
    parser.add_argument(
        "--sciplex-lfc-params", default=SCIPLEX_DEFAULTS["lfc_params_json"]
    )

    parser.add_argument("--dspin-h5ad", default=DSPIN_DEFAULTS["h5ad"])
    parser.add_argument("--dspin-lodo-dir", default=DSPIN_DEFAULTS["lodo_dir"])
    parser.add_argument("--dspin-genelist-dir", default=DSPIN_DEFAULTS["genelist_dir"])
    parser.add_argument("--dspin-split-json", default=DSPIN_DEFAULTS["split_json"])
    parser.add_argument("--dspin-smiles-json", default=DSPIN_DEFAULTS["smiles_json"])
    parser.add_argument("--dspin-scgpt", default=DSPIN_DEFAULTS["scgpt_embeddings"])
    parser.add_argument("--dspin-lfc-params", default=DSPIN_DEFAULTS["lfc_params_json"])

    parser.add_argument("--string-npz", default=STRING_NPZ)
    parser.add_argument("--trrust-npz", default=TRRUST_NPZ)
    parser.add_argument(
        "--output-dir",
        default=str(ROOT / "model_output/baseline_comparison/lodo_sota_comparison"),
    )

    # Shared evaluation settings
    parser.add_argument("--n-hvgs", type=int, default=2000)
    parser.add_argument("--batch-size", type=int, default=256)
    parser.add_argument(
        "--device",
        choices=["auto", "cuda", "mps", "cpu"],
        default="auto",
    )

    # scBalFlow hyperparameters
    parser.add_argument("--scbalflow-stage1-epochs", type=int, default=120)
    parser.add_argument("--scbalflow-stage2-epochs", type=int, default=40)
    parser.add_argument("--scbalflow-batch-size", type=int, default=32)
    parser.add_argument("--scbalflow-sampling-steps", type=int, default=50)
    parser.add_argument("--scbalflow-r2-threshold", type=float, default=0.8)
    parser.add_argument("--scbalflow-max-train-cells", type=int, default=0)

    # chemCPA hyperparameters
    parser.add_argument("--chemcpa-epochs", type=int, default=80)
    parser.add_argument("--chemcpa-patience", type=int, default=8)
    parser.add_argument("--chemcpa-batch-size", type=int, default=128)
    parser.add_argument("--chemcpa-max-train-cells", type=int, default=0)

    # Method toggles / resume / smoke test
    parser.add_argument(
        "--resume",
        action="store_true",
        help="Load existing CSVs in --output-dir and skip already-completed folds",
    )
    parser.add_argument("--skip-eppt", action="store_true")
    parser.add_argument("--skip-scbalflow", action="store_true")
    parser.add_argument("--skip-chemcpa", action="store_true")
    parser.add_argument(
        "--smoke-test",
        action="store_true",
        help="Quick end-to-end verification (2 epochs, 2 sampling steps, 1024 train cells)",
    )
    return parser.parse_args()


def resolve_device(choice: str) -> torch.device:
    if choice == "auto":
        if torch.cuda.is_available():
            return torch.device("cuda")
        return torch.device("cpu")
    return torch.device(choice)


def main():
    args = parse_args()
    if args.smoke_test:
        args.scbalflow_stage1_epochs = 5
        args.scbalflow_stage2_epochs = 2
        args.scbalflow_sampling_steps = 4
        args.scbalflow_max_train_cells = 256
        args.chemcpa_epochs = 2
        args.chemcpa_patience = 2
        args.chemcpa_max_train_cells = 1024

    device = resolve_device(args.device)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    print(f"Device: {device} | Output dir: {out_dir}")

    specs = {
        "sciplex3": DatasetSpec(
            name="sciplex3",
            h5ad_path=args.sciplex_h5ad,
            genelist_dir=args.sciplex_genelist_dir,
            split_json=args.sciplex_split_json,
            smiles_json=args.sciplex_smiles_json,
            scgpt_embeddings=args.sciplex_scgpt,
            lodo_dir=args.sciplex_lodo_dir,
            bulkformer_paths=SCIPLEX_DEFAULTS["bulkformer_paths"],
            condition_col="perturbation",
            control_value="control",
            sample_col="plate",
            celltype_col="cell_line",
            checkpoint_filename=f"phase{args.sciplex_phase}.pt",
            signif_csv=SCIPLEX_DEFAULTS["signif_csv"],
            lfc_params_json=args.sciplex_lfc_params,
            default_floor=SCIPLEX_DEFAULTS["default_floor"],
            default_cap=SCIPLEX_DEFAULTS["default_cap"],
        ),
        "dspin": DatasetSpec(
            name="dspin",
            h5ad_path=args.dspin_h5ad,
            genelist_dir=args.dspin_genelist_dir,
            split_json=args.dspin_split_json,
            smiles_json=args.dspin_smiles_json,
            scgpt_embeddings=args.dspin_scgpt,
            lodo_dir=args.dspin_lodo_dir,
            bulkformer_paths=DSPIN_DEFAULTS["bulkformer_paths"],
            condition_col="condition_merged",
            control_value="CONTROL",
            sample_col="sample_batch",
            celltype_col="cell_type_coarse",
            checkpoint_filename="checkpoint.pt",
            signif_csv=DSPIN_DEFAULTS["signif_csv"],
            lfc_params_json=args.dspin_lfc_params,
            default_floor=DSPIN_DEFAULTS["default_floor"],
            default_cap=DSPIN_DEFAULTS["default_cap"],
        ),
    }

    # Resolve drug selections upfront before loading large AnnData objects
    selected_plan = {}
    prepared = {}
    for ds_name in args.datasets:
        spec = specs[ds_name]
        all_drugs, pool_33 = load_dataset_drugs(spec)
        available_folds = discover_dataset_folds(spec, all_drugs)
        smiles_map = load_smiles_map(spec.smiles_json)
        explicit = args.sciplex_drugs if ds_name == "sciplex3" else args.dspin_drugs
        chosen = select_fold_drugs(
            spec=spec,
            fold_pool_33=pool_33,
            available_folds=available_folds,
            smiles_map=smiles_map,
            n_select=args.n_per_dataset,
            seed=args.seed,
            explicit_drugs=explicit,
        )
        selected_plan[ds_name] = chosen
        prepared[ds_name] = (spec, chosen, all_drugs, available_folds, smiles_map)

    wide_rows: list[dict] = []
    per_drug_rows: list[dict] = []
    per_sample_frames: list[pd.DataFrame] = []

    if args.resume:
        sum_p = out_dir / "sota_lodo_summary.csv"
        drug_p = out_dir / "sota_lodo_per_drug_metrics.csv"
        samp_p = out_dir / "sota_lodo_per_sample_metrics.csv"
        if sum_p.is_file():
            wide_rows = pd.read_csv(sum_p).to_dict(orient="records")
        if drug_p.is_file():
            per_drug_rows = pd.read_csv(drug_p).to_dict(orient="records")
        if samp_p.is_file():
            per_sample_frames = [pd.read_csv(samp_p)]
        print(f"Resuming from {out_dir}: loaded {len(wide_rows)} completed fold(s)")

        sel_p = out_dir / "selected_drugs.json"
        if sel_p.is_file():
            prev_drugs = json.load(open(sel_p)).get("drugs", {})
            for ds_k, ds_list in prev_drugs.items():
                merged = list(
                    dict.fromkeys(list(ds_list) + selected_plan.get(ds_k, []))
                )
                selected_plan[ds_k] = merged

    print("Selected LODO drugs (seed={}):".format(args.seed))
    for ds_name, drugs in selected_plan.items():
        print(f"  {ds_name}: {drugs}")
    with open(out_dir / "selected_drugs.json", "w") as f:
        json.dump(
            {
                "seed": args.seed,
                "n_per_dataset": args.n_per_dataset,
                "drugs": selected_plan,
            },
            f,
            indent=2,
        )

    for ds_name in args.datasets:
        spec, chosen, all_drugs, available_folds, smiles_map = prepared[ds_name]
        run_dataset_comparison(
            spec=spec,
            chosen_drugs=chosen,
            all_drugs=all_drugs,
            available_folds=available_folds,
            smiles_map=smiles_map,
            args=args,
            device=device,
            out_dir=out_dir,
            wide_rows=wide_rows,
            per_drug_rows=per_drug_rows,
            per_sample_frames=per_sample_frames,
        )

    print_final_tables(per_drug_rows)
    print(f"\nSaved outputs under {out_dir}:")
    for fname in (
        "selected_drugs.json",
        "sota_lodo_per_drug_metrics.csv",
        "sota_lodo_macro_summary.csv",
        "sota_lodo_summary.csv",
        "sota_lodo_per_sample_metrics.csv",
    ):
        print(f"  {out_dir / fname}")


if __name__ == "__main__":
    main()
