"""Compare LODO checkpoints with ML baselines.

Each fold is evaluated on its own held-out drug. Baselines are fit using the
fold's ``train`` rows from ``split_assignments.csv``; the held-out drug is
never used for fitting.

Per method, each fold reports the same metric set as
``compare_loso_baselines.py``: per-sample MSE, Huber, Pearson and Spearman.
The per-drug table keeps the regression metrics only (Huber, changed-Huber,
Pearson, Spearman; MSE stays in the fold summary and per-sample table) --
the top-k DEG metrics (``deg_*``, up/down recovery, ``vec_l2``/``vec_cosine``,
responses) are gone, and the perturbation-level scoreboard keeps only the
Huber / changed-Huber mean±std columns.  Outputs are a wide summary CSV (one
row per fold) plus ``lodo_per_sample_metrics.csv``,
``lodo_per_drug_metrics.csv`` and ``lodo_scoreboard.csv``.

MI-weighted metrics are intentionally not computed.

Usage::

    python scripts/model_result_comparison/compare_lodo_baselines.py

Override paths as needed::

    python scripts/model_result_comparison/compare_lodo_baselines.py \
        --lodo-dir /path/to/checkpoints/lodo \
        --output-csv /path/to/lodo_baseline_summary.csv
"""

import argparse
import json
import os
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import torch
from sklearn.decomposition import PCA
from torch.utils.data import DataLoader, TensorDataset

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR.parent.parent / "src"))
# Repository root, so the fallback `scripts.model_result_comparison...` import
# below works regardless of the current working directory.
sys.path.insert(0, str(SCRIPT_DIR.parent.parent))

try:  # Support both direct script execution and package imports.
    from .compare_loso_baselines import (  # noqa: E402
        compute_baseline_predictions,
        evaluate_eppt_on_loader,
        evaluate_predictions,
        write_per_cell_gene_table,
    )
except ImportError:  # pragma: no cover - exercised by direct execution.
    from scripts.model_result_comparison.compare_loso_baselines import (  # noqa: E402
        compute_baseline_predictions,
        evaluate_eppt_on_loader,
        evaluate_predictions,
        write_per_cell_gene_table,
    )
from eppt.context_models.load_gnn_bulk import GNNBulkConfig, GNNBulkEmbedding  # noqa: E402
from eppt.model import EPPTModel  # noqa: E402
from eppt.utils import (  # noqa: E402
    compute_split_lfc_targets,
    load_scgpt_embeddings,
)


CONDITION_COL = "condition_merged"
CONTROL_VALUE = "CONTROL"
SAMPLE_COL = "sample_batch"
CELLTYPE_COL = "cell_type_coarse"

LODO_DIR = "path/to/lodo"
DEFAULT_LFC_PARAMS_JSON = "path/to/d-spin_lfc_compression_params.json"
DEFAULT_LFC_FLOOR = 0.0313999124019684
DEFAULT_LFC_CAP = 2.0

H5AD_PATH = "path/to/d-spin_processed.h5ad"
GENELIST_DIR = "path/to/filtered_exact_synon_collated"
SPLIT_JSON = "path/to/d-spin_drug_split.json"

STRING_NPZ = "path/to/final_embeddings.npz"
TRRUST_NPZ = "path/to/final_embeddings.npz"
# BulkFormer embeddings (cell-line specific)
BULKFORMER_DIR = "path/to/ready"
BULKFORMER_PATHS = {
    ct: os.path.join(BULKFORMER_DIR, f"{ct}_gene_embeddings.npz")
    for ct in ("CD8T", "CD4T", "Myeloid")
}
BULKFORMER_PATHS["B_cell"] = os.path.join(BULKFORMER_DIR, "BCell_gene_embeddings.npz")
SCGPT_EMBEDDINGS_PATH = "path/to/dspin_scgpt_embeddings.npz"

# The saved d-spin fold reports use these spellings for labels that have
# different spellings in the current h5ad and split JSON.
REPORT_TO_DATASET_DRUG = {
    "(+:-)-Sulfinpyrazone": "(+/-)-Sulfinpyrazone",
    "BMS202 (PD-1_PD-L1 inhibitor 2)": "BMS202 (PD-1/PD-L1 inhibitor 2)",
    "PD-1_PD-L1 inhibitor 1": "PD-1/PD-L1 inhibitor 1",
    "Dexrazoxane HCl": "Dexrazoxane HCI",
}


METHODS = (
    "eppt",
    "no_change",
    "context_mean",
    "scgpt_knn",
    "pca_knn",
    "random_knn",
    "string_gnn",
)


def _legacy_safe_name(drug: str) -> str:
    """Match the checkpoint folder naming used by the training script."""
    return (
        drug.strip()
        .replace("/", "_")
        .replace("?", "")
        .replace(" ", "_")
        .replace("(", "")
        .replace(")", "")[:60]
    )


def safe_name(drug: str) -> str:
    """Make a filesystem name, normalizing the two known CTD spelling variants."""
    drug = drug.strip()
    drug = re.sub(r"^\(\+/-\)-Sulfinpyrazone$", "(+:-)-Sulfinpyrazone", drug)
    drug = re.sub(r"^Dexrazoxane HCI$", "Dexrazoxane HCl", drug)
    return _legacy_safe_name(drug)


def build_gene_list_dict(drug_names, genelist_dir):
    """Build the all-drug CTD mapping needed for checkpoint-compatible masks.

    CTD files may retain the spellings used in the saved training reports.
    Check those explicit alternatives as well as the dataset label and its
    filesystem-safe forms. Report spellings also preserve the original CTD
    filenames, which can contain spaces and parentheses.
    """
    result = {}
    dataset_to_report = {
        dataset: report for report, dataset in REPORT_TO_DATASET_DRUG.items()
    }
    for drug in drug_names:
        candidates = []
        for label in (drug, dataset_to_report.get(drug, drug)):
            stem = label.strip().replace("/", "_").replace("?", "")
            if stem.endswith("_CD3"):
                stem = stem[:-4]
            candidates.extend((stem, safe_name(label)))
        for stem in dict.fromkeys(candidates):
            csv_path = Path(genelist_dir) / f"{stem}.csv"
            if csv_path.is_file():
                result[drug] = str(csv_path)
                break
        else:
            print(f"  WARNING: missing CTD gene list for {drug!r} in {genelist_dir}")
    return result


def load_drug_split(split_json):
    with open(split_json) as handle:
        split = json.load(handle)
    all_drugs = split.get("drugs", split.get("drugs"))
    if not all_drugs:
        raise ValueError(f"No drugs found in {split_json}")
    return list(all_drugs)


def discover_folds(lodo_dir, all_drugs):
    """Return (held-out drug, checkpoint, split report) for completed folds."""
    safe_to_drug = {}
    for drug in all_drugs:
        for key in {safe_name(drug), _legacy_safe_name(drug)}:
            if key in safe_to_drug and safe_to_drug[key] != drug:
                raise ValueError(f"Duplicate safe LODO name {key!r}")
            safe_to_drug[key] = drug

    folds = []
    for fold_dir in sorted(Path(lodo_dir).iterdir()):
        if not fold_dir.is_dir():
            continue
        checkpoint = fold_dir / "checkpoint.pt"
        assignments_path = fold_dir / "split_assignments.csv"
        if not checkpoint.exists():
            continue
        if not assignments_path.exists():
            raise FileNotFoundError(
                f"{fold_dir} has checkpoint.pt but no split_assignments.csv"
            )

        heldout_drug = None
        result_path = fold_dir / "fold_result.json"
        if result_path.exists():
            with open(result_path) as handle:
                heldout_drug = json.load(handle).get("held_out_drug")
            heldout_drug = REPORT_TO_DATASET_DRUG.get(heldout_drug, heldout_drug)
        if heldout_drug is None:
            heldout_drug = safe_to_drug.get(fold_dir.name)
        if heldout_drug is None:
            raise ValueError(
                f"Cannot map LODO folder {fold_dir.name!r} to a drug in the split JSON"
            )
        folds.append((heldout_drug, checkpoint, assignments_path))

    if not folds:
        raise FileNotFoundError(f"No .pt checkpoints found under {lodo_dir}")
    return folds


def read_fold_masks(
    assignments_path, perturbations, heldout_drug, all_drugs, cell_types=None
):
    """Return baseline-fit and held-out indices for one LODO fold."""
    training_mask = (perturbations == CONTROL_VALUE) | np.isin(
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
        actual = (
            assignments["perturbation"]
            .astype(str)
            .replace(REPORT_TO_DATASET_DRUG)
            .to_numpy()
        )
        if not np.array_equal(actual, expected):
            raise ValueError(
                f"{assignments_path} does not match the current dataset ordering"
            )

    if cell_types is not None and CELLTYPE_COL in assignments:
        expected_types = np.asarray(cell_types)[training_indices].astype(str)
        actual_types = assignments[CELLTYPE_COL].astype(str).to_numpy()
        if not np.array_equal(actual_types, expected_types):
            raise ValueError(
                f"{assignments_path} cell types do not match the current dataset ordering"
            )

    fold_train_indices = training_indices[
        assignments["split"].astype(str).to_numpy() == "train"
    ]
    if len(fold_train_indices) == 0:
        raise ValueError(f"No train rows found in {assignments_path}")
    if len(heldout_indices) == 0:
        raise ValueError(f"No cells found for held-out drug {heldout_drug!r}")
    return fold_train_indices, heldout_indices


def make_gnn_inputs(all_drugs, args):
    """Load GNN/BulkFormer inputs once; every fold uses the same tensors."""
    composite_dict = build_gene_list_dict(all_drugs, args.genelist_dir)
    gnn_config = GNNBulkConfig(
        main_gnn_embeddings_paths={
            "STRING GNN": args.string_npz,
            "TRRUST GNN": args.trrust_npz,
        },
        composite_exposure_dictionary=composite_dict,
        bulkformer_embeddings_paths=args.bulkformer_paths,
    )
    gnn_bundle = GNNBulkEmbedding(gnn_config).load_filter_gnn()

    compound_mask = gnn_bundle.compound_mask
    compound_mask = torch.cat(
        [compound_mask, torch.zeros(compound_mask.shape[0], 1)], dim=1
    )
    control_idx = compound_mask.shape[1] - 1
    perturb_name_to_idx = {
        name: index for index, name in enumerate(gnn_bundle.compound_names)
    }

    if gnn_bundle.bulkformer_embeddings:
        gnn_x = {
            tissue: torch.cat([gnn_bundle.embeddings, embedding], dim=-1)
            for tissue, embedding in gnn_bundle.bulkformer_embeddings.items()
        }
    else:
        gnn_x = gnn_bundle.embeddings

    return (
        gnn_bundle,
        compound_mask,
        control_idx,
        perturb_name_to_idx,
        gnn_bundle.embeddings,
        gnn_x,
    )


def evaluate_checkpoint(
    checkpoint_path,
    heldout_indices,
    heldout_x,
    heldout_y,
    heldout_perturb_idx,
    heldout_cell_line_idx,
    embedding_dim,
    n_genes,
    compound_mask,
    base_gnn_x,
    gnn_x,
    idx_to_tissue,
    device,
    batch_size,
    collect_preds=False,
    ctrl_matrix=None,
):
    """Evaluate one checkpoint on only its held-out drug cells.

    With ``collect_preds=True`` the returned dict also carries 'preds'
    ([n_heldout, n_genes]), which :func:`evaluate_predictions` needs for the
    correlation / DEG metrics.
    """
    state = torch.load(checkpoint_path, weights_only=True, map_location=device)
    try:
        checkpoint_gnn_dim = state["attn.gnn_proj.weight"].shape[1]
    except KeyError as exc:
        raise KeyError(f"Missing attn.gnn_proj.weight in {checkpoint_path}") from exc

    full_gnn_dim = (
        next(iter(gnn_x.values())).shape[-1]
        if isinstance(gnn_x, dict)
        else gnn_x.shape[-1]
    )
    checkpoint_gnn_x = gnn_x if checkpoint_gnn_dim == full_gnn_dim else base_gnn_x
    loaded_gnn_dim = (
        next(iter(checkpoint_gnn_x.values())).shape[-1]
        if isinstance(checkpoint_gnn_x, dict)
        else checkpoint_gnn_x.shape[-1]
    )
    if checkpoint_gnn_dim != loaded_gnn_dim:
        raise ValueError(
            f"Checkpoint expects GNN dimension {checkpoint_gnn_dim}, but the loaded "
            f"inputs provide {loaded_gnn_dim}"
        )

    model = EPPTModel(
        compound_mask=compound_mask,
        embedding_dim=embedding_dim,
        gnn_concat_dim=checkpoint_gnn_dim,
        n_genes=n_genes,
    )
    model.load_state_dict(state)
    model.to(device)
    model.attn.compound_mask = model.attn.compound_mask.to(device)

    dataset = TensorDataset(
        heldout_x,
        heldout_y,
        heldout_perturb_idx,
        torch.as_tensor(heldout_indices, dtype=torch.long),
        heldout_cell_line_idx,
    )
    loader = DataLoader(
        dataset,
        batch_size=batch_size,
        shuffle=False,
        num_workers=0,
        pin_memory=device.type == "cuda",
    )
    metrics = evaluate_eppt_on_loader(
        model,
        loader,
        checkpoint_gnn_x,
        device,
        idx_to_tissue,
        mi_weights=None,
        collect_preds=collect_preds,
        ctrl_matrix=ctrl_matrix,
    )
    del model, loader, dataset
    if device.type == "cuda":
        torch.cuda.empty_cache()
    return metrics


def summarize_method(row, method, metrics):
    """Write per-fold summary columns for one method into ``row``.

    ``metrics`` is the dict returned by :func:`evaluate_predictions`
    (per-sample 'mse'/'huber'/'pearson'/'spearman' arrays).
    """
    for metric_name in ("mse", "huber", "pearson", "spearman"):
        values = np.asarray(metrics[metric_name])
        row[f"{method}_{metric_name}_mean"] = float(values.mean())
        row[f"{method}_{metric_name}_std"] = float(values.std())


def _per_sample_frame(method, heldout_drug, metrics, groups, cell_lines):
    """Long-format per-cell regression rows (top-k DEG responses removed)."""
    return pd.DataFrame(
        {
            "method": method,
            "heldout_drug": heldout_drug,
            "perturbation": groups,
            "cell_line": cell_lines,
            "mse": metrics["mse"],
            "huber": metrics["huber"],
            "pearson": metrics["pearson"],
            "spearman": metrics["spearman"],
            "changed_n": metrics["changed_n"],
            "changed_mae": metrics["changed_mae"],
            "changed_bias": metrics["changed_bias"],
            "changed_huber": metrics["changed_huber"],
            "changed_spearman": metrics["changed_spearman"],
        }
    )


def _per_drug_row(method, heldout_drug, metrics):
    """Long-format per-drug row (one held-out drug per fold/method).

    Per-sample metrics are averaged over the fold's eval cells, which are all
    the held-out drug's cells — so the plain mean is the per-drug mean.
    """
    out = {
        "method": method,
        "heldout_drug": heldout_drug,
        "drug": heldout_drug,
        "category": "high-data",  # LODO folds hold out high-data drugs
        "n_cells": int(len(np.asarray(metrics["huber"]))),
    }
    for metric_name in ("huber", "pearson", "spearman"):
        out[metric_name] = float(np.asarray(metrics[metric_name]).mean())
    out["changed_huber"] = float(np.nanmean(metrics["changed_huber"]))
    return out


def fit_fold_pca(raw_x, fold_train_indices, heldout_indices, seed, max_fit_cells):
    """Fit PCA on fold-train cells only, then transform train + held-out cells.

    Fitting PCA on all cells (the previous behaviour) let the held-out drug's
    covariance structure shape the pca_knn baseline's features — the same
    feature-space leak described in docs/issues/001_lfc_target_leakage.md.
    ``max_fit_cells`` caps the fit set (seeded subsample of fold-train cells)
    to keep per-fold PCA tractable across many folds; 0 disables the cap.
    """
    fit_indices = fold_train_indices
    if max_fit_cells and len(fit_indices) > max_fit_cells:
        fit_indices = np.random.default_rng(seed).choice(
            fit_indices, size=max_fit_cells, replace=False
        )
    n_components = min(100, len(fit_indices), raw_x.shape[1])
    pca = PCA(n_components=n_components, random_state=seed)
    pca.fit(raw_x[fit_indices])
    train_emb = pca.transform(raw_x[fold_train_indices])
    test_emb = pca.transform(raw_x[heldout_indices])
    return train_emb, test_emb


def build_string_gnn_embeddings(raw_x, var_names, string_npz):
    """Expression-weighted per-cell STRING GNN embeddings for the kNN baseline.

    Mirrors compare_loso_baselines.py §3b exactly: gene embeddings are matched
    case-insensitively and each cell is represented by the expression-weighted
    mean of its gene embeddings. Computed once for the whole dataset — every
    fold slices it, so the held-out drug contributes nothing beyond its own
    expression (the same data any embedding baseline sees).
    """
    string_obj = np.load(string_npz, allow_pickle=False)
    string_gene_to_emb = {k.strip().lower(): string_obj[k] for k in string_obj.files}
    string_emb_dim = next(iter(string_gene_to_emb.values())).shape[0]

    dataset_genes = [g.strip().lower() for g in var_names]
    string_emb_matrix = np.zeros((len(dataset_genes), string_emb_dim), dtype=np.float32)
    matched = 0
    for i, gene in enumerate(dataset_genes):
        if gene in string_gene_to_emb:
            string_emb_matrix[i] = string_gene_to_emb[gene]
            matched += 1
    print(f"    STRING GNN matched: {matched}/{len(dataset_genes)} genes")

    # Weighted mean: expression-weighted average of gene embeddings per cell
    x_norm = raw_x / (raw_x.sum(axis=1, keepdims=True) + 1e-8)
    string_gnn_full = x_norm @ string_emb_matrix  # [n_cells, string_emb_dim]
    print(f"    STRING GNN cell embeddings: {string_gnn_full.shape}")
    return string_gnn_full


def run_fold(
    heldout_drug,
    checkpoint_path,
    assignments_path,
    args,
    adata,
    perturbations,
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
    fold_train_indices, heldout_indices = read_fold_masks(
        assignments_path, perturbations, heldout_drug, args.all_drugs, args.cell_lines
    )

    train_emb = sc_embeddings[fold_train_indices]
    test_emb = sc_embeddings[heldout_indices]
    # Fit targets use only fold-train rows. Held-out targets are computed from
    # held-out drug cells against controls from those same train rows, matching
    # run_lodo.py without using validation/test control plates.
    lfc_kwargs = {}
    if getattr(args, "lfc_floor", None) is not None:
        lfc_kwargs["floor"] = float(args.lfc_floor)
    if getattr(args, "lfc_cap", None) is not None:
        lfc_kwargs["cap"] = float(args.lfc_cap)

    train_y_tensor, ctrl_ref = compute_split_lfc_targets(
        adata=adata[fold_train_indices],
        condition_col=CONDITION_COL,
        control_value=CONTROL_VALUE,
        perturbed_value=[drug for drug in args.all_drugs if drug != heldout_drug],
        sample_col=SAMPLE_COL,
        celltype_col=CELLTYPE_COL,
        split_masks={"train": np.ones(len(fold_train_indices), dtype=bool)},
        return_control=True,
        **lfc_kwargs,
    )
    train_y = train_y_tensor.numpy()
    # Train-only control reference (issue #001) as per-cell-line matrix for the
    # control-conditioned decoder. Row i matches cell_line_idx == i — the FULL
    # cell_line_to_idx ordering (idx_to_tissue is BulkFormer-filtered).
    ctrl_matrix = torch.stack(
        [
            torch.as_tensor(ctrl_ref[name], dtype=torch.float32)
            for name in sorted(cell_line_to_idx, key=cell_line_to_idx.get)
        ]
    )  # [n_cell_lines, n_genes]
    train_control_indices = fold_train_indices[
        perturbations[fold_train_indices] == CONTROL_VALUE
    ]
    eval_indices = np.concatenate([train_control_indices, heldout_indices])
    eval_adata = adata[eval_indices].copy()
    n_train_controls = len(train_control_indices)
    eval_split_masks = {
        "train": np.arange(len(eval_indices)) < n_train_controls,
        "heldout": np.arange(len(eval_indices)) >= n_train_controls,
    }
    heldout_targets = compute_split_lfc_targets(
        adata=eval_adata,
        condition_col=CONDITION_COL,
        control_value=CONTROL_VALUE,
        perturbed_value=[heldout_drug],
        sample_col=SAMPLE_COL,
        celltype_col=CELLTYPE_COL,
        split_masks=eval_split_masks,
        **lfc_kwargs,
    )
    test_y = heldout_targets[n_train_controls:].numpy()

    pca_train_emb, pca_test_emb = fit_fold_pca(
        raw_x,
        fold_train_indices,
        heldout_indices,
        seed=args.seed,
        max_fit_cells=args.pca_fit_cells,
    )
    random_train_emb = random_embeddings[fold_train_indices]
    random_test_emb = random_embeddings[heldout_indices]
    string_train_emb = string_gnn_embeddings[fold_train_indices]
    string_test_emb = string_gnn_embeddings[heldout_indices]

    row = {
        "heldout_drug": heldout_drug,
        "checkpoint": str(checkpoint_path),
        "n_fold_training_cells": int(len(fold_train_indices)),
        "n_heldout_cells": int(len(heldout_indices)),
    }

    baseline_inputs = {
        "no_change": (train_emb, test_emb, "no_change"),
        "context_mean": (train_emb, test_emb, "context_mean"),
        "scgpt_knn": (train_emb, test_emb, "knn"),
        "pca_knn": (pca_train_emb, pca_test_emb, "knn"),
        "random_knn": (random_train_emb, random_test_emb, "knn"),
        "string_gnn": (string_train_emb, string_test_emb, "knn"),
    }
    baseline_metrics = {}
    heldout_groups = perturbations[heldout_indices]
    heldout_cell_lines = args.cell_lines[heldout_indices]
    per_sample_frames = []
    per_drug_rows = []
    gene_preds = {}  # raw per-cell x per-gene matrices, dumped per fold
    for method, (fit_emb, eval_emb, estimator) in baseline_inputs.items():
        print(f"    Running {method}...")
        predictions = compute_baseline_predictions(
            estimator,
            fit_emb,
            train_y,
            eval_emb,
            n_jobs=args.n_jobs,
        )
        # Keep the raw [n_heldout, n_genes] matrix for the per-cell gene table.
        gene_preds[method] = predictions.astype(np.float32)
        # Uniform metric path: same formulas as compare_loso_baselines
        baseline_metrics[method] = evaluate_predictions(
            predictions,
            test_y,
            heldout_groups,
        )
        summarize_method(row, method, baseline_metrics[method])
        per_sample_frames.append(
            _per_sample_frame(
                method,
                heldout_drug,
                baseline_metrics[method],
                heldout_groups,
                heldout_cell_lines,
            )
        )
        per_drug_rows.append(
            _per_drug_row(method, heldout_drug, baseline_metrics[method])
        )

    heldout_x = torch.as_tensor(test_emb, dtype=torch.float32)
    heldout_y = torch.as_tensor(test_y, dtype=torch.float32)
    heldout_perturb_idx = torch.as_tensor(
        [
            perturb_name_to_idx.get(perturbations[index], control_idx)
            for index in heldout_indices
        ],
        dtype=torch.long,
    )
    heldout_cell_line_idx = torch.as_tensor(
        [cell_line_to_idx[cell_line] for cell_line in args.cell_lines[heldout_indices]],
        dtype=torch.long,
    )
    eppt_raw = evaluate_checkpoint(
        checkpoint_path=checkpoint_path,
        heldout_indices=heldout_indices,
        heldout_x=heldout_x,
        heldout_y=heldout_y,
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
    eppt_preds = eppt_raw.pop("preds")
    gene_preds["eppt"] = eppt_preds.astype(np.float32)
    # Uniform metric path: same formulas as every baseline
    eppt_metrics = evaluate_predictions(
        eppt_preds,
        test_y,
        heldout_groups,
    )
    summarize_method(row, "eppt", eppt_metrics)

    per_sample_frames.append(
        _per_sample_frame(
            "eppt",
            heldout_drug,
            eppt_metrics,
            heldout_groups,
            heldout_cell_lines,
        )
    )
    per_drug_rows.append(_per_drug_row("eppt", heldout_drug, eppt_metrics))

    for baseline in METHODS[1:]:
        for metric in ("mse", "huber", "pearson", "spearman"):
            row[f"eppt_minus_{baseline}_{metric}"] = (
                row[f"eppt_{metric}_mean"] - row[f"{baseline}_{metric}_mean"]
            )

    # Raw per-cell x per-gene true/pred LFC tables (un-averaged), one file
    # per method under per_cell_gene_lfc/ next to --output-csv.
    if args.gene_table != "none":
        wanted = (
            gene_preds if args.gene_table == "all" else {"eppt": gene_preds.get("eppt")}
        )
        for method, pred_matrix in wanted.items():
            if pred_matrix is None:
                continue
            write_per_cell_gene_table(
                str(Path(args.output_csv).parent),
                safe_name(heldout_drug),
                method,
                adata.var_names,
                test_y,
                pred_matrix,
                heldout_groups,
                heldout_cell_lines,
            )

    return row, per_sample_frames, per_drug_rows


def build_scoreboard(all_drug_rows):
    """Aggregate per-drug rows into one row per method (mean over folds).

    Feeds both the printed perturbation-level scoreboard and
    ``lodo_scoreboard.csv``: per-cell Huber over all genes and over the
    true-changed genes (|LFC| > 1), mean ± std over the held-out-drug folds.
    """

    def _mean(method_rows, key):
        vals = [r[key] for r in method_rows if r[key] == r[key]]  # drop NaN
        return float(np.mean(vals)) if vals else float("nan")

    def _std(method_rows, key):
        vals = [r[key] for r in method_rows if r[key] == r[key]]  # drop NaN
        return float(np.std(vals)) if vals else float("nan")

    scoreboard = []
    for name in METHODS:
        method_rows = [r for r in all_drug_rows if r["method"] == name]
        if not method_rows:
            continue
        scoreboard.append(
            {
                "method": name,
                "huber": _mean(method_rows, "huber"),
                "huber_std": _std(method_rows, "huber"),
                "changed_huber": _mean(method_rows, "changed_huber"),
                "changed_huber_std": _std(method_rows, "changed_huber"),
            }
        )
    return scoreboard


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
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
        "--drugs",
        nargs="*",
        default=None,
        help="Only evaluate these held-out drugs (space-separated, e.g. "
        "'--drugs Decitabine'); default: all completed folds. When set, all "
        "outputs default under model_output/baseline_comparison/lodo_specified/ "
        "so full-run files are not overwritten",
    )
    parser.add_argument(
        "--output-csv",
        default=None,
        help="Wide summary CSV (default: model_output/baseline_comparison/"
        "lodo_baseline_summary.csv, or .../lodo_specified/lodo_baseline_summary.csv "
        "when --drugs is given)",
    )
    parser.add_argument(
        "--per-sample-csv",
        default=None,
        help="Long-format per-cell metrics (default: lodo_per_sample_metrics.csv "
        "next to --output-csv)",
    )
    parser.add_argument(
        "--per-drug-csv",
        default=None,
        help="Long-format per-drug metrics (default: lodo_per_drug_metrics.csv "
        "next to --output-csv)",
    )
    parser.add_argument(
        "--scoreboard-csv",
        default=None,
        help="Huber scoreboard aggregated over folds "
        "(default: lodo_scoreboard.csv next to --output-csv)",
    )
    parser.add_argument(
        "--gene-table",
        choices=["all", "eppt", "none"],
        default="all",
        help="Write raw per-cell x per-gene true/pred LFC tables under "
        "per_cell_gene_lfc/ next to --output-csv (one file per fold and method; "
        "large — use Parquet): 'all' = every method, 'eppt' = EPPT only, "
        "'none' = skip",
    )
    parser.add_argument("--n-jobs", type=int, default=1)
    parser.add_argument("--batch-size", type=int, default=128)
    parser.add_argument(
        "--pca-fit-cells",
        type=int,
        default=30000,
        help="Max fold-train cells used to fit per-fold PCA (0 = use all)",
    )
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument(
        "--lfc-params-json",
        default=None,
        help="Path to *_lfc_compression_params.json (default: auto-detected next to --lodo-dir)",
    )
    parser.add_argument(
        "--lfc-floor",
        type=float,
        default=None,
        help=f"Override LFC compression floor (default from JSON or {DEFAULT_LFC_FLOOR:.6f})",
    )
    parser.add_argument(
        "--lfc-cap",
        type=float,
        default=None,
        help=f"Override LFC compression cap (default from JSON or {DEFAULT_LFC_CAP:.6f})",
    )
    parser.add_argument(
        "--resume",
        action="store_true",
        help="Load existing summary/per-drug/per-sample CSVs and skip already-completed folds",
    )
    return parser.parse_args()


def resolve_lfc_params(args) -> tuple[float, float]:
    """Resolve (floor, cap) from CLI overrides, lfc_compression_params.json, or D-SPIN defaults."""
    candidates: list[Path] = []
    if args.lfc_params_json:
        candidates.append(Path(args.lfc_params_json))
    else:
        lodo_path = Path(args.lodo_dir)
        if len(lodo_path.parents) >= 2:
            candidates.append(
                lodo_path.parents[1] / "d-spin_lfc_compression_params.json"
            )
            candidates.append(lodo_path.parents[1] / "lfc_compression_params.json")
        candidates.append(Path(DEFAULT_LFC_PARAMS_JSON))

    floor, cap = DEFAULT_LFC_FLOOR, DEFAULT_LFC_CAP
    loaded_from = None
    for cand in candidates:
        try:
            if cand.is_file():
                with open(cand) as f:
                    params = json.load(f)
                floor = float(params["floor"])
                cap = float(params["cap"])
                loaded_from = cand
                break
        except OSError:
            continue

    if args.lfc_floor is not None:
        floor = float(args.lfc_floor)
    if args.lfc_cap is not None:
        cap = float(args.lfc_cap)

    if loaded_from is not None and args.lfc_floor is None and args.lfc_cap is None:
        print(
            f"LFC compression params ({loaded_from.name}): floor={floor:.6f}, cap={cap:.6f}"
        )
    else:
        src = loaded_from.name if loaded_from is not None else "D-SPIN defaults"
        print(f"LFC compression params ({src} + CLI): floor={floor:.6f}, cap={cap:.6f}")
    return floor, cap


def main():
    args = parse_args()
    args.lfc_floor, args.lfc_cap = resolve_lfc_params(args)
    args.all_drugs = load_drug_split(args.split_json)
    if args.output_csv is None:
        summary_dir = (
            "model_output/baseline_comparison/lodo_specified"
            if args.drugs
            else "model_output/baseline_comparison"
        )
        args.output_csv = str(Path(summary_dir) / "lodo_baseline_summary.csv")
    out_dir = Path(args.output_csv).parent
    if args.per_sample_csv is None:
        args.per_sample_csv = str(out_dir / "lodo_per_sample_metrics.csv")
    if args.per_drug_csv is None:
        args.per_drug_csv = str(out_dir / "lodo_per_drug_metrics.csv")
    if args.scoreboard_csv is None:
        args.scoreboard_csv = str(out_dir / "lodo_scoreboard.csv")
    if args.bulkformer_paths is None:
        args.bulkformer_paths = BULKFORMER_PATHS
    else:
        parsed_paths = {}
        for value in args.bulkformer_paths:
            try:
                cell_line, path = value.split("=", 1)
            except ValueError as exc:
                raise ValueError(
                    f"Expected --bulkformer-path CELL_LINE=PATH, got {value!r}"
                ) from exc
            parsed_paths[cell_line] = path
        args.bulkformer_paths = parsed_paths

    folds = discover_folds(args.lodo_dir, args.all_drugs)
    print(f"Found {len(folds)} completed LODO folds")
    if args.drugs:
        wanted = {d.strip() for d in args.drugs if d.strip()}
        available = {heldout for heldout, _, _ in folds}
        missing = sorted(wanted - available)
        if missing:
            raise SystemExit(
                f"--drugs with no completed fold: {missing}\n"
                f"Available: {sorted(available)}"
            )
        folds = [f for f in folds if f[0] in wanted]
        print(f"--drugs: evaluating {len(folds)} fold(s): {[d for d, _, _ in folds]}")

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Device: {device}")
    print("MI metrics: disabled")

    print("Loading dataset...")
    adata = sc.read_h5ad(args.h5ad)
    perturbations = np.asarray(adata.obs[CONDITION_COL], dtype=str)
    cell_lines = np.asarray(adata.obs[CELLTYPE_COL], dtype=str)
    args.cell_lines = cell_lines
    print("Loading scGPT embeddings...")
    sc_embeddings_tensor, embedding_dim, _ = load_scgpt_embeddings(
        h5ad_path=args.h5ad,
        cache_path=args.scgpt_embeddings,
    )
    sc_embeddings = sc_embeddings_tensor.cpu().numpy()
    if len(sc_embeddings) != len(adata):
        raise ValueError(
            f"scGPT embeddings have {len(sc_embeddings):,} rows, but dataset has "
            f"{len(adata):,} cells"
        )
    if embedding_dim != sc_embeddings.shape[1]:
        raise ValueError("Embedding dimension metadata does not match embedding array")

    print("Loading raw expression and generating random embeddings...")
    raw_x = adata.X.toarray() if hasattr(adata.X, "toarray") else np.asarray(adata.X)
    # PCA is fit per fold inside run_fold on fold-train cells only, so the
    # held-out drug never shapes the pca_knn baseline's features.
    random_embeddings = (
        np.random.default_rng(args.seed)
        .standard_normal((len(adata), 100))
        .astype(np.float32)
    )

    print("Loading STRING GNN embeddings for the string_gnn baseline...")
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
    cell_lines_sorted = sorted(set(cell_lines))
    cell_line_to_idx = {
        cell_line: index for index, cell_line in enumerate(cell_lines_sorted)
    }
    idx_to_tissue = {
        index: cell_line
        for cell_line, index in cell_line_to_idx.items()
        if not isinstance(gnn_x, dict) or cell_line in gnn_x
    }

    results = []
    all_sample_frames = []
    all_drug_rows = []
    completed_drugs: set[str] = set()
    if args.resume:
        sum_p = Path(args.output_csv)
        drug_p = Path(args.per_drug_csv)
        samp_p = Path(args.per_sample_csv)
        if sum_p.is_file() and drug_p.is_file() and samp_p.is_file():
            prev_sum = pd.read_csv(sum_p)
            prev_drug = pd.read_csv(drug_p)
            prev_samp = pd.read_csv(samp_p)
            # Only treat a fold as complete if it is present in all 3 CSVs
            done_set = (
                set(prev_sum["heldout_drug"].astype(str))
                & set(prev_drug["heldout_drug"].astype(str))
                & set(prev_samp["heldout_drug"].astype(str))
            )
            completed_drugs = done_set
            results = prev_sum[
                prev_sum["heldout_drug"].astype(str).isin(completed_drugs)
            ].to_dict(orient="records")
            all_drug_rows = prev_drug[
                prev_drug["heldout_drug"].astype(str).isin(completed_drugs)
            ].to_dict(orient="records")
            all_sample_frames = [
                prev_samp[
                    prev_samp["heldout_drug"].astype(str).isin(completed_drugs)
                ].copy()
            ]
            print(
                f"Resuming from {sum_p.parent}: loaded {len(completed_drugs)} completed fold(s); "
                f"{len([f for f in folds if f[0] not in completed_drugs])} fold(s) remaining."
            )
        else:
            print(
                f"--resume requested, but existing CSVs not all found under {sum_p.parent}; starting fresh."
            )

    for fold_number, (heldout_drug, checkpoint_path, assignments_path) in enumerate(
        folds, 1
    ):
        if heldout_drug in completed_drugs:
            print(
                f"[{fold_number}/{len(folds)}] Skipping already-completed fold: {heldout_drug}"
            )
            continue
        print(f"\n[{fold_number}/{len(folds)}] Held out: {heldout_drug}")
        result, sample_frames, drug_rows = run_fold(
            heldout_drug=heldout_drug,
            checkpoint_path=checkpoint_path,
            assignments_path=assignments_path,
            args=args,
            adata=adata,
            perturbations=perturbations,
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
        results.append(result)
        all_sample_frames.extend(sample_frames)
        all_drug_rows.extend(drug_rows)
        print(
            f"    EPPT MSE={result['eppt_mse_mean']:.6f}; "
            f"scGPT kNN MSE={result['scgpt_knn_mse_mean']:.6f}; "
            f"STRING GNN kNN MSE={result.get('string_gnn_mse_mean', float('nan')):.6f}; "
            f"EPPT Pearson={result['eppt_pearson_mean']:.4f}"
        )

        output_path = Path(args.output_csv)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(results).sort_values("heldout_drug").to_csv(
            output_path, index=False
        )
        # Long-format metric tables, written incrementally so a crash mid-run
        # still leaves usable data for the figure scripts.
        if all_sample_frames:
            pd.concat(all_sample_frames, ignore_index=True).to_csv(
                args.per_sample_csv, index=False
            )
        if all_drug_rows:
            pd.DataFrame(all_drug_rows)[
                [
                    "method",
                    "heldout_drug",
                    "drug",
                    "category",
                    "n_cells",
                    "huber",
                    "changed_huber",
                    "pearson",
                    "spearman",
                ]
            ].to_csv(args.per_drug_csv, index=False)
            # Aggregated Huber scoreboard, same crash-safe cadence.
            pd.DataFrame(build_scoreboard(all_drug_rows)).to_csv(
                args.scoreboard_csv, index=False
            )

    # ── Perturbation-level scoreboard ─────────────────────────────────
    # Per-drug Huber mean±std over folds (one held-out drug per fold); the
    # top-k DEG columns (r_DE/rho_DE, UpRec/DnRec, F1, L2, beats0) are gone.
    if all_drug_rows:
        print("\n" + "=" * 70)
        print("PERTURBATION-LEVEL SCOREBOARD (held-out drug per fold, mean over folds)")
        print("=" * 70)
        print(f"  {'Method':20s}  {'Huber':>13s}  {'Huber(chg)':>13s}")
        print(f"  {'-' * 20}  {'-' * 13}  {'-' * 13}")
        # build_scoreboard also backs the lodo_scoreboard.csv written per fold.
        for entry in build_scoreboard(all_drug_rows):
            hub = f"{entry['huber']:.3f}±{entry['huber_std']:.3f}"
            hubc = f"{entry['changed_huber']:.3f}±{entry['changed_huber_std']:.3f}"
            print(f"  {entry['method']:20s}  {hub:>13s}  {hubc:>13s}")
        print(
            "  (Huber/Huber(chg) = per-cell Huber mean±std over folds,"
            "\n  all genes vs true-changed genes (|LFC| > 1))"
        )

    print(f"\nSaved {len(results)} fold summaries to {args.output_csv}")
    print(f"  {args.per_sample_csv}")
    print(f"  {args.per_drug_csv}")
    print(f"  {args.scoreboard_csv}")


if __name__ == "__main__":
    main()
