"""Phased training runner for EPPT on SciPlex3.

Phase 1: Train on high-data drugs (warm start)
Phase 2: Fine-tune on all drugs from Phase 1 checkpoint

Run: python scripts/training_scripts/run_loso_sciplex_training.py
"""

import json
import os
import sys

# Add src to path so eppt can be imported
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from eppt.model import EPPTModel
from eppt.data import EPPTDataLoader, SplitConfig, LoaderConfig, assign_splits
from eppt.splits import SCIPLEX3_PLATE_SPLITS
from eppt.train import TrainConfig, Trainer
from eppt.utils import (
    compute_split_lfc_targets,
    load_scgpt_embeddings,
)
from eppt.context_models.load_gnn_bulk import GNNBulkConfig, GNNBulkEmbedding
import numpy as np
import torch
import getpass
import argparse
import wandb


# ── Paths ──────────────────────────────────────────────────────────────
H5AD_PATH = "path/to/sciplex3_processed.h5ad"
GENELIST_DIR = "path/to/ctd_genelists_renamed"
SPLIT_JSON = "path/to/sciplex_drug_split.json"
CHECKPOINT_DIR = "path/to/checkpoints"

# GNN embeddings
STRING_NPZ = "path/to/final_embeddings.npz"
TRRUST_NPZ = "path/to/final_embeddings.npz"

# Bulk embeddings
A549 = "path/to/A549_gene_embeddings.npz"
K562 = "path/to/K562_gene_embeddings.npz"
MCF7 = "path/to/MCF7_gene_embeddings.npz"

# scGPT embeddings
SCGPT_EMBEDDINGS_PATH = (
    "path/to/scgpt_embeddings.npz"
)


def build_gene_list_dicts(drug_names, genelist_dir):
    """Build composite_exposure_dictionary for given drugs.

    Returns:
        composite_dict: {drug_name: path_to_csv}
    """
    composite_dict = {}

    for drug in drug_names:
        safe_name = drug.strip().replace("/", "_").replace("?", "")
        csv_path = os.path.join(genelist_dir, f"{safe_name}_genelist.csv")
        if os.path.exists(csv_path):
            composite_dict[drug] = csv_path

    print(f"  Built composite dict: {len(composite_dict)} drugs")

    return composite_dict


def run_phase(
    phase_name,
    drug_names,
    checkpoint_path,
    adata,  # AnnData object (replaces sc_model)
    sc_embeddings,  # pre-computed embeddings (cached)
    embedding_dim,  # pre-computed dimension
    load_from_checkpoint=None,
    n_epochs=10,
    batch_size=64,
    learning_rate=1e-4,
    use_mi=False,
):
    """Run one training phase."""
    print(f"\n{'=' * 70}")
    print(f"PHASE: {phase_name}")
    print(f"Drugs: {len(drug_names)}")
    print(f"{'=' * 70}\n")

    # Build gene list dicts
    composite_dict = build_gene_list_dicts(drug_names, GENELIST_DIR)

    # Filter adata to control + specified drugs only
    drug_set = set(drug_names)
    keep_mask = (adata.obs["perturbation"] == "control") | (
        adata.obs["perturbation"].isin(drug_set)
    )
    keep_idx = np.where(keep_mask)[0]
    print(
        f"  Cells: {len(keep_idx):,} / {adata.shape[0]:,} "
        f"(control + {len(drug_names)} drugs)"
    )

    # Filter embeddings and adata to matching cells
    cell_x_filtered = sc_embeddings[keep_idx]
    adata_filtered = adata[keep_idx].copy()

    # GNN loading
    gnn_config = GNNBulkConfig(
        main_gnn_embeddings_paths={"STRING GNN": STRING_NPZ, "TRRUST GNN": TRRUST_NPZ},
        composite_exposure_dictionary=composite_dict,
        bulkformer_embeddings_paths={"A549": A549, "K562": K562, "MCF7": MCF7},
    )
    gnn_model = GNNBulkEmbedding(gnn_config)
    gnn_bundle = gnn_model.load_filter_gnn()

    # Split plates first, then compute LFC per split so no held-out plate
    # contributes to a training target.  Targets and loader read the same
    # stratified plate table
    split_config = SplitConfig(train_split=0.7, batch_size=batch_size, seed=42)

    sample_ids = np.asarray(adata_filtered.obs["plate"], dtype=str)
    split_labels = assign_splits(sample_ids, split_config, SCIPLEX3_PLATE_SPLITS)
    split_masks = {name: split_labels == name for name in ("train", "val", "test")}

    # Perturbed means are per-split; the control reference is train-only.
    cell_y_lfc, ctrl_ref = compute_split_lfc_targets(
        adata=adata_filtered,
        condition_col="perturbation",
        control_value="control",
        perturbed_value=drug_names,
        sample_col="plate",
        celltype_col="cell_line",
        split_masks=split_masks,
        return_control=True,
    )

    # Val/test rows are re-referenced to their OWN split's controls ("controls
    # kept for test"). Those references never enter training targets or
    # ctrl_matrix, so the eval keys are disjoint from everything the model saw
    # and shared-reference inflation (Nicol et al. 2026; issue A001) cannot
    # touch val/test metrics. The frozen SCIPLEX3_PLATE_SPLITS table guarantees
    # every split holds control plates from all three cell lines; the guard in
    # compute_split_lfc_targets raises otherwise.
    for eval_split in ("val", "test"):
        eval_mask = split_masks[eval_split]
        if not eval_mask.any():
            continue
        eval_targets = compute_split_lfc_targets(
            adata=adata_filtered[eval_mask].copy(),
            condition_col="perturbation",
            control_value="control",
            perturbed_value=drug_names,
            sample_col="plate",
            celltype_col="cell_line",
            split_masks={"train": np.ones(int(eval_mask.sum()), dtype=bool)},
        )
        cell_y_lfc[torch.from_numpy(eval_mask)] = eval_targets

    # Build perturb_idx: per-cell integer index into compound_mask columns
    # Append a control column (all zeros) as the last column
    compound_mask = gnn_bundle.compound_mask
    control_col = torch.zeros(compound_mask.shape[0], 1)
    compound_mask = torch.cat([compound_mask, control_col], dim=1)
    control_idx = compound_mask.shape[1] - 1

    perturb_name_to_idx = {name: i for i, name in enumerate(gnn_bundle.compound_names)}
    perturb_str_array = np.asarray(adata_filtered.obs["perturbation"], dtype=str)
    perturb_idx = torch.tensor(
        [perturb_name_to_idx.get(d, control_idx) for d in perturb_str_array],
        dtype=torch.long,
    )

    # Build cell_line_idx for BulkFormer routing
    cell_lines = sorted(adata_filtered.obs["cell_line"].dropna().unique())
    cl_to_idx = {cl: i for i, cl in enumerate(cell_lines)}
    cell_line_idx = torch.tensor(
        [cl_to_idx.get(cl, 0) for cl in adata_filtered.obs["cell_line"]],
        dtype=torch.long,
    )

    # Train-only control reference (issue #001) as per-cell-line matrix for the
    # decoder's gate x c conditioning. Row i matches cell_line_idx == i — the
    # FULL cl_to_idx ordering (trainer.idx_to_tissue is BulkFormer-filtered).
    ctrl_matrix = torch.stack(
        [
            torch.as_tensor(ctrl_ref[name], dtype=torch.float32)
            for name in sorted(cl_to_idx, key=cl_to_idx.get)
        ]
    )  # [n_cell_lines, n_genes]

    # Dataloader (split_config already built above for the target split)
    loader_config = LoaderConfig(pin_mem=True, num_workers=4)
    eppt_dataloader = EPPTDataLoader(
        cell_x=cell_x_filtered,
        cell_y=cell_y_lfc,
        perturb_idx=perturb_idx,
        sample_ids=sample_ids,
        split_config=split_config,
        split_assignments=SCIPLEX3_PLATE_SPLITS,
        loader_config=loader_config,
        metadata={
            "perturbation": perturb_str_array,
            "cell_line": np.asarray(adata_filtered.obs["cell_line"], dtype=str),
        },
        cell_line_idx=cell_line_idx,
    )

    # The targets were built from split_masks — verify the loader's internal
    # split matches it (guards against RNG drift making targets leak silently).
    if not np.array_equal(
        eppt_dataloader._sample_split == "train", split_masks["train"]
    ) or not np.array_equal(
        eppt_dataloader._sample_split == "test", split_masks["test"]
    ):
        raise RuntimeError(
            "EPPTDataLoader split drifted from the split used to compute LFC targets."
        )

    # Save split report to checkpoint directory
    eppt_dataloader.save_split_report(os.path.dirname(checkpoint_path))

    # Build BulkFormer concat dict and compute full embedding dim
    bf_gnn_x = {
        tissue: torch.cat([gnn_bundle.embeddings, bf_emb], dim=-1)
        for tissue, bf_emb in gnn_bundle.bulkformer_embeddings.items()
    }
    full_gnn_concat_dim = next(iter(bf_gnn_x.values())).shape[-1]

    # Model
    eppt_model = EPPTModel(
        compound_mask=compound_mask,
        embedding_dim=embedding_dim,
        gnn_concat_dim=full_gnn_concat_dim,
        n_genes=adata_filtered.n_vars,
    )

    # Load checkpoint if fine-tuning
    if load_from_checkpoint and os.path.exists(load_from_checkpoint):
        print(f"  Loading checkpoint: {load_from_checkpoint}")
        eppt_model.load_state_dict(torch.load(load_from_checkpoint, weights_only=True))

    mi_weights = None
    # Train
    train_config = TrainConfig(
        embedding_dim=embedding_dim,
        n_genes=adata_filtered.n_vars,
        n_epochs=n_epochs,
        learning_rate=learning_rate,
    )
    trainer = Trainer(
        model=eppt_model,
        dataloader=eppt_dataloader,
        gnn_x=bf_gnn_x,
        checkpoint_path=checkpoint_path,
        train_config=train_config,
        mi_weights=mi_weights,
        ctrl_matrix=ctrl_matrix,
    )
    # Map cell_line_idx → tissue name for BulkFormer sub-batching
    trainer.idx_to_tissue = {i: cl for i, cl in enumerate(cell_lines) if cl in bf_gnn_x}
    print(f"Bulkformer embeddings loaded: {trainer.has_bulkformer}")
    trainer.train()
    trainer.test()

    return checkpoint_path


def main():
    parser = argparse.ArgumentParser(description="EPPT phased training")
    parser.add_argument(
        "--no-mi-weights", action="store_true", help="Disable MI-weighted loss"
    )
    parser.add_argument(
        "--use-mi-weights", action="store_true", help="Enable MI-weighted loss"
    )
    args = parser.parse_args()
    use_mi = not args.no_mi_weights  # default is enabled

    # Load drug split
    with open(SPLIT_JSON) as f:
        split = json.load(f)

    high_data_drugs = split["high_data_drugs"]
    all_drugs = split["all_active_drugs"]

    os.makedirs(CHECKPOINT_DIR, exist_ok=True)

    # W&B login
    wandb.login(key=getpass.getpass("Enter W&B API key: "))

    # ── Compute scGPT embeddings ONCE ──────────────────────────────────
    print("\n Getting scGPT embeddings...")
    if SCGPT_EMBEDDINGS_PATH:
        sc_embeddings, embedding_dim, adata = load_scgpt_embeddings(
            h5ad_path=H5AD_PATH,
            cache_path=SCGPT_EMBEDDINGS_PATH,
        )

    # ── Phase 1: High-data drugs ───────────────────────────────────────
    phase1_checkpoint = os.path.join(CHECKPOINT_DIR, "phase1_high_data.pt")
    run_phase(
        phase_name="Phase 1 - High Data Drugs (Warm Start)",
        drug_names=high_data_drugs,
        checkpoint_path=phase1_checkpoint,
        adata=adata,
        sc_embeddings=sc_embeddings,
        embedding_dim=embedding_dim,
        load_from_checkpoint=None,  # train from scratch
        n_epochs=15,
        batch_size=64,
        learning_rate=1e-4,
        use_mi=use_mi,
    )

    # ── Phase 2: All drugs (fine-tune) ─────────────────────────────────
    phase2_checkpoint = os.path.join(CHECKPOINT_DIR, "phase2_all_drugs.pt")
    run_phase(
        phase_name="Phase 2 - All Drugs (Fine-tune)",
        drug_names=all_drugs,
        checkpoint_path=phase2_checkpoint,
        adata=adata,
        sc_embeddings=sc_embeddings,
        embedding_dim=embedding_dim,
        load_from_checkpoint=phase1_checkpoint,  # warm start from Phase 1
        n_epochs=10,  # fewer epochs for fine-tuning
        batch_size=64,
        learning_rate=1e-5,  # lower LR for fine-tuning
        use_mi=use_mi,
    )

    print(f"\n{'=' * 70}")
    print("TRAINING COMPLETE")
    print(f"Phase 1 checkpoint: {phase1_checkpoint}")
    print(f"Phase 2 checkpoint: {phase2_checkpoint}")
    print(f"{'=' * 70}")


if __name__ == "__main__":
    main()
