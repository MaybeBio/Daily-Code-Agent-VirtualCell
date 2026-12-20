"""Attention weight analysis for trained EPPT model.

Generates diagnostic plots to verify the cross-attention pathway is learning
meaningful gene-level structure rather than shortcuts.

Outputs (saved to --output-dir):
  1. per_cell_attention.png        — attention weights for sample cells
  2. attention_by_cellline.png     — mean attention per cell line per drug
  3. attention_entropy.png         — distribution of attention entropy
  4. top_attended_genes.png        — bar chart of most-attended genes
  5. ablation_results.txt          — loss with/without attention
  6. attention_summary.txt         — all statistics in one file

With ``--lodo-ablation --drugs <drug> ...`` the script skips the plots and
instead rebuilds each LODO fold exactly as ``run_lodo.py`` does, then evaluates
the fold checkpoint with cross-attention on vs. off:

  7. ablation_lodo_results.txt     — per-fold normal vs. ablated MSE
  8. ablation_lodo_results.json    — same numbers, machine-readable

Run: python scripts/analyse_attention.py
     python scripts/analyse_attention.py --lodo-ablation --drugs "(+)-JQ1"
"""

import argparse
import json
import os
import re
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
import torch
import torch.nn.functional as F

# Add src to path
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))

from eppt.model import EPPTModel
from eppt.sc_model.gen_embeddings import ModelConfig, scGPTmodel
from eppt.context_models.load_gnn_bulk import GNNBulkConfig, GNNBulkEmbedding
from eppt.data import EPPTDataLoader, SplitConfig, LoaderConfig
from eppt.utils import (
    compute_lfc_targets,
    compute_split_lfc_targets,
    load_scgpt_embeddings,
)


# ── Defaults (match run_sciplex_training.py) ───────────────────────────
H5AD_PATH = "path/to/sciplex3_processed.h5ad"
GENELIST_DIR = "path/to/ctd_genelists_renamed"
SPLIT_JSON = "path/to/sciplex_drug_split.json"
CHECKPOINT_DIR = "path/to/checkpoints"
CHECKPOINT_PATH = (
    "path/to/v4_phase2_all_drugs.pt"
)
LODO_DIR = os.path.join(CHECKPOINT_DIR, "lodo")

# GNN embeddings
STRING_NPZ = "path/to/final_embeddings.npz"
TRRUST_NPZ = "path/to/final_embeddings.npz"

# BulkFormer embeddings (cell-line specific)
BULK_A549 = "path/to/A549_gene_embeddings.npz"
BULK_K562 = "path/to/K562_gene_embeddings.npz"
BULK_MCF7 = "path/to/MCF7_gene_embeddings.npz"

SCGPT_EMBEDDINGS_PATH = (
    "path/to/scgpt_embeddings.npz"
)

# ═══════════════════════════════════════════════════════════════════════
#  Helpers
# ═══════════════════════════════════════════════════════════════════════


def compute_attention_entropy(attn_weights):
    """Per-cell entropy of mean-pooled attention distribution.

    Parameters
    ----------
    attn_weights : torch.Tensor
        Shape [n_cells, n_heads, Lq, Lk]. Lq is typically 1.

    Returns
    -------
    np.ndarray
        Entropy per cell, shape [n_cells].
    """
    # Average across heads, squeeze query dim → [n_cells, Lk]
    w = attn_weights.mean(dim=1).squeeze(1)
    eps = 1e-10
    entropy = -(w * torch.log(w + eps)).sum(dim=-1)
    return entropy.numpy()


# ═══════════════════════════════════════════════════════════════════════
#  LODO fold ablation — cross-attention on vs. off, per held-out drug
# ═══════════════════════════════════════════════════════════════════════

#: Conditioning parameters that must exist in the checkpoint.  They are
#: optional to ``load_state_dict`` (see ``decoder._ctrl_mlp_head_checker``), so
#: a pre-ctrl checkpoint loads silently with a zero-initialised ``ctrl_mlp``
#: and the control prior is inert — which would make "normal vs. ablated" a
#: meaningless comparison of two ctrl-free paths.
REQUIRED_CONDITIONING_KEYS = (
    "decoder.ctrl_mlp.0.weight",
    "decoder.gate_heads.default.weight",
)


def safe_name(drug: str) -> str:
    """LODO fold folder name — must match ``run_lodo._safe_name``."""
    return (
        drug.strip()
        .replace("/", "_")
        .replace("?", "")
        .replace(" ", "_")
        .replace("(", "")
        .replace(")", "")[:60]
    )


def genelist_path(drug: str, genelist_dir: str) -> str:
    """CTD gene-list filename — must match ``run_lodo.build_gene_list_dicts``."""
    stem = re.sub(r"_CD3$", "", drug).strip().replace("/", "_").replace("?", "")
    return os.path.join(genelist_dir, f"{stem}_genelist.csv")


def build_gene_list_dicts(drug_names, genelist_dir):
    """Map drug name -> CTD gene-list CSV, warning on misses."""
    composite_dict = {}
    for drug in drug_names:
        path = genelist_path(drug, genelist_dir)
        if os.path.exists(path):
            composite_dict[drug] = path
        else:
            print(f"  WARNING: No CTD gene list for '{drug}' at {path}")
    return composite_dict


def load_gnn_inputs(all_drugs, args):
    """Load STRING/TRRUST/BulkFormer inputs exactly as ``run_lodo`` step 3."""
    gnn_config = GNNBulkConfig(
        main_gnn_embeddings_paths={
            "STRING GNN": args.string_npz,
            "TRRUST GNN": args.trrust_npz,
        },
        composite_exposure_dictionary=build_gene_list_dicts(
            all_drugs, args.genelist_dir
        ),
        bulkformer_embeddings_paths={
            "A549": args.bulk_a549,
            "K562": args.bulk_k562,
            "MCF7": args.bulk_mcf7,
        },
    )
    bundle = GNNBulkEmbedding(gnn_config).load_filter_gnn()

    # Append the zero control column (always last — hub.py relies on this).
    compound_mask = torch.cat(
        [bundle.compound_mask, torch.zeros(bundle.compound_mask.shape[0], 1)], dim=1
    )
    perturb_name_to_idx = {name: i for i, name in enumerate(bundle.compound_names)}

    if bundle.bulkformer_embeddings:
        gnn_x = {
            tissue: torch.cat([bundle.embeddings, emb], dim=-1)
            for tissue, emb in bundle.bulkformer_embeddings.items()
        }
    else:
        gnn_x = None

    return bundle, compound_mask, perturb_name_to_idx, bundle.embeddings, gnn_x


def select_gnn_source(state, checkpoint_path, plain_gnn_x, gnn_x):
    """Pick the GNN tensor matching the checkpoint's ``gnn_proj`` input width.

    BulkFormer-era folds expect ``gnn_concat_dim`` = STRING 512 + TRRUST 512 +
    BulkFormer 640 = 1664; plain-GNN checkpoints expect 1024.  Comparing
    against the loaded bundle (not a hard-coded constant) accepts both.
    """
    if "attn.gnn_proj.weight" not in state:
        raise KeyError(f"Missing attn.gnn_proj.weight in {checkpoint_path}")
    ckpt_dim = int(state["attn.gnn_proj.weight"].shape[1])

    full_dim = (
        next(iter(gnn_x.values())).shape[-1]
        if isinstance(gnn_x, dict)
        else plain_gnn_x.shape[-1]
    )
    if isinstance(gnn_x, dict) and ckpt_dim == full_dim:
        return gnn_x, ckpt_dim
    if ckpt_dim == plain_gnn_x.shape[-1]:
        return plain_gnn_x, ckpt_dim
    raise ValueError(
        f"{checkpoint_path} expects GNN dim {ckpt_dim}, but the loaded inputs "
        f"provide {full_dim} (GNN+BulkFormer) / {plain_gnn_x.shape[-1]} (GNN only). "
        "Likely a 1-D-GNN-era checkpoint."
    )


def assert_checkpoint_compatible(state, checkpoint_path):
    """Fail fast on checkpoints whose conditioning heads are absent."""
    missing = [key for key in REQUIRED_CONDITIONING_KEYS if key not in state]
    if missing:
        raise ValueError(
            f"{checkpoint_path} has no conditioning heads ({', '.join(missing)}). "
            "It predates the ctrl prior: ctrl_mlp would load zero-initialised "
            "(c == 0), so the attention ablation would compare two ctrl-free "
            "paths. Re-run the fold with the current trainer."
        )


def build_lodo_fold_inputs(
    held_out_drug, adata, fold_dir, perturb_name_to_idx, control_index
):
    """Rebuild one fold's held-out evaluation set exactly as ``run_lodo`` does.

    Uses the fold's own ``split_assignments.csv`` for the train mask instead of
    replaying ``assign_splits`` RNG, so the reconstruction is order-stable and
    self-verifying.  Held-out targets reference train-split controls only
    (issue #001) — validation/test control plates never enter the target.

    ``perturb_name_to_idx`` maps drug -> compound_mask column (``control_index``
    is the appended control column), used to build ``perturb_idx``.
    """
    pert = np.asarray(adata.obs["perturbation"], dtype=str)
    cell_line = np.asarray(adata.obs["cell_line"], dtype=str)

    train_idx = np.flatnonzero(pert != held_out_drug)
    heldout_idx = np.flatnonzero(pert == held_out_drug)
    if len(heldout_idx) == 0:
        raise ValueError(f"No cells found for held-out drug {held_out_drug!r}")

    assignments_path = os.path.join(fold_dir, "split_assignments.csv")
    if not os.path.exists(assignments_path):
        raise FileNotFoundError(assignments_path)
    assignments = pd.read_csv(assignments_path)
    if len(assignments) != len(train_idx):
        raise ValueError(
            f"{assignments_path} has {len(assignments):,} rows but the reconstructed "
            f"training fold has {len(train_idx):,} cells"
        )
    if "perturbation" in assignments:
        # Older fold reports retain trailing spaces removed from the current
        # dataset labels. Compare trimmed labels, keeping every row in place.
        actual = assignments["perturbation"].astype(str).str.strip().to_numpy()
        expected = np.char.strip(pert[train_idx])
        if not np.array_equal(actual, expected):
            raise ValueError(
                f"{assignments_path} does not match the current dataset ordering"
            )
    if "cell_line" in assignments:
        actual = assignments["cell_line"].astype(str).to_numpy()
        if not np.array_equal(actual, cell_line[train_idx]):
            raise ValueError(
                f"{assignments_path} cell lines do not match the current dataset ordering"
            )
    if "split" not in assignments:
        raise ValueError(f"Missing 'split' column in {assignments_path}")
    local_split = assignments["split"].astype(str).to_numpy()
    train_split_local = local_split == "train"
    if not train_split_local.any():
        raise ValueError(f"No train rows found in {assignments_path}")

    adata_train = adata[train_idx].copy()
    pert_train = pert[train_idx]

    # Train-only control reference (issue #001).  ``split_masks`` must carry the
    # fold's real labels, not an all-ones mask: run_lodo builds ctrl_ref from
    # *train-split* controls only, so including val/test controls here would
    # shift ctrl_matrix and break the fold_result.json reproduction check.
    # With ``perturbed_value=[]`` the drug loop is a no-op and the
    # missing-target guard cannot fire, so this pays only for the control
    # pseudobulk — not 130 drug pseudobulks.
    _, ctrl_ref = compute_split_lfc_targets(
        adata=adata_train,
        condition_col="perturbation",
        control_value="control",
        perturbed_value=[],
        sample_col="plate",
        celltype_col="cell_line",
        split_masks={name: local_split == name for name in ("train", "val", "test")},
        return_control=True,
    )

    # Held-out targets: held-out drug cells against train-split controls only
    # (verbatim from run_lodo.run_lodo_fold step 4).
    train_control_local = train_split_local & (pert_train == "control")
    train_control_idx = train_idx[train_control_local]
    if len(train_control_idx) == 0:
        raise ValueError(f"No train-split control cells in {assignments_path}")
    eval_idx = np.concatenate([train_control_idx, heldout_idx])
    n_train_controls = len(train_control_idx)
    eval_lfc = compute_split_lfc_targets(
        adata=adata[eval_idx].copy(),
        condition_col="perturbation",
        control_value="control",
        perturbed_value=[held_out_drug],
        sample_col="plate",
        celltype_col="cell_line",
        split_masks={
            "train": np.arange(len(eval_idx)) < n_train_controls,
            "heldout": np.arange(len(eval_idx)) >= n_train_controls,
        },
    )
    cell_y_heldout = eval_lfc[n_train_controls:]

    # Cell-line ordering from the fold's TRAINING cells (run_lodo step 6), so
    # ctrl_matrix rows line up with the ordering the checkpoint was trained on.
    cell_lines_train = sorted(adata_train.obs["cell_line"].dropna().unique())
    cl_to_idx = {cl: i for i, cl in enumerate(cell_lines_train)}
    ctrl_matrix = torch.stack(
        [
            torch.as_tensor(ctrl_ref[name], dtype=torch.float32)
            for name in sorted(cl_to_idx, key=lambda k: cl_to_idx[k])
        ]
    )  # [n_cell_lines, n_genes]

    heldout_perturb_idx = torch.tensor(
        [perturb_name_to_idx.get(drug, control_index) for drug in pert[heldout_idx]],
        dtype=torch.long,
    )
    heldout_cell_line_idx = torch.tensor(
        [cl_to_idx.get(cl, 0) for cl in cell_line[heldout_idx]], dtype=torch.long
    )

    return {
        "cell_y": cell_y_heldout,
        "perturb_idx": heldout_perturb_idx,
        "cell_line_idx": heldout_cell_line_idx,
        "heldout_idx": heldout_idx,
        "ctrl_matrix": ctrl_matrix,
        "cl_to_idx": cl_to_idx,
        "cell_lines_train": cell_lines_train,
    }


def _decode_without_attention(model, cell_x, ctrl=None):
    """Decoder output with the cross-attention term zeroed.

    ``hub._squeeze_merge_heads`` returns ``attn_out + q``; zeroing ``attn_out``
    leaves ``q`` alone.  ``ctrl`` is passed through so this path keeps the same
    control prior as the normal forward — dropping it would ablate the prior
    too and confound the comparison.
    """
    x_q = cell_x.unsqueeze(1) if cell_x.ndim == 2 else cell_x
    q = model.attn.q_encoder(x_q) / model.attn.config.temperature
    return model.decoder(q.squeeze(1), ctrl=ctrl)


def evaluate_cells(
    model,
    cell_x,
    cell_y,
    perturb_idx,
    cell_line_idx,
    gnn_x,
    idx_to_tissue,
    ctrl_matrix,
    device,
    use_attention=True,
    batch_size=64,
):
    """Held-out-drug metrics with cross-attention on or off.

    Metric definitions match ``run_lodo.evaluate_on_cells`` (sum-based MSE and
    Huber over all elements), so ``use_attention=True`` must reproduce the
    fold's ``fold_result.json`` numbers.
    """
    model.eval()
    has_bulkformer = isinstance(gnn_x, dict)
    total_mse = 0.0
    total_huber = 0.0
    total_elements = 0
    per_sample_chunks = []

    with torch.no_grad():
        n = cell_x.size(0)
        for start in range(0, n, batch_size):
            end = min(start + batch_size, n)
            x = cell_x[start:end].to(device)
            y = cell_y[start:end].to(device)
            pidx = perturb_idx[start:end].to(device)
            cli = cell_line_idx[start:end].to(device)
            ctrl = ctrl_matrix[cli].to(device)

            if has_bulkformer:
                pred_out = x.new_empty(x.size(0), y.size(1))
                for cl_id in cli.unique():
                    mask = cli == cl_id
                    tissue = idx_to_tissue[cl_id.item()]
                    if use_attention:
                        pred_sub, _ = model(
                            x[mask], gnn_x[tissue], pidx[mask], ctrl=ctrl[mask]
                        )
                    else:
                        pred_sub = _decode_without_attention(model, x[mask], ctrl[mask])
                    pred_out[mask] = pred_sub
                pred = pred_out
            elif use_attention:
                pred, _ = model(x, gnn_x, pidx, ctrl=ctrl)
            else:
                pred = _decode_without_attention(model, x, ctrl)

            total_mse += F.mse_loss(pred, y, reduction="sum").item()
            total_huber += F.huber_loss(pred, y, reduction="sum", delta=1.0).item()
            total_elements += y.numel()
            per_sample_chunks.append(((pred - y) ** 2).mean(dim=1).cpu())

    per_sample = torch.cat(per_sample_chunks)
    return {
        "mse": total_mse / total_elements,
        "huber": total_huber / total_elements,
        "per_sample_mse_mean": float(per_sample.mean()),
        "per_sample_mse_std": float(per_sample.std()),
    }


def run_lodo_ablation(args, adata, sc_embeddings, embedding_dim, all_drugs):
    """Evaluate every requested LODO fold with attention on vs. ablated."""
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Device: {device}")

    _, compound_mask, pn2i, plain_gnn_x, gnn_x = load_gnn_inputs(all_drugs, args)
    print(f"  compound_mask: {tuple(compound_mask.shape)} (last col = control)")
    print(f"  GNN-only dim: {plain_gnn_x.shape[-1]}")

    drugs = args.drugs or json.load(open(args.split_json))["high_data_drugs"]
    records = []

    for drug in drugs:
        fold_dir = os.path.join(args.lodo_dir, safe_name(drug))
        checkpoint = os.path.join(fold_dir, "phase2.pt")
        print(f"\n{'=' * 70}\nFOLD: {drug}\n{'=' * 70}")
        if not os.path.exists(checkpoint):
            print(f"  SKIP: no phase2.pt at {checkpoint}")
            continue

        # ── Checkpoint-shape assertions (cheap, before any GPU work) ──
        state = torch.load(checkpoint, weights_only=True, map_location="cpu")
        gnn_source, gnn_dim = select_gnn_source(state, checkpoint, plain_gnn_x, gnn_x)
        assert_checkpoint_compatible(state, checkpoint)

        # A drug absent from the mask (unresolved CTD list) is evaluated with
        # no logit bias — a real number, but not a CTD-conditioned ablation.
        if drug not in pn2i:
            raise ValueError(f"{drug!r} has no compound_mask column")
        if compound_mask[:, pn2i[drug]].sum() == 0:
            raise ValueError(
                f"{drug!r} has an all-zero compound_mask column — CTD gene list "
                f"failed to resolve ({genelist_path(drug, args.genelist_dir)})"
            )
        print(f"  gnn_proj in-dim: {gnn_dim}  ✓ conditioning heads present")

        # ── Rebuild the fold's held-out set ────────────────────────────
        control_idx = compound_mask.shape[1] - 1
        fold = build_lodo_fold_inputs(drug, adata, fold_dir, pn2i, control_idx)
        heldout_idx = fold["heldout_idx"]
        fold["cell_x"] = sc_embeddings[heldout_idx]
        print(
            f"  held-out cells: {len(heldout_idx):,}  "
            f"(ctrl_matrix: {fold['ctrl_matrix'].shape[0]} cell lines)"
        )

        # If this fold recorded its cell counts, the rebuild must agree — a
        # mismatch means split_assignments.csv is stale for this dataset.
        result_path = os.path.join(fold_dir, "fold_result.json")
        fold_result = {}
        if os.path.exists(result_path):
            with open(result_path) as handle:
                fold_result = json.load(handle)
        recorded = fold_result.get("n_heldout_cells")
        if recorded is not None and int(recorded) != len(heldout_idx):
            raise ValueError(
                f"{result_path} recorded {recorded:,} held-out cells but the "
                f"rebuild found {len(heldout_idx):,} — dataset or split table drift."
            )

        if isinstance(gnn_source, dict):
            idx_to_tissue = {
                i: cl for cl, i in fold["cl_to_idx"].items() if cl in gnn_source
            }
            requested = {
                fold["cell_lines_train"][i]
                for i in fold["cell_line_idx"].unique().tolist()
            }
            unroutable = sorted(requested - set(idx_to_tissue.values()))
            if unroutable:
                raise ValueError(
                    f"No GNN embeddings for held-out cell line(s) {unroutable}"
                )
            gnn_for_eval = {k: v.to(device) for k, v in gnn_source.items()}
        else:
            idx_to_tissue = {}
            gnn_for_eval = gnn_source.to(device)

        # ── Model ──────────────────────────────────────────────────────
        model = EPPTModel(
            compound_mask=compound_mask,
            embedding_dim=embedding_dim,
            gnn_concat_dim=gnn_dim,
            n_genes=adata.n_vars,
        )
        model.load_state_dict(state)
        model.to(device)
        model.attn.compound_mask = model.attn.compound_mask.to(device)
        model.eval()

        common = dict(
            cell_x=fold["cell_x"],
            cell_y=fold["cell_y"],
            perturb_idx=fold["perturb_idx"],
            cell_line_idx=fold["cell_line_idx"],
            gnn_x=gnn_for_eval,
            idx_to_tissue=idx_to_tissue,
            ctrl_matrix=fold["ctrl_matrix"],
            device=device,
        )
        normal = evaluate_cells(
            model,
            use_attention=True,
            batch_size=args.ablation_batch_size,
            **common,
        )
        ablated = evaluate_cells(
            model,
            use_attention=False,
            batch_size=args.ablation_batch_size,
            **common,
        )

        # ── Baselines + training-time sanity check ─────────────────────
        zero_mse = float((fold["cell_y"] ** 2).mean())

        record = {
            "held_out_drug": drug,
            "checkpoint": checkpoint,
            "n_heldout_cells": int(len(heldout_idx)),
            "mse_normal": normal["mse"],
            "huber_normal": normal["huber"],
            "mse_ablated": ablated["mse"],
            "huber_ablated": ablated["huber"],
            "delta_mse": ablated["mse"] - normal["mse"],
            "delta_huber": ablated["huber"] - normal["huber"],
            "mse_normal_per_sample_mean": normal["per_sample_mse_mean"],
            "mse_ablated_per_sample_mean": ablated["per_sample_mse_mean"],
            "baseline_zero_mse": zero_mse,
            "baseline_mean_mse": fold_result.get("baseline_mean_mse"),
            "fold_result_heldout_mse": fold_result.get("heldout_mse"),
            "fold_result_heldout_huber": fold_result.get("heldout_huber"),
        }
        if fold_result.get("heldout_mse") is not None:
            record["recompute_mse_delta"] = normal["mse"] - fold_result["heldout_mse"]
        if fold_result.get("heldout_huber") is not None:
            record["recompute_huber_delta"] = (
                normal["huber"] - fold_result["heldout_huber"]
            )

        print(
            f"  normal   MSE={normal['mse']:.6f}  Huber={normal['huber']:.6f}\n"
            f"  ablated  MSE={ablated['mse']:.6f}  Huber={ablated['huber']:.6f}\n"
            f"  ΔMSE (ablated - normal) = {record['delta_mse']:+.6f}\n"
            f"  baselines: zero={zero_mse:.6f}  "
            f"train-mean={record['baseline_mean_mse']}\n"
            f"  fold_result.json: MSE={record['fold_result_heldout_mse']} "
            f"(recompute Δ={record.get('recompute_mse_delta')})"
        )
        records.append(record)

        del model
        if device.type == "cuda":
            torch.cuda.empty_cache()

    if not records:
        print("No folds evaluated.")
        return []

    # ── Report ────────────────────────────────────────────────────────
    header = (
        f"{'Drug':<28}{'MSE normal':>12}{'MSE ablated':>13}{'ΔMSE':>11}"
        f"{'zero':>10}{'train-mean':>12}{'repro Δ':>10}"
    )
    lines = ["=" * 96, "LODO CROSS-ATTENTION ABLATION", "=" * 96, header, "-" * 96]
    for rec in sorted(records, key=lambda r: r["delta_mse"], reverse=True):
        lines.append(
            f"{rec['held_out_drug']:<28}"
            f"{rec['mse_normal']:>12.6f}{rec['mse_ablated']:>13.6f}"
            f"{rec['delta_mse']:>+11.6f}"
            f"{rec['baseline_zero_mse']:>10.6f}"
            f"{(rec['baseline_mean_mse'] if rec['baseline_mean_mse'] is not None else float('nan')):>12.6f}"
            f"{(rec['recompute_mse_delta'] if rec.get('recompute_mse_delta') is not None else float('nan')):>+10.6f}"
        )
    lines.append("-" * 96)
    mean_delta = float(np.mean([r["delta_mse"] for r in records]))
    n_help = sum(1 for r in records if r["delta_mse"] > 0)
    lines += [
        f"{'MEAN':<28}{np.mean([r['mse_normal'] for r in records]):>12.6f}"
        f"{np.mean([r['mse_ablated'] for r in records]):>13.6f}{mean_delta:>+11.6f}",
        "",
        f"Attention helps (ablated MSE higher) in {n_help}/{len(records)} folds.",
        "Note: controls are excluded from this eval set by construction —",
        "hub.forward already zeroes attn_out for perturb_idx == control, so",
        "ΔMSE here is an upper bound on what a control-inclusive eval shows.",
        "=" * 96,
    ]
    report = "\n".join(lines)
    print("\n" + report)

    out_txt = os.path.join(args.output_dir, "ablation_lodo_results.txt")
    out_json = os.path.join(args.output_dir, "ablation_lodo_results.json")
    with open(out_txt, "w") as handle:
        handle.write(report)
    with open(out_json, "w") as handle:
        json.dump(records, handle, indent=2)
    print(f"\nSaved {out_txt} and {out_json}")
    return records


def ablation_test(model, loader, device, has_bulkformer=False, batch_size=64):
    """Compare normal attention vs. zeroed attention on a DataLoader.

    Processes in small sub-batches to avoid OOM (the test loader may have
    batch_size=4096, which broadcasts gnn_x to [B, Lk, D]).

    Returns per-sample MSE and Huber for the full EPPT model, the ablated
    model (attention output zeroed), and a no-change baseline.  Metrics are
    computed the same way as in compare_baselines.py so the numbers are
    directly comparable across scripts.
    """
    model.eval()
    normal_preds, ablated_preds, targets_list = [], [], []

    with torch.no_grad():
        for batch in loader:
            x, y, perturb_idx, _, cell_line_idx = batch
            x = x.to(device)
            y = y.to(device)
            perturb_idx = perturb_idx.to(device)
            if has_bulkformer:
                cell_line_idx = cell_line_idx.to(device)

            n = x.size(0)
            for start in range(0, n, batch_size):
                end = min(start + batch_size, n)
                x_sub = x[start:end]
                y_sub = y[start:end]
                p_sub = perturb_idx[start:end]

                # Normal forward with correct BulkFormer routing
                if has_bulkformer:
                    cl_sub = cell_line_idx[start:end]
                    B = x_sub.size(0)
                    pred_out = torch.zeros(B, y_sub.size(1), device=device)
                    for cl_id in cl_sub.unique():
                        mask = cl_sub == cl_id
                        tissue = model._idx_to_tissue[cl_id.item()]
                        pred_sub, _ = model(
                            x_sub[mask], model._gnn_x_dict[tissue], p_sub[mask]
                        )
                        pred_out[mask] = pred_sub
                    pred = pred_out
                else:
                    pred, _ = model(x_sub, model._gnn_x, p_sub)

                # Ablated: attention output is zero, decoder sees only q/temperature
                x_q = x_sub.unsqueeze(1) if x_sub.ndim == 2 else x_sub
                q = model.attn.q_encoder(x_q)
                q = q / model.attn.config.temperature
                pred_ablated = model.decoder(q.squeeze(1))

                normal_preds.append(pred.cpu())
                ablated_preds.append(pred_ablated.cpu())
                targets_list.append(y_sub.cpu())

    preds = torch.cat(normal_preds)
    ablated = torch.cat(ablated_preds)
    targets = torch.cat(targets_list)

    def _per_sample_metrics(p, t):
        mse = ((p - t) ** 2).mean(dim=-1)
        huber = torch.nn.functional.huber_loss(p, t, reduction="none", delta=1.0).mean(
            dim=-1
        )
        return mse, huber

    mse_normal, huber_normal = _per_sample_metrics(preds, targets)
    mse_ablated, huber_ablated = _per_sample_metrics(ablated, targets)

    # No-change baseline for context
    zeros = torch.zeros_like(targets)
    mse_no_change, huber_no_change = _per_sample_metrics(zeros, targets)

    return {
        "mse_normal": mse_normal,
        "huber_normal": huber_normal,
        "mse_ablated": mse_ablated,
        "huber_ablated": huber_ablated,
        "mse_no_change": mse_no_change,
        "huber_no_change": huber_no_change,
    }


# ═══════════════════════════════════════════════════════════════════════
#  Plotting
# ═══════════════════════════════════════════════════════════════════════


def plot_per_cell_attention(attn_weights, cell_indices, adata, gene_names, output_dir):
    """Plot attention weights for individual cells."""
    n_cells = len(cell_indices)
    fig, axes = plt.subplots(n_cells, 1, figsize=(18, 3 * n_cells))
    if n_cells == 1:
        axes = [axes]

    for ax, ci in zip(axes, cell_indices):
        w = attn_weights[ci].mean(dim=0).squeeze().numpy()
        ax.bar(range(len(w)), w, width=1.0, alpha=0.7, color="steelblue")
        drug = adata.obs["perturbation"].iloc[ci]
        cl = adata.obs["cell_line"].iloc[ci]
        ax.set_title(f"Cell {ci} | {drug} | {cl}", fontsize=10)
        ax.set_ylabel("Attn Weight")
        ax.set_xlim(-1, len(w))

    axes[-1].set_xlabel("GNN Gene Index")
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "per_cell_attention.png"), dpi=150)
    plt.close()


def plot_attention_by_cellline(attn_weights, adata, gene_names, drugs, output_dir):
    """For each drug, show mean attention per cell line."""
    cell_lines = sorted(adata.obs["cell_line"].dropna().unique())
    n_drugs = len(drugs)
    n_cls = len(cell_lines)

    fig, axes = plt.subplots(
        n_cls, n_drugs, figsize=(7 * n_drugs, 3 * n_cls), squeeze=False
    )

    for col, drug in enumerate(drugs):
        for row, cl in enumerate(cell_lines):
            mask = (adata.obs["cell_line"] == cl) & (adata.obs["perturbation"] == drug)
            idx = np.where(mask)[0]
            ax = axes[row][col]

            if len(idx) == 0:
                ax.set_title(f"{cl}\n{drug}\n(no cells)", fontsize=8)
                ax.set_xticks([])
                ax.set_yticks([])
                continue

            w = attn_weights[idx].mean(dim=0).mean(dim=0).squeeze().numpy()
            ax.bar(range(len(w)), w, width=1.0, alpha=0.7, color="steelblue")
            ax.set_title(f"{cl}\n{drug}\n(n={len(idx)})", fontsize=8)
            ax.set_xlim(-1, len(w))

    for row, cl in enumerate(cell_lines):
        axes[row][0].set_ylabel("Mean Attn", fontsize=8)
    for col in range(n_drugs):
        axes[-1][col].set_xlabel("Gene Index", fontsize=8)

    plt.suptitle("Mean Attention Weights by Cell Line × Drug", fontsize=14, y=1.01)
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "attention_by_cellline.png"), dpi=150)
    plt.close()


def plot_entropy_distribution(entropy, adata, output_dir):
    """Histogram of attention entropy across all cells."""
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))

    # Overall distribution
    axes[0].hist(entropy, bins=80, alpha=0.7, color="steelblue", edgecolor="white")
    axes[0].axvline(
        entropy.mean(), color="red", linestyle="--", label=f"Mean: {entropy.mean():.2f}"
    )
    axes[0].axvline(
        np.median(entropy),
        color="orange",
        linestyle="--",
        label=f"Median: {np.median(entropy):.2f}",
    )
    axes[0].set_xlabel("Attention Entropy")
    axes[0].set_ylabel("Number of Cells")
    axes[0].set_title("Attention Entropy Distribution (All Cells)")
    axes[0].legend()

    # By cell line
    cell_lines = sorted(adata.obs["cell_line"].dropna().unique())
    for cl in cell_lines:
        cl_idx = np.where(adata.obs["cell_line"] == cl)[0]
        axes[1].hist(entropy[cl_idx], bins=50, alpha=0.5, label=cl)
    axes[1].set_xlabel("Attention Entropy")
    axes[1].set_ylabel("Number of Cells")
    axes[1].set_title("Attention Entropy by Cell Line")
    axes[1].legend()

    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "attention_entropy.png"), dpi=150)
    plt.close()


def plot_top_genes(attn_weights, gene_names, k, output_dir):
    """Bar chart of top-K most attended genes."""
    # Average across all cells and heads → [Lk]
    mean_w = attn_weights.mean(dim=0).mean(dim=0).squeeze().numpy()

    top_idx = np.argsort(mean_w)[-k:][::-1]
    top_genes = [gene_names[i] for i in top_idx]
    top_weights = mean_w[top_idx]

    fig, ax = plt.subplots(figsize=(10, max(4, k * 0.4)))
    bars = ax.barh(range(k), top_weights[::-1], color="steelblue", alpha=0.8)
    ax.set_yticks(range(k))
    ax.set_yticklabels(top_genes[::-1], fontsize=9)
    ax.set_xlabel("Mean Attention Weight")
    ax.set_title(f"Top {k} Most Attended Genes (averaged across all cells)")
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "top_attended_genes.png"), dpi=150)
    plt.close()

    return top_genes, top_weights


def plot_per_head_heatmap(attn_weights, cell_indices, adata, output_dir, n_heads=8):
    """Heatmap: heads × genes for a few sample cells."""
    n_cells = min(4, len(cell_indices))
    fig, axes = plt.subplots(1, n_cells, figsize=(6 * n_cells, 4))
    if n_cells == 1:
        axes = [axes]

    for ax, ci in zip(axes, cell_indices[:n_cells]):
        # [n_heads, 1, Lk] → [n_heads, Lk]
        w = attn_weights[ci].squeeze(1).numpy()
        # Subsample genes if too many
        if w.shape[1] > 100:
            step = w.shape[1] // 100
            w = w[:, ::step]
        sns.heatmap(w, ax=ax, cmap="viridis", cbar_kws={"shrink": 0.8})
        drug = adata.obs["perturbation"].iloc[ci]
        cl = adata.obs["cell_line"].iloc[ci]
        ax.set_title(f"Cell {ci} | {drug} | {cl}", fontsize=9)
        ax.set_xlabel("Gene Index (subsampled)")
        ax.set_ylabel("Head")

    plt.suptitle("Per-Head Attention Patterns", fontsize=13, y=1.01)
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "per_head_heatmap.png"), dpi=150)
    plt.close()


# ═══════════════════════════════════════════════════════════════════════
#  Main
# ═══════════════════════════════════════════════════════════════════════


def main():
    parser = argparse.ArgumentParser(description="EPPT Attention Analysis")
    parser.add_argument("--h5ad", default=H5AD_PATH)
    parser.add_argument("--genelist-dir", default=GENELIST_DIR)
    parser.add_argument("--split-json", default=SPLIT_JSON)
    parser.add_argument("--checkpoint", default=CHECKPOINT_PATH)
    parser.add_argument("--string-npz", default=STRING_NPZ)
    parser.add_argument("--trrust-npz", default=TRRUST_NPZ)
    parser.add_argument("--bulk-a549", default=BULK_A549)
    parser.add_argument("--bulk-k562", default=BULK_K562)
    parser.add_argument("--bulk-mcf7", default=BULK_MCF7)
    parser.add_argument("--output-dir", default="attention_analysis")
    parser.add_argument("--top-k", type=int, default=20)
    parser.add_argument("--n-sample-cells", type=int, default=8)
    parser.add_argument(
        "--max-cells",
        type=int,
        default=0,
        help="Subsample cells before scGPT embedding (0 = use all).",
    )
    parser.add_argument(
        "--drugs",
        nargs="*",
        default=None,
        help="Specific drugs to analyse (default: 3 high-data drugs)",
    )
    parser.add_argument(
        "--lodo-ablation",
        action="store_true",
        help=(
            "Skip plotting; for each --drugs fold, rebuild the LODO held-out set "
            "and evaluate its phase2.pt with cross-attention on vs. off."
        ),
    )
    parser.add_argument(
        "--lodo-dir",
        default=LODO_DIR,
        help="Directory of per-fold <safe_drug_name>/phase2.pt folders",
    )
    parser.add_argument(
        "--ablation-batch-size",
        type=int,
        default=64,
        help="Sub-batch size for the LODO ablation eval (default: 64)",
    )
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"Device: {device}")

    # ── LODO ablation mode: per-fold cross-attention on vs. off ──────
    if args.lodo_ablation:
        if not args.drugs:
            parser.error(
                "--lodo-ablation requires --drugs (one or more held-out drugs)"
            )
        with open(args.split_json) as handle:
            all_drugs = json.load(handle)["all_active_drugs"]
        adata = sc.read_h5ad(args.h5ad)
        sc_embeddings, embedding_dim, _ = load_scgpt_embeddings(
            h5ad_path=args.h5ad, cache_path=SCGPT_EMBEDDINGS_PATH
        )
        if sc_embeddings.shape[0] != len(adata):
            raise ValueError(
                f"scGPT embeddings ({sc_embeddings.shape[0]} rows) do not match "
                f"adata ({len(adata)} cells)"
            )
        run_lodo_ablation(args, adata, sc_embeddings, embedding_dim, all_drugs)
        return

    # ── Shared: load split JSON for drug lists ──────────────────────
    with open(args.split_json) as f:
        split = json.load(f)
    all_drugs = split["all_active_drugs"]

    # ── 1. Load data ──────────────────────────────────────────────────
    print("\n[1/7] Loading data...")

    # ── GPU path: run scGPT ──────────────────────────────────────
    adata = sc.read_h5ad(args.h5ad)
    n_genes = adata.n_vars
    print(f"  Full shape: {adata.shape}")
    print(f"  Cell lines: {sorted(adata.obs['cell_line'].dropna().unique())}")

    # Subsample
    adata_sub_idx = None
    scgpt_h5ad = args.h5ad
    if args.max_cells > 0 and adata.shape[0] > args.max_cells:
        rng_sub = np.random.default_rng(42)
        idx = []
        for cl in adata.obs["cell_line"].dropna().unique():
            for drug in adata.obs["perturbation"].unique():
                mask = (adata.obs["cell_line"] == cl) & (
                    adata.obs["perturbation"] == drug
                )
                available = np.where(mask)[0]
                if len(available) > 0:
                    n = max(1, int(len(available) * args.max_cells / adata.shape[0]))
                    n = min(n, len(available))
                    idx.extend(rng_sub.choice(available, n, replace=False))
        adata_sub_idx = np.array(sorted(idx))
        tmp_h5ad = os.path.join(args.output_dir, "_tmp_subsampled.h5ad")
        adata[adata_sub_idx].copy().write_h5ad(tmp_h5ad)
        scgpt_h5ad = tmp_h5ad
        print(f"  Subsampled to {len(adata_sub_idx)} cells")
    else:
        print(f"  Using all {adata.shape[0]} cells")

    # ── 2. Gene names ────────────────────────────────────────────
    print("\n[2/7] Reconstructing GNN gene list...")
    # Gene names will come from GNN union after loading GNN embeddings
    gene_names = None
    print("  Gene names will be sourced from GNN union")

    # ── 3. scGPT embeddings ──────────────────────────────────────
    print("\n[3/7] Getting scGPT embeddings...")
    if SCGPT_EMBEDDINGS_PATH:
        sc_embeddings, embedding_dim, _ = load_scgpt_embeddings(
            h5ad_path=args.h5ad, cache_path=SCGPT_EMBEDDINGS_PATH
        )
    else:
        sc_config = ModelConfig(anndata_path=args.h5ad, cell_batch_size=4)
        sc_model = scGPTmodel(sc_config)
        sc_embeddings, embedding_dim, _ = sc_model.run_model()
        print(f"  Embeddings: {sc_embeddings.shape}, dim={embedding_dim}")

    # Compute LFC targets for ablation test

    lfc_targets = compute_lfc_targets(
        adata=adata,
        condition_col="perturbation",
        control_value="control",
        perturbed_value=list(all_drugs),
        sample_col="plate",
        celltype_col="cell_line",
    )
    print(f"  LFC targets: {lfc_targets.shape}")

    # ── 4. Load GNN embeddings ───────────────────────────────────────
    print("\n[4/7] Loading GNN embeddings...")
    composite_dict = {}
    for drug in all_drugs:
        safe = drug.strip().replace("/", "_").replace("?", "")
        csv_path = os.path.join(args.genelist_dir, f"{safe}_genelist.csv")
        if os.path.exists(csv_path):
            composite_dict[drug] = csv_path

    gnn_config = GNNBulkConfig(
        main_gnn_embeddings_paths={
            "STRING GNN": args.string_npz,
            "TRRUST GNN": args.trrust_npz,
        },
        composite_exposure_dictionary=composite_dict,
        bulkformer_embeddings_paths={
            "A549": args.bulk_a549,
            "K562": args.bulk_k562,
            "MCF7": args.bulk_mcf7,
        },
    )
    gnn_model = GNNBulkEmbedding(gnn_config)
    gnn_bundle = gnn_model.load_filter_gnn()

    # Build concatenated GNN + BulkFormer embeddings
    if gnn_bundle.bulkformer_embeddings:
        gnn_x = {
            tissue: torch.cat([gnn_bundle.embeddings, bf_emb], dim=-1)
            for tissue, bf_emb in gnn_bundle.bulkformer_embeddings.items()
        }
        full_gnn_concat_dim = next(iter(gnn_x.values())).shape[-1]
    else:
        gnn_x = gnn_bundle.embeddings
        full_gnn_concat_dim = gnn_bundle.embeddings.shape[-1]
    print(f"  GNN embeddings: {full_gnn_concat_dim} dim")

    # Gene names from the full GNN union (always override — bundle gene order ≠ GNN order)
    gene_names = gnn_model.all_gnn_genes
    print(f"  GNN genes: {len(gene_names)}")

    # ── Build compound_mask with control column ───────────────────
    compound_mask = gnn_bundle.compound_mask
    control_col = torch.zeros(compound_mask.shape[0], 1)
    compound_mask = torch.cat([compound_mask, control_col], dim=1)
    control_idx = compound_mask.shape[1] - 1

    # Build perturb_idx for all cells
    perturb_name_to_idx = {name: i for i, name in enumerate(gnn_bundle.compound_names)}
    perturb_str_array = np.asarray(adata.obs["perturbation"], dtype=str)
    perturb_idx = torch.tensor(
        [perturb_name_to_idx.get(d, control_idx) for d in perturb_str_array],
        dtype=torch.long,
    )

    # Build cell_line_idx for BulkFormer routing
    cl_array = np.asarray(adata.obs["cell_line"], dtype=str)
    cell_lines = sorted(set(cl_array))
    cl_to_idx = {cl: i for i, cl in enumerate(cell_lines)}
    cell_line_idx = torch.tensor(
        [cl_to_idx.get(cl, 0) for cl in cl_array], dtype=torch.long
    )

    # Build the same train/val/test split as EPPT training / compare_baselines
    # so ablation metrics are directly comparable.
    split_config = SplitConfig(train_split=0.7, batch_size=4096, seed=42)
    loader_config = LoaderConfig(pin_mem=True, num_workers=4)
    eppt_dataloader = EPPTDataLoader(
        cell_x=sc_embeddings,
        cell_y=lfc_targets,
        perturb_idx=perturb_idx,
        sample_ids=np.asarray(adata.obs["plate"], dtype=str),
        split_config=split_config,
        loader_config=loader_config,
        metadata={
            "perturbation": perturb_str_array,
            "cell_line": cl_array,
        },
        cell_line_idx=cell_line_idx,
    )

    # ── 5. Load model ────────────────────────────────────────────────
    print(f"\n[5/7] Loading model from {args.checkpoint}...")
    model = EPPTModel(
        compound_mask=compound_mask,
        embedding_dim=embedding_dim,
        gnn_concat_dim=full_gnn_concat_dim,
        n_genes=n_genes,
    )
    model.load_state_dict(
        torch.load(args.checkpoint, weights_only=True, map_location=device)
    )
    model.to(device)
    model.attn.compound_mask = model.attn.compound_mask.to(device)
    model.eval()

    # Attach gnn data for evaluation helpers
    if isinstance(gnn_x, dict):
        idx_to_tissue = {i: cl for i, cl in enumerate(cell_lines) if cl in gnn_x}
        model._gnn_x_dict = {k: v.to(device) for k, v in gnn_x.items()}
        model._gnn_x = None
        model._idx_to_tissue = idx_to_tissue
        has_bulkformer = True
    else:
        model._gnn_x = gnn_x.to(device)
        model._gnn_x_dict = None
        model._idx_to_tissue = {}
        has_bulkformer = False

    # ── 6. Run inference (batched — matches training DataLoader bs) ──
    print("\n[6/7] Running inference (capturing attention weights)...")
    perturb_idx_dev = perturb_idx.to(device)
    n_cells = sc_embeddings.shape[0]
    all_attn = []

    if has_bulkformer:
        gnn_x_dev = model._gnn_x_dict
        print(f"  BulkFormer mode: {len(gnn_x_dev)} tissues")
    else:
        gnn_x_dev = model._gnn_x
        print("  Plain GNN mode")

    for start in range(0, n_cells, 64):
        end = min(start + 64, n_cells)
        x_batch = sc_embeddings[start:end].to(device)
        p_batch = perturb_idx_dev[start:end]

        with torch.no_grad():
            if has_bulkformer:
                cl_batch = cell_line_idx[start:end].to(device)
                attn_parts = []
                idx_parts = []
                for cl_id in cl_batch.unique():
                    mask = cl_id == cl_batch
                    tissue = idx_to_tissue[cl_id.item()]
                    _, attn_sub = model(x_batch[mask], gnn_x_dev[tissue], p_batch[mask])
                    attn_parts.append(attn_sub)
                    idx_parts.append(mask.nonzero(as_tuple=True)[0])
                # Reassemble in original order
                attn_batch = torch.cat(attn_parts, dim=0)
                reorder = torch.cat(idx_parts)
                attn_batch = attn_batch[reorder.argsort()]
            else:
                _, attn_batch = model(x_batch, gnn_x_dev, p_batch)
        all_attn.append(attn_batch.cpu())
        print(f"    batch {start:,}–{end:,} / {n_cells:,}")

    attn_weights = torch.cat(all_attn, dim=0)
    del all_attn
    print(f"  Attention weights: {attn_weights.shape}")

    # ── 7. Generate plots ────────────────────────────────────────────
    print(f"\n[7/7] Generating plots → {args.output_dir}/")

    # Choose drugs to analyse
    if args.drugs:
        drugs = args.drugs
    else:
        # Default: 3 high-data drugs with most cells
        drug_counts = (
            adata.obs[adata.obs["perturbation"] != "control"]["perturbation"]
            .value_counts()
            .head(3)
        )
        drugs = drug_counts.index.tolist()
    print(f"  Analysing drugs: {drugs}")

    # Sample cells for per-cell plots (all cells already used in aggregated plots)
    rng = np.random.default_rng(42)
    cell_indices = []
    for cl in sorted(adata.obs["cell_line"].dropna().unique()):
        for drug in drugs:
            mask_arr = (adata.obs["cell_line"] == cl) & (
                adata.obs["perturbation"] == drug
            )
            idx = np.where(mask_arr)[0]
            if len(idx) > 0:
                n = min(4, len(idx))
                cell_indices.extend(rng.choice(idx, n, replace=False))
    cell_indices = sorted(cell_indices)
    print(f"  Sample cells for per-cell plots: {len(cell_indices)}")

    # 7a. Per-cell attention
    print("  → per_cell_attention.png")
    plot_per_cell_attention(
        attn_weights, cell_indices, adata, gene_names, args.output_dir
    )

    # 7b. Attention by cell line
    print("  → attention_by_cellline.png")
    plot_attention_by_cellline(attn_weights, adata, gene_names, drugs, args.output_dir)

    # 7c. Entropy distribution
    print("  → attention_entropy.png")
    entropy = compute_attention_entropy(attn_weights)
    plot_entropy_distribution(entropy, adata, args.output_dir)

    # 7d. Top attended genes
    print("  → top_attended_genes.png")
    top_genes, top_weights = plot_top_genes(
        attn_weights, gene_names, args.top_k, args.output_dir
    )

    # 7e. Per-head heatmap
    print("  → per_head_heatmap.png")
    plot_per_head_heatmap(attn_weights, cell_indices, adata, args.output_dir)

    # 7f. Ablation test
    print("  → ablation_results.txt")
    # Evaluate on the same held-out test split as compare_baselines.py
    ablation_metrics = ablation_test(
        model, eppt_dataloader.test_loader, device, has_bulkformer, batch_size=64
    )

    mse_normal_mean = ablation_metrics["mse_normal"].mean().item()
    mse_ablated_mean = ablation_metrics["mse_ablated"].mean().item()
    mse_no_change_mean = ablation_metrics["mse_no_change"].mean().item()
    huber_normal_mean = ablation_metrics["huber_normal"].mean().item()
    huber_ablated_mean = ablation_metrics["huber_ablated"].mean().item()

    # ── 8. Write summary ─────────────────────────────────────────────
    summary_lines = [
        "=" * 60,
        "EPPT ATTENTION ANALYSIS SUMMARY",
        "=" * 60,
        "",
        f"Model checkpoint: {args.checkpoint}",
        f"Dataset: {adata.shape[0]} cells × {adata.shape[1]} genes",
        f"GNN genes: {len(gene_names)}",
        f"Drugs analysed: {drugs}",
        "",
        "── Attention Entropy ──",
        f"  Mean:   {entropy.mean():.3f}",
        f"  Std:    {entropy.std():.3f}",
        f"  Min:    {entropy.min():.3f}",
        f"  Max:    {entropy.max():.3f}",
        f"  Median: {np.median(entropy):.3f}",
        f"MODEL alpha: {model.attn.alpha}",
        "",
        "── Top Attended Genes ──",
    ]
    for i, (g, w) in enumerate(zip(top_genes, top_weights), 1):
        summary_lines.append(f"  {i:2d}. {g:20s}  weight={w:.4f}")

    summary_lines += [
        "",
        "── Ablation Test (test split, unweighted) ──",
        f"  EPPT with attention    MSE={mse_normal_mean:.6f}  Huber={huber_normal_mean:.6f}",
        f"  EPPT without attention MSE={mse_ablated_mean:.6f}  Huber={huber_ablated_mean:.6f}",
        f"  No-change baseline     MSE={mse_no_change_mean:.6f}",
        f"  Δ MSE (ablated - normal): {mse_ablated_mean - mse_normal_mean:+.6f}",
    ]

    if mse_ablated_mean > mse_normal_mean * 1.1:
        summary_lines.append(
            "  ✅ Attention contributes >10% — model is using GNN structure"
        )
    elif mse_ablated_mean > mse_normal_mean:
        summary_lines.append("  ⚠️  Attention contributes <10% — weak but present")
    else:
        summary_lines.append(
            "  ❌ Attention makes no difference — model may be ignoring GNN"
        )

    summary_lines += [
        "",
        "── Interpretation Guide ──",
        f"  Entropy > 2.0 = spread attention (good)     | yours: {entropy.mean():.2f}",
        f"  Entropy std > 0.3 = cell-varying (good)     | yours: {entropy.std():.2f}",
        f"  Top gene weight < 0.3 = no shortcut (good)  | yours: {top_weights[0]:.2f}",
        "",
        "=" * 60,
    ]

    summary_text = "\n".join(summary_lines)
    print("\n" + summary_text)

    with open(os.path.join(args.output_dir, "attention_summary.txt"), "w") as f:
        f.write(summary_text)

    # Also write the ablation results to their own file
    ablation_text = "\n".join(
        summary_lines[
            summary_lines.index("── Ablation Test (test split, unweighted) ──") - 1 :
        ]
    )
    with open(os.path.join(args.output_dir, "ablation_results.txt"), "w") as f:
        f.write(ablation_text)

    print(f"\nAll outputs saved to {args.output_dir}/")


if __name__ == "__main__":
    main()
