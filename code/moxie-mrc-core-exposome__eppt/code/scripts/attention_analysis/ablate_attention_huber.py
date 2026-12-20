#!/usr/bin/env python3
"""Prediction-time component ablations for SciPlex LODO checkpoints.

Example (quote drug names containing spaces or parentheses)::

    python scripts/attention_analysis/ablate_attention_huber.py \\
        --drugs 'PD98059' 'MC1568' 'Resveratrol'

All high-data drugs listed in the split JSON (33 for SciPlex)::

    python scripts/attention_analysis/ablate_attention_huber.py --all-drugs

The original checkpoint is evaluated first and must reproduce its recorded
heldout_huber before ablations run. Results are saved after each completed fold.
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from analyse_attention import (  # noqa: E402
    _decode_without_attention,
    assert_checkpoint_compatible,
    build_lodo_fold_inputs,
    load_gnn_inputs,
    safe_name,
)
from eppt.model import EPPTModel  # noqa: E402
from eppt.utils import load_scgpt_embeddings  # noqa: E402


RUN_DIR = Path("path/to/run_dir")
DATA = ROOT / "datasets"
GNN = DATA / "gnn_models"
BULK = DATA / "bulk_models/bulkformer_weights/sciplex-3/embeddings_by_cell_type"
CONDITIONS = ("no_attention", "no_string", "no_trrust", "no_bulkformer", "no_ctd_bias")


def embedding_width(path):
    """Read the feature width from an NPZ without assuming model dimensions."""
    with np.load(path, allow_pickle=False) as obj:
        if not obj.files:
            raise ValueError(f"Empty embedding file: {path}")
        vector = obj[obj.files[0]]
        if vector.ndim != 1:
            raise ValueError(f"Expected a gene embedding vector in {path}")
        return vector.shape[0]


def evaluate_huber(model, fold, gnn, widths, mode, device, batch_size):
    """Compute Huber over all held-out cells and genes for one condition."""
    string_width, trrust_width, bulk_width = widths
    if mode in {"no_string", "no_trrust", "no_bulkformer"}:
        bounds = {
            "no_string": (0, string_width),
            "no_trrust": (string_width, string_width + trrust_width),
            "no_bulkformer": (string_width + trrust_width, sum(widths)),
        }
        start, end = bounds[mode]
        sources = {}
        for tissue, source in gnn.items():
            changed = source.clone()
            changed[:, start:end] = 0
            sources[tissue] = changed
    else:
        sources = gnn

    # A zero membership mask yields zero bias, while preserving the last
    # column as the control index and keeping cross-attention enabled.
    mask = torch.zeros_like(model.attn.compound_mask) if mode == "no_ctd_bias" else None
    total, count = 0.0, 0
    model.eval()
    with torch.inference_mode():
        for start in range(0, len(fold["cell_x"]), batch_size):
            end = start + batch_size
            x = fold["cell_x"][start:end].to(device)
            y = fold["cell_y"][start:end].to(device)
            perturb = fold["perturb_idx"][start:end].to(device)
            cell_line = fold["cell_line_idx"][start:end].to(device)
            ctrl = fold["ctrl_matrix"].to(device)[cell_line]
            if mode == "no_attention":
                pred = _decode_without_attention(model, x, ctrl)
            else:
                pred = torch.empty_like(y)
                for idx in cell_line.unique():
                    rows = cell_line == idx
                    tissue = fold["cell_lines_train"][idx.item()]
                    pred[rows], _ = model(
                        x[rows],
                        sources[tissue],
                        perturb[rows],
                        compound_mask=mask,
                        ctrl=ctrl[rows],
                    )
            total += F.huber_loss(pred, y, reduction="sum", delta=1.0).item()
            count += y.numel()
    return total / count


def save_results(records, out_dir):
    frame = pd.DataFrame(records)
    out_dir.mkdir(parents=True, exist_ok=True)
    frame.to_csv(out_dir / "lodo_huber_ablations.csv", index=False)
    summary = frame.groupby("ablation", as_index=False).agg(
        n_drugs=("heldout_drug", "nunique"),
        mean_full_huber=("full_huber", "mean"),
        mean_ablated_huber=("ablated_huber", "mean"),
        mean_delta_huber=("delta_huber", "mean"),
        median_delta_huber=("delta_huber", "median"),
        n_increased=("delta_huber", lambda x: (x > 0).sum()),
        n_decreased=("delta_huber", lambda x: (x < 0).sum()),
    )
    summary.to_csv(out_dir / "lodo_huber_ablation_summary.csv", index=False)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    selection = parser.add_mutually_exclusive_group(required=True)
    selection.add_argument("--drugs", nargs="+", help="Exact held-out drug names")
    selection.add_argument(
        "--all-drugs",
        action="store_true",
        help="Evaluate every high_data_drugs entry in the split JSON",
    )
    parser.add_argument("--lodo-dir", type=Path, default=RUN_DIR / "checkpoints/lodo")
    parser.add_argument(
        "--h5ad", default=str(DATA / "scrna-seq/sciplex-3/sciplex3_processed.h5ad")
    )
    parser.add_argument(
        "--scgpt-embeddings",
        default=str(DATA / "scrna-seq/sciplex-3/scgpt_embeddings.npz"),
    )
    parser.add_argument(
        "--split-json",
        default=str(DATA / "ctd_files/sciplex-3/ctd_json/sciplex_drug_split.json"),
    )
    parser.add_argument(
        "--genelist-dir",
        default=str(DATA / "ctd_files/sciplex-3/ctd_files/ctd_genelists_renamed"),
    )
    parser.add_argument(
        "--string-npz",
        default=str(
            GNN
            / "protein-protein_gnn/human/dim512_layers3_gcn_weighted_link_prediction_lr0.001_wd0.0_dropout0.1_bs4096_thresh300/embeddings/final_embeddings.npz"
        ),
    )
    parser.add_argument(
        "--trrust-npz",
        default=str(
            GNN
            / "tf-gene_gnn/human/dim512_layers3_gcn_unweighted_link_prediction_lr0.001_wd0.0001_dropout0.3_bs4096_thresh700/embeddings/final_embeddings.npz"
        ),
    )
    for tissue in ("a549", "k562", "mcf7"):
        parser.add_argument(
            f"--bulk-{tissue}",
            default=str(BULK / f"{tissue.upper()}_gene_embeddings.npz"),
        )
    parser.add_argument(
        "--output-dir", type=Path, default=ROOT / "model_output/attention_ablation"
    )
    parser.add_argument("--batch-size", type=int, default=64)
    parser.add_argument(
        "--huber-atol",
        type=float,
        default=1e-4,
        help="Maximum absolute full-model Huber difference",
    )
    parser.add_argument(
        "--device", default="auto", choices=("auto", "cpu", "cuda", "mps")
    )
    args = parser.parse_args()
    if args.batch_size < 1 or args.huber_atol < 0:
        parser.error("batch-size must be positive and huber-atol non-negative")
    with open(args.split_json) as handle:
        split = json.load(handle)
    all_drugs = split["all_active_drugs"]
    if args.all_drugs:
        args.drugs = split["high_data_drugs"]
    if not args.drugs:
        parser.error("No held-out drugs selected")
    if len(set(args.drugs)) != len(args.drugs):
        parser.error("Each held-out drug must be named once")
    missing = set(args.drugs) - set(all_drugs)
    if missing:
        parser.error(f"Unknown drugs: {sorted(missing)}")
    # Never silently generate a new scGPT cache during an ablation.
    if not Path(args.scgpt_embeddings).is_file():
        raise FileNotFoundError(args.scgpt_embeddings)
    device = torch.device(
        "cuda"
        if args.device == "auto" and torch.cuda.is_available()
        else "cpu"
        if args.device == "auto"
        else args.device
    )
    print(f"Device: {device}", flush=True)
    embeddings, embedding_dim, adata = load_scgpt_embeddings(
        args.h5ad, args.scgpt_embeddings
    )
    if len(embeddings) != len(adata):
        raise ValueError("scGPT embedding rows do not match the dataset")
    # Keep the original dataset and embedding row order. The saved fold reports
    # include cells whose labels are absent from today's active-drug JSON. That
    # JSON supplies CTD masks; it must not redefine the saved training rows.
    bundle, compound_mask, drug_indices, _, gnn = load_gnn_inputs(all_drugs, args)
    if not bundle.bulkformer_embeddings or gnn is None:
        raise ValueError("BulkFormer embeddings are required for this analysis")
    widths = (
        embedding_width(args.string_npz),
        embedding_width(args.trrust_npz),
        next(iter(bundle.bulkformer_embeddings.values())).shape[-1],
    )
    if any(x.shape[1] != sum(widths) for x in gnn.values()):
        raise ValueError(
            "Expected STRING + TRRUST + BulkFormer embeddings for every tissue"
        )
    device_gnn = {name: value.to(device) for name, value in gnn.items()}
    records = []
    for drug in args.drugs:
        print(f"\nEvaluating {drug}", flush=True)
        fold_dir = args.lodo_dir / safe_name(drug)
        checkpoint = fold_dir / "phase2.pt"
        with open(fold_dir / "fold_result.json") as handle:
            recorded = json.load(handle)
        if (
            recorded.get("held_out_drug") != drug
            or recorded.get("heldout_huber") is None
        ):
            raise ValueError(f"Missing or mismatched recorded Huber for {drug}")
        if drug not in drug_indices or not compound_mask[:, drug_indices[drug]].any():
            raise ValueError(
                f"No matching CTD genes for {drug}; cannot compare CTD bias"
            )
        state = torch.load(checkpoint, weights_only=True, map_location="cpu")
        assert_checkpoint_compatible(state, checkpoint)
        if state["attn.gnn_proj.weight"].shape[1] != sum(widths):
            raise ValueError(
                f"{checkpoint} does not match the configured embedding widths {widths}"
            )
        fold = build_lodo_fold_inputs(
            drug, adata, str(fold_dir), drug_indices, compound_mask.shape[1] - 1
        )
        fold["cell_x"] = embeddings[fold["heldout_idx"]]
        if recorded.get("n_heldout_cells") != len(fold["cell_x"]):
            raise ValueError(f"Held-out cell count mismatch for {drug}")
        model = EPPTModel(embedding_dim, sum(widths), adata.n_vars, compound_mask)
        model.load_state_dict(state)
        model.to(device)
        model.attn.compound_mask = model.attn.compound_mask.to(device)
        full = evaluate_huber(
            model, fold, device_gnn, widths, "full", device, args.batch_size
        )
        expected = float(recorded["heldout_huber"])
        difference = full - expected
        print(
            f"  Full Huber: {full:.6f}; recorded: {expected:.6f}; difference: {difference:+.6g}",
            flush=True,
        )
        if not np.isfinite(full) or not np.isclose(
            full, expected, rtol=0, atol=args.huber_atol
        ):
            raise ValueError(
                f"Full-model Huber does not reproduce {drug}; check inputs and checkpoint"
            )
        for condition in CONDITIONS:
            ablated = evaluate_huber(
                model, fold, device_gnn, widths, condition, device, args.batch_size
            )
            if not np.isfinite(ablated):
                raise ValueError(f"Non-finite Huber for {drug}/{condition}")
            records.append(
                {
                    "heldout_drug": drug,
                    "ablation": condition,
                    "n_cells": len(fold["cell_x"]),
                    "full_huber": full,
                    "ablated_huber": ablated,
                    "delta_huber": ablated - full,
                    "recorded_huber": expected,
                    "full_huber_difference": difference,
                    "full_model_check": "pass",
                    "checkpoint": str(checkpoint),
                }
            )
            print(
                f"  {condition}: Huber={ablated:.6f}, delta={ablated - full:+.6f}",
                flush=True,
            )
        save_results(records, args.output_dir)
        del model
    print(f"\nSaved results to {args.output_dir}")


if __name__ == "__main__":
    main()
