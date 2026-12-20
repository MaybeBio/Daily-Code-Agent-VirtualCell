#!/usr/bin/env python3

import argparse
import sys
from collections import OrderedDict
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from torch.utils.data import DataLoader, TensorDataset
from torch_geometric.typing import SparseTensor


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--expression",
        type=Path,
        default=Path(
            "path/to/bulkformer_ready_log1p_tpm.csv"
        ),
    )
    parser.add_argument(
        "--gene-info",
        type=Path,
        default=Path(
            "path/to/bulkformer_gene_info.csv"
        ),
    )
    parser.add_argument(
        "--graph",
        type=Path,
        default=Path(
            "path/to/G_tcga.pt"
        ),
    )
    parser.add_argument(
        "--graph-weights",
        type=Path,
        default=Path(
            "path/to/G_tcga_weight.pt"
        ),
    )
    parser.add_argument(
        "--gene-emb",
        type=Path,
        default=Path(
            "path/to/esm2_feature_concat.pt"
        ),
    )
    parser.add_argument(
        "--checkpoint",
        type=Path,
        default=Path(
            "path/to/BulkFormer_147M.pt"
        ),
    )
    parser.add_argument(
        "--bulkformer-dir",
        type=Path,
        default=Path("path/to/BulkFormer"),
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path(
            "path/to/bulkformer_cell_line_features"
        ),
    )

    parser.add_argument("--batch-size", type=int, default=1)
    parser.add_argument(
        "--device", default="auto", help="auto, cuda, cuda:0, mps, or cpu"
    )
    parser.add_argument("--num-workers", type=int, default=0)
    parser.add_argument("--mask-prob", type=float, default=0.0)

    parser.add_argument("--save-aligned-expression", action="store_true")
    parser.add_argument("--save-gene-embeddings", action="store_true")
    parser.add_argument("--no-sample-mean", action="store_true")

    return parser.parse_args()


def resolve_device(device):
    if device == "auto":
        if torch.cuda.is_available():
            return "cuda"
        if hasattr(torch.backends, "mps") and torch.backends.mps.is_available():
            return "mps"
        return "cpu"

    if device.startswith("cuda") and not torch.cuda.is_available():
        print("CUDA requested but not available. Falling back to CPU.")
        return "cpu"

    return device


def read_expression(path):
    expression = pd.read_csv(path, index_col=0)

    expression.index = expression.index.astype(str)
    expression.columns = expression.columns.astype(str)

    return expression


def load_inputs(expression_path, gene_info_path):
    expression = read_expression(expression_path)
    gene_info = pd.read_csv(gene_info_path, dtype=str)

    if "ensg_id" not in gene_info.columns:
        raise ValueError(
            "bulkformer_gene_info.csv does not contain an 'ensg_id' column"
        )

    expression.columns = (
        expression.columns.astype(str)
        .str.strip()
        .str.replace(r"\.\d+$", "", regex=True)
    )

    gene_info["ensg_id"] = (
        gene_info["ensg_id"]
        .astype(str)
        .str.strip()
        .str.replace(r"\.\d+$", "", regex=True)
    )

    expected_genes = gene_info["ensg_id"].tolist()
    input_genes = expression.columns.tolist()

    print(f"Input samples: {expression.shape[0]}")
    print(f"Input genes: {len(input_genes)}")
    print(f"BulkFormer expected genes: {len(expected_genes)}")
    print(
        "Overlapping genes:",
        len(set(input_genes) & set(expected_genes)),
    )
    print("Exact order match:", input_genes == expected_genes)

    if expression.index.duplicated().any():
        raise ValueError("Duplicate sample IDs found")

    if expression.columns.duplicated().any():
        raise ValueError("Duplicate Ensembl gene IDs found")

    if input_genes != expected_genes:
        input_set = set(input_genes)
        expected_set = set(expected_genes)

        missing_genes = [gene for gene in expected_genes if gene not in input_set]
        extra_genes = [gene for gene in input_genes if gene not in expected_set]

        raise ValueError(
            "Expression genes do not match BulkFormer gene order.\n"
            f"Missing genes: {len(missing_genes)}\n"
            f"Extra genes: {len(extra_genes)}\n"
            f"First missing genes: {missing_genes[:5]}\n"
            f"First extra genes: {extra_genes[:5]}"
        )

    expression = expression.apply(
        pd.to_numeric,
        errors="raise",
    )

    if expression.isna().any().any():
        raise ValueError("Expression matrix contains missing values")

    if (expression.to_numpy() < 0).any():
        raise ValueError("Expression matrix contains negative values")

    report = pd.DataFrame(
        {
            "metric": [
                "input_samples",
                "input_genes",
                "expected_genes",
                "overlapping_genes",
                "exact_order_match",
            ],
            "value": [
                expression.shape[0],
                len(input_genes),
                len(expected_genes),
                len(set(input_genes) & set(expected_genes)),
                True,
            ],
        }
    )

    return expression, gene_info, expected_genes, report


def load_bulkformer(args, n_genes):
    sys.path.insert(0, str(args.bulkformer_dir))

    from utils.BulkFormer import BulkFormer
    from model.config import model_params

    graph = torch.load(args.graph, map_location="cpu", weights_only=False)
    weights = torch.load(args.graph_weights, map_location="cpu", weights_only=False)
    gene_emb = torch.load(args.gene_emb, map_location="cpu", weights_only=False)

    graph = (
        SparseTensor(
            row=graph[1],
            col=graph[0],
            value=weights,
        )
        .t()
        .to(args.device)
    )

    model_params["graph"] = graph
    model_params["gene_emb"] = gene_emb
    model_params["gene_length"] = n_genes

    model = BulkFormer(**model_params).to(args.device)

    checkpoint = torch.load(args.checkpoint, map_location="cpu", weights_only=False)

    if isinstance(checkpoint, dict) and "state_dict" in checkpoint:
        checkpoint = checkpoint["state_dict"]
    elif isinstance(checkpoint, dict) and "model_state_dict" in checkpoint:
        checkpoint = checkpoint["model_state_dict"]

    state_dict = OrderedDict()

    for key, value in checkpoint.items():
        new_key = key[7:] if key.startswith("module.") else key
        state_dict[new_key] = value

    model.load_state_dict(state_dict, strict=True)
    model.eval()

    return model


def extract_features(model, expression, args):
    x = torch.tensor(expression.values, dtype=torch.float32)

    dataset = TensorDataset(x)
    loader = DataLoader(
        dataset,
        batch_size=args.batch_size,
        shuffle=False,
        num_workers=args.num_workers,
    )

    sample_embeddings = []
    gene_embeddings = []

    with torch.no_grad():
        for batch in loader:
            batch_x = batch[0].to(args.device)

            output = model(
                batch_x,
                mask_prob=args.mask_prob,
                output_expr=False,
            )

            if isinstance(output, tuple):
                output = output[0]

            if output.ndim == 3:
                gene_emb = output.detach().cpu().numpy()
                sample_emb = output.mean(dim=1).detach().cpu().numpy()

                sample_embeddings.append(sample_emb)

                if args.save_gene_embeddings:
                    gene_embeddings.append(gene_emb)

            elif output.ndim == 2:
                sample_embeddings.append(output.detach().cpu().numpy())

            else:
                raise ValueError(
                    f"Unexpected model output shape: {tuple(output.shape)}"
                )

    sample_embeddings = np.concatenate(sample_embeddings, axis=0)

    if args.save_gene_embeddings:
        gene_embeddings = np.concatenate(gene_embeddings, axis=0)
    else:
        gene_embeddings = None

    return sample_embeddings, gene_embeddings


def main():
    args = parse_args()
    args.device = resolve_device(args.device)

    args.output_dir.mkdir(parents=True, exist_ok=True)

    expression, gene_info, expected_genes, report = load_inputs(
        args.expression,
        args.gene_info,
    )

    report_path = args.output_dir / "bulkformer_gene_padding_report.csv"
    report.to_csv(report_path, index=False)

    if args.save_aligned_expression:
        aligned_path = args.output_dir / "bulkformer_aligned_expression.csv"
        expression.to_csv(aligned_path)

    model = load_bulkformer(args, n_genes=len(expected_genes))

    sample_embeddings, gene_embeddings = extract_features(
        model,
        expression,
        args,
    )

    if not args.no_sample_mean:
        sample_embedding_df = pd.DataFrame(
            sample_embeddings,
            index=expression.index,
            columns=[f"BulkFormer_{i}" for i in range(sample_embeddings.shape[1])],
        )

        sample_embedding_path = args.output_dir / "bulkformer_sample_embeddings.csv"
        sample_embedding_df.to_csv(sample_embedding_path)

    if gene_embeddings is not None:
        gene_embedding_path = args.output_dir / "bulkformer_gene_embeddings.npz"
        np.savez_compressed(
            gene_embedding_path,
            embeddings=gene_embeddings,
            samples=np.array(expression.index),
            genes=np.array(expected_genes),
        )

    print("Done.")
    print(f"Padding report: {report_path}")

    if not args.no_sample_mean:
        print(f"Sample embeddings: {sample_embedding_path}")

    if args.save_gene_embeddings:
        print(f"Gene embeddings: {gene_embedding_path}")


if __name__ == "__main__":
    main()
