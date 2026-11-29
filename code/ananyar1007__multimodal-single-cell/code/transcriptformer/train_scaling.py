"""Shared ESM-2 and Late Fusion scaling trainer."""

import argparse
import json
from pathlib import Path

import numpy as np
import torch
import torch._dynamo
import anndata as ad

from transcriptformer.data.dataclasses import (
    BatchData, ModelConfig, DataConfig, LossConfig
)
from transcriptformer.tokenizer.vocab import construct_gene_embeddings
from transcriptformer.model.model import Transcriptformer

torch._dynamo.config.suppress_errors = True

ROOT = Path("/orcd/scratch/orcd/008/anishar")
ESM_PATH = ROOT / "tf_sapiens_embeddings/all_embeddings/homo_sapiens_gene.h5"

LATE_DIR = Path(
    "/home/ananyar7/orcd/pool/optimuskg/"
    "shared_single_cell_embeddings/late_fusion"
)

SEED = 42
SEQ_LEN = 2048
SPECIAL = ["[PAD]", "[START]", "[END]", "[CELL]"]


def load_embeddings(mode):
    """Construct the same gene vocabulary for both models."""

    esm_vocab, esm_matrix = construct_gene_embeddings(
        [str(ESM_PATH)], SPECIAL
    )

    with (LATE_DIR / "gene_ids.txt").open() as f:
        late_genes = [line.strip() for line in f if line.strip()]

    late_matrix = np.load(LATE_DIR / "gene_embeddings.npy")

    assert len(late_genes) == len(late_matrix)
    assert len(set(late_genes)) == len(late_genes)

    late_vocab = {
        gene: i for i, gene in enumerate(late_genes)
    }

    shared = sorted(
        (set(esm_vocab) & set(late_vocab)) - set(SPECIAL)
    )

    genes = SPECIAL + shared
    vocab = {gene: i for i, gene in enumerate(genes)}

    if mode == "esm":
        matrix = np.stack([
            esm_matrix[esm_vocab[gene]] for gene in genes
        ])
    else:
        matrix = np.zeros(
            (len(genes), late_matrix.shape[1]),
            dtype=np.float32
        )

        for gene in shared:
            matrix[vocab[gene]] = late_matrix[late_vocab[gene]]

    print("Embedding mode:", mode, flush=True)
    print("Shared genes:", len(shared), flush=True)
    print("Embedding shape:", matrix.shape, flush=True)

    return vocab, matrix


class CellLoader:
    """Read individual cells without loading entire datasets."""

    def __init__(self, vocab):
        self.vocab = vocab
        self.datasets = {}
        self.pad_id = vocab["[PAD]"]

    def open_dataset(self, path):
        if path not in self.datasets:
            data = ad.read_h5ad(path, backed="r")

            source = data.raw if data.raw is not None else data

            mask = np.array([
                gene in self.vocab
                for gene in source.var_names
            ], dtype=bool)

            ids = np.array([
                self.vocab[gene]
                for gene in source.var_names[mask]
            ], dtype=np.int64)

            self.datasets[path] = (data, source, mask, ids)

        return self.datasets[path]

    def make_batch(self, record, device):
        path, row_index = record
        data, source, mask, ids = self.open_dataset(path)

        # Load one 1,000-cell chunk at a time.
        chunk_start = (int(row_index) // 1000) * 1000
        chunk_key = (path, chunk_start)

        if getattr(self, "chunk_key", None) != chunk_key:
            chunk_end = min(chunk_start + 1000, source.shape[0])

            self.chunk = source.X[chunk_start:chunk_end, :]
            self.chunk_key = chunk_key

        row = self.chunk[int(row_index) - chunk_start, :]


        if hasattr(row, "toarray"):
            counts = row.toarray().ravel()
        else:
            counts = np.asarray(row).ravel()

        if not np.all(np.isfinite(counts)):
            raise RuntimeError("Nonfinite expression counts")

        if np.any(counts < 0):
            raise RuntimeError("Negative expression counts")

        if not np.allclose(counts, np.rint(counts), rtol=0, atol=1e-5):
            raise RuntimeError("Noninteger expression counts")

        counts = counts[mask]
        expressed = np.flatnonzero(counts > 0)

        if len(expressed) < 200:
            raise RuntimeError(
                f"Insufficient expressed genes: {path}, {row_index}"
            )

        order = expressed[
            np.argsort(-counts[expressed], kind="stable")
        ][:SEQ_LEN]

        tokens = ids[order]
        values = np.clip(counts[order], 0, 30)

        padding = SEQ_LEN - len(order)

        tokens = np.pad(
            tokens, (0, padding),
            constant_values=self.pad_id
        )

        values = np.pad(
            values, (0, padding),
            constant_values=0
        )

        return BatchData(
            gene_token_indices=torch.tensor(
                tokens[None, :],
                dtype=torch.long,
                device=device
            ),
            gene_counts=torch.tensor(
                values[None, :],
                dtype=torch.float32,
                device=device
            ),
            aux_token_indices=None
        )

    def close(self):
        for data, _, _, _ in self.datasets.values():
            data.file.close()


def build_model(vocab, matrix, device):
    """Use the same reduced architecture for both embeddings."""

    model_config = ModelConfig(
        num_layers=6,
        embed_dim=2048,
        model_dim=2048,
        num_heads=16,
        gene_head_hidden_dim=2048,
        seq_len=SEQ_LEN,
        aux_len=0,
        block_len=128,
        dropout=0.1,
        activation="gelu",
        attn_bias=False,
        fw_bias=False,
        mu_link_fn="softmax",
        softcap=10,
        log_counts_eps=1e-6,
        use_aux=False,
        compile_block_mask=False,
    )

    data_config = DataConfig(
        aux_vocab_path="",
        pin_memory=False,
        aux_cols=None,
        gene_col_name="index",
        clip_counts=True,
        filter_to_vocabs=True,
        filter_outliers=False,
        pad_zeros=True,
        normalize_to_scale=False,
        n_data_workers=0,
        sort_genes=True,
        randomize_genes=False,
        min_expressed_genes=200,
        gene_pad_token="[PAD]",
        aux_pad_token="unknown",
    )

    loss_config = LossConfig(
        gene_id_loss_weight=1.0,
        softplus_approx=True,
    )

    return Transcriptformer(
        data_config=data_config,
        model_config=model_config,
        loss_config=loss_config,
        gene_vocab_dict=vocab,
        aux_vocab_dict=None,
        emb_matrix=torch.tensor(matrix, dtype=torch.float32),
    ).to(device)


def compute_loss(model, batch):
    output = model(batch)

    count_loss = model.criterion(
        output["mu"],
        output["input_counts"],
        output["mask"],
    )

    gene_loss = model.gene_id_criterion(
        output["gene_logit"],
        batch.gene_token_indices,
        output["mask"],
    )

    return count_loss + gene_loss


@torch.no_grad()
def validate(model, loader, records, device):
    """Evaluate on the common held-out validation set."""

    model.eval()
    total = 0.0

    for record in records:
        batch = loader.make_batch(record, device)
        loss = compute_loss(model, batch)

        if not torch.isfinite(loss):
            raise RuntimeError("Nonfinite validation loss")

        total += loss.item()

    model.train()
    return total / len(records)


def train():
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--embedding", choices=["esm", "late"], required=True
    )
    parser.add_argument(
        "--size", type=int,
        choices=[10000, 100000, 500000],
        required=True
    )
    parser.add_argument("--epochs", type=int, default=1)
    parser.add_argument("--accumulation", type=int, default=8)

    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()

    if not torch.cuda.is_available():
        raise RuntimeError("GPU required")

    torch.manual_seed(SEED)
    torch.cuda.manual_seed_all(SEED)
    rng = np.random.default_rng(SEED)

    device = torch.device("cuda")

    # Only use manifests that have passed preprocessing and QC.
    manifest_path = (
        Path("scaling_manifests")
        / f"qc_cells_{args.size}.json"
    )

    with manifest_path.open() as f:
        manifest = json.load(f)

    training = manifest["training"]
    validation = sorted(
        manifest["validation"],
        key=lambda record: (
            record[0],
            int(record[1]) // 1000,
            int(record[1])
        )
    )

    assert len(training) == args.size
    assert len(validation) == 10000

    vocab, matrix = load_embeddings(args.embedding)
    loader = CellLoader(vocab)
    model = build_model(vocab, matrix, device)

    optimizer = torch.optim.AdamW(
        [p for p in model.parameters() if p.requires_grad],
        lr=1.5e-5,
        betas=(0.9, 0.95),
        weight_decay=0.1,
    )

    name = f"{args.embedding}_{args.size}"
    outdir = Path("scaling_checkpoints") / name
    outdir.mkdir(parents=True, exist_ok=True)

    print("Experiment:", name, flush=True)
    print("Training cells:", len(training), flush=True)
    print("Validation cells:", len(validation), flush=True)

    print(
        "Trainable parameters:",
        sum(p.numel() for p in model.parameters()
            if p.requires_grad),
        flush=True
    )

    global_step = 0
    start_epoch = 0
    checkpoint = None

    if args.resume:
        checkpoint = torch.load(
            outdir / "latest.pt",
            map_location="cpu",
            weights_only=False
        )

        model.load_state_dict(checkpoint["model"])
        optimizer.load_state_dict(checkpoint["optimizer"])

        start_epoch = checkpoint["epoch"]
        global_step = checkpoint["global_step"]

        assert checkpoint["embedding"] == args.embedding
        assert checkpoint["training_size"] == args.size
        assert checkpoint["accumulation"] == args.accumulation

        print(
            "Resuming from cell:",
            checkpoint["cells_seen"],
            flush=True
        )

    try:
        for epoch in range(start_epoch, args.epochs):
            model.train()
            # Group QC-approved training cells by their source chunk.
            chunks = {}

            for index, (path, row_index) in enumerate(training):
                key = (path, int(row_index) // 1000)
                chunks.setdefault(key, []).append(index)

            chunk_groups = list(chunks.values())

            # Randomly select chunks with replacement.
            # Sample up to 16 cells from each selected chunk.
            indices = []

            while len(indices) < len(training):
                group = chunk_groups[rng.integers(len(chunk_groups))]

                count = min(
                    16,
                    len(group),
                    len(training) - len(indices)
                )

                selected = rng.choice(
                    group,
                    size=count,
                    replace=False
                )

                indices.extend(selected.tolist())

            assert len(indices) == len(training)

            print("Available chunks:", len(chunk_groups), flush=True)
            print("Sampled cells:", len(indices), flush=True)
            print("Unique sampled cells:", len(set(indices)), flush=True)

            optimizer.zero_grad(set_to_none=True)

            running_loss = 0.0
            start_cell = 0

            if checkpoint is not None:
                indices = checkpoint["indices"]
                start_cell = checkpoint["cells_seen"]
                running_loss = checkpoint["running_loss"]

                rng.bit_generator.state = checkpoint["rng_state"]
                torch.set_rng_state(checkpoint["torch_rng_state"])
                torch.cuda.set_rng_state_all(
                    checkpoint["cuda_rng_state"]
                )

                checkpoint = None

            for i, index in enumerate(
                indices[start_cell:], start=start_cell
            ):
                batch = loader.make_batch(
                    training[int(index)], device
                )

                loss = compute_loss(model, batch)

                if not torch.isfinite(loss):
                    raise RuntimeError(
                        f"Nonfinite loss at cell {i}"
                    )

                group_start = (
                    i // args.accumulation
                ) * args.accumulation

                group_size = min(
                    args.accumulation,
                    len(training) - group_start
                )

                (loss / group_size).backward()
                running_loss += loss.item()

                if (
                    (i + 1) % args.accumulation == 0
                    or i + 1 == len(training)
                ):
                    torch.nn.utils.clip_grad_norm_(
                        model.parameters(), 1.0
                    )

                    optimizer.step()
                    optimizer.zero_grad(set_to_none=True)
                    global_step += 1

                if (i + 1) % 100 == 0:
                    print(
                        f"Epoch {epoch+1}, "
                        f"cells {i+1}/{len(training)}, "
                        f"mean loss {running_loss/(i+1):.4f}",
                        flush=True
                    )

                if (
                    (i + 1) % 10000 == 0
                    and (i + 1) % args.accumulation == 0
                ):
                    torch.save({
                        "model": model.state_dict(),
                        "optimizer": optimizer.state_dict(),
                        "epoch": epoch,
                        "cells_seen": i + 1,
                        "global_step": global_step,
                        "indices": indices,
                        "running_loss": running_loss,
                        "rng_state": rng.bit_generator.state,
                        "torch_rng_state": torch.get_rng_state(),
                        "cuda_rng_state": torch.cuda.get_rng_state_all(),
                        "embedding": args.embedding,
                        "training_size": args.size,
                        "accumulation": args.accumulation,
                    }, outdir / "latest.tmp")

                    (outdir / "latest.tmp").replace(
                        outdir / "latest.pt"
                    )

            train_loss = running_loss / len(training)

            val_loss = validate(
                model, loader, validation, device
            )

            metrics = {
                "epoch": epoch + 1,
                "embedding": args.embedding,
                "training_size": args.size,
                "train_loss": train_loss,
                "validation_loss": val_loss,
                "global_step": global_step,
            }

            print(metrics, flush=True)

            with (outdir / "metrics.jsonl").open("a") as f:
                f.write(json.dumps(metrics) + "\n")

            torch.save({
                "model": model.state_dict(),
                "optimizer": optimizer.state_dict(),
                "metrics": metrics,
                "vocab": vocab,
            }, outdir / f"epoch_{epoch+1}.pt")

    finally:
        loader.close()

    print("SCALING TRAINING FINISHED", flush=True)


if __name__ == "__main__":
    train()
