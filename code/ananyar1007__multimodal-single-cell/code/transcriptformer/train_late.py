"""
TF-Sapiens 10K-cell pilot.
Baseline: frozen human ESM-2 gene embeddings.
"""

import os
import numpy as np
import torch
import torch._dynamo
torch._dynamo.config.suppress_errors = True
import anndata as ad

from transcriptformer.data.dataclasses import BatchData
from transcriptformer.tokenizer.vocab import construct_gene_embeddings

ROOT = "/orcd/scratch/orcd/008/anishar"

DATA_PATH = ROOT + "/tf_sapiens_10k_raw.h5ad"
EMB_PATH = os.environ.get("GENE_EMB_PATH", ROOT + "/tf_sapiens_embeddings/all_embeddings/homo_sapiens_gene.h5")

SEED = 42
SEQ_LEN = 2048
BATCH_SIZE = 1

torch.manual_seed(SEED)
np.random.seed(SEED)

print("Loading human ESM-2 embeddings...", flush=True)


from pathlib import Path as _Path
_late_root = _Path("/home/ananyar7/orcd/pool/optimuskg/shared_single_cell_embeddings/late_fusion")
_late_emb = np.load(_late_root / "gene_embeddings.npy")
_late_genes = (_late_root / "gene_ids.txt").read_text().splitlines()
assert len(_late_genes) == len(_late_emb)
gene_vocab = {g: i + 4 for i, g in enumerate(_late_genes)}
gene_vocab.update({"[PAD]": 0, "[START]": 1, "[END]": 2, "[CELL]": 3})
emb_matrix = np.vstack([
    np.zeros((4, _late_emb.shape[1]), dtype=np.float32),
    _late_emb.astype(np.float32),
])

print("Vocabulary size:", len(gene_vocab), flush=True)
print("Embedding shape:", emb_matrix.shape, flush=True)

print("Loading 10K-cell dataset...", flush=True)

adata = ad.read_h5ad(DATA_PATH, backed="r")

shared_gene_mask = np.array(
    [gene in gene_vocab for gene in adata.var_names],
    dtype=bool,
)
gene_ids = np.array(
    [gene_vocab[gene] for gene in adata.var_names[shared_gene_mask]],
    dtype=np.int64,
)
print("Shared genes:", shared_gene_mask.sum(), flush=True)

PAD_ID = gene_vocab["[PAD]"]


def make_batch(cell_indices):
    token_rows = []
    count_rows = []

    for cell_idx in cell_indices:
        row = adata.X[int(cell_idx), shared_gene_mask]

        if hasattr(row, "toarray"):
            counts = row.toarray().ravel()
        else:
            counts = np.asarray(row).ravel()

        expressed = np.flatnonzero(counts > 0)

        # Original TF-Sapiens ordering: highest counts first.
        order = expressed[np.argsort(-counts[expressed], kind="stable")]
        order = order[:SEQ_LEN]

        tokens = gene_ids[order]
        values = counts[order]

        padding = SEQ_LEN - len(order)

        tokens = np.pad(
            tokens,
            (0, padding),
            constant_values=PAD_ID,
        )

        values = np.pad(
            values,
            (0, padding),
            constant_values=0,
        )

        token_rows.append(tokens)
        count_rows.append(values)

    return BatchData(
        gene_token_indices=torch.tensor(
            np.stack(token_rows), dtype=torch.long
        ),
        gene_counts=torch.tensor(
            np.stack(count_rows), dtype=torch.float32
        ),
        aux_token_indices=None,
    )



from transcriptformer.model.model import Transcriptformer
from transcriptformer.data.dataclasses import ModelConfig, DataConfig, LossConfig
from pathlib import Path
import argparse

def train():
    parser = argparse.ArgumentParser()
    parser.add_argument("--name", required=True)
    parser.add_argument("--epochs", type=int, default=1)
    parser.add_argument("--accumulation", type=int, default=8)
    args = parser.parse_args()

    if not torch.cuda.is_available():
        raise RuntimeError("GPU required; submit through SLURM")

    device = torch.device("cuda")
    torch.manual_seed(SEED)
    torch.cuda.manual_seed_all(SEED)

    model_config = ModelConfig(
        num_layers=6,
        embed_dim=2048,
        model_dim=2048,
        num_heads=16,
        gene_head_hidden_dim=2048,
        seq_len=2048,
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

    model = Transcriptformer(
        data_config=data_config,
        model_config=model_config,
        loss_config=loss_config,
        gene_vocab_dict=gene_vocab,
        aux_vocab_dict=None,
        emb_matrix=torch.tensor(emb_matrix, dtype=torch.float32),
    ).to(device)

    total = sum(p.numel() for p in model.parameters())
    trainable = sum(p.numel() for p in model.parameters() if p.requires_grad)
    print(f"Total parameters: {total:,}", flush=True)
    print(f"Trainable parameters: {trainable:,}", flush=True)

    optimizer = torch.optim.AdamW(
        [p for p in model.parameters() if p.requires_grad],
        lr=1.5e-5,
        betas=(0.9, 0.95),
        weight_decay=0.1,
    )


    model = model.to(device)
    model.train()

    optimizer = torch.optim.AdamW(
        [p for p in model.parameters() if p.requires_grad],
        lr=1.5e-5,
        betas=(0.9, 0.95),
        weight_decay=0.1,
    )

    rng = np.random.default_rng(SEED)
    indices = rng.permutation(len(adata))
    train_indices = indices[:9000]
    val_indices = indices[9000:]

    outdir = Path("checkpoints") / args.name
    outdir.mkdir(parents=True, exist_ok=True)

    print(
        f"Experiment={args.name}, train={len(train_indices)}, "
        f"validation={len(val_indices)}",
        flush=True,
    )

    global_step = 0

    for epoch in range(args.epochs):
        rng.shuffle(train_indices)
        optimizer.zero_grad(set_to_none=True)
        running_loss = 0.0

        for i, cell_idx in enumerate(train_indices):
            batch = make_batch([int(cell_idx)])
            batch = BatchData(
                gene_counts=batch.gene_counts.to(device),
                gene_token_indices=batch.gene_token_indices.to(device),
                aux_token_indices=None,
            )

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
            loss = count_loss + gene_loss

            if not torch.isfinite(loss):
                raise RuntimeError(f"Nonfinite loss at cell {i}")

            (loss / args.accumulation).backward()
            running_loss += loss.item()

            if (i + 1) % args.accumulation == 0 or i + 1 == len(train_indices):
                torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
                optimizer.step()
                optimizer.zero_grad(set_to_none=True)
                global_step += 1

            if (i + 1) % 100 == 0:
                print(
                    f"Epoch {epoch+1}, cells {i+1}/9000, "
                    f"mean loss {running_loss/(i+1):.4f}",
                    flush=True,
                )

            if (i + 1) % 1000 == 0:
                torch.save(
                    {
                        "model": model.state_dict(),
                        "optimizer": optimizer.state_dict(),
                        "epoch": epoch,
                        "cells_seen": i + 1,
                        "global_step": global_step,
                        "train_indices": train_indices,
                        "val_indices": val_indices,
                    },
                    outdir / "latest.pt",
                )

        torch.save(
            {
                "model": model.state_dict(),
                "epoch": epoch + 1,
                "global_step": global_step,
                "train_indices": train_indices,
                "val_indices": val_indices,
            },
            outdir / f"epoch_{epoch+1}.pt",
        )

    adata.file.close()
    print("FULL TRAINING FINISHED", flush=True)

if __name__ == "__main__":
    train()
