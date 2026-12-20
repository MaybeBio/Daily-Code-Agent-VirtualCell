"""Smoke tests of the training objective and the pre-training data pipeline (CPU)."""
import numpy as np
import pytest
import torch
from datasets import Dataset
from scipy.sparse import coo_matrix

from spatialformer.dataloader.dataloader_paired import (EdgeBasedHFPairDataset, SingleCellCollator,
                                                        SingleCellDataset, SpatialPairCollator)
from spatialformer.utils import complete_masking


def _cells(n=12, vocab_lo=27, vocab_hi=500, seed=0):
    rng = np.random.default_rng(seed)
    rows = []
    for i in range(n):
        n_genes = int(rng.integers(3, 9))
        tokens = rng.choice(np.arange(vocab_lo, vocab_hi), size=n_genes, replace=False)
        prefix = [26, 8, 3, 6]  # condition, tissue, species, assay
        adj = (rng.random((n_genes, n_genes)) > 0.6).astype(int)
        adj = np.triu(adj, 1); adj = adj + adj.T
        coo = coo_matrix(adj)
        rows.append({
            "Full_Tokens": prefix + tokens.tolist(),
            "Rows": coo.row.tolist(), "Cols": coo.col.tolist(), "Shape": list(adj.shape),
            "Sample_Names": "slide_A" if i < n // 2 else "slide_B", "Cell_Ids": f"c{i}",
            "centroid_x": float(rng.uniform(0, 50)), "centroid_y": float(rng.uniform(0, 50)),
        })
    return Dataset.from_list(rows)


@pytest.fixture(scope="module")
def cell_dataset():
    return _cells()


def test_single_collator_layout(cell_dataset):
    ds = SingleCellDataset(cell_dataset, filter_empty=True)
    batch = SingleCellCollator()([ds[i] for i in range(4)])
    assert batch["indices"][:, 0].eq(1).all()  # CLS first
    assert batch["attention_mask"].shape == batch["indices"].shape
    assert batch["adjmtx"].shape[1:] == (batch["indices"].shape[1],) * 2
    # adjacency starts after CLS + 4 metadata tokens
    dense = batch["adjmtx"].to_dense()
    assert dense[:, :5, :].sum() == 0 and dense[:, :, :5].sum() == 0
    assert (batch["sequence_length"][:, 1] == 0).all()


def test_pair_collator_layout(cell_dataset):
    pairs = Dataset.from_list([
        {"anchor_idx": 0, "slide_name": "slide_A", "positive_indices": [1, 2],
         "hard_negative_indices": [3], "easy_negative_indices": [4, 5]},
        {"anchor_idx": 6, "slide_name": "slide_B", "positive_indices": [7],
         "hard_negative_indices": [], "easy_negative_indices": [8]},
    ])
    edge_ds = EdgeBasedHFPairDataset(pairs, num_hard_negatives=1, num_easy_negatives=1, shuffle_edges=False)
    assert len(edge_ds) == 3  # one sample per (anchor, positive) edge
    collator = SpatialPairCollator(cell_dataset, no_sparse=True)
    batch = collator([edge_ds[0], edge_ds[2]])
    labels = batch["pair_label"].tolist()
    assert labels.count(1) == 2 and labels.count(0) >= 2
    sep = 1949
    for row, (l1, l2) in zip(batch["indices"], batch["sequence_length"].tolist()):
        assert row[l1 - 1] == sep and row[l1 + l2 - 1] == sep
    assert set(batch["token_type_ids"].unique().tolist()) <= {0, 1, 2}


def test_complete_masking_never_touches_special_tokens():
    torch.manual_seed(0)
    indices = torch.tensor([[1, 26, 8, 3, 6, 100, 200, 300, 400, 1949, 0, 0]] * 64)
    batch = complete_masking({"indices": indices.clone()}, p=0.5, n_tokens=6061,
                             cls_token=1, mask_token=2, sep_token=1949, pad_token=0)
    m = batch["masked_indices"]
    assert (m[:, 0] == 1).all() and (m[:, 9] == 1949).all() and (m[:, 10:] == 0).all()
    assert (batch["mask"][:, 5:9] == 2).any()  # some gene tokens were masked


def test_training_step_runs(tiny_model, tiny_config, cell_dataset):
    """One optimisation step in single mode on CPU produces a finite loss."""
    model = type(tiny_model)(**{k: v for k, v in tiny_model.hparams.items()})
    model.outer_config["input_type"] = "single"
    model.input_type = "single"
    model.train()
    ds = SingleCellDataset(cell_dataset, filter_empty=True)
    batch = SingleCellCollator()([ds[i] for i in range(4)])
    batch["adjmtx"] = batch["adjmtx"].to_dense()
    torch.manual_seed(0)
    model.trainer = None
    model.log = lambda *a, **k: None  # no Trainer attached
    loss = model.training_step(batch, 0)
    assert loss is not None and torch.isfinite(loss)
    loss.backward()
    grads = [p.grad for p in model.parameters() if p.grad is not None]
    assert grads and all(torch.isfinite(g).all() for g in grads)
