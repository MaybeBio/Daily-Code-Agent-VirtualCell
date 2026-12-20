import numpy as np
import pytest
import torch

from spatialformer.tools.get_embeddings import (N_PREFIX_TOKENS, GeneExpressionDataset,
                                                GeneExpressionPairDataset, GeneTokenizer, collate_fn)
from tests.conftest import GENE_MEDIAN_PATH, TOKEN_PATH


def make_tokenizer(mode="single", **kw):
    return GeneTokenizer(TOKEN_PATH, mode=mode, tissue="Lung", condition="Disease", assay="Xenium",
                         gene_median_path=GENE_MEDIAN_PATH, **kw)


def test_prefix_tokens(vocab):
    tok = make_tokenizer()
    tok.set_genes(np.array(["A2M"]))
    tokens, prefix, end = tok.encode(np.array([1.0]))
    assert prefix == [vocab["<CLS>"], vocab["Disease"], vocab["Lung"], vocab["Human"], vocab["Xenium"]]
    assert end == [vocab["<SEP>"]]
    assert tokens == [vocab["A2M"]]
    assert len(prefix) == N_PREFIX_TOKENS


def test_ranking_and_unknown_genes(vocab, gene_names):
    tok = make_tokenizer()
    tok.set_genes(gene_names)
    expr = np.zeros(len(gene_names))
    expr[0], expr[1], expr[2] = 1.0, 3.0, 2.0
    expr[-1] = 10.0  # unknown gene: must be dropped
    tokens = tok.single_cell(expr)
    assert tokens == [vocab[gene_names[1]], vocab[gene_names[2]], vocab[gene_names[0]]]


def test_unknown_metadata_raises():
    with pytest.raises(ValueError, match="Tissue"):
        GeneTokenizer(TOKEN_PATH, tissue="Mars", condition="Disease", assay="Xenium")
    with pytest.raises(ValueError, match="Assay"):
        GeneTokenizer(TOKEN_PATH, tissue="Lung", condition="Disease", assay="Visium")


def test_metadata_token_lists():
    tok = make_tokenizer()
    assert "Lung" in tok.metadata_tokens("tissue")
    assert tok.metadata_tokens("condition") == ["Healthy", "Disease"]
    assert "Xenium" in tok.metadata_tokens("assay")


def test_single_dataset_and_collate(small_adata, vocab):
    ds = GeneExpressionDataset(small_adata, make_tokenizer(), max_len=10)
    batch = collate_fn([ds[i] for i in range(4)])
    assert batch["indices"].shape[0] == 4
    assert batch["indices"].shape[1] <= N_PREFIX_TOKENS + 10 + 1
    assert batch["attention_mask"].dtype == torch.bool
    # the empty cell has only prefix + SEP
    assert batch["sequence_length"][0, 0] == N_PREFIX_TOKENS + 1
    assert batch["sequence_length"][0, 1] == 0
    assert (batch["indices"][:, 0] == vocab["<CLS>"]).all()
    # padding is masked out
    assert (batch["indices"][~batch["attention_mask"]] == 0).all()


def test_pair_dataset_and_collate(small_adata, vocab):
    names = list(small_adata.obs_names)
    ds = GeneExpressionPairDataset(small_adata, names[:3], names[3:6], [1, 0, 1], make_tokenizer("pair"))
    batch = collate_fn([ds[i] for i in range(3)])
    sep = vocab["<SEP>"]
    for row, (l1, l2) in zip(batch["indices"], batch["sequence_length"].tolist()):
        assert row[l1 - 1] == sep and row[l1 + l2 - 1] == sep
    assert batch["pair_label"].tolist() == [1, 0, 1]
    assert (batch["token_type_ids"][batch["attention_mask"]] > 0).all()
    assert set(batch["token_type_ids"].unique().tolist()) <= {0, 1, 2}


def test_pair_dataset_unknown_cell(small_adata):
    with pytest.raises(ValueError, match="not in adata.obs_names"):
        GeneExpressionPairDataset(small_adata, ["cell_0"], ["ghost"], None, make_tokenizer("pair"))
