import numpy as np
import pytest
import torch

from spatialformer.checkpoint import attention_variant, build_model, extend_state_dict
from spatialformer.model.submodules.modules import AltAttention
from spatialformer.tools.get_embeddings import (GeneExpressionDataset, GeneExpressionPairDataset, GeneTokenizer,
                                                collate_fn, rearrange_sentences, valid_mean_embedding)
from tests.conftest import GENE_MEDIAN_PATH, TOKEN_PATH


def _tokenizer(mode):
    return GeneTokenizer(TOKEN_PATH, mode=mode, tissue="Lung", condition="Disease", assay="Xenium",
                         gene_median_path=GENE_MEDIAN_PATH)


def test_forward_single(tiny_model, small_adata):
    ds = GeneExpressionDataset(small_adata, _tokenizer("single"))
    batch = collate_fn([ds[i] for i in range(4)])
    tiny_model.input_type = "single"
    with torch.no_grad():
        hidden, blocks = tiny_model.get_embeddings(batch, layers=[-1], co_prediction=True)
    assert hidden[0].shape == (4, batch["indices"].shape[1], 32)
    assert len(blocks) == 4
    L1 = batch["sequence_length"][2, 0].item()
    assert blocks[2][0].shape == (L1, L1)
    assert blocks[2][1] == []
    mean = valid_mean_embedding(batch["attention_mask"].numpy(), hidden[0].numpy())
    assert mean.shape == (4, 32) and np.isfinite(mean).all()


def test_forward_pair_and_reverse(tiny_model, small_adata, vocab):
    names = list(small_adata.obs_names)
    ds = GeneExpressionPairDataset(small_adata, names[:3], names[3:6], None, _tokenizer("pair"))
    batch = collate_fn([ds[i] for i in range(3)])
    tiny_model.input_type = "pair"
    with torch.no_grad():
        hidden, probs = tiny_model.get_embeddings(batch, layers=[-1], pair_prediction=True)
    assert probs.shape == (3, 2)
    assert torch.allclose(probs.sum(1), torch.ones(3), atol=1e-5)

    swapped = rearrange_sentences(batch, sep_token=vocab["<SEP>"])
    assert swapped["indices"].shape == batch["indices"].shape
    assert (swapped["attention_mask"] == batch["attention_mask"]).all()
    # swapping twice restores the original pair
    back = rearrange_sentences(swapped, sep_token=vocab["<SEP>"])
    assert (back["indices"] == batch["indices"]).all()
    assert (back["sequence_length"] == batch["sequence_length"]).all()


def test_padding_invariance(tiny_model, small_adata):
    """A cell's embedding must not depend on how much padding its batch has."""
    ds = GeneExpressionDataset(small_adata, _tokenizer("single"))
    lengths = [len(ds[i][0]) for i in range(len(ds))]
    short = min((i for i in range(len(ds)) if lengths[i] > 0), key=lambda i: lengths[i])
    longest = max(range(len(ds)), key=lambda i: lengths[i])
    alone = collate_fn([ds[short]])
    with_long = collate_fn([ds[short], ds[longest]])
    tiny_model.input_type = "single"
    with torch.no_grad():
        a = tiny_model.get_embeddings(alone, layers=[-1])[0][0, 0]
        b = tiny_model.get_embeddings(with_long, layers=[-1])[0][0, 0]
    assert with_long["indices"].shape[1] > alone["indices"].shape[1]
    assert torch.allclose(a, b, atol=1e-4)


def test_attention_variants_are_distinct_parameterisations():
    torch.manual_seed(0)
    std = AltAttention(dim=32, num_heads=4, attention_variant="standard")
    flash = AltAttention(dim=32, num_heads=4, attention_variant="flash")
    flash.load_state_dict(std.state_dict())
    x = torch.randn(2, 7, 32)
    assert std.scale == 32 ** -0.5 and flash.scale == 8 ** -0.5
    assert not torch.allclose(std(x), flash(x))
    with pytest.raises(ValueError):
        AltAttention(dim=32, num_heads=4, attention_variant="other")


def test_attention_variant_detection():
    assert attention_variant({"hyper_parameters": {"use_flash_attn": True}}) == "flash"
    assert attention_variant({"hyper_parameters": {"outer_config": {"use_flash_attn": True}}}) == "flash"
    assert attention_variant({"hyper_parameters": {}}) == "standard"


def test_extend_state_dict(tiny_config):
    small = dict(tiny_config, n_tokens=1946)
    small_model = build_model(small)
    big_model = build_model(tiny_config)
    old_sd = small_model.state_dict()
    new_sd = extend_state_dict(big_model.state_dict(), old_sd)
    assert new_sd["embeddings.weight"].shape[0] == 6065
    assert torch.equal(new_sd["embeddings.weight"][:1950], old_sd["embeddings.weight"])
    assert torch.equal(new_sd["classifier_head.bias"][:1950], old_sd["classifier_head.bias"])
    big_model.load_state_dict(new_sd)
