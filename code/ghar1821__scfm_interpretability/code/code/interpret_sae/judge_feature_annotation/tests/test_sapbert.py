"""Tests for sapbert: GO ID stripping, the percentile, and embeddings from the real model."""

import numpy as np
import pytest

from interpret_sae.judge_feature_annotation import sapbert


@pytest.fixture(scope="module")
def tokenizer_and_model():
    return sapbert.load_model("cpu")


def test_strip_go_id_removes_only_a_trailing_go_id():
    assert sapbert.strip_go_id("DNA Repair (GO:0006281)") == "DNA Repair"
    assert sapbert.strip_go_id("Oxidative phosphorylation") == "Oxidative phosphorylation"
    assert sapbert.strip_go_id("Response To Interleukin-1 (GO:0070555) extra") == "Response To Interleukin-1 (GO:0070555) extra"


def test_similarity_percentile_follows_hu_et_al():
    background = np.array([0.9, 0.5, 0.4, 0.3])
    # One background term scores higher: rank 2 of 5 terms, so 60th percentile.
    assert sapbert.similarity_percentile(0.6, background) == pytest.approx(60.0)
    # Nothing scores higher: rank 1 of 5.
    assert sapbert.similarity_percentile(0.95, background) == pytest.approx(80.0)
    # A tie doesn't count as higher.
    assert sapbert.similarity_percentile(0.5, background) == pytest.approx(60.0)


def test_embedding_does_not_depend_on_the_batch(tokenizer_and_model):
    # Padding added to match a longer text in the batch must not change an embedding.
    tokenizer, model = tokenizer_and_model
    texts = ["DNA repair", "Positive regulation of telomere maintenance via telomerase in proliferating cells"]
    together = sapbert.embed(texts, tokenizer, model)
    alone = sapbert.embed(texts[:1], tokenizer, model)
    np.testing.assert_allclose(together[0], alone[0], rtol=1e-4, atol=1e-5)


def test_a_text_is_closest_to_itself(tokenizer_and_model):
    tokenizer, model = tokenizer_and_model
    terms = ["DNA repair", "Oxidative phosphorylation", "Ribosome", "Heme biosynthetic process"]
    embeddings = sapbert.embed(terms, tokenizer, model)
    similarities = sapbert.cosine_similarities(embeddings[0], embeddings)
    assert similarities[0] == pytest.approx(1.0, abs=1e-5)
    assert np.argmax(similarities) == 0
