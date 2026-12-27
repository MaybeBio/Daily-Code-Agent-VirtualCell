"""Tests for run_llm_annotations and llm_client's cache, with the batch API replaced.

The Anthropic call is the only thing faked: it bills per token and its answers
vary, so the tests swap llm_client's submit function for one that writes a canned
answer to the cache, the way the real one does.
"""

import json

import numpy as np
import pandas as pd
import pytest

from interpret_sae.judge_feature_annotation import llm_client
from interpret_sae.judge_feature_annotation.run_llm_annotations import (
    REFUSED,
    TRUNCATED,
    UNPARSEABLE,
    run_llm_annotations,
)


def _write_inputs(tmp_path):
    """Two features' gene sets."""
    pd.DataFrame({"feature": [0, 2], "genes": ["SYM1, SYM2, SYM3", "SYM20, SYM21, SYM22"]}).to_csv(
        tmp_path / "gene_sets.csv", index=False
    )


def _fake_submit(response: str, stop_reason: str, sent_prompts: list):
    """A stand-in for llm_client's submit function that answers every prompt alike."""

    def submit(prompts, cache_dir):
        for key, prompt in prompts.items():
            sent_prompts.append(prompt)
            llm_client._save_response(cache_dir, key, "fake-model", prompt, response, stop_reason)

    return submit


def _run(tmp_path, **kwargs):
    run_llm_annotations(
        gene_sets_path=tmp_path / "gene_sets.csv",
        cache_dir=tmp_path / "cache",
        output_path=tmp_path / "annotations.csv",
        **kwargs,
    )
    return pd.read_csv(tmp_path / "annotations.csv")


def test_each_gene_set_is_sent_and_annotated(tmp_path, monkeypatch):
    _write_inputs(tmp_path)
    sent_prompts = []
    monkeypatch.setattr(
        llm_client,
        "_submit_anthropic",
        _fake_submit("ANNOTATION: Heme biosynthesis.\nCONFIDENCE: 0.85", "end_turn", sent_prompts),
    )

    annotations = _run(tmp_path)

    # One prompt per feature, holding its genes as given.
    assert len(sent_prompts) == 2
    assert "Genes: SYM1, SYM2, SYM3\n" in sent_prompts[0]
    assert "Genes: SYM20, SYM21, SYM22\n" in sent_prompts[1]
    expected = pd.DataFrame(
        {
            "feature": [0, 2],
            "method": ["llm_context_free"] * 2,
            "annotation": ["Heme biosynthesis."] * 2,
            "ora_adj_pval": [np.nan, np.nan],
            "llm_confidence": [0.85, 0.85],
        }
    )
    pd.testing.assert_frame_equal(annotations, expected)


def test_prompt_asks_for_the_word_limit(tmp_path, monkeypatch):
    _write_inputs(tmp_path)
    sent_prompts = []
    monkeypatch.setattr(
        llm_client,
        "_submit_anthropic",
        _fake_submit("ANNOTATION: Heme biosynthesis.\nCONFIDENCE: 0.85", "end_turn", sent_prompts),
    )

    _run(tmp_path)
    _run(tmp_path, max_words=5)

    # The default limit is the one the main pipeline's cached prompts were made with.
    # Each limit is a different prompt, so it gets its own cache entry and is sent.
    assert len(sent_prompts) == 4
    assert all("Limit to 40 words." in prompt for prompt in sent_prompts[:2])
    assert all("Limit to 5 words." in prompt for prompt in sent_prompts[2:])


def test_cached_responses_are_not_sent_again(tmp_path, monkeypatch):
    _write_inputs(tmp_path)
    sent_prompts = []
    monkeypatch.setattr(
        llm_client,
        "_submit_anthropic",
        _fake_submit("ANNOTATION: Heme biosynthesis.\nCONFIDENCE: 0.85", "end_turn", sent_prompts),
    )

    first = _run(tmp_path)
    second = _run(tmp_path)

    assert len(sent_prompts) == 2
    pd.testing.assert_frame_equal(first, second)


@pytest.mark.parametrize(
    ("response", "stop_reason", "expected_annotation"),
    [
        ("", "refusal", REFUSED),
        ("ANNOTATION: Heme", "max_tokens", TRUNCATED),
        ("The genes are involved in heme biosynthesis.", "end_turn", UNPARSEABLE),
    ],
)
def test_answers_without_an_annotation_are_marked(tmp_path, monkeypatch, response, stop_reason, expected_annotation):
    _write_inputs(tmp_path)
    monkeypatch.setattr(llm_client, "_submit_anthropic", _fake_submit(response, stop_reason, []))

    annotations = _run(tmp_path)

    assert annotations.loc[annotations["feature"] == 0, "annotation"].item() == expected_annotation


def test_unexpected_stop_reason_raises(tmp_path, monkeypatch):
    _write_inputs(tmp_path)
    monkeypatch.setattr(llm_client, "_submit_anthropic", _fake_submit("", "tool_use", []))

    with pytest.raises(ValueError, match="unexpected stop reason 'tool_use'"):
        _run(tmp_path)


def test_cache_entry_holds_the_prompt_and_response(tmp_path):
    llm_client._save_response(tmp_path, "abc", "fake-model", "the prompt", "the answer", "end_turn")

    assert json.loads((tmp_path / "abc.json").read_text()) == {
        "model": "fake-model",
        "prompt": "the prompt",
        "response": "the answer",
        "stop_reason": "end_turn",
    }
