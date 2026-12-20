"""Assembles all five CellGemma prompt sections and computes SHA-256 provenance digest."""
from __future__ import annotations

import hashlib
from typing import Mapping, Sequence

from cork.contracts import AnyPerturbation, PromptBundle
from cork.data.cell_sentence import build_top_k_sentence, compute_mean_shift_baseline
from cork.data.kg_sentences import KgSentenceIndex
from cork.prompt.perturbations import render_perturbation
from cork.prompt.templates import MEAN_GLOBAL_PREAMBLE, wrap_gemma4_user_turn
from cork.prompt.validate import validate_wire_prompt


def build_prompt_bundle(
    *,
    decoder_key: str,
    cell_identifier: str,
    perturbation: AnyPerturbation,
    genes: Sequence[str],
    control_expr: Sequence[float],
    mean_deltas_upper: Mapping[str, float],
    kg_index: KgSentenceIndex,
    gene_vocab: set[str] | None = None,
    top_k: int = 1000,
) -> PromptBundle:
    baseline = compute_mean_shift_baseline(genes, control_expr, mean_deltas_upper)
    source_sentence = build_top_k_sentence(
        genes,
        control_expr,
        dataset_key=decoder_key,
        cell_identifier=cell_identifier,
        k=top_k,
        known_vocab=gene_vocab,
    )
    mean_global_sentence = build_top_k_sentence(
        genes,
        baseline,
        dataset_key=decoder_key,
        cell_identifier=f"{cell_identifier}_mean_global",
        k=top_k,
        known_vocab=gene_vocab,
    )
    pert_block = render_perturbation(perturbation, kg_index)
    raw_user_prompt = (
        f"{MEAN_GLOBAL_PREAMBLE}\n\n"
        f"{pert_block}\n\n"
        f"Source: {source_sentence.as_space_separated()}\n\n"
        f"Mean Global prediction: {mean_global_sentence.as_space_separated()}\n"
        "Target: "
    )
    wrapped = wrap_gemma4_user_turn(raw_user_prompt)
    native_toks, bpe_toks = validate_wire_prompt(
        raw_user_prompt,
        wrapped,
        gene_vocab=gene_vocab,
    )
    digest = hashlib.sha256(wrapped.encode("utf-8")).hexdigest()
    return PromptBundle(
        decoder_key=decoder_key,
        cell_identifier=cell_identifier,
        perturbation_kind=perturbation.kind,
        perturbation_block=pert_block,
        source_sentence=source_sentence,
        mean_global_sentence=mean_global_sentence,
        raw_user_prompt=raw_user_prompt,
        wrapped_wire_prompt=wrapped,
        sha256_digest=digest,
        estimated_gene_native_tokens=native_toks,
        estimated_bpe_tokens_without_extension=bpe_toks,
    )
