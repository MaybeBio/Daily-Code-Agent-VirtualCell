"""Score how close each feature's LLM annotation is to its ORA terms, with SapBERT,
calibrated as in Hu et al. 2025 (see sapbert.py).

The features are every feature in --llm_annotations (run_llm_annotations.py's
output, e.g. for a run's selective features or its random sample of ORA-annotated
features). Each is scored against every ORA term it has in --ora_annotations, GO
and/or KEGG, one row per (feature, ORA method), each against its own library:

  similarity   SapBERT cosine similarity between the LLM annotation and the ORA
               term name, with the GO ID stripped from GO terms
  percentile   that similarity's percentile against the LLM annotation's
               similarity to every other term name in the same library ORA used
               (GO_Biological_Process_2023 or KEGG_2021_Human)
  close_match  percentile >= sapbert.CLOSE_MATCH_PERCENTILE

As Hu et al.'s random baseline, each row is also scored against one term drawn at
random (seed RANDOM_TERM_SEED) from the rest of the same library.

LLM rows without an annotation (refused, truncated or unparseable) are left out,
and their number is printed. Features with no ORA term (no significant enrichment,
or not enough genes) have nothing to score, so they get no rows.

For the random sample of ORA-annotated features (build_sampled_ora_gene_sets.py),
also give --n_sampled, as given to that script: the draw is then reproduced from
--ora_annotations, every LLM-annotated feature must be in it, and a drawn_for column
records which ORA methods each feature was drawn for. A feature drawn for GO can
have a KEGG term too, so the notebooks use drawn_for to keep only each feature's
rows for the methods it was drawn for.

Input:
  --llm_annotations  run_llm_annotations.py's output
  --ora_annotations  run_pathway_analysis.py's annotations.csv for the same run
  --n_sampled        (optional) for the random sample only, as given to
                     build_sampled_ora_gene_sets.py
  --library_dir      the pre-fetched GO/KEGG libraries ORA used
  --device           cpu, mps or cuda
  --output           scores CSV to write

Output columns: feature, ora_method, drawn_for (only with --n_sampled: the ORA
methods the feature was drawn for, joined by ";"), llm_annotation, ora_term,
similarity, percentile, close_match, n_background, random_term, random_similarity,
random_percentile.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from interpret_sae.judge_feature_annotation import sapbert
from interpret_sae.judge_feature_annotation.build_sampled_ora_gene_sets import draw_ora_features
from interpret_sae.judge_feature_annotation.ora import (
    GENE_SETS,
    NO_ENRICHMENT,
    NO_TERM_OVERLAP,
    NOT_ENOUGH_GENES,
    load_local_library,
)
from interpret_sae.judge_feature_annotation.run_llm_annotations import REFUSED, TRUNCATED, UNPARSEABLE

RANDOM_TERM_SEED = 42


def score_llm_vs_ora(
    llm_annotations_path: Path,
    ora_annotations_path: Path,
    library_dir: Path,
    device: str,
    n_sampled: int | None = None,
) -> pd.DataFrame:
    # The LLM annotations, without the rows that have none.
    llm_annotations = pd.read_csv(llm_annotations_path)
    no_annotation = llm_annotations["annotation"].isin([REFUSED, TRUNCATED, UNPARSEABLE])
    if no_annotation.any():
        print(f"[sapbert] {no_annotation.sum()} LLM rows have no annotation, left out", flush=True)
    llm_annotations = llm_annotations[~no_annotation]
    llm_text = dict(zip(llm_annotations["feature"], llm_annotations["annotation"]))

    # Every annotated feature must have ORA rows (a term or a no-term status), or the
    # two files are from different runs.
    ora_annotations = pd.read_csv(ora_annotations_path)
    features_without_ora = sorted(set(llm_text) - set(ora_annotations["feature"]))
    if features_without_ora:
        raise ValueError(
            f"{len(features_without_ora)} LLM-annotated features are not in {ora_annotations_path}, "
            f"e.g. {features_without_ora[:5]}"
        )

    # For the random sample only: which ORA methods each feature was drawn for.
    drawn_for = None
    if n_sampled is not None:
        drawn_for = {}
        for method, features in draw_ora_features(ora_annotations_path, n_sampled).items():
            for feature in features:
                drawn_for.setdefault(feature, []).append(method)
        # Every annotated feature must come from the draw, or the inputs don't match.
        undrawn_features = sorted(set(llm_text) - set(drawn_for))
        if undrawn_features:
            raise ValueError(
                f"{len(undrawn_features)} LLM-annotated features were not drawn from {ora_annotations_path}, "
                f"e.g. {undrawn_features[:5]}"
            )

    # The ORA terms of the annotated features, one row per (feature, method).
    ora_terms = ora_annotations[
        ora_annotations["feature"].isin(llm_text)
        & ~ora_annotations["annotation"].isin([NO_ENRICHMENT, NOT_ENOUGH_GENES, NO_TERM_OVERLAP])
    ].sort_values(["feature", "method"])
    print(f"[sapbert] {len(ora_terms)} (feature, ORA term) pairs to score", flush=True)

    tokenizer, model = sapbert.load_model(device)
    llm_features = sorted(llm_text)
    llm_embeddings = dict(zip(llm_features, sapbert.embed([llm_text[f] for f in llm_features], tokenizer, model)))

    rng = np.random.default_rng(RANDOM_TERM_SEED)
    rows = []
    for method, method_terms in ora_terms.groupby("method", sort=True):
        # Every term name in the library ORA used, GO IDs stripped, embedded once.
        library_terms = list(load_local_library(GENE_SETS[method], library_dir))
        term_index = {term: index for index, term in enumerate(library_terms)}
        term_names = [sapbert.strip_go_id(term) for term in library_terms]
        library_embeddings = sapbert.embed(term_names, tokenizer, model)
        print(f"[sapbert] {method}: {len(method_terms)} pairs, {len(library_terms)} library terms", flush=True)

        for feature, ora_term in zip(method_terms["feature"], method_terms["annotation"]):
            # ORA took its terms from this library, so the term has to be in it.
            true_index = term_index[ora_term]
            similarities = sapbert.cosine_similarities(llm_embeddings[feature], library_embeddings)
            # The background is every other term in the library.
            similarity = similarities[true_index]
            percentile = sapbert.similarity_percentile(similarity, np.delete(similarities, true_index))

            # Random baseline: a term drawn from the rest of the library, scored the same way.
            random_index = rng.choice(np.delete(np.arange(len(library_terms)), true_index))
            random_similarity = similarities[random_index]
            random_percentile = sapbert.similarity_percentile(random_similarity, np.delete(similarities, random_index))

            row = {"feature": feature, "ora_method": method}
            if drawn_for is not None:
                row["drawn_for"] = ";".join(drawn_for[feature])
            rows.append(
                {
                    **row,
                    "llm_annotation": llm_text[feature],
                    "ora_term": term_names[true_index],
                    "similarity": float(similarity),
                    "percentile": percentile,
                    "close_match": percentile >= sapbert.CLOSE_MATCH_PERCENTILE,
                    "n_background": len(library_terms) - 1,
                    "random_term": term_names[random_index],
                    "random_similarity": float(random_similarity),
                    "random_percentile": random_percentile,
                }
            )
    return pd.DataFrame(rows).sort_values(["feature", "ora_method"], ignore_index=True)


def _build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="SapBERT similarity of features' LLM annotations to their ORA terms.")
    p.add_argument("--llm_annotations", required=True, help="run_llm_annotations.py output")
    p.add_argument("--ora_annotations", required=True, help="run_pathway_analysis.py's annotations.csv for the same run")
    p.add_argument(
        "--n_sampled", type=int, default=None,
        help="For the random sample only: as given to build_sampled_ora_gene_sets.py",
    )
    p.add_argument("--library_dir", required=True, help="Pre-fetched GO/KEGG libraries")
    p.add_argument("--device", required=True, choices=["cpu", "mps", "cuda"])
    p.add_argument("--output", required=True, help="Scores CSV to write")
    return p


def main() -> None:
    args = _build_arg_parser().parse_args()
    scores = score_llm_vs_ora(
        llm_annotations_path=Path(args.llm_annotations),
        ora_annotations_path=Path(args.ora_annotations),
        library_dir=Path(args.library_dir),
        device=args.device,
        n_sampled=args.n_sampled,
    )
    output_path = Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    scores.to_csv(output_path, index=False)
    print(f"[sapbert] {len(scores)} scores written to {output_path}", flush=True)


if __name__ == "__main__":
    main()
