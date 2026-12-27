"""Randomly sample a run's ORA-annotated features and write each one's top genes,
for run_llm_annotations.py.

--n_sampled features are drawn at random (seed SAMPLE_SEED) from those ORA
annotated with a GO term, and --n_sampled from those it annotated with a KEGG term.
A feature drawn for both is written once. Each feature's genes are its top --top_k
as ranked for ORA (run_pathway_analysis.top_gene_sets).

With --drawn_for, only the features drawn for that one method are written. The
draw itself is unchanged, so they are the same features as in the full sample.

Input:
  --ora_annotations  run_pathway_analysis.py's annotations.csv (ora_go and ora_kegg rows)
  --n_sampled        features to draw from each of GO and KEGG (default: 100)
  --drawn_for        (optional) ora_go or ora_kegg: keep only the features drawn
                     for that method
  --gene_stats       feature_gene_stats.parquet from build_gene_sets.py
  --background_csv   the model's background genes, as given to run_pathway_analysis.py
  --ensembl_map      (optional) ensembl_id,gene_symbol CSV
  --top_k            genes per feature (default: 50)
  --output           gene sets CSV to write

Output: one row per sampled feature, columns feature and genes (gene symbols,
highest-ranked first, joined by ", ").
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from interpret_sae.judge_feature_annotation.ora import NO_ENRICHMENT, NO_TERM_OVERLAP, NOT_ENOUGH_GENES
from interpret_sae.judge_feature_annotation.run_pathway_analysis import top_gene_sets

# Seed for drawing the features, and the ORA methods they're drawn from.
SAMPLE_SEED = 42
ORA_METHODS = ["ora_go", "ora_kegg"]


def draw_ora_features(ora_annotations_path: Path, n_sampled: int) -> dict[str, set[int]]:
    """Return, for each ORA method, n_sampled random features it annotated, drawn
    with SAMPLE_SEED.

    If a method annotated fewer than n_sampled features, all of them are taken, which
    is printed.
    """
    ora_annotations = pd.read_csv(ora_annotations_path)
    annotated = ora_annotations[~ora_annotations["annotation"].isin([NO_ENRICHMENT, NOT_ENOUGH_GENES, NO_TERM_OVERLAP])]
    rng = np.random.default_rng(SAMPLE_SEED)
    drawn_per_method = {}
    for method in ORA_METHODS:
        method_features = np.sort(annotated.loc[annotated["method"] == method, "feature"].unique())
        if len(method_features) < n_sampled:
            print(f"[gene sets] only {len(method_features)} features have an {method} term; taking all of them", flush=True)
            drawn = method_features
        else:
            drawn = rng.choice(method_features, size=n_sampled, replace=False)
        print(f"[gene sets] {len(drawn)} features drawn from the {len(method_features)} with an {method} term", flush=True)
        drawn_per_method[method] = {int(feature) for feature in drawn}
    return drawn_per_method


def sampled_ora_features(ora_annotations_path: Path, n_sampled: int, drawn_for: str | None = None) -> list[int]:
    """Return the features drawn by draw_ora_features for any method, each once.

    If drawn_for names one ORA method, return only the features drawn for it.
    """
    drawn_per_method = draw_ora_features(ora_annotations_path, n_sampled)
    if drawn_for is not None:
        return sorted(drawn_per_method[drawn_for])
    # A feature drawn for both GO and KEGG is kept once.
    drawn_for_both = set.intersection(*drawn_per_method.values())
    sampled = set.union(*drawn_per_method.values())
    print(
        f"[gene sets] {len(drawn_for_both)} features drawn for both GO and KEGG, kept once: "
        f"{len(sampled)} sampled features",
        flush=True,
    )
    return sorted(sampled)


def _build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Randomly sample ORA-annotated features and write their top genes.")
    p.add_argument("--ora_annotations", required=True, help="run_pathway_analysis.py's annotations.csv")
    p.add_argument(
        "--n_sampled", type=int, default=100,
        help="Features to draw from each of the GO- and KEGG-annotated ones (default: 100)",
    )
    p.add_argument(
        "--drawn_for", choices=ORA_METHODS, default=None,
        help="Keep only the features drawn for this ORA method (default: keep the features drawn for either)",
    )
    p.add_argument("--gene_stats", required=True, help="feature_gene_stats.parquet from build_gene_sets.py")
    p.add_argument("--background_csv", required=True, help="The model's background genes (gene_ensembl_id)")
    p.add_argument("--ensembl_map", default=None, help="Optional ensembl_id,gene_symbol mapping CSV")
    p.add_argument("--top_k", type=int, default=50, help="Genes per feature (default: 50)")
    p.add_argument("--output", required=True, help="Gene sets CSV to write")
    return p


def main() -> None:
    args = _build_arg_parser().parse_args()
    features = sampled_ora_features(Path(args.ora_annotations), args.n_sampled, drawn_for=args.drawn_for)
    gene_sets = top_gene_sets(
        features,
        gene_stats_path=Path(args.gene_stats),
        background_csv_path=Path(args.background_csv),
        ensembl_map_path=Path(args.ensembl_map) if args.ensembl_map else None,
        top_k=args.top_k,
    )
    output_path = Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    gene_sets.to_csv(output_path, index=False)
    print(f"[gene sets] {len(gene_sets)} gene sets written to {output_path}", flush=True)


if __name__ == "__main__":
    main()
