"""Write the top genes of a run's selective features, for run_llm_annotations.py.

A feature is selective if its AUROC is at least --auroc_threshold for at least one
group. Each feature's genes are its top --top_k as ranked for ORA
(run_pathway_analysis.top_gene_sets).

Input:
  --auroc_scores     all_auroc_scores.parquet (group, feature_idx, auroc_score)
  --auroc_threshold  AUROC a feature needs for some group (default: 0.7)
  --gene_stats       feature_gene_stats.parquet from build_gene_sets.py
  --background_csv   the model's background genes, as given to run_pathway_analysis.py
  --ensembl_map      (optional) ensembl_id,gene_symbol CSV
  --top_k            genes per feature (default: 50)
  --output           gene sets CSV to write

Output: one row per selective feature, columns feature and genes (gene symbols,
highest-ranked first, joined by ", ").
"""

import argparse
from pathlib import Path

import pandas as pd

from interpret_sae.judge_feature_annotation.run_pathway_analysis import top_gene_sets


def selective_features(auroc_scores_path: Path, auroc_threshold: float) -> list[int]:
    """Return the features whose AUROC is at least auroc_threshold for some group."""
    auroc_scores = pd.read_parquet(auroc_scores_path, columns=["feature_idx", "auroc_score"])
    passing = auroc_scores.loc[auroc_scores["auroc_score"] >= auroc_threshold, "feature_idx"]
    features = sorted(int(feature) for feature in passing.unique())
    print(f"[gene sets] {len(features)} features with AUROC >= {auroc_threshold} for some group", flush=True)
    return features


def _build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Write the top genes of a run's selective features.")
    p.add_argument("--auroc_scores", required=True, help="all_auroc_scores.parquet")
    p.add_argument(
        "--auroc_threshold", type=float, default=0.7,
        help="AUROC a feature needs for some group (default: 0.7)",
    )
    p.add_argument("--gene_stats", required=True, help="feature_gene_stats.parquet from build_gene_sets.py")
    p.add_argument("--background_csv", required=True, help="The model's background genes (gene_ensembl_id)")
    p.add_argument("--ensembl_map", default=None, help="Optional ensembl_id,gene_symbol mapping CSV")
    p.add_argument("--top_k", type=int, default=50, help="Genes per feature (default: 50)")
    p.add_argument("--output", required=True, help="Gene sets CSV to write")
    return p


def main() -> None:
    args = _build_arg_parser().parse_args()
    features = selective_features(Path(args.auroc_scores), args.auroc_threshold)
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
