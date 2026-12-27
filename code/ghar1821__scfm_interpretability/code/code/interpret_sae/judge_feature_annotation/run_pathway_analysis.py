"""Run GO/KEGG ORA on every feature, with genes ranked by mean activation.

Each feature's gene scores come from feature_gene_stats.parquet (build_gene_sets.py):
mean_activation_active, the mean activation over the gene's tokens that activate
the feature, and n_active_tokens, how many of the gene's tokens that is.

ORA: a feature's genes active on fewer than MIN_ACTIVE_TOKENS tokens are dropped
first, as a mean over one or two tokens can top the ranking by chance. For each
--top_k, the top_k remaining genes by mean_activation_active then go through
gseapy's offline hypergeometric test against --background_csv. A feature with
fewer than top_k genes left isn't tested and gets NOT_ENOUGH_GENES instead.

Features are spread over --n_workers processes.

Input:
  --gene_stats      feature_gene_stats.parquet from build_gene_sets.py
  --background_csv  output of extract_background_genes.py (gene_ensembl_id): the
                    model's gene universe, used as ORA's background
  --library_dir     directory of pre-fetched GO/KEGG libraries
                    (prefetch_gene_set_libraries.py)
  --ensembl_map     (optional) ensembl_id,gene_symbol CSV
  --output_dir      where the per-method folders below are written
  --top_k           ORA gene-set sizes (default: 50 100 200)
  --pval_threshold  significance threshold on ORA's adjusted p-value (default: 0.05)
  --n_workers       worker processes (default: 8)

Output, in the annotations.csv columns
(feature, method, annotation, ora_adj_pval, llm_confidence):
  output_dir/ora_top<k>/annotations.csv  methods ora_go, ora_kegg
The folders are written in --top_k order, so if the last top_k's annotations.csv
exists the run finished.
"""

import argparse
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from interpret_sae.judge_feature_annotation.feature_prep import load_ensembl_to_symbol
from interpret_sae.judge_feature_annotation.ora import (
    GENE_SETS,
    NOT_ENOUGH_GENES,
    load_background_genes,
    load_local_library,
    run_ora,
)

ANNOTATION_COLUMNS = ["feature", "method", "annotation", "ora_adj_pval", "llm_confidence"]

# A gene has to be active on at least this many of its tokens to be ranked for a
# feature. Picked from the n_active_tokens distribution across feature-gene pairs
# (notebooks/evaluation_v2/n_active_tokens_distribution.ipynb).
MIN_ACTIVE_TOKENS = 10

# Settings every worker process needs, set once per process by _init_worker so
# the libraries aren't sent again with every feature.
_worker_settings: dict = {}


def _init_worker(settings: dict) -> None:
    _worker_settings.update(settings)


def annotate_feature(task: tuple[int, np.ndarray, np.ndarray, np.ndarray]) -> list[dict]:
    """Run ORA at every top_k for one feature; return its annotation rows.

    task is (feature, gene_positions, gene_scores, gene_active_tokens): the
    positions in the background list of the genes that activate the feature,
    their mean_activation_active and their n_active_tokens. Each row carries an
    extra "folder" key naming the output folder it belongs in.
    """
    feature, gene_positions, gene_scores, gene_active_tokens = task
    settings = _worker_settings
    ensembl_to_symbol = settings["ensembl_to_symbol"]
    libraries = settings["libraries"]
    rows = []

    # ORA on the top_k ranked genes, for each top_k.
    ranked_ensembl = rank_genes(
        gene_positions, gene_scores, gene_active_tokens, settings["background_ensembl"]
    )
    for top_k in settings["top_ks"]:
        if len(ranked_ensembl) < top_k:
            for method_name in GENE_SETS:
                rows.append(_annotation_row(f"ora_top{top_k}", feature, method_name, NOT_ENOUGH_GENES, None))
            continue
        top_symbols = [ensembl_to_symbol.get(e, e) for e in ranked_ensembl[:top_k]]
        for method_name, gene_set in GENE_SETS.items():
            term, adj_pval = run_ora(
                top_symbols,
                gene_set,
                pval_threshold=settings["pval_threshold"],
                background_genes=settings["background_symbols"],
                engine="local",
                local_library=libraries[gene_set],
            )
            rows.append(_annotation_row(f"ora_top{top_k}", feature, method_name, term, adj_pval))
    return rows


def rank_genes(
    gene_positions: np.ndarray,
    gene_scores: np.ndarray,
    gene_active_tokens: np.ndarray,
    background_ensembl: np.ndarray,
) -> np.ndarray:
    """Return a feature's genes active on at least MIN_ACTIVE_TOKENS tokens, as Ensembl
    ids, highest mean_activation_active first.

    The arguments are one task from split_by_feature, minus the feature.
    """
    # The mask keeps the genes' parquet order, so the stable sort breaks ties by it.
    enough_tokens = gene_active_tokens >= MIN_ACTIVE_TOKENS
    kept_positions = gene_positions[enough_tokens]
    kept_scores = gene_scores[enough_tokens]
    return background_ensembl[kept_positions[np.argsort(-kept_scores, kind="stable")]]


def _annotation_row(folder: str, feature: int, method: str, annotation: str, pval: float | None) -> dict:
    return {
        "folder": folder,
        "feature": feature,
        "method": method,
        "annotation": annotation,
        "ora_adj_pval": pval,
        "llm_confidence": None,
    }


def split_by_feature(
    gene_stats: pd.DataFrame, background_ensembl: np.ndarray
) -> list[tuple[int, np.ndarray, np.ndarray, np.ndarray]]:
    """Return one (feature, gene_positions, gene_scores, gene_active_tokens) task per feature in gene_stats."""
    # Position of each row's gene in the background list, looked up once per
    # distinct gene through the parquet's dictionary-encoded gene column.
    # get_indexer gives -1 for a gene not in the background, which would
    # silently index the last background gene, so that has to stop the run.
    gene_column = gene_stats["gene_ensembl_id"]
    category_positions = pd.Index(background_ensembl).get_indexer(gene_column.cat.categories)
    missing_genes = gene_column.cat.categories[category_positions == -1]
    if len(missing_genes) > 0:
        raise ValueError(
            f"{len(missing_genes)} genes in the gene stats are not in the background, "
            f"e.g. {list(missing_genes[:5])}"
        )
    gene_positions = category_positions[gene_column.cat.codes.to_numpy()]

    order = np.argsort(gene_stats["feature"].to_numpy(), kind="stable")
    features = gene_stats["feature"].to_numpy()[order]
    positions = gene_positions[order]
    scores = gene_stats["mean_activation_active"].to_numpy()[order]
    active_tokens = gene_stats["n_active_tokens"].to_numpy()[order]

    unique_features, first_rows = np.unique(features, return_index=True)
    return [
        (int(feature), feature_positions, feature_scores, feature_active_tokens)
        for feature, feature_positions, feature_scores, feature_active_tokens in zip(
            unique_features,
            np.split(positions, first_rows[1:]),
            np.split(scores, first_rows[1:]),
            np.split(active_tokens, first_rows[1:]),
        )
    ]


def top_gene_sets(
    features: list[int],
    gene_stats_path: Path,
    background_csv_path: Path,
    ensembl_map_path: Path | None,
    top_k: int,
) -> pd.DataFrame:
    """Return each feature's top_k genes as ranked for ORA (rank_genes), as gene
    symbols joined by ", ", in columns feature and genes.

    Features with fewer than top_k genes are left out, and the number left out is
    printed.
    """
    # Gene stats for these features only, split per feature.
    gene_stats = pd.read_parquet(
        gene_stats_path,
        columns=["feature", "gene_ensembl_id", "mean_activation_active", "n_active_tokens"],
        filters=[("feature", "in", features)],
    )
    background_ensembl = pd.read_csv(background_csv_path)["gene_ensembl_id"].to_numpy()
    feature_genes = {task[0]: task[1:] for task in split_by_feature(gene_stats, background_ensembl)}
    # The features are picked from ones that fired, so each must have gene stats.
    missing_features = sorted(set(features) - set(feature_genes))
    if missing_features:
        raise ValueError(f"{len(missing_features)} features have no gene stats, e.g. {missing_features[:5]}")

    ensembl_to_symbol = load_ensembl_to_symbol(ensembl_map_path)
    rows = []
    for feature in features:
        ranked_ensembl = rank_genes(*feature_genes[feature], background_ensembl)
        if len(ranked_ensembl) < top_k:
            continue
        top_symbols = [ensembl_to_symbol.get(ensembl_id, ensembl_id) for ensembl_id in ranked_ensembl[:top_k]]
        rows.append({"feature": feature, "genes": ", ".join(top_symbols)})
    print(f"[gene sets] {len(features) - len(rows)} features have fewer than {top_k} genes, left out", flush=True)
    return pd.DataFrame(rows, columns=["feature", "genes"])


def run_pathway_analysis(
    gene_stats_path: Path,
    background_csv_path: Path,
    library_dir: Path,
    output_dir: Path,
    ensembl_map_path: Path | None = None,
    top_ks: list[int] | None = None,
    pval_threshold: float = 0.05,
    n_workers: int = 8,
) -> None:
    if top_ks is None:
        top_ks = [50, 100, 200]

    gene_stats = pd.read_parquet(
        gene_stats_path,
        columns=["feature", "gene_ensembl_id", "mean_activation_active", "n_active_tokens"],
    )
    ensembl_to_symbol = load_ensembl_to_symbol(ensembl_map_path)
    background_ensembl = pd.read_csv(background_csv_path)["gene_ensembl_id"].to_numpy()
    background_symbols = load_background_genes(background_csv_path, ensembl_to_symbol)

    tasks = split_by_feature(gene_stats, background_ensembl)
    del gene_stats
    print(f"[pathway] {len(tasks)} features, {n_workers} workers ...", flush=True)

    settings = {
        "background_ensembl": background_ensembl,
        "background_symbols": background_symbols,
        "ensembl_to_symbol": ensembl_to_symbol,
        "libraries": {gene_set: load_local_library(gene_set, library_dir) for gene_set in set(GENE_SETS.values())},
        "top_ks": top_ks,
        "pval_threshold": pval_threshold,
    }

    started = time.time()
    rows = []
    with ProcessPoolExecutor(max_workers=n_workers, initializer=_init_worker, initargs=(settings,)) as pool:
        for n_done, feature_rows in enumerate(pool.map(annotate_feature, tasks, chunksize=8), start=1):
            rows.extend(feature_rows)
            if n_done % 500 == 0 or n_done == len(tasks):
                print(
                    f"[pathway] {n_done}/{len(tasks)} features done ({time.time() - started:.0f}s elapsed)",
                    flush=True,
                )

    # One annotations.csv per top_k folder, in --top_k order.
    annotations = pd.DataFrame(rows)
    for folder in [f"ora_top{top_k}" for top_k in top_ks]:
        folder_path = output_dir / folder
        folder_path.mkdir(parents=True, exist_ok=True)
        annotations.loc[annotations["folder"] == folder, ANNOTATION_COLUMNS].to_csv(
            folder_path / "annotations.csv", index=False
        )
        print(f"[pathway] results written to {folder_path / 'annotations.csv'}", flush=True)


def _build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Run GO/KEGG ORA (top-k genes) on every feature, ranked by mean activation."
    )
    p.add_argument("--gene_stats", required=True, help="feature_gene_stats.parquet from build_gene_sets.py")
    p.add_argument(
        "--background_csv", required=True,
        help="Output of extract_background_genes.py (gene_ensembl_id): the model's gene universe",
    )
    p.add_argument(
        "--library_dir", required=True,
        help="Directory of pre-fetched GO/KEGG libraries (prefetch_gene_set_libraries.py)",
    )
    p.add_argument("--ensembl_map", default=None, help="Optional ensembl_id,gene_symbol mapping CSV")
    p.add_argument("--output_dir", required=True, help="Directory for the ora_top<k>/ folders")
    p.add_argument(
        "--top_k", type=int, nargs="+", default=[50, 100, 200],
        help="ORA gene-set sizes (default: 50 100 200)",
    )
    p.add_argument(
        "--pval_threshold", type=float, default=0.05,
        help="Threshold on ORA's adjusted p-value (default: 0.05)",
    )
    p.add_argument("--n_workers", type=int, default=8, help="Worker processes (default: 8)")
    return p


def main() -> None:
    args = _build_arg_parser().parse_args()
    run_pathway_analysis(
        gene_stats_path=Path(args.gene_stats),
        background_csv_path=Path(args.background_csv),
        library_dir=Path(args.library_dir),
        output_dir=Path(args.output_dir),
        ensembl_map_path=Path(args.ensembl_map) if args.ensembl_map else None,
        top_ks=args.top_k,
        pval_threshold=args.pval_threshold,
        n_workers=args.n_workers,
    )


if __name__ == "__main__":
    main()
