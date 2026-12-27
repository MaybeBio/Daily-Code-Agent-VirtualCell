"""Write a dataset's Ensembl → gene symbol map from its prepared h5ad.

run_pathway_analysis.py (--ensembl_map) turns each feature's Ensembl ids into
symbols before ORA. An id the map doesn't have goes through as a bare ENSG id,
which ORA can't match. The K562 map covers only about two thirds of the Kang/Perez genes,
so each dataset gets its own map, built from the symbols its prep notebook
already settled on (code/notebooks/perez_lupus/):

  Kang 2018:   kang_2018_for_geneformer.h5ad, var["gene_symbol"]
  Perez lupus: perez_lupus_batch4_asian_geneformer.h5ad, var["feature_name"]

Both h5ads use Ensembl ids as var_names. The Geneformer h5ad is used because it
keeps every gene, while the scGPT one is cut down to the scGPT vocabulary.

Usage:
  python -m interpret_sae.judge_feature_annotation.export_ensembl_map \
      --h5ad /path/to/kang_2018_for_geneformer.h5ad \
      --symbol_column gene_symbol \
      --output_csv data/judge_feature_annotation/ensembl_to_symbol_kang_2018.csv

Output: CSV with columns ensembl_id, gene_symbol (the format
feature_prep.load_ensembl_to_symbol reads).
"""

import argparse
from pathlib import Path

import anndata as ad
import pandas as pd


def export_ensembl_map(h5ad_path: Path, symbol_column: str) -> pd.DataFrame:
    """Return one (ensembl_id, gene_symbol) row per var entry of *h5ad_path*."""
    # backed="r" reads var without loading the expression matrix into memory
    var = ad.read_h5ad(h5ad_path, backed="r").var
    if var[symbol_column].isna().any():
        raise ValueError(f"{h5ad_path}: var[{symbol_column!r}] has missing symbols")
    return pd.DataFrame(
        {
            "ensembl_id": var.index.astype(str),
            "gene_symbol": var[symbol_column].astype(str).to_numpy(),
        }
    )


def _build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Write a dataset's Ensembl -> gene symbol map from its prepared h5ad."
    )
    parser.add_argument("--h5ad", required=True, help="Prepared h5ad whose var_names are Ensembl ids")
    parser.add_argument("--symbol_column", required=True, help="var column holding the gene symbol")
    parser.add_argument("--output_csv", required=True, help="Output CSV path")
    return parser


def main() -> None:
    args = _build_arg_parser().parse_args()
    mapping = export_ensembl_map(Path(args.h5ad), args.symbol_column)
    output_path = Path(args.output_csv)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    mapping.to_csv(output_path, index=False)
    print(f"[export_ensembl_map] {len(mapping):,} genes saved to {output_path}", flush=True)


if __name__ == "__main__":
    main()
