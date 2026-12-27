"""Load the optional Ensembl ID to gene symbol mapping used for ORA."""

from pathlib import Path

import pandas as pd


def load_ensembl_to_symbol(ensembl_map_path: Path | None) -> dict[str, str]:
    """Load an optional ensembl_id,gene_symbol mapping CSV."""
    if ensembl_map_path is None:
        return {}
    mapping = pd.read_csv(ensembl_map_path)
    return dict(zip(mapping["ensembl_id"], mapping["gene_symbol"]))
