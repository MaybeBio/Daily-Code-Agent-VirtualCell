"""Test setup for token_embedding.uce: run from inside the UCE checkout, as the jobs do.

UCE reads ./model_files/... relative to the working directory, some of it while
being imported, so the working directory and import path are set here, before
pytest imports any test module. The tests use the real UCE files (with the
4-layer model, which is much faster than the 33-layer one), not mocks.

The checkout defaults to <repo>/data/UCE (made by `bash envs/uce/fetch_uce.sh
data/UCE`); set UCE_DIR to use another one.
"""

import os
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

REPO = Path(__file__).resolve().parents[4]
UCE_DIR = Path(os.environ.get("UCE_DIR", REPO / "data" / "UCE"))

if not (UCE_DIR / "model_files" / "4layer_model.torch").exists():
    raise pytest.UsageError(
        f"UCE checkout with model files not found at {UCE_DIR}. "
        "Run `bash envs/uce/fetch_uce.sh data/UCE` or set UCE_DIR."
    )

os.chdir(UCE_DIR)
if str(UCE_DIR) not in sys.path:
    sys.path.insert(0, str(UCE_DIR))

N_TEST_CELLS = 30
N_TEST_GENES = 300


def make_test_adata() -> ad.AnnData:
    """Raw counts for N_TEST_CELLS cells over N_TEST_GENES real human genes.

    The genes are real symbols that UCE can use (they have an ESM2 embedding and
    a chromosome position), with made-up Ensembl ids. One extra gene repeats the
    first gene's symbol in lower case, to exercise the one-gene-per-symbol rule.
    """
    import torch

    model_files = UCE_DIR / "model_files"
    symbols_with_embedding = {
        symbol.upper()
        for symbol in torch.load(model_files / "protein_embeddings" / "Homo_sapiens.GRCh38.gene_symbol_to_embedding_ESM2.pt")
    }
    chromosome_table = pd.read_csv(model_files / "species_chrom.csv")
    human_symbols = chromosome_table.loc[chromosome_table["species"] == "human", "gene_symbol"].astype(str)
    usable_symbols = sorted(set(human_symbols.str.upper()) & symbols_with_embedding)
    symbols = usable_symbols[:N_TEST_GENES]
    symbols = symbols + [symbols[0].lower()]

    rng = np.random.default_rng(0)
    counts = rng.poisson(1.0, size=(N_TEST_CELLS, len(symbols))).astype(np.float32)
    return ad.AnnData(
        X=sp.csr_matrix(counts),
        obs=pd.DataFrame(
            {"label": ["ctrl", "stim"] * (N_TEST_CELLS // 2)},
            index=[f"cell_{i}" for i in range(N_TEST_CELLS)],
        ),
        var=pd.DataFrame(
            {"gene_symbol": symbols},
            index=[f"ENSGTEST{i:05d}" for i in range(len(symbols))],
        ),
    )


@pytest.fixture(scope="session")
def prepared_dataset(tmp_path_factory):
    """Run prepare.py once on the test cells; shared by all tests."""
    from token_embedding.uce import prepare

    work_dir = tmp_path_factory.mktemp("uce")
    input_h5ad = work_dir / "test_input.h5ad"
    make_test_adata().write_h5ad(input_h5ad)

    prepared_dir = work_dir / "prepared"
    argv = [
        "prepare",
        "--input_h5ad", str(input_h5ad),
        "--gene_symbol_col", "gene_symbol",
        "--condition_key", "label",
        "--dataset_name", "test_cells",
        "--uce_dir", str(UCE_DIR),
        "--output_dir", str(prepared_dir),
    ]
    old_argv = sys.argv
    sys.argv = argv
    try:
        prepare.main()
    finally:
        sys.argv = old_argv
    return {"work_dir": work_dir, "prepared_dir": prepared_dir}
