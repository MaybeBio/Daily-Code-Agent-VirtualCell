"""Small deterministic integer-count dataset for examples and tests."""
from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd


def simulate_counts(n_cells=256, n_genes=100, seed=0):
    """Generate two-cancer, two-sample counts with shared and context effects."""
    if n_cells < 16 or n_genes < 20:
        raise ValueError("Use at least 16 cells and 20 genes")
    rng = np.random.default_rng(seed)
    batches = rng.choice(["Sample_A", "Sample_B"], size=n_cells)
    cancers = rng.choice(["Cancer_X", "Cancer_Y"], size=n_cells)
    cell_types = rng.choice(["Type_A", "Type_B", "Type_C"], size=n_cells, p=[.4, .35, .25])
    type_effect = {"Type_A": 0.0, "Type_B": 1.2, "Type_C": 2.0}
    cancer_effect = {"Cancer_X": 0.0, "Cancer_Y": 0.7}
    batch_effect = {"Sample_A": 0.0, "Sample_B": -0.6}
    z = np.array([type_effect[x] for x in cell_types])[:, None]
    zc = np.array([cancer_effect[x] for x in cancers])[:, None]
    zb = np.array([batch_effect[x] for x in batches])[:, None]
    gene_weights = rng.normal(0, .7, size=(1, n_genes))
    mu = np.exp(.4 + z * gene_weights + zc * .3 + zb * .5)
    mu *= rng.uniform(.5, 1.5, size=(n_cells, 1))
    dispersion = 4.0
    probs = dispersion / (dispersion + mu)
    counts = rng.negative_binomial(dispersion, probs).astype(np.int32)
    dropout = rng.random(counts.shape) < .08
    counts[dropout] = 0
    obs = pd.DataFrame({"Batch": batches, "Cancer_Type": cancers,
                        "CellType": cell_types}, index=[f"Cell_{i}" for i in range(n_cells)])
    var = pd.DataFrame(index=[f"Gene_{i}" for i in range(n_genes)])
    a = ad.AnnData(X=counts.copy(), obs=obs, var=var)
    a.layers["counts"] = counts
    return a
