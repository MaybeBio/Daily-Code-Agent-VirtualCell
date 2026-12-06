"""Tier A baseline: predict perturbed = control (no change).

For each target gene in a context, sample `cells_per_pert` cells (with replacement)
from that context's real control pool and label them as the predicted knockdown
response. This is the null reference every other model should beat — it also
exercises the full submission pipeline (assembly, `vcc prep`, format checks) with
no external data and no training required.
"""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from ..data.loading import CELLS_PER_PERT, ContextData, load_all_contexts
from ..data.submission import assemble_submission, save_submission


def predict_context(
    ctx: ContextData, cells_per_pert: int = CELLS_PER_PERT, seed: int = 0
) -> ad.AnnData:
    rng = np.random.default_rng(seed)
    n_control = ctx.controls.n_obs
    X_control = ctx.controls.X
    is_sparse = sp.issparse(X_control)
    if is_sparse:
        X_control = X_control.tocsr()

    blocks = []
    target_gene_col = []
    obs_names = []
    for gene in ctx.target_genes:
        idx = rng.integers(0, n_control, size=cells_per_pert)
        blocks.append(X_control[idx])
        target_gene_col.extend([gene] * cells_per_pert)
        obs_names.extend(f"{ctx.context}_{gene}_{i:04d}" for i in range(cells_per_pert))

    X = sp.vstack(blocks).tocsr() if is_sparse else np.vstack(blocks)
    obs = pd.DataFrame(
        {"target_gene": target_gene_col, "context": ctx.context},
        index=pd.Index(obs_names, dtype=object),
    )
    # source var index can come back as a pandas nullable/Arrow string dtype from
    # the loaded h5ad, which the anndata writer rejects by default — normalize it
    var = ctx.controls.var.copy()
    var.index = pd.Index(np.asarray(var.index, dtype=object))
    return ad.AnnData(X=X, obs=obs, var=var)


def build(seed: int = 0) -> ad.AnnData:
    contexts = load_all_contexts()
    predictions = {
        ctx: predict_context(data, seed=seed) for ctx, data in contexts.items()
    }
    return assemble_submission(predictions)


if __name__ == "__main__":
    from pathlib import Path

    out = save_submission(
        build(), Path(__file__).resolve().parents[3] / "data" / "processed" / "control_copy.h5ad"
    )
    print(f"wrote {out}")
