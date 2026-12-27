"""Choose which cells to send to the model."""

from __future__ import annotations

import pandas as pd

from .labels import TRUTH_TO_COARSE


def select_cells(
    obs: pd.DataFrame,
    cancer_type: str = "iCCA",
    max_per_type: int = 200,
    seed: int = 0,
    per_sample: bool = False,
) -> pd.DataFrame:
    """Keep cells that have a usable label, at most ``max_per_type`` per label.

    cancer_type is a value of ``obs["cancer_type"]`` or "all". max_per_type of
    0 keeps every cell. With per_sample the cap applies to each label within
    each sample, so no patient is dropped by the sampling. The same seed
    always picks the same cells.
    """
    obs = obs[obs["cell_type"].isin(list(TRUTH_TO_COARSE))]
    if cancer_type != "all":
        obs = obs[obs["cancer_type"] == cancer_type]
    if max_per_type > 0:
        keys = ["sample", "cell_type"] if per_sample else ["cell_type"]
        shuffled = obs.sample(frac=1, random_state=seed)
        obs = shuffled.groupby(keys, observed=True).head(max_per_type)
    return obs.sort_index()
