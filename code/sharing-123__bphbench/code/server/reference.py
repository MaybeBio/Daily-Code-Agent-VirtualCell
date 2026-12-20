"""PCA scored on exactly the cells that were uploaded, so the comparison is like for like."""
import hashlib
import json
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

from bphbench import BenchError, evaluate

FILE = Path(__file__).with_name("reference_pca.npz")
_done: dict[str, dict] = {}


@lru_cache(maxsize=1)
def _table():
    if not FILE.exists():
        return None
    z = np.load(FILE)
    return pd.Index(z["cell_id"]), z["pca"]


def baseline(meta: pd.DataFrame) -> dict | None:
    """None when the upload cannot be matched cell for cell to the public table."""
    table = _table()
    if table is None or "cell_id" not in meta.columns or not meta.cell_id.is_unique:
        return None
    ids, pca = table
    at = ids.get_indexer(meta.cell_id.astype(str))
    if (at < 0).any():
        return None
    key = hashlib.sha256(meta[["cell_id", "donor", "study", "label"]].to_csv(index=False).encode()).hexdigest()
    if key not in _done:
        try:
            r = evaluate(pca[at], meta, detail=True)
        except BenchError:
            return None
        if len(_done) > 32:
            _done.clear()
        _done[key] = dict(cells=r["cells"], internal=r["internal"]["macro_f1"],
                          external=r["external"]["macro_f1"] if r["external"] else None,
                          mixing=r["study_mixing"], silhouette=r["label_silhouette"],
                          # same seed and same rows as the upload, so the points line up one to one
                          map={k: r["map"][k] for k in ("x", "y", "correct")})
    return json.loads(json.dumps(_done[key]))
