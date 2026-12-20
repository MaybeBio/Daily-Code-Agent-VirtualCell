"""R8 — the per-compound Boltz-2 feature cache.

This is the "shrink" the PVR's experiment item 2 names: the Boltz-2 feature pass
is one-shot per compound, and the <=20 surrogate trials then cost no GPU at all.
It is also what makes R8's hard guarantee true -- *a resumed run does not
re-issue a paid call for a compound already cached*.

**The key is the compound, and nothing else.** Not the fold, not the trial, not
the run. Two consequences, and the second is the one that matters for the ml
lens:

* a resumed run physically cannot pay twice for one compound; and
* the cache cannot carry information across the train/held-out split, because it
  is not aware the split exists. A cache keyed by anything fold-shaped would be
  a leakage channel (ml-lens M7) that no split assertion would catch.

The panel is part of the stored record rather than the key: changing the panel
changes what the features *mean*, so a cache written under one panel must not be
silently served under another. `FeatureCache` therefore refuses a hit whose
panel fingerprint differs, rather than returning rows that would quietly answer
a different question.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    from numpy.typing import NDArray

    from chipsim_transport.features.panel import Panel


class CacheError(RuntimeError):
    """The cache could not be read or written."""


def panel_fingerprint(panel: Panel) -> str:
    """Identity of the panel a cached row was computed under."""
    payload = ";".join(f"{m.gene}:{m.accession}:{m.checksum}" for m in panel.members)
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()[:16]


class FeatureCache:
    """Per-compound LBM feature rows on disk."""

    def __init__(self, root: Path | str, *, panel: Panel | None = None) -> None:
        self.root = Path(root)
        self.fingerprint = panel_fingerprint(panel) if panel is not None else "nopanel"

    def _path(self, compound_id: str) -> Path:
        # The compound id is a SMILES string, which is not a safe filename, so
        # the file is named by its hash and the id is stored inside for audit.
        key = hashlib.sha256(compound_id.encode("utf-8")).hexdigest()
        return self.root / key[:2] / f"{key}.json"

    def __contains__(self, compound_id: str) -> bool:
        return self.get(compound_id) is not None

    def get(self, compound_id: str) -> NDArray | None:
        """Return the cached row, or None on a miss.

        A row cached under a different panel is a **miss**, not a hit: it would
        answer a different question with the same shape.
        """
        path = self._path(compound_id)
        if not path.is_file():
            return None
        try:
            with path.open(encoding="utf-8") as fh:
                payload = json.load(fh)
        except (OSError, ValueError) as exc:
            raise CacheError(
                f"cached features for a compound exist at {path} but could not be read "
                f"({exc}). Delete the file deliberately if you mean to recompute -- "
                "treating it as a miss would silently re-issue a paid GPU call"
            ) from exc

        if payload.get("panel") != self.fingerprint:
            return None
        if payload.get("compound_id") != compound_id:
            raise CacheError(
                f"cache collision at {path}: stored id does not match the requested one"
            )
        return np.asarray(payload["row"], dtype=float)

    def put(self, compound_id: str, row: NDArray) -> None:
        """Store a computed row for `compound_id`."""
        values = np.asarray(row, dtype=float)
        if values.ndim != 1:
            raise CacheError(f"expected a 1-D feature row, got shape {values.shape}")
        if not np.isfinite(values).all():
            raise CacheError(
                "refusing to cache a non-finite feature row; caching it would make a "
                "transient failure permanent and invisible"
            )

        path = self._path(compound_id)
        path.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "compound_id": compound_id,
            "panel": self.fingerprint,
            "row": values.tolist(),
        }
        tmp = path.with_suffix(".json.tmp")
        try:
            with tmp.open("w", encoding="utf-8") as fh:
                json.dump(payload, fh)
            tmp.replace(path)
        except OSError as exc:
            tmp.unlink(missing_ok=True)
            raise CacheError(f"could not write {path}: {exc}") from exc

    def missing(self, compound_ids: list[str]) -> list[str]:
        """Which of `compound_ids` still need a GPU call."""
        return [cid for cid in compound_ids if self.get(cid) is None]
