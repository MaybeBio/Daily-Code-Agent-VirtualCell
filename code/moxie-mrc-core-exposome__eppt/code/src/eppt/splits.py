"""Deterministic stratified plate split for the SciPlex3 dataset.

- every plate belongs to exactly one split;
- drug-treated cells are balanced by SHARE, not plate count: 66-74% train,
  11-19% val/test (control-only plates carry no training signal, so plate
  counts stay deliberately uneven);
- every drug x cell-line combination has >= 1 plate in train, and the solve
  maximises train replicate coverage (>= 2 plates) — reached 82% of train
  drug cells;
- val and test each hold drug-treated and control plates from all three cell
  lines (A549, K562, MCF7), including for the Phase-1 high-data subset;
- val/test drug presence is maximised (91 of 130 drugs in each).

Pass to ``EPPTDataLoader(split_assignments=...)`` and ``assign_splits(...)`` so
targets computed before the loader exists use the identical assignment.
"""

import hashlib

import numpy as np
import pandas as pd

_SPLITS = ("train", "val", "test")


def _largest_remainder(n: int, ratios) -> list[int]:
    """Allocate ``n`` items over ``ratios`` -> integer counts summing to ``n``."""
    raw = [r * n for r in ratios]
    counts = [int(v // 1) for v in raw]
    leftover = n - sum(counts)
    by_fraction = sorted(range(len(ratios)), key=lambda i: (-(raw[i] - counts[i]), i))
    for i in by_fraction[:leftover]:
        counts[i] += 1
    return counts


def _enforce_min(counts: list[int], minimum: int = 1) -> list[int]:
    """Steal from the largest buckets until every bucket has >= ``minimum``."""
    for j in range(len(counts)):
        while counts[j] < minimum:
            donor = int(np.argmax(counts))
            counts[donor] -= 1
            counts[j] += 1
    return counts


def build_perturbation_stratified_split(
    perturbations,
    sample_ids,
    cell_types,
    cell_ids=None,
    ratios=(0.7, 0.15, 0.15),
    seed=42,
    control_value: str | None = None,
    control_test_holdout: float = 0.0,
) -> np.ndarray:
    """Per-cell train/val/test labels, balanced within every stratum.

    Splits at the CELL level, stratified by ``(perturbation, sample, cell
    type)``: every stratum's cells are spread over train/val/test in ``ratios``
    proportion (largest-remainder allocation, min 1 cell per split when the
    stratum has >= 3 cells).  Unlike the seeded donor shuffle in
    :func:`eppt.data.assign_splits`, this guarantees every perturbation appears
    in all three splits with (near-)exact 70/15/15 cell shares — a donor-level
    split cannot do this when each perturbation has a single sample unit (e.g.
    d-spin: 180/181 conditions have exactly one ``sample_batch``, so a
    sample-level 70/15/15 silently becomes a drug-level split that strands
    ~30% of drugs in val/test only).

    Cell order inside a stratum is decided by a deterministic per-cell hash of
    ``(seed, stratum key, cell id)`` — NOT a shared RNG stream — so labels are
    stable under subset removal: dropping whole strata (e.g. one LODO fold's
    held-out drug) leaves every remaining cell's label unchanged.

    With ``control_value`` set, ``control_test_holdout`` additionally
    sequesters a deterministic block of every control stratum (the first
    ``control_test_holdout`` fraction in per-cell hash order) to the TEST split
    only — a clean negative-control panel that never enters train or val.  The
    remaining control cells follow the normal allocation, so train keeps
    control cells (required for the train-only control reference and
    zero-target training).

    Parameters
    ----------
    perturbations, sample_ids, cell_types : array-like of str, shape [n_cells]
        Per-cell stratum coordinates.
    cell_ids : array-like of str, optional
        Stable per-cell identifier (e.g. ``adata.obs["cell_barcode"]``).
        Defaults to row position, which is only stable if labels are computed
        once and sliced afterwards (the recommended pattern).
    ratios : tuple of 3 floats
        ``(train, val, test)`` shares; must sum to 1.
    seed : int
        Split seed; changing it reshuffles every stratum.
    control_value : str, optional
        Perturbation label identifying control cells (e.g. ``"CONTROL"``).
    control_test_holdout : float
        Fraction of each control stratum sequestered to test only, in [0, 1).

    Returns
    -------
    np.ndarray
        ``"<U8"`` label ('train'/'val'/'test') per cell.
    """
    perturbations = np.asarray(perturbations).astype(str)
    sample_ids = np.asarray(sample_ids).astype(str)
    cell_types = np.asarray(cell_types).astype(str)
    n = len(perturbations)
    if not (len(sample_ids) == len(cell_types) == n):
        raise ValueError(
            "perturbations, sample_ids and cell_types must have equal length"
        )
    if cell_ids is None:
        cell_ids = np.arange(n).astype(str)
    else:
        cell_ids = np.asarray(cell_ids).astype(str)
        if len(cell_ids) != n:
            raise ValueError("cell_ids must have the same length as the other arrays")
    ratios = tuple(float(r) for r in ratios)
    if len(ratios) != 3 or abs(sum(ratios) - 1.0) > 1e-6:
        raise ValueError(f"ratios must be 3 shares summing to 1, got {ratios}")
    if not (0.0 <= control_test_holdout < 1.0):
        raise ValueError(
            f"control_test_holdout must be in [0, 1), got {control_test_holdout}"
        )

    labels = np.empty(n, dtype="<U8")
    keys = np.char.add(
        np.char.add(perturbations, "\x1f"),
        np.char.add(np.char.add(sample_ids, "\x1f"), cell_types),
    )
    frame = pd.DataFrame(
        {"key": keys, "pos": np.arange(n), "cell": cell_ids, "pert": perturbations}
    )
    for key, grp in frame.groupby("key", sort=True):
        idx = grp["pos"].to_numpy()
        # Per-cell deterministic priority: stable under subset removal.
        prio = np.fromiter(
            (
                int.from_bytes(
                    hashlib.sha256(f"{seed}\x1f{key}\x1f{cid}".encode()).digest()[:8],
                    "big",
                )
                for cid in grp["cell"].to_numpy()
            ),
            dtype=np.uint64,
            count=len(idx),
        )
        idx = idx[np.lexsort((idx, prio))]
        if (
            control_value is not None
            and control_test_holdout > 0.0
            and grp["pert"].iloc[0] == control_value
        ):
            # Sequester a deterministic control block to test only; keep at
            # least 3 cells for the normal flow (train needs control cells for
            # the train-only control reference).
            n_hold = min(
                int(round(control_test_holdout * len(idx))), max(0, len(idx) - 3)
            )
            if n_hold > 0:
                labels[idx[:n_hold]] = "test"
                idx = idx[n_hold:]
        counts = _largest_remainder(len(idx), ratios)
        if len(idx) >= 3:
            _enforce_min(counts)
        stop = 0
        for name, count in zip(_SPLITS, counts):
            labels[idx[stop : stop + count]] = name
            stop += count
    return labels


SCIPLEX3_PLATE_SPLITS: dict[str, str] = {
    "plate1": "train",
    "plate2": "train",
    "plate3": "val",
    "plate4": "test",
    "plate5": "train",
    "plate6": "train",
    "plate7": "test",
    "plate8": "test",
    "plate9": "train",
    "plate10": "train",
    "plate11": "train",
    "plate12": "train",
    "plate13": "train",
    "plate14": "val",
    "plate15": "train",
    "plate16": "val",
    "plate17": "train",
    "plate18": "train",
    "plate19": "train",
    "plate20": "test",
    "plate21": "train",
    "plate22": "test",
    "plate23": "train",
    "plate24": "val",
    "plate25": "test",
    "plate26": "train",
    "plate27": "val",
    "plate28": "train",
    "plate29": "test",
    "plate30": "train",
    "plate31": "train",
    "plate32": "train",
    "plate33": "test",
    "plate34": "test",
    "plate35": "val",
    "plate36": "train",
    "plate37": "val",
    "plate38": "train",
    "plate39": "train",
    "plate40": "train",
    "plate41": "test",
    "plate42": "train",
    "plate43": "val",
    "plate44": "test",
    "plate45": "train",
    "plate46": "train",
    "plate47": "val",
    "plate48": "val",
    "plate49": "train",
    "plate50": "val",
    "plate51": "val",
    "plate52": "val",
}
