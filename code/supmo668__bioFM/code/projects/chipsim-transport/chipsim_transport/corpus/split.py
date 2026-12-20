"""R1 / ml-lens M7 — the scaffold-disjoint held-out split.

Three design points, each of which is a leakage defence rather than a style
choice.

**The split is computed over the UNION of both sets.** A scaffold that appears in
both the permeability set and the efflux set would otherwise be free to land in
train for one task and held-out for the other. The two tasks share a surrogate
and share a feature cache, so that is a live path for information to cross the
split. Splitting the union closes it.

**Whole scaffold groups move together, never individual compounds.** That is what
makes the split a *scaffold* split: assigning compounds independently would put
near-identical analogues on both sides, which is the leakage this is for.

**The seed resamples the whole split (A&D §6.2, AM-6), not only a tie-break.**
The seed shuffles the group-assignment order outright, so a different seed holds
out a different set of scaffolds. That is required: the harness derives
`scaffold_split(records, seed=<eval seed>)` per eval seed, and the across-seed SD
the §6.3 null bar is calibrated against is only meaningful if the split varies
with the seed. Groups are visited in the seed's shuffled order and each whole
group is sent to the scarce fold furthest below its target, so the realised
fractions stay close to the requested ones; whole scaffold groups still move
together (scaffold-disjoint, M7) and the split is still reproducible for a given
seed. The earlier largest-first / tie-break-only scheme left the split all but
fixed across seeds and collapsed that SD -- it is a leakage-adjacent defect, not
a style choice, and must not be restored. See `scaffold_split` for the mechanics.
"""

from __future__ import annotations

import random
from collections import defaultdict
from dataclasses import dataclass
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence

    from chipsim_transport.corpus.ingest import CompoundRecord


class LeakageError(AssertionError):
    """Train and held-out share information they must not share."""


class SplitError(ValueError):
    """The split could not be computed as requested."""


@dataclass(frozen=True)
class Split:
    """Compound ids per fold. Frozen: a split that can be edited is a split a
    later step can quietly rebalance after seeing a score."""

    train: tuple[str, ...]
    val: tuple[str, ...]
    held_out: tuple[str, ...]

    def __post_init__(self) -> None:
        overlap = (
            (set(self.train) & set(self.val))
            | (set(self.train) & set(self.held_out))
            | (set(self.val) & set(self.held_out))
        )
        if overlap:
            raise LeakageError(
                f"{len(overlap)} compound id(s) appear in more than one fold, "
                f"e.g. {sorted(overlap)[:3]}"
            )

    @property
    def sizes(self) -> dict[str, int]:
        return {
            "train": len(self.train),
            "val": len(self.val),
            "held_out": len(self.held_out),
        }

    def assert_scaffold_disjoint(self, records: Sequence[CompoundRecord]) -> None:
        """Raise `LeakageError` if any scaffold spans two folds.

        Re-checked at score time as well as at split time (ml-lens M7): a split
        can be correct when made and corrupted later by a join, a re-ingest or a
        cache that reused stale ids.
        """
        by_id = {r.compound_id: r for r in records}
        fold_scaffolds: dict[str, set[str]] = {}
        for fold, ids in (
            ("train", self.train),
            ("val", self.val),
            ("held_out", self.held_out),
        ):
            scaffolds: set[str] = set()
            for cid in ids:
                record = by_id.get(cid)
                if record is None:
                    raise LeakageError(
                        f"compound {cid!r} is in fold {fold!r} but absent from the "
                        "records being scored; the split and the corpus have drifted"
                    )
                if record.scaffold is None:
                    raise LeakageError(
                        f"compound {cid!r} has no scaffold assigned; run "
                        "corpus.scaffold.assign_scaffolds before splitting or scoring"
                    )
                scaffolds.add(record.scaffold)
            fold_scaffolds[fold] = scaffolds

        for a, b in (("train", "held_out"), ("train", "val"), ("val", "held_out")):
            shared = fold_scaffolds[a] & fold_scaffolds[b]
            if shared:
                raise LeakageError(
                    f"{len(shared)} scaffold(s) span {a} and {b}, e.g. "
                    f"{sorted(shared)[:3]}. A scaffold on both sides means near-"
                    "identical analogues are being used to predict each other"
                )


def group_by_scaffold(records: Sequence[CompoundRecord]) -> Mapping[str, list[str]]:
    """Map scaffold -> DISTINCT compound ids, over the union of all sources.

    Ids are deduplicated because one molecule can carry several records: a
    replicate measurement within a set, or -- for the 41 molecules present in
    both TDC sets -- one permeability record and one efflux record. All of those
    records describe one chemical identity and must be allocated to one fold
    together, so the unit of allocation is the id, not the row.
    """
    groups: dict[str, list[str]] = defaultdict(list)
    seen: set[str] = set()
    for r in records:
        if r.scaffold is None:
            raise SplitError(
                f"compound {r.compound_id!r} has no scaffold; call assign_scaffolds first"
            )
        if r.compound_id in seen:
            continue
        seen.add(r.compound_id)
        groups[r.scaffold].append(r.compound_id)
    return groups


def scaffold_split(
    records: Sequence[CompoundRecord],
    *,
    held_out_frac: float = 0.2,
    val_frac: float = 0.1,
    seed: int = 0,
) -> Split:
    """Split `records` into train/val/held-out with no scaffold shared between folds.

    Raises:
        SplitError: on impossible fractions or an empty corpus.
    """
    if not records:
        raise SplitError("cannot split an empty corpus")
    if held_out_frac <= 0 or val_frac < 0 or held_out_frac + val_frac >= 1:
        raise SplitError(
            f"invalid fractions held_out={held_out_frac}, val={val_frac}: both must be "
            "non-negative and leave a non-empty train fold"
        )

    groups = group_by_scaffold(records)
    total = sum(len(ids) for ids in groups.values())

    # The seed genuinely RESAMPLES the split (A&D §6.2, AM-6). The harness
    # derives scaffold_split(records, seed=<eval seed>) per eval seed, and the
    # across-seed SD the §6.3 null bar is calibrated against is only meaningful
    # if a different seed can hold out a different set of scaffolds. So the seed
    # shuffles the group-assignment order outright, rather than (as before) only
    # breaking ties among equal-sized groups -- which left the split all but
    # fixed across seeds and collapsed the SD. Whole scaffold groups still move
    # together (scaffold-disjoint, M7) and the split is still reproducible for a
    # given seed, since the shuffle is driven by random.Random(seed).
    #
    # Groups are visited in the seed's shuffled order and each whole group is
    # sent to the scarce fold furthest below its target (held-out and val fill
    # first; the remainder is train). The deficit test adds a group only while
    # that fold is still short, so a fold overshoots its target by at most one
    # group -- negligible for a corpus of many small scaffolds, and the realised
    # fractions stay close to the requested ones without a largest-first pass
    # that would pin the split across seeds. A corpus dominated by too few
    # scaffolds to leave a train fold still raises SplitError below.
    rng = random.Random(seed)
    ordered = sorted(groups.items(), key=lambda kv: kv[0])
    rng.shuffle(ordered)

    want_held = held_out_frac * total
    want_val = val_frac * total

    held: list[str] = []
    val: list[str] = []
    train: list[str] = []
    for _scaffold, ids in ordered:
        # Fill the scarce folds first, by whichever is furthest from its target.
        held_deficit = (want_held - len(held)) / want_held if want_held else -1.0
        val_deficit = (want_val - len(val)) / want_val if want_val else -1.0
        if held_deficit <= 0 and val_deficit <= 0:
            train.extend(ids)
        elif held_deficit >= val_deficit:
            held.extend(ids)
        else:
            val.extend(ids)

    if not train:
        raise SplitError(
            "the train fold came out empty; the corpus is dominated by too few "
            "scaffolds for these fractions"
        )

    split = Split(train=tuple(train), val=tuple(val), held_out=tuple(held))
    split.assert_scaffold_disjoint(records)
    return split
