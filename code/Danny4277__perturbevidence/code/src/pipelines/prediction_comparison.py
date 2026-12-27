"""Compare two verified predictions' outputs, and say what the comparison cannot support.

The methodology is `docs/phase6c/comparison-protocol.md`, written before this module; this is
its implementation and the document is the specification. The 2026-12-21 correction recorded
at the end of that document applies here too.

What this module does: takes two ``PredictionSelection`` objects, each already verified by
``prediction_selection`` (so an unregistered, modified or invalid artifact never reaches
here), and produces one deterministic, exportable ``ComparisonResult`` describing the
relationship between their ranked token lists.

What it refuses to do, and why each refusal is in the code rather than in a caveat:

* **It never reports biological directional agreement.** Two predictions giving a gene the
  same sign is a string comparison. That the gene's expression moves the same way, against a
  comparable reference, needs each prediction's token semantics to have been independently
  established -- the requirement Phase 6B recorded as blocking. The metric exists in the
  result, permanently unavailable, with that requirement as its reason.
* **It never compares magnitudes.** Equal representation strings do not make two decoded
  arrays comparable: the manifest schema records no units and no normalization, so two
  artifacts can both say ``log2_fold_change`` and mean different things. The requirement list
  is evaluated field by field and reported; in this phase it cannot be satisfied.
* **It never treats missing metadata as matching.** Every comparability field carries the
  value *and* how well it is established, and a match requires both sides to be recorded in
  something checksummed. A value documented only in a source note cannot make a match, and
  two silences are ``unknown``.
* **It never reports an undefined metric as zero.** An empty union, fewer than two shared
  genes, a mean over nothing: each is unavailable with its reason. An *invalid* input is a
  different thing and raises ``ComparisonError`` rather than returning an unavailable metric.

Nothing here is time-dependent or randomized: the same two selections always produce the same
result, byte for byte.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal

from src.pipelines.perturbation import PROVENANCE_MANIFEST, REPO_ROOT
from src.pipelines.prediction_selection import PredictionSelection

#: Bumped when a metric definition changes. Part of every result, so an exported comparison
#: says which definitions produced it. v2: top-k reports each side's prefix length separately,
#: amounts compare as recorded numbers rather than formatted strings, and every comparability
#: value carries how well it is established.
COMPARISON_VERSION = "prediction-comparison-v2"

#: Default top-k cut-offs. 25 is the length of the committed reference prediction's token
#: list, so it is the point at which that prediction is exhausted.
DEFAULT_TOP_K = (5, 10, 25)

ComparisonClass = Literal[
    "descriptive_only",
    "matched_conditions",
    "cross_context",
]

FieldStatus = Literal["match", "differ", "unknown"]

#: How well a recorded value is established. ``recorded`` means it is in something this
#: repository checksums -- an artifact's own manifest, or a committed run's files and their
#: provenance sidecar. ``documented`` means a source note asserts it and nothing here can
#: check it against the run. ``partial`` means some of it is recorded and some is known to be
#: missing. The last two can never produce a match.
Establishment = Literal["recorded", "documented", "partial", "not_recorded", "not_applicable"]

NOT_RECORDED = "not recorded"
#: A drug concentration for a CRISPRi knockdown: the recorded perturbation kind says none
#: applies. Distinct from ``not recorded``, which is a value that could exist and does not.
#: Only concentration is treated this way -- a genetic perturbation does have a duration
#: between transduction and readout, so an absent one is unrecorded, not inapplicable.
NOT_APPLICABLE = "not applicable"

#: Attached verbatim to every result. Six sentences that a reader of an exported comparison
#: needs in front of them, whatever they do with the numbers.
STANDING_LIMITATIONS = (
    "Prediction overlap is not experimental validation: nothing here was measured.",
    "Prediction overlap is not a causal mechanism: nothing was perturbed outside a prompt.",
    "Prediction overlap is not statistical significance: no null distribution was built and "
    "no p-value is computed.",
    "Prediction overlap is not therapeutic effectiveness.",
    "Every metric here describes two generated token lists. Agreement between them may "
    "reflect shared biology, shared training data, shared prompt structure or a shared "
    "gene-frequency prior, and this comparison cannot tell those apart.",
    "The manifest schema records no gene vocabulary, so a symbol absent from one prediction "
    "cannot be distinguished from a symbol that prediction could not emit. Every set metric "
    "below inherits that ambiguity.",
)

#: The reason biological directional agreement is never reported. Phase 6B's blocking
#: requirement, preserved here as the code's own refusal rather than as documentation.
DIRECTIONAL_AGREEMENT_UNAVAILABLE = (
    "Not licensed. Biological directional agreement requires each prediction's token "
    "semantics to have been independently established -- against held-out measurements or a "
    "validated decoder -- and Phase 6B recorded that as blocking: no additional genuine "
    "prediction may be activated before its token semantics have been independently "
    "established. A manifest asserting a direction reference is not evidence of one, and the "
    "committed reference prediction's own sign semantics remain qualified by the unresolved "
    "decoder direction caveat. Signed-token agreement is reported instead, and it is a "
    "string comparison."
)


class ComparisonError(ValueError):
    """An input this module refuses: a malformed token list, an invalid configuration, or
    something that is not a verified selection.

    Deliberately distinct from ``Unavailable``. An unavailable metric is a well-formed
    comparison whose arithmetic has no value or whose conclusion is not licensed; this is a
    caller's mistake, and silently returning a metric for it would hide the mistake.
    """


# --------------------------------------------------------------------------- inputs


@dataclass(frozen=True)
class RankedToken:
    """One signed token at one rank. The unit every metric is computed from."""

    symbol: str
    direction: Literal["up", "down"]
    rank: int

    @property
    def signed(self) -> str:
        return ("+" if self.direction == "up" else "-") + self.symbol


@dataclass(frozen=True)
class ComparisonConfig:
    """What was asked for. Part of the result, so a comparison can be reproduced.

    Validated here rather than in the CLI: the library is the boundary, and a caller using it
    directly must not be able to ask for a cut-off that is silently dropped.
    """

    top_k: tuple[int, ...] = DEFAULT_TOP_K
    #: Below this many shared genes a rank correlation is reported with a limitation
    #: attached rather than presented as a finding.
    small_sample_shared: int = 5

    def __post_init__(self) -> None:
        if not isinstance(self.top_k, tuple) or not self.top_k:
            raise ComparisonError(
                "top_k must be a non-empty tuple of cut-offs; a comparison with no cut-off "
                "has no top-k overlap to report"
            )
        for k in self.top_k:
            if isinstance(k, bool) or not isinstance(k, int):
                raise ComparisonError(f"top_k contains {k!r}, which is not a whole number")
            if k < 1:
                # Not filtered out quietly: a caller who asked for top-0 asked for something
                # meaningless and should hear so, rather than get a result missing a cut-off.
                raise ComparisonError(
                    f"top_k contains {k}, and a cut-off must be at least 1; invalid cut-offs "
                    "are refused rather than dropped"
                )
        if len(set(self.top_k)) != len(self.top_k):
            raise ComparisonError(f"top_k repeats a cut-off: {list(self.top_k)}")
        if isinstance(self.small_sample_shared, bool) or not isinstance(
            self.small_sample_shared, int
        ):
            raise ComparisonError("small_sample_shared must be a whole number")
        if self.small_sample_shared < 0:
            raise ComparisonError("small_sample_shared cannot be negative")

    def as_dict(self) -> dict:
        return {"top_k": list(self.top_k), "small_sample_shared": self.small_sample_shared}


def _checked_tokens(tokens, side: str) -> tuple[RankedToken, ...]:
    """Refuse a malformed or ambiguous token list, whoever passed it.

    A repeated symbol would make "its rank" ambiguous and every rank metric arbitrary; a
    repeated rank would make the prefix order arbitrary; a rank below 1 is not a position in
    a 1-based list. None of the three is an undefined metric -- they are invalid input, and
    overwriting one silently in a dictionary is exactly the failure this refuses.
    """
    tokens = tuple(tokens)
    for token in tokens:
        if not isinstance(token, RankedToken):
            raise ComparisonError(
                f"the {side} token list contains {type(token).__name__}, not a RankedToken"
            )
        if not isinstance(token.symbol, str):
            raise ComparisonError(
                f"the {side} token list contains the symbol {token.symbol!r}, which is "
                f"{type(token.symbol).__name__} and not text; a gene symbol is a string, and "
                "comparing one to a number would silently never match"
            )
        if token.direction not in ("up", "down"):
            raise ComparisonError(
                f"the {side} token list gives {token.symbol} the direction "
                f"{token.direction!r}; a signed token is 'up' or 'down'. Anything else was "
                "counted as opposite, because opposite signs are the remainder of the shared "
                "genes after the identical ones, so an unrecognised direction was reported "
                "as a disagreement the data never recorded"
            )
        if isinstance(token.rank, bool) or not isinstance(token.rank, int):
            raise ComparisonError(
                f"the {side} token list gives {token.symbol} the rank {token.rank!r}, which "
                "is not a whole number"
            )
        if token.rank < 1:
            raise ComparisonError(
                f"the {side} token list gives {token.symbol} rank {token.rank}; ranks are "
                "1-based positions"
            )
        if not token.symbol.strip():
            raise ComparisonError(f"the {side} token list contains a blank symbol")
    symbols = [t.symbol for t in tokens]
    if len(set(symbols)) != len(symbols):
        duplicates = sorted({s for s in symbols if symbols.count(s) > 1})
        raise ComparisonError(
            f"the {side} token list contains {', '.join(duplicates)} more than once; a "
            "symbol's rank would be ambiguous and every rank metric meaningless"
        )
    ranks = [t.rank for t in tokens]
    if len(set(ranks)) != len(ranks):
        repeated = sorted({r for r in ranks if ranks.count(r) > 1})
        raise ComparisonError(
            f"the {side} token list uses rank(s) {repeated} more than once; which token comes "
            "first in a prefix would be arbitrary"
        )
    return tokens


def _tokens_of(selection: PredictionSelection) -> tuple[RankedToken, ...]:
    """A selection's ranked tokens, in rank order, checked."""
    tokens = tuple(
        RankedToken(symbol=g.symbol, direction=g.direction, rank=g.rank)
        for g in selection.predictions.genes
    )
    try:
        return _checked_tokens(tokens, selection.prediction_id)
    except ComparisonError as e:
        raise ComparisonError(f"{selection.prediction_id!r}: {e}") from e


# --------------------------------------------------------------------------- metrics


@dataclass(frozen=True)
class Unavailable:
    """A metric that was asked for and is not being given, with why.

    Three kinds, kept apart because they mean different things to a reader: ``undefined``
    (the arithmetic has no value), ``insufficient_data`` (there was not enough to compute it
    from) and ``not_licensed`` (it is computable and must not be reported). An invalid input
    is none of these -- it raises.
    """

    kind: Literal["undefined", "insufficient_data", "not_licensed"]
    reason: str

    def as_dict(self) -> dict:
        return {"available": False, "kind": self.kind, "reason": self.reason}


@dataclass(frozen=True)
class TopKOverlap:
    """Overlap within each list's first *k*, with the denominator and both prefixes spelled
    out.

    The overlap is between ``left[:k]`` and ``right[:k]``: each side is cut at *k* or at its
    own length, whichever is smaller, so the two prefixes may be different lengths. The
    denominator is ``min(k, len(left), len(right))`` -- the largest overlap those two prefixes
    could have had. Both prefix lengths are reported, because when they differ there is no
    single depth at which the comparison was made, and calling the denominator an "effective
    k" would claim there was one.
    """

    requested_k: int
    #: ``min(k, len(left), len(right))``: the largest overlap the two prefixes could have had.
    denominator: int
    overlap: int
    left_length: int
    right_length: int
    left_prefix_length: int
    right_prefix_length: int
    shared: tuple[str, ...]

    @property
    def asymmetric(self) -> bool:
        """Whether the two prefixes are different lengths."""
        return self.left_prefix_length != self.right_prefix_length

    @property
    def truncated(self) -> bool:
        """Whether either side ran out before *k*."""
        return min(self.left_prefix_length, self.right_prefix_length) < self.requested_k

    def as_dict(self) -> dict:
        if self.asymmetric:
            note = (
                f"The prefixes are different lengths: left {self.left_prefix_length}, right "
                f"{self.right_prefix_length}. The overlap was taken between those two "
                f"prefixes, so there is no single depth at which it was measured. The "
                f"denominator is {self.denominator}, the shorter list was not padded, and a "
                f"symbol deep in the longer prefix can count here while an equal-depth "
                f"comparison would miss it."
            )
        elif self.truncated:
            note = (
                f"Both lists are shorter than k={self.requested_k}: each prefix is "
                f"{self.left_prefix_length} long and the denominator is {self.denominator}."
            )
        else:
            note = ""
        return {
            "available": True,
            "requested_k": self.requested_k,
            "left_prefix_length": self.left_prefix_length,
            "right_prefix_length": self.right_prefix_length,
            "asymmetric_prefixes": self.asymmetric,
            "denominator": self.denominator,
            "overlap": self.overlap,
            "fraction": self.overlap / self.denominator if self.denominator else None,
            "left_length": self.left_length,
            "right_length": self.right_length,
            "shared": list(self.shared),
            "note": note,
        }


@dataclass(frozen=True)
class RankDifference:
    symbol: str
    left_rank: int
    right_rank: int

    @property
    def difference(self) -> int:
        """Right minus left: positive means the symbol sits later in the right list."""
        return self.right_rank - self.left_rank

    def as_dict(self) -> dict:
        return {
            "symbol": self.symbol,
            "left_rank": self.left_rank,
            "right_rank": self.right_rank,
            "difference": self.difference,
        }


@dataclass(frozen=True)
class TokenMetrics:
    """Everything computable from two ranked token lists. Descriptive, every one of them."""

    left_length: int
    right_length: int
    shared: tuple[str, ...]
    unique_left: tuple[str, ...]
    unique_right: tuple[str, ...]
    jaccard: float | Unavailable
    top_k: tuple[TopKOverlap, ...] | Unavailable
    identical_signs: int | Unavailable
    opposite_signs: int | Unavailable
    rank_differences: tuple[RankDifference, ...]
    mean_absolute_rank_difference: float | Unavailable
    spearman: float | Unavailable
    #: Number of shared genes every shared-gene metric above was computed over. Reported
    #: beside the correlation always, since the coefficient alone says nothing about n.
    shared_count: int = 0

    def as_dict(self) -> dict:
        def value(v):
            return v.as_dict() if isinstance(v, Unavailable) else {"available": True, "value": v}

        return {
            "left_length": self.left_length,
            "right_length": self.right_length,
            "shared_symbols": list(self.shared),
            "unique_to_left": list(self.unique_left),
            "unique_to_right": list(self.unique_right),
            "shared_count": self.shared_count,
            "jaccard_similarity": value(self.jaccard),
            "top_k_overlap": (
                self.top_k.as_dict()
                if isinstance(self.top_k, Unavailable)
                else [o.as_dict() for o in self.top_k]
            ),
            "signed_token_agreement": {
                "identical": value(self.identical_signs),
                "opposite": value(self.opposite_signs),
                "denominator": self.shared_count,
                "note": (
                    "A string comparison of token signs. Not biological directional "
                    "agreement; see biological_directional_agreement."
                ),
            },
            "rank_differences": [d.as_dict() for d in self.rank_differences],
            "mean_absolute_rank_difference": value(self.mean_absolute_rank_difference),
            "spearman_rank_correlation": {
                **value(self.spearman),
                "shared_genes": self.shared_count,
                "p_value": None,
                "note": "No significance test is performed; no p-value is computed.",
            },
            "biological_directional_agreement": Unavailable(
                kind="not_licensed", reason=DIRECTIONAL_AGREEMENT_UNAVAILABLE
            ).as_dict(),
        }


def _spearman(pairs: list[tuple[int, int]]) -> float:
    """Spearman's rho over distinct ranks: Pearson's r on the two rank vectors.

    Ranks within one prediction are distinct (a repeated rank is refused upstream), so the
    shared symbols' ranks have no ties. It is computed as Pearson on the within-shared
    orderings, which is the same number and does not assume consecutive ranks.
    """
    n = len(pairs)
    left = _within_order([p[0] for p in pairs])
    right = _within_order([p[1] for p in pairs])
    mean_l = sum(left) / n
    mean_r = sum(right) / n
    cov = sum((a - mean_l) * (b - mean_r) for a, b in zip(left, right, strict=True))
    var_l = sum((a - mean_l) ** 2 for a in left)
    var_r = sum((b - mean_r) ** 2 for b in right)
    if var_l == 0 or var_r == 0:  # impossible with distinct ranks; not silently a zero
        raise ComparisonError("a rank vector has no variance, so no correlation is defined")
    return cov / (var_l * var_r) ** 0.5


def _within_order(ranks: list[int]) -> list[int]:
    """Positions of these ranks among themselves: 1 for the smallest, 2 for the next."""
    order = {r: i for i, r in enumerate(sorted(ranks), start=1)}
    return [order[r] for r in ranks]


def token_metrics(
    left: tuple[RankedToken, ...],
    right: tuple[RankedToken, ...],
    config: ComparisonConfig = ComparisonConfig(),
) -> TokenMetrics:
    """The descriptive comparison of two ranked token lists.

    Pure: two lists in, one value out, no I/O and no state. Malformed input raises; a
    well-formed comparison whose metric has no value returns that metric as unavailable,
    with which of the three kinds it is. The two are never conflated.
    """
    if not isinstance(config, ComparisonConfig):
        raise ComparisonError(
            f"config is {type(config).__name__}, not a ComparisonConfig; the configuration is "
            "validated as a whole, not field by field at the call site"
        )
    left = _checked_tokens(left, "left")
    right = _checked_tokens(right, "right")
    left_by_symbol = {t.symbol: t for t in left}
    right_by_symbol = {t.symbol: t for t in right}
    shared = tuple(sorted(set(left_by_symbol) & set(right_by_symbol)))
    union = set(left_by_symbol) | set(right_by_symbol)
    unique_left = tuple(sorted(set(left_by_symbol) - set(right_by_symbol)))
    unique_right = tuple(sorted(set(right_by_symbol) - set(left_by_symbol)))

    if union:
        jaccard: float | Unavailable = len(shared) / len(union)
    else:
        jaccard = Unavailable(
            kind="undefined",
            reason=(
                "Jaccard similarity is |shared| / |union| and both predictions are empty, so "
                "the denominator is zero. This is undefined, not a similarity of 0."
            ),
        )

    if not left or not right:
        empty = "left" if not left else "right"
        both = "both predictions are" if not left and not right else f"the {empty} prediction is"
        top_k: tuple[TopKOverlap, ...] | Unavailable = Unavailable(
            kind="insufficient_data",
            reason=(
                f"Top-k overlap needs a first k from each list and {both} empty, so there is "
                "no denominator. Not an overlap of 0."
            ),
        )
    else:
        top_k = tuple(_top_k_overlap(left, right, k) for k in sorted(config.top_k))

    if shared:
        identical: int | Unavailable = sum(
            1 for s in shared if left_by_symbol[s].direction == right_by_symbol[s].direction
        )
        opposite: int | Unavailable = len(shared) - identical
        differences = tuple(
            RankDifference(
                symbol=s, left_rank=left_by_symbol[s].rank, right_rank=right_by_symbol[s].rank
            )
            for s in shared
        )
        mean_abs: float | Unavailable = sum(abs(d.difference) for d in differences) / len(
            differences
        )
    else:
        no_shared = (
            "The two predictions share no gene symbol, so there is nothing to compare "
            "per gene. Not an agreement of 0: the metric has no denominator."
        )
        identical = Unavailable(kind="undefined", reason=no_shared)
        opposite = Unavailable(kind="undefined", reason=no_shared)
        differences = ()
        mean_abs = Unavailable(kind="undefined", reason=no_shared)

    if len(shared) >= 2:
        spearman: float | Unavailable = _spearman(
            [(left_by_symbol[s].rank, right_by_symbol[s].rank) for s in shared]
        )
    else:
        spearman = Unavailable(
            kind="insufficient_data",
            reason=(
                f"A rank correlation needs at least two shared genes and there "
                f"{'is 1' if len(shared) == 1 else 'are 0'}. Undefined, not 0."
            ),
        )

    return TokenMetrics(
        left_length=len(left),
        right_length=len(right),
        shared=shared,
        unique_left=unique_left,
        unique_right=unique_right,
        jaccard=jaccard,
        top_k=top_k,
        identical_signs=identical,
        opposite_signs=opposite,
        rank_differences=differences,
        mean_absolute_rank_difference=mean_abs,
        spearman=spearman,
        shared_count=len(shared),
    )


def _top_k_overlap(
    left: tuple[RankedToken, ...], right: tuple[RankedToken, ...], k: int
) -> TopKOverlap:
    """Overlap between each list's own first *k* by rank.

    The two prefixes are cut independently, so they may be different lengths; the denominator
    is the largest overlap they could have had. Nothing is padded and nothing is divided by a
    *k* a side could not reach.
    """
    left_prefix = sorted(left, key=lambda t: t.rank)[:k]
    right_prefix = sorted(right, key=lambda t: t.rank)[:k]
    shared = tuple(sorted({t.symbol for t in left_prefix} & {t.symbol for t in right_prefix}))
    return TopKOverlap(
        requested_k=k,
        denominator=min(k, len(left), len(right)),
        overlap=len(shared),
        left_length=len(left),
        right_length=len(right),
        left_prefix_length=len(left_prefix),
        right_prefix_length=len(right_prefix),
        shared=shared,
    )


# ------------------------------------------------------------------- comparability


@dataclass(frozen=True)
class RecordedValue:
    """One comparability value and how well it is established.

    The distinction matters for exactly one reason: a value that only a source note asserts,
    or one that is known to be partly missing, cannot establish that two predictions match.
    It can still establish that they differ -- a difference is a difference whatever recorded
    it -- so the two sides are compared on value and on establishment separately.
    """

    value: str
    establishment: Establishment = "recorded"
    note: str = ""

    @property
    def present(self) -> bool:
        return self.establishment != "not_recorded"

    @property
    def can_establish_a_match(self) -> bool:
        return self.establishment in ("recorded", "not_applicable")

    def as_dict(self) -> dict:
        return {"value": self.value, "establishment": self.establishment, "note": self.note}


@dataclass(frozen=True)
class FieldComparison:
    field_name: str
    left: str
    right: str
    status: FieldStatus
    note: str = ""
    left_establishment: Establishment = "recorded"
    right_establishment: Establishment = "recorded"

    def as_dict(self) -> dict:
        return {
            "field": self.field_name,
            "left": self.left,
            "right": self.right,
            "left_establishment": self.left_establishment,
            "right_establishment": self.right_establishment,
            "status": self.status,
            "note": self.note,
        }


def _recorded(value) -> RecordedValue:
    """A recorded value, or ``not recorded``. ``0`` is recorded; ``None`` and blank are not."""
    if value is None:
        return RecordedValue(NOT_RECORDED, "not_recorded")
    text = str(value).strip()
    return RecordedValue(text) if text else RecordedValue(NOT_RECORDED, "not_recorded")


def _amount(
    value: float | None, units: str | None, *, applicable: bool | None, kind_note: str = ""
) -> RecordedValue:
    """A dose or a duration, compared as the number and unit that were recorded.

    ``repr`` of the float, not ``%g``: two concentrations differing in the seventh significant
    figure are two different concentrations, and a display format that rounds them together
    would make them match. The unit travels with the number, so 1 uM and 1 nM never compare
    equal, and a number with no unit cannot establish a match at all.

    ``applicable`` is three-valued. ``True`` means the quantity applies and an absent value is
    unrecorded; ``False`` means the recorded kind establishes that none applies; ``None``
    means the recorded kind settles nothing, so the field stays unknown rather than being
    declared inapplicable on no evidence.
    """
    if value is None:
        if applicable is None:
            # The recorded kind does not settle whether the quantity applies, so neither
            # "not recorded" nor "not applicable" is established. Unknown is the honest one.
            return RecordedValue(NOT_RECORDED, "not_recorded", kind_note)
        if applicable:
            return RecordedValue(NOT_RECORDED, "not_recorded", kind_note)
        return RecordedValue(NOT_APPLICABLE, "not_applicable", kind_note)
    number = repr(float(value))
    if units:
        return RecordedValue(f"{number} {units}")
    return RecordedValue(
        f"{number} (units not recorded)",
        "partial",
        "A number with no unit cannot be compared with another number: 1 of an unrecorded "
        "unit is not 1 uM.",
    )


# --------------------------------------------------- the reference run's sidecar


def _sidecar_run(run_dir: str) -> dict:
    """The committed reference run's entry in its provenance sidecar, or ``{}``.

    Read, never written. The sidecar exists precisely to record what ``run_info.json`` does
    not, and reading it is why the reference prediction no longer reports no control cell and
    no model revision at all. Nothing here manufactures a manifest for the reference run or
    touches a run file.
    """
    try:
        manifest = json.loads(PROVENANCE_MANIFEST.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {}
    try:
        key = Path(run_dir).resolve().relative_to(REPO_ROOT).as_posix()
    except ValueError:
        key = str(run_dir)
    runs = manifest.get("runs", {})
    entry = runs.get(key) or runs.get(str(run_dir)) or {}
    if entry:
        entry = {**entry, "_source": manifest.get("source", {})}
    return entry


def _reference_fields(selection: PredictionSelection) -> dict[str, RecordedValue]:
    """Comparability values for the committed reference run, from its provenance sidecar.

    Four deliberate outcomes, each matching what the sidecar actually says:

    * the control cell is the recorded barcode, not "not recorded" and not the index alone;
    * the model revision is ``documented`` -- the notebook states it, and the sidecar says it
      is not verifiable from the run files while its own ``not_recorded`` list names the
      missing revision inside ``run_info.json`` -- so it can never establish a match;
    * the generation settings are ``partial``, because the sidecar lists what was not
      recorded, so they cannot establish fully matched conditions either;
    * the organism is absent from the sidecar and stays unknown.
    """
    entry = _sidecar_run(selection.provenance.run_dir)
    context = entry.get("context", {})
    generation = entry.get("generation", {})
    run_info = generation.get("recorded_in_run_info", {})
    missing = generation.get("not_recorded", [])
    documented = entry.get("_source", {}).get("documented", {})
    decoder = entry.get("_source", {}).get("k562_decoder", {})
    fields: dict[str, RecordedValue] = {}

    cell_id = context.get("cell_id")
    if cell_id:
        index = context.get("cell_index", selection.context.cell_index)
        fields["control_cell"] = RecordedValue(
            f"{cell_id} (cell_index {index})",
            note="The control cell's barcode, as recorded in the run's provenance sidecar.",
        )

    revision = documented.get("model_revision")
    if revision:
        fields["model_revision"] = RecordedValue(
            revision,
            "documented",
            "Stated in the source notebook's attribution cell and carried in the provenance "
            "sidecar, which also records that it is not verifiable from the run files; the "
            "sidecar's own not_recorded list names the missing revision inside run_info.json. "
            "It therefore cannot establish that two predictions used the same model.",
        )

    if run_info:
        fields["generation_settings"] = RecordedValue(
            json.dumps(
                {k: run_info[k] for k in sorted(run_info) if k != "model_id"}, sort_keys=True
            ),
            "partial",
            "run_info.json records the decoding flags and the token budget; the provenance "
            "sidecar lists what was not recorded: " + "; ".join(missing) + ".",
        )

    if context:
        fields["decoder_name"] = RecordedValue(
            f"{context.get('decoder', 'k562')} ExpressionDecoder",
            note="The decoder named in the run's provenance sidecar.",
        )
    if decoder.get("revision"):
        fields["decoder_revision"] = RecordedValue(
            decoder["revision"],
            note=(
                "The decoder's revision, with file checksums, recorded in the sidecar as "
                "reproducing this run's decoded values within 1e-4."
            ),
        )
    return fields


def _generation_settings(settings: dict | None) -> RecordedValue:
    """Recorded generation settings, with explicitly missing values kept visible.

    A manifest may record a setting whose value is null -- ``temperature: null`` beside
    ``do_sample: false``, say. The key is present and the value is not, so the set is
    partially unknown: serialising it into one string and calling the whole thing recorded
    would let two partially unknown configurations establish matched conditions.
    """
    if not settings:
        return RecordedValue(NOT_RECORDED, "not_recorded")
    missing = sorted(
        key
        for key, value in settings.items()
        if value is None or (isinstance(value, str) and not value.strip())
    )
    text = json.dumps(settings, sort_keys=True)
    if missing:
        return RecordedValue(
            text,
            "partial",
            "These settings are recorded with no value: "
            + ", ".join(missing)
            + ". A partially unknown configuration cannot establish that two runs were "
            "generated the same way.",
        )
    return RecordedValue(text)


#: Whether a drug concentration applies, by recorded perturbation kind. ``other`` is absent
#: on purpose: it names no mechanism, so it establishes neither that a concentration exists
#: nor that none does, and ``_amount`` leaves such a field unknown.
CONCENTRATION_APPLIES: dict[str, bool] = {"chemical": True, "genetic": False}

CONCENTRATION_NOTES = {
    "genetic": "A genetic perturbation has no drug concentration; the recorded perturbation "
    "kind says so.",
    "other": "The recorded perturbation kind is 'other', which names no mechanism, so "
    "nothing establishes whether a drug concentration applies here. Unknown, rather than "
    "inapplicable on no evidence.",
}


def comparability_fields(selection: PredictionSelection) -> dict[str, RecordedValue]:
    """Every field the protocol compares, read from what the selection actually records.

    An artifact's values come from its own checksummed manifest. The committed reference run's
    come from its files and the provenance sidecar beside them, which is read and never
    written. What neither records -- the organism of the reference run, the gene vocabulary of
    anything -- stays unrecorded rather than being filled in from what everyone knows about
    K562.
    """
    m = selection.manifest
    pert = m.perturbation if m else None
    bio = m.context if m else None
    decoder = m.decoder if m else None
    context = selection.context
    kind = pert.kind if pert else "genetic"
    fields = {
        "organism": _recorded(bio.organism if bio else None),
        "cell_line": _recorded(context.cell_line),
        # The manifest's own value, not the display context's: a selection fills an absent
        # dataset in with the words "not recorded" so a reader sees something, and comparing
        # those two filled-in strings would turn two silences into a match.
        "dataset": _recorded(bio.dataset if m else context.dataset),
        "control_cell": _recorded(bio.control_cell_id if bio else None),
        "perturbation_kind": _recorded(kind),
        "perturbation_type": _recorded(context.perturbation_type),
        "perturbation_target": _recorded(context.perturbation_target),
        # A drug concentration applies only to a chemical perturbation. A duration applies to
        # any perturbation -- a knockdown is read out some time after transduction -- so an
        # absent duration is unrecorded rather than inapplicable, whatever the kind.
        "drug_concentration": _amount(
            pert.drug_concentration if pert else None,
            pert.drug_concentration_units if pert else None,
            applicable=CONCENTRATION_APPLIES.get(kind),
            kind_note=CONCENTRATION_NOTES.get(kind, "").format(kind=kind),
        ),
        "exposure_duration": _amount(
            pert.exposure_duration if pert else None,
            pert.exposure_duration_units if pert else None,
            applicable=True,
            kind_note=(
                ""
                if kind == "chemical"
                else f"A {kind} perturbation also has a duration between perturbation and "
                "readout; this prediction records none, which is not the same as there being "
                "none."
            ),
        ),
        "model_name": _recorded(m.model.name if m else selection.provenance.model_id),
        "model_revision": _recorded(m.model.revision if m else None),
        "decoding": _recorded(m.model.decoding if m else selection.provenance.decoding),
        "generation_settings": _generation_settings(m.model.generation_settings if m else None),
        "gene_vocabulary": RecordedValue(NOT_RECORDED, "not_recorded"),
        "decoded_values_representation": _recorded(
            m.decoded_values_representation
            if m
            else ("log2_fold_change" if selection.decoded_values_available else None)
        ),
        "decoder_name": _recorded(decoder.name if decoder else None),
        "decoder_revision": _recorded(decoder.revision if decoder else None),
        "baseline_semantics": _recorded(
            decoder.baseline_description
            if decoder
            else (selection.predictions.direction_reference if m is None else None)
        ),
    }
    if m is None:
        fields.update(_reference_fields(selection))
    return fields


#: Fields whose difference makes a comparison cross-context rather than matched. The
#: remaining fields are about how numbers should be read, not about the experiment.
CONDITION_FIELDS = (
    "organism",
    "cell_line",
    "dataset",
    "control_cell",
    "perturbation_kind",
    "perturbation_type",
    "perturbation_target",
    "drug_concentration",
    "exposure_duration",
    "model_name",
    "model_revision",
    "decoding",
    "generation_settings",
)

FIELD_NOTES = {
    "gene_vocabulary": (
        "The manifest schema has no field for the gene vocabulary, so this is unknown for "
        "every prediction. A symbol missing from one list cannot be told from one that "
        "prediction could not emit."
    ),
    "organism": (
        "Recorded only in an artifact manifest's biological context. The committed reference "
        "run's provenance sidecar records no organism, so it is unknown rather than assumed."
    ),
}


def compare_fields(
    left: PredictionSelection, right: PredictionSelection
) -> tuple[FieldComparison, ...]:
    """Each comparability field as match, differ or unknown.

    A match needs both sides recorded in something checksummed: a value only a source note
    asserts, or one known to be partly missing, leaves the field unknown even when the two
    strings are equal. A *difference* is reported whatever established it, because a
    documented difference is still a difference.
    """
    left_fields = comparability_fields(left)
    right_fields = comparability_fields(right)
    out = []
    for name in left_fields:
        a, b = left_fields[name], right_fields[name]
        if not a.present or not b.present:
            status: FieldStatus = "unknown"
        elif a.value != b.value:
            status = "differ"
        elif a.can_establish_a_match and b.can_establish_a_match:
            status = "match"
        else:
            status = "unknown"
        notes = [FIELD_NOTES.get(name, ""), a.note, b.note if b.note != a.note else ""]
        if status == "unknown" and a.present and b.present:
            notes.append(
                "The two values are equal, but at least one of them is not established well "
                "enough to call it a match."
            )
        out.append(
            FieldComparison(
                name,
                a.value,
                b.value,
                status,
                " ".join(n for n in notes if n),
                a.establishment,
                b.establishment,
            )
        )
    return tuple(out)


# --------------------------------------------------- what the schema represents


#: Which field of a ranked gene carries an artifact's decoded number, by what the manifest
#: says its array holds. ``expression`` is absent on purpose: with a baseline it reaches the
#: application as a residual, and without one it does not reach it at all.
SCHEMA_FIELD_BY_REPRESENTATION = {"log2_fold_change": "lfc", "residual": "residual"}


def schema_quantity(selection: PredictionSelection) -> tuple[str, str]:
    """``(field, label)`` for the decoded number the prediction schema actually carries.

    The manifest's ``decoded_values_representation`` says what is in the artifact's file; it
    is not always what reaches the application. Expression values with a recorded baseline
    arrive as a residual, and an absolute level with no baseline does not arrive at all,
    because the schema carries a log2 fold change and a residual and nothing else. ``field``
    is ``""`` when nothing arrives, and ``label`` then says what was recorded and lost.

    The same rule drives the application's Prediction tab (``app.view_models``); a test
    asserts the two agree, so they cannot drift apart.
    """
    m = selection.manifest
    if m is None:
        return ("lfc", "log2 fold change") if selection.decoded_values_available else ("", "")
    if not m.decoded_values_available:
        return "", ""
    representation = m.decoded_values_representation
    if representation in SCHEMA_FIELD_BY_REPRESENTATION:
        return SCHEMA_FIELD_BY_REPRESENTATION[representation], representation.replace("_", " ")
    if representation == "expression":
        if any(f.role == "baseline" for f in m.files):
            return "residual", "expression minus recorded baseline (residual)"
        return "", "absolute expression"
    return "", representation or ""


@dataclass(frozen=True)
class Requirement:
    """One precondition for comparing magnitudes, and whether it is satisfied."""

    name: str
    satisfied: bool
    detail: str

    def as_dict(self) -> dict:
        return {"requirement": self.name, "satisfied": self.satisfied, "detail": self.detail}


def magnitude_requirements(
    left: PredictionSelection, right: PredictionSelection, fields: tuple[FieldComparison, ...]
) -> tuple[Requirement, ...]:
    """The protocol's requirement table, evaluated for this pair.

    Units and normalization have no manifest field, so they are unsatisfiable in this phase
    and the requirement says exactly that rather than being left out. Everything else is
    checked against what is recorded, so a refused pair learns the real reason and not a
    single blanket one.
    """
    by_name = {f.field_name: f for f in fields}
    quantity = by_name["decoded_values_representation"]
    baseline = by_name["baseline_semantics"]
    decoder_name = by_name["decoder_name"]
    decoder_revision = by_name["decoder_revision"]
    conditions = [f for f in fields if f.field_name in CONDITION_FIELDS]
    unmatched = [f.field_name for f in conditions if f.status != "match"]

    both_decoded = left.decoded_values_available and right.decoded_values_available
    lost = []
    for side, selection in (("left", left), ("right", right)):
        if not selection.decoded_values_available:
            continue
        schema_field, label = schema_quantity(selection)
        if not schema_field:
            lost.append(
                f"{side} ({selection.prediction_id}) records {label or 'decoded values'} and "
                "the prediction schema does not represent it: the schema carries a log2 fold "
                "change and a residual against a baseline, and an absolute level is neither, "
                "so the recorded numbers never reach this comparison"
            )
    return (
        Requirement(
            "decoded values recorded on both sides",
            both_decoded,
            "both manifests record decoded values"
            if both_decoded
            else (
                "at least one prediction records signed tokens only, so there is no "
                "magnitude to compare"
            ),
        ),
        Requirement(
            "the recorded values reach the prediction schema",
            both_decoded and not lost,
            "both predictions' decoded values are represented in the schema this comparison reads"
            if both_decoded and not lost
            else (
                "; ".join(lost)
                if lost
                else "no decoded values are recorded, so none could reach the schema"
            ),
        ),
        Requirement(
            "same quantity",
            quantity.status == "match",
            f"decoded_values_representation: {quantity.left} vs {quantity.right} "
            f"({quantity.status})",
        ),
        Requirement(
            "documented units",
            False,
            "The manifest schema has no units field. Two artifacts can both declare "
            "log2_fold_change while one is a ratio of normalized counts and the other of raw "
            "counts, and nothing recorded distinguishes them. Unsatisfiable until such a "
            "field exists; see the Phase 6D prerequisites.",
        ),
        Requirement(
            "documented normalization",
            False,
            "The manifest schema has no normalization field, so how each array was scaled is "
            "unrecorded on both sides. Unsatisfiable until such a field exists.",
        ),
        Requirement(
            "same decoder",
            decoder_name.status == "match" and decoder_revision.status == "match",
            f"decoder name: {decoder_name.left} vs {decoder_name.right} "
            f"({decoder_name.status}); decoder revision: {decoder_revision.left} vs "
            f"{decoder_revision.right} ({decoder_revision.status}). A decoder trained on one "
            "dataset's screens says nothing about another's, so two different decoders "
            "produce numbers that are not on one scale.",
        ),
        Requirement(
            "same baseline semantics",
            baseline.status == "match",
            f"baseline description: {baseline.left!r} vs {baseline.right!r} "
            f"({baseline.status}). Free text, so equality here is string equality, not "
            "established equivalence.",
        ),
        Requirement(
            "matched biological and generation conditions",
            not unmatched,
            "every field in the recorded-condition list matches"
            if not unmatched
            else "not matched or not established: " + ", ".join(unmatched),
        ),
    )


def classify(fields: tuple[FieldComparison, ...]) -> tuple[ComparisonClass, str]:
    """Which of the protocol's comparison classes this pair falls in, and why.

    ``matched_conditions`` is a statement about *this list of recorded fields* and nothing
    else. It is not a finding that two predictions are experimentally reproducible: it says
    the fields named in ``CONDITION_FIELDS`` are recorded on both sides, established well
    enough to compare, and equal. Conditions nobody records cannot be checked by anything
    here.
    """
    conditions = [f for f in fields if f.field_name in CONDITION_FIELDS]
    differ = [f.field_name for f in conditions if f.status == "differ"]
    unknown = [f.field_name for f in conditions if f.status == "unknown"]
    if not differ and not unknown:
        return (
            "matched_conditions",
            "These recorded fields match on both sides and none is unknown: "
            + ", ".join(f.field_name for f in conditions)
            + ". That is all this class asserts. It is not independently established "
            "experimental reproducibility, and it says nothing about conditions outside that "
            "list -- including any nobody recorded. No condition was deliberately varied, so "
            "no difference between the two token lists can be attributed to one.",
        )
    if differ:
        unmatched = len(differ) + len(unknown)
        if unmatched == 1:
            attribution = (
                "That is the only field in the list that is unmatched. It is still not a "
                "one-factor design: the conditions nobody records are unchecked, so a "
                "difference between the two token lists cannot be attributed to this field "
                "either. A matched pair differing in exactly one recorded condition, with "
                "everything else recorded and equal, is a Phase 6D prerequisite."
            )
        else:
            attribution = (
                f"{unmatched} fields in the list are unmatched, so no difference between the "
                "lists can be attributed to any single one of them."
            )
        return (
            "cross_context",
            "Recorded conditions differ in: "
            + ", ".join(differ)
            + ("; and are unknown in: " + ", ".join(unknown) + ". " if unknown else ". ")
            + attribution,
        )
    return (
        "descriptive_only",
        "No recorded condition differs, but these are unknown on at least one side: "
        + ", ".join(unknown)
        + ". Unknown is not a match -- a field nobody recorded, or one only a source note "
        "asserts, cannot establish agreement -- so this is not a matched comparison; the "
        "metrics describe the two token lists and nothing else.",
    )


# --------------------------------------------------------------------------- result


@dataclass(frozen=True)
class ComparisonResult:
    """One comparison, complete and exportable. Deterministic: no clock, no randomness."""

    comparison_version: str
    config: ComparisonConfig
    left: dict
    right: dict
    metrics: TokenMetrics
    fields: tuple[FieldComparison, ...]
    classification: ComparisonClass
    classification_reason: str
    magnitude: tuple[Requirement, ...]
    limitations: tuple[str, ...] = field(default=STANDING_LIMITATIONS)

    @property
    def magnitude_available(self) -> bool:
        return all(r.satisfied for r in self.magnitude)

    def as_dict(self) -> dict:
        unmet = [r.name for r in self.magnitude if not r.satisfied]
        return {
            "comparison_version": self.comparison_version,
            "protocol": "docs/phase6c/comparison-protocol.md",
            "configuration": self.config.as_dict(),
            "metric_definitions": METRIC_DEFINITIONS,
            "left": self.left,
            "right": self.right,
            "classification": {
                "class": self.classification,
                "reason": self.classification_reason,
            },
            "context_differences": [f.as_dict() for f in self.fields],
            "metrics": self.metrics.as_dict(),
            "quantitative_magnitude_comparison": (
                {"available": True, "requirements": [r.as_dict() for r in self.magnitude]}
                if self.magnitude_available
                else {
                    "available": False,
                    "kind": "not_licensed",
                    "reason": (
                        "Comparability of the decoded numbers is not documented. Unmet "
                        "requirements: " + "; ".join(unmet) + "."
                    ),
                    "requirements": [r.as_dict() for r in self.magnitude],
                }
            ),
            "limitations": list(self.limitations),
        }

    def to_json(self) -> str:
        """Stable JSON: indented, newline-terminated, and the same bytes every time."""
        return json.dumps(self.as_dict(), indent=2) + "\n"


METRIC_DEFINITIONS = {
    "jaccard_similarity": "|shared symbols| / |union of symbols|; undefined when both lists "
    "are empty.",
    "top_k_overlap": "Symbols shared between each list's own first k by rank, over a "
    "denominator of min(k, len(left), len(right)). Each prefix is cut at k or at its list's "
    "own length, so the two prefixes may differ in length; both lengths are reported, the "
    "shorter list is never padded, and there is no single effective k when they differ.",
    "signed_token_agreement": "Among shared symbols, how many carry the same sign in both "
    "lists and how many carry opposite signs. A string comparison, not a biological claim.",
    "rank_differences": "For each shared symbol, right rank minus left rank, each rank taken "
    "within its own full list.",
    "mean_absolute_rank_difference": "Mean of |right rank - left rank| over shared symbols; "
    "undefined when none are shared.",
    "spearman_rank_correlation": "Pearson correlation of the two within-shared rank "
    "orderings; defined for at least two shared genes, reported with that count, and with no "
    "significance test.",
    "biological_directional_agreement": "Never reported. See its reason field.",
    "establishment": "Per comparability value: recorded (in a checksummed manifest, or a "
    "committed run's files and provenance sidecar), documented (a source note asserts it and "
    "nothing here can check it against the run), partial, not_recorded or not_applicable. "
    "Only recorded and not_applicable values can establish that two fields match; any value "
    "can establish that they differ.",
}


def _describe(selection: PredictionSelection) -> dict:
    """One side's identity and complete recorded context, as the result carries it."""
    schema_field, schema_label = schema_quantity(selection)
    return {
        "prediction_id": selection.prediction_id,
        "label": selection.label,
        "origin": selection.origin,
        "identity": selection.identity,
        "cache_digest": selection.cache_digest(),
        "synthetic": selection.synthetic,
        "synthetic_note": (selection.manifest.synthetic_note if selection.manifest else ""),
        "token_count": len(selection.predictions.genes),
        "ranked_tokens": [t.signed for t in _tokens_of(selection)],
        "decoded_values_available": selection.decoded_values_available,
        "schema_quantity": {
            "field": schema_field,
            "label": schema_label,
            "represented_in_schema": bool(schema_field),
        },
        "direction_reference": selection.predictions.direction_reference,
        "direction_reference_known": selection.direction_reference_known,
        "experimental_context": selection.context.model_dump(),
        "provenance": selection.provenance.model_dump(),
        "comparability_fields": {
            name: value.as_dict() for name, value in comparability_fields(selection).items()
        },
        "scientific_limitations": list(selection.limitations),
    }


def compare_selections(
    left: PredictionSelection,
    right: PredictionSelection,
    config: ComparisonConfig = ComparisonConfig(),
) -> ComparisonResult:
    """Compare two verified selections. The only entry point a caller needs.

    Both arguments must already have been verified by ``prediction_selection``; nothing here
    loads, re-checks or repairs an artifact, and comparing a prediction with itself is allowed
    and reported as such rather than refused.
    """
    for side, selection in (("left", left), ("right", right)):
        if not isinstance(selection, PredictionSelection):
            raise ComparisonError(
                f"the {side} argument is {type(selection).__name__}, not a verified "
                "PredictionSelection; this module compares selections that something else "
                "has already verified"
            )
    if not isinstance(config, ComparisonConfig):
        raise ComparisonError(f"config is {type(config).__name__}, not a ComparisonConfig")
    fields = compare_fields(left, right)
    classification, reason = classify(fields)
    limitations = list(STANDING_LIMITATIONS)
    metrics = token_metrics(_tokens_of(left), _tokens_of(right), config)
    if left.identity == right.identity:
        limitations.append(
            "The two selections are the same prediction: every metric below is a "
            "self-comparison and describes nothing about agreement between predictions."
        )
    if 0 < metrics.shared_count < config.small_sample_shared:
        limitations.append(
            f"Only {metrics.shared_count} gene(s) are shared, so the rank correlation is "
            "dominated by sampling; at two shared genes it can only be +1 or -1 and carries "
            "no information."
        )
    if not isinstance(metrics.top_k, Unavailable) and any(o.asymmetric for o in metrics.top_k):
        limitations.append(
            "At least one top-k cut-off compared prefixes of different lengths, because one "
            "prediction is shorter than the other. There is no single depth at which those "
            "overlaps were measured; each reports both prefix lengths."
        )
    if left.synthetic or right.synthetic:
        limitations.append(
            "SYNTHETIC FIXTURE: at least one side is a labelled test fixture with invented "
            "numbers. This comparison is an engineering demonstration and is not evidence "
            "about any gene."
        )
    return ComparisonResult(
        comparison_version=COMPARISON_VERSION,
        config=config,
        left=_describe(left),
        right=_describe(right),
        metrics=metrics,
        fields=fields,
        classification=classification,
        classification_reason=reason,
        magnitude=magnitude_requirements(left, right, fields),
        limitations=tuple(limitations),
    )
