"""Provenance — the project's integrity model, in types.

The standing constraint this implements (repository `CLAUDE.md`, and the PVR's
"Standing scientific constraints"):

    No coding agent writes a biological number. Every filled row declares
    `cited`, `derived` or `assumed`; `cited`/`derived` need a verbatim quote and
    a confirmed source; `assumed` needs a stated width and must carry no quote.

The reason the quote/width rules are *inverted* between the classes is the whole
point, and it is worth stating because it looks like fussiness until it bites:

* A `cited` or `derived` value claims to come from somewhere. The verbatim quote
  is what lets a reviewer check that claim without trusting the writer. A cited
  value with no quote is indistinguishable from an invented one -- and, as
  `CLAUDE.md` puts it, *a fabricated citation passes every schema check ever
  written*. The quote does not prove honesty; it makes dishonesty checkable.

* An `assumed` value claims the opposite: that nobody measured this and we chose
  it. Attaching a quote to an assumption is how an assumption launders itself
  into looking sourced. So a quote on an `assumed` row is not merely unnecessary,
  it is the specific failure mode, and it is refused. What an assumption owes
  instead is its *width* -- how wrong it might be -- because a point assumption
  with no stated width cannot be propagated into any honest uncertainty.
"""

from __future__ import annotations

from dataclasses import dataclass
from datetime import date
from enum import StrEnum


class ProvenanceError(ValueError):
    """A value's provenance declaration is incomplete or self-contradictory."""


class Kind(StrEnum):
    """How a value came to be known."""

    CITED = "cited"
    """Read from a source, as the source states it."""

    DERIVED = "derived"
    """Computed from cited values by a stated transformation."""

    ASSUMED = "assumed"
    """Chosen by us because nobody measured it. Owes a width, never a quote."""


#: The classes that make an external claim and therefore owe evidence.
SOURCED_KINDS = frozenset({Kind.CITED, Kind.DERIVED})


@dataclass(frozen=True)
class Provenance:
    """Where a single value came from.

    Frozen on purpose: a provenance that can be edited after the fact is a
    provenance a later step can quietly upgrade from `assumed` to `cited`.
    """

    kind: Kind
    source: str
    """DOI, URL or dataset name. Required for every kind -- an assumption still
    has to say which document or decision it belongs to."""

    quote: str | None = None
    """Verbatim text supporting the value. Required for cited/derived,
    forbidden for assumed."""

    width: str | None = None
    """Stated uncertainty, e.g. "+/- 0.5 log units" or "order of magnitude".
    Required for assumed."""

    retrieved: date | None = None
    """When the source was read. Required for cited/derived: a URL without a
    retrieval date cannot be checked against what it said at the time."""

    def __post_init__(self) -> None:
        self.validate()

    def validate(self) -> None:
        """Raise `ProvenanceError` unless this declaration is complete.

        Called automatically on construction, so an invalid `Provenance` cannot
        exist -- callers never have to remember to validate.
        """
        if not self.source or not self.source.strip():
            raise ProvenanceError(
                f"{self.kind} provenance needs a source; an unattributed value is "
                "exactly what the standing constraint forbids"
            )

        if self.kind in SOURCED_KINDS:
            if not self.quote or not self.quote.strip():
                raise ProvenanceError(
                    f"{self.kind} provenance from {self.source!r} needs a verbatim quote: "
                    "without one, a reviewer cannot tell a real citation from an invented "
                    "one, and a fabricated citation passes every schema check ever written"
                )
            if self.retrieved is None:
                raise ProvenanceError(
                    f"{self.kind} provenance from {self.source!r} needs a retrieval date: "
                    "a source without one cannot be checked against what it said at the time"
                )
            if self.width is not None:
                raise ProvenanceError(
                    f"{self.kind} provenance from {self.source!r} carries a width; width "
                    "states the uncertainty of an assumption, not of a sourced value"
                )
        else:  # Kind.ASSUMED
            if self.quote is not None:
                raise ProvenanceError(
                    f"assumed provenance from {self.source!r} carries a quote. An "
                    "assumption with a quote is an assumption laundering itself as "
                    "sourced -- declare it cited/derived, or drop the quote"
                )
            if not self.width or not self.width.strip():
                raise ProvenanceError(
                    f"assumed provenance from {self.source!r} needs a stated width: a "
                    "point assumption with no width cannot be propagated into any "
                    "honest uncertainty"
                )

    @property
    def is_sourced(self) -> bool:
        """True when this value makes a checkable external claim."""
        return self.kind in SOURCED_KINDS


def cited(source: str, quote: str, retrieved: date) -> Provenance:
    """A value read from a source, as the source states it."""
    return Provenance(kind=Kind.CITED, source=source, quote=quote, retrieved=retrieved)


def derived(source: str, quote: str, retrieved: date) -> Provenance:
    """A value computed from cited values by a stated transformation."""
    return Provenance(kind=Kind.DERIVED, source=source, quote=quote, retrieved=retrieved)


def assumed(source: str, width: str) -> Provenance:
    """A value we chose, with how wrong it might be."""
    return Provenance(kind=Kind.ASSUMED, source=source, width=width)
