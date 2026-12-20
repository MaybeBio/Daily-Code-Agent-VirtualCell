"""T2 — the provenance declaration rules."""

from __future__ import annotations

from dataclasses import FrozenInstanceError
from datetime import date

import pytest

from chipsim_transport.provenance import (
    Kind,
    Provenance,
    ProvenanceError,
    assumed,
    cited,
    derived,
)

RETRIEVED = date(2026, 12, 18)


def test_cited_with_quote_and_date_is_valid() -> None:
    p = cited("TDC Caco2_Wang", quote="Y is log10 Papp in cm/s", retrieved=RETRIEVED)
    assert p.kind is Kind.CITED
    assert p.is_sourced


def test_derived_is_sourced_too() -> None:
    assert derived("TDC Caco2_Wang", quote="range -7.76..-3.51", retrieved=RETRIEVED).is_sourced


def test_assumed_with_width_is_valid() -> None:
    p = assumed("A&D D-3", width="order of magnitude")
    assert p.kind is Kind.ASSUMED
    assert not p.is_sourced


def test_cited_without_quote_is_refused() -> None:
    # The core rule: a citation nobody can check is indistinguishable from an
    # invented one.
    with pytest.raises(ProvenanceError, match="verbatim quote"):
        Provenance(kind=Kind.CITED, source="TDC", retrieved=RETRIEVED)


def test_cited_without_retrieval_date_is_refused() -> None:
    with pytest.raises(ProvenanceError, match="retrieval date"):
        Provenance(kind=Kind.CITED, source="TDC", quote="something")


def test_assumed_with_quote_is_refused() -> None:
    # The inverse rule, and the one that matters most: this is how an assumption
    # launders itself into looking sourced.
    with pytest.raises(ProvenanceError, match="laundering"):
        Provenance(kind=Kind.ASSUMED, source="A&D", quote="a quote", width="+/- 1")


def test_assumed_without_width_is_refused() -> None:
    with pytest.raises(ProvenanceError, match="stated width"):
        Provenance(kind=Kind.ASSUMED, source="A&D")


def test_sourced_value_may_not_carry_a_width() -> None:
    with pytest.raises(ProvenanceError, match="width"):
        Provenance(
            kind=Kind.CITED,
            source="TDC",
            quote="q",
            retrieved=RETRIEVED,
            width="+/- 1",
        )


@pytest.mark.parametrize("blank", ["", "   "])
def test_blank_source_is_refused_for_every_kind(blank: str) -> None:
    with pytest.raises(ProvenanceError, match="source"):
        Provenance(kind=Kind.ASSUMED, source=blank, width="w")
    with pytest.raises(ProvenanceError, match="source"):
        Provenance(kind=Kind.CITED, source=blank, quote="q", retrieved=RETRIEVED)


def test_provenance_is_frozen() -> None:
    # A provenance that can be edited after the fact is one a later step can
    # quietly upgrade from assumed to cited.
    p = assumed("A&D", width="w")
    with pytest.raises(FrozenInstanceError):
        p.kind = Kind.CITED  # type: ignore[misc]


def test_validate_is_automatic_on_construction() -> None:
    # Callers must not have to remember to call validate().
    with pytest.raises(ProvenanceError):
        Provenance(kind=Kind.CITED, source="TDC")
