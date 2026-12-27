"""M1 human-input contracts — build-plan S13, S14, T21, T24, T28.

**T20, T21 and T28 are human-owned and ABSENT.** Nothing here fabricates a θ value, a
transport prior or a published transport measurement: every assertion runs against
tests/fixtures/, whose contents are FIXTURE-prefixed sentinels with no physical meaning.

Each test below names the property it protects rather than the line of code that
happens to implement it. That is the Stage 1 closure's mechanism applied in advance: a
fix verified against the thing that was changed, instead of against the property the
claim names, is how nine defects arrived and six of them arrived through repair.
"""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from chipsim.harmonize.reference_compounds import (
    MAX_REFERENCE_ENTRIES,
    MIN_REFERENCE_ENTRIES,
    REFERENCE_COLUMNS,
    ReferenceCompoundError,
    load_reference_compounds,
)
from chipsim.transport import prior as prior_mod
from chipsim.transport import theta as theta_mod
from chipsim.transport.prior import (
    PRIOR_NAMES,
    TransportPrior,
    TransportPriorError,
    TransportPriorSourceError,
)
from chipsim.transport.theta import (
    FIELD_NAMES,
    S6_FORBIDDEN_RELPATHS,
    ThetaConfig,
    ThetaError,
    ThetaSourceError,
    ThetaTemplateError,
)

PROJECT_ROOT = Path(__file__).resolve().parent.parent
FIXTURES = PROJECT_ROOT / "tests" / "fixtures"


# --------------------------------------------------------------------------- #
# T24 · θ container and validator
# --------------------------------------------------------------------------- #


def test_t24_loads_a_complete_fixture_with_every_field_accessible_by_name():
    cfg = ThetaConfig.load(FIXTURES / "theta_priors_complete.yaml")
    assert tuple(cfg.entries) == FIELD_NAMES
    for name in FIELD_NAMES:
        assert cfg.value(name) is not None
        assert cfg.unit(name) == theta_mod._BY_NAME[name].unit


def test_t24_load_is_idempotent():
    """Two loads of one file agree. The done-condition says idempotent, so assert it."""
    path = FIXTURES / "theta_priors_complete.yaml"
    first, second = ThetaConfig.load(path), ThetaConfig.load(path)
    assert {k: dict(v) for k, v in first.entries.items()} == {
        k: dict(v) for k, v in second.entries.items()
    }


def test_t24_raises_when_a_field_has_neither_citation_nor_assumed():
    """T24's central refusal, and the only reason this validator exists."""
    with pytest.raises(ThetaSourceError, match="strain_pct"):
        ThetaConfig.load(FIXTURES / "theta_priors_unsourced.yaml")


def test_t24_rejects_a_unit_the_schema_does_not_declare():
    with pytest.raises(ThetaError, match="declares unit 'mm'"):
        ThetaConfig.load(FIXTURES / "theta_priors_wrong_unit.yaml")


def test_t24_rejects_an_empty_value_even_when_flagged_assumed():
    """`assumed` states where a number came from; it does not excuse its absence."""
    with pytest.raises(ThetaError, match="empty `value`"):
        ThetaConfig.load(FIXTURES / "theta_priors_empty_value.yaml")


def test_t24_rejects_a_missing_field():
    with pytest.raises(ThetaError, match="missing θ field"):
        ThetaConfig.load(FIXTURES / "theta_priors_missing_field.yaml")


def test_t24_rejects_a_misspelled_key_rather_than_ignoring_it():
    """A permissive loader drops `citaton:` and reads the field as uncited-but-fine."""
    with pytest.raises(ThetaError, match="unknown key"):
        ThetaConfig.load(FIXTURES / "theta_priors_misspelled_key.yaml")


def test_t24_rejects_a_quoted_number():
    doc = yaml.safe_load((FIXTURES / "theta_priors_complete.yaml").read_text())
    doc["theta"]["membrane_um"]["value"] = "1.0"
    tmp = FIXTURES.parent / "_tmp_theta_quoted.yaml"
    tmp.write_text(yaml.safe_dump(doc))
    try:
        with pytest.raises(ThetaError, match="expects a number"):
            ThetaConfig.load(tmp)
    finally:
        tmp.unlink()


def test_t24_rejects_a_truthy_string_as_the_assumed_flag(tmp_path):
    """`assumed: "yes"` is truthy in Python and would silence the guard everywhere."""
    doc = yaml.safe_load((FIXTURES / "theta_priors_unsourced.yaml").read_text())
    doc["theta"]["strain_pct"]["assumed"] = "yes"
    path = tmp_path / "theta.yaml"
    path.write_text(yaml.safe_dump(doc))
    with pytest.raises(ThetaError, match="must be true or false"):
        ThetaConfig.load(path)


def test_t24_counts_cited_and_assumed_fields_without_asserting_a_ratio():
    """Two of six assumed is a stated limitation, not a failure. Report, never gate."""
    cfg = ThetaConfig.load(FIXTURES / "theta_priors_complete.yaml")
    assert cfg.cited_count + cfg.assumed_count == len(FIELD_NAMES)
    assert set(cfg.assumed_fields()) <= set(FIELD_NAMES)


def test_t24_config_is_frozen_and_its_entries_are_read_only():
    """The fit must not be able to adjust the prior it was handed."""
    cfg = ThetaConfig.load(FIXTURES / "theta_priors_complete.yaml")
    with pytest.raises(TypeError):
        cfg.entries["membrane_um"]["value"] = 999  # type: ignore[index]
    assert cfg.value("membrane_um") != 999


def test_the_guard_the_decision_ledger_cites_exists_under_that_name():
    """The HACP ledger and the Stage 1 paper both cite `_require_sourced_theta`.

    A rule cited by a published document and absent from the code is the pinning defect
    the Stage 1 closure is about, so the name is asserted here, not assumed.
    """
    assert callable(theta_mod._require_sourced_theta)
    assert theta_mod.require_sourced_theta is theta_mod._require_sourced_theta


# --------------------------------------------------------------------------- #
# S13 · θ scaffold
# --------------------------------------------------------------------------- #


def test_s13_scaffold_parses_with_exactly_the_six_fields_empty_and_assumed():
    doc = yaml.safe_load((PROJECT_ROOT / theta_mod.THETA_SCAFFOLD_RELPATH).read_text())
    assert tuple(doc["theta"]) == FIELD_NAMES
    for name, entry in doc["theta"].items():
        assert entry["value"] is None, f"{name} ships a value"
        assert entry["citation"] is None, f"{name} ships a citation"
        assert entry["assumed"] is True, f"{name} does not start assumed"


@pytest.mark.parametrize("relpath", [p.as_posix() for p in S6_FORBIDDEN_RELPATHS])
def test_s13_reasserts_the_s6_invariant(relpath):
    """Asserted at the task that could cause the regression, not only at S6's own test."""
    assert not (PROJECT_ROOT / relpath).exists(), (
        f"{relpath} exists — it is human-owned and no agent may create it"
    )


def test_s13_writer_refuses_the_path_s6_guards(tmp_path):
    target = tmp_path / "configs" / "theta_priors.yaml"
    with pytest.raises(ThetaTemplateError, match="human-owned"):
        theta_mod.write_theta_scaffold(target)
    assert not target.exists()


def test_s13_writer_refuses_to_blank_a_filled_file(tmp_path):
    """Defect 22's failure mode: a re-emit that destroys human work with no error."""
    target = tmp_path / "theta_priors.yaml"
    target.write_text((FIXTURES / "theta_priors_complete.yaml").read_text())
    before = target.read_text()
    with pytest.raises(ThetaTemplateError, match="already carries filled"):
        theta_mod.write_theta_scaffold(target)
    assert target.read_text() == before


def test_s13_writer_overwrites_an_untouched_scaffold():
    """The legitimate case: regenerating a template nobody has started."""
    import tempfile

    with tempfile.TemporaryDirectory() as d:
        target = Path(d) / "scaffold.yaml"
        theta_mod.write_theta_scaffold(target)
        theta_mod.write_theta_scaffold(target)  # no force needed: nothing was filled
        assert yaml.safe_load(target.read_text())["theta"]["porosity"]["value"] is None


def test_s13_scaffold_carries_no_number_at_all():
    """An agent-written number in a θ file is prohibition (1). Check the bytes."""
    text = theta_mod.theta_scaffold_text()
    body = "\n".join(line for line in text.splitlines() if not line.lstrip().startswith("#"))
    doc = yaml.safe_load(body)

    def numeric_leaves(node):
        if isinstance(node, dict):
            for v in node.values():
                yield from numeric_leaves(v)
        elif isinstance(node, list):
            for v in node:
                yield from numeric_leaves(v)
        elif isinstance(node, (int, float)) and not isinstance(node, bool):
            yield node

    assert list(numeric_leaves(doc)) == []


# --------------------------------------------------------------------------- #
# T28 · transport prior
# --------------------------------------------------------------------------- #


def test_t28_loads_a_complete_fixture():
    p = TransportPrior.load(FIXTURES / "transport_prior_complete.yaml")
    assert tuple(p.entries) == PRIOR_NAMES
    assert p.is_assumed("k_sink_prior") and not p.is_assumed("alpha_prior")


def test_t28_raises_when_an_entry_is_neither_cited_nor_assumed():
    with pytest.raises(TransportPriorSourceError, match="k_sink_prior"):
        TransportPrior.load(FIXTURES / "transport_prior_unsourced.yaml")


def test_t28_rejects_a_zero_width_prior():
    """sigma_log = 0 fixes the parameter instead of prioring it."""
    with pytest.raises(TransportPriorError, match="must be positive"):
        TransportPrior.load(FIXTURES / "transport_prior_zero_width.yaml")


def test_t28_rejects_a_file_carrying_only_one_prior(tmp_path):
    doc = yaml.safe_load((FIXTURES / "transport_prior_complete.yaml").read_text())
    del doc["k_sink_prior"]
    path = tmp_path / "prior.yaml"
    path.write_text(yaml.safe_dump(doc))
    with pytest.raises(TransportPriorError, match="missing"):
        TransportPrior.load(path)


def test_s14_scaffold_parses_with_exactly_two_entries_both_assumed():
    doc = yaml.safe_load((PROJECT_ROOT / prior_mod.PRIOR_SCAFFOLD_RELPATH).read_text())
    assert tuple(doc) == PRIOR_NAMES
    for name, entry in doc.items():
        assert entry["mean_log"] is None and entry["sigma_log"] is None, name
        assert entry["assumed"] is True, name


# --------------------------------------------------------------------------- #
# T21 · M1 reference compounds
# --------------------------------------------------------------------------- #


def test_t21_accepts_the_happy_fixture():
    frame = load_reference_compounds(FIXTURES / "m1_reference_compounds.yaml")
    assert MIN_REFERENCE_ENTRIES <= len(frame) <= MAX_REFERENCE_ENTRIES
    assert list(frame.columns) == list(REFERENCE_COLUMNS)


def test_t21_rejects_too_few_entries():
    with pytest.raises(ReferenceCompoundError, match="T21 requires"):
        load_reference_compounds(FIXTURES / "m1_reference_compounds_too_few.yaml")


def test_t21_rejects_a_duplicate_key():
    with pytest.raises(ReferenceCompoundError, match="repeats canonical_inchikey"):
        load_reference_compounds(FIXTURES / "m1_reference_compounds_duplicate_key.yaml")


def test_t21_rejects_an_empty_evidence_doi():
    with pytest.raises(ReferenceCompoundError, match="empty `evidence_doi`"):
        load_reference_compounds(FIXTURES / "m1_reference_compounds_missing_doi.yaml")


def test_t21_does_not_require_roster_membership_by_default():
    """The plan's scope note: T21 is an INDEPENDENT yardstick, not a roster subset.

    Requiring membership would quietly make the M1 gate check the model against a
    subset of the thing being tested.
    """
    frame = load_reference_compounds(FIXTURES / "m1_reference_compounds.yaml", roster_keys=set())
    assert frame["in_roster"].eq(False).all()


def test_t21_enforces_roster_membership_only_when_asked():
    with pytest.raises(ReferenceCompoundError, match="outside T18's roster"):
        load_reference_compounds(
            FIXTURES / "m1_reference_compounds.yaml",
            roster_keys=set(),
            require_in_roster=True,
        )


def test_t21_strips_before_the_duplicate_check(tmp_path):
    """S11a's lesson: validating the stripped form while keying on the raw one lets
    " AAA" evade a duplicate check against "AAA" and then fail every join."""
    doc = yaml.safe_load((FIXTURES / "m1_reference_compounds.yaml").read_text())
    doc["compounds"][1]["canonical_inchikey"] = (
        "  " + doc["compounds"][0]["canonical_inchikey"] + "  "
    )
    path = tmp_path / "ref.yaml"
    path.write_text(yaml.safe_dump(doc))
    with pytest.raises(ReferenceCompoundError, match="repeats canonical_inchikey"):
        load_reference_compounds(path)


# --------------------------------------------------------------------------- #
# Sourcing worksheet · the "unbacked data cannot be used" rule, mechanized
# --------------------------------------------------------------------------- #


def _row(**kw):
    base = {"field": "flow_ul_min", "needs": "x", "unit": "uL/min"}
    base.update(kw)
    return {"worksheet": {"theta": [base]}}


def _write(tmp_path, doc):
    path = tmp_path / "worksheet.yaml"
    path.write_text(yaml.safe_dump(doc))
    return path


def test_sourcing_accepts_an_empty_row(tmp_path):
    """An unfinished worksheet is the honest state of work whose sources are unreachable.

    Failing on it would push whoever holds it to fill the rows from whatever is to hand, which
    is the outcome the whole rule exists to prevent. Asserted on a fixture rather than on the
    live worksheet, so that filling the live one in does not break this property.
    """
    from chipsim.transport.sourcing import load_sourcing_worksheet

    doc = {"worksheet": {"theta": [{"field": "flow_ul_min", "needs": "x", "unit": "uL/min"}]}}
    w = load_sourcing_worksheet(_write(tmp_path, doc))
    assert w["theta"][0].get("value") is None


def _live_worksheet():
    from chipsim.transport.sourcing import load_sourcing_worksheet

    return load_sourcing_worksheet(
        PROJECT_ROOT.parent.parent
        / "airdlc/context/lung-on-chipsim/experiment-setup/sourcing-worksheet.yaml"
    )


def test_the_live_worksheet_validates_and_covers_every_theta_field():
    """The live worksheet is checked as a worksheet, not frozen as a snapshot.

    It is expected to gain values over time, so this asserts what must hold at every stage: it
    still passes the backing rule, and it still carries a row per theta field the fit reads. A
    test asserting the values were empty would fail the moment the sourcing work succeeded,
    which is a test measuring the wrong thing.
    """
    from chipsim.transport.sourcing import completion_report

    w = _live_worksheet()
    assert [r["field"] for r in w["theta"]] == list(FIELD_NAMES)
    theta = completion_report(w)["theta"]
    assert theta["rows"] == len(FIELD_NAMES)
    assert theta["cited"] + theta["derived"] + theta["assumed"] + theta["empty"] == theta["rows"]


def test_the_live_worksheet_leaves_the_k_sink_prior_empty_on_evidential_grounds():
    """The cited source says a single first-order loss constant cannot represent device loss.

    Those rows must therefore stay EMPTY rather than carry a fitted constant, and the reason
    must travel with the row. This test exists because the tempting failure is to fill them
    later for completeness and lose the reason.
    """
    k_sink = [r for r in _live_worksheet()["transport_prior"] if r["field"].startswith("k_sink")]
    assert k_sink, "the k_sink rows must exist, so that their emptiness is visible"
    for row in k_sink:
        assert row.get("value") is None, (
            "a k_sink value appeared. The source that measured device loss states a single "
            "constant will not capture it; filling this needs a model decision first."
        )
        # Every empty row must say WHY, in its note or its source. An empty row with no stated
        # reason is indistinguishable from unfinished work, and these rows are a decision.
        assert (row.get("note") or "").strip() or (row.get("source") or "").strip(), (
            f"{row['field']} is empty with no stated reason"
        )
    # And the evidential reason itself must appear somewhere in the group, in the source's own
    # terms, so that a later reader cannot mistake the gap for a sourcing failure.
    stated = " ".join((r.get("note") or "") + (r.get("source") or "") for r in k_sink)
    assert "single constant" in stated, (
        "the k_sink rows are empty because a cited source says a single constant cannot "
        "represent device loss; that reason must be recorded with the rows"
    )


def test_sourcing_refuses_a_value_with_no_quote(tmp_path):
    """The central rule: a row may be empty, but may not be filled without its backing."""
    from chipsim.transport.sourcing import SourcingError, load_sourcing_worksheet

    doc = _row(value=1.0, provenance="cited", doi="10.0000/x", doi_confirmed=True)
    with pytest.raises(SourcingError, match="empty `quote`"):
        load_sourcing_worksheet(_write(tmp_path, doc))


def test_sourcing_refuses_a_value_with_no_doi(tmp_path):
    from chipsim.transport.sourcing import SourcingError, load_sourcing_worksheet

    doc = _row(value=1.0, provenance="cited", quote="the channel was perfused", doi_confirmed=True)
    with pytest.raises(SourcingError, match="empty `doi`"):
        load_sourcing_worksheet(_write(tmp_path, doc))


def test_sourcing_refuses_an_unconfirmed_doi(tmp_path):
    """A DOI from a search summary is the fabricated citation this project refuses."""
    from chipsim.transport.sourcing import SourcingError, load_sourcing_worksheet

    doc = _row(value=1.0, provenance="cited", quote="q", doi="10.0000/x")
    with pytest.raises(SourcingError, match="doi_confirmed"):
        load_sourcing_worksheet(_write(tmp_path, doc))


def test_sourcing_refuses_a_filled_row_with_no_provenance_class(tmp_path):
    from chipsim.transport.sourcing import SourcingError, load_sourcing_worksheet

    doc = _row(value=1.0, quote="q", doi="10.0000/x", doi_confirmed=True)
    with pytest.raises(SourcingError, match="must declare one of"):
        load_sourcing_worksheet(_write(tmp_path, doc))


def test_sourcing_requires_the_derivation_for_a_derived_value(tmp_path):
    """The derived number appears in no source, so the arithmetic is all a reader can check."""
    from chipsim.transport.sourcing import SourcingError, load_sourcing_worksheet

    doc = _row(
        value=0.4,
        provenance="derived",
        quote="pores were 10 um",
        doi="10.0000/x",
        doi_confirmed=True,
    )
    with pytest.raises(SourcingError, match="no `derivation`"):
        load_sourcing_worksheet(_write(tmp_path, doc))


def test_sourcing_requires_a_width_for_an_assumed_value(tmp_path):
    from chipsim.transport.sourcing import SourcingError, load_sourcing_worksheet

    doc = _row(value=0.4, provenance="assumed")
    with pytest.raises(SourcingError, match="no `assumed_width`"):
        load_sourcing_worksheet(_write(tmp_path, doc))


def test_sourcing_refuses_an_assumed_value_that_quotes_a_source(tmp_path):
    """Quoting a source for a value you are calling unsourced misrepresents both."""
    from chipsim.transport.sourcing import SourcingError, load_sourcing_worksheet

    doc = _row(value=0.4, provenance="assumed", assumed_width="0.3-0.5", quote="q")
    with pytest.raises(SourcingError, match="carries a `quote`"):
        load_sourcing_worksheet(_write(tmp_path, doc))


def test_sourcing_accepts_a_properly_backed_row(tmp_path):
    from chipsim.transport.sourcing import completion_report, load_sourcing_worksheet

    doc = _row(
        value=1.0,
        provenance="cited",
        quote="FIXTURE: the channel was perfused at 1 unit per minute",
        doi="10.0000/chipsim.fixture.sourcing",
        doi_confirmed=True,
    )
    w = load_sourcing_worksheet(_write(tmp_path, doc))
    assert completion_report(w)["theta"] == {
        "rows": 1,
        "filled": 1,
        "empty": 0,
        "cited": 1,
        "derived": 0,
        "assumed": 0,
    }


def test_sourcing_rejects_an_unknown_key(tmp_path):
    from chipsim.transport.sourcing import SourcingError, load_sourcing_worksheet

    doc = _row(valeu=1.0)
    with pytest.raises(SourcingError, match="unknown key"):
        load_sourcing_worksheet(_write(tmp_path, doc))


# --- S14's writer and validator, which had no tests at all until 2026-11-09 ---------------
# theta's equivalents were each pinned; the prior's were not. `prior.write_scaffold`,
# `prior.scaffold_text`, the "already carries filled prior entries" refusal and the
# unknown-key branch were all unexercised, so defect 22's failure mode was guarded on one
# side of a symmetric pair and unguarded on the other. The asymmetry is the finding.


def _filled_prior_file(tmp_path: Path) -> Path:
    """A prior file carrying real human content, written through the real writer."""
    target = tmp_path / "transport_prior.yaml"
    prior_mod.write_prior_scaffold(target)
    target.write_text(
        target.read_text()
        .replace("mean_log:", "mean_log: -1.2")
        .replace("citation:", "citation: doi:10.1234/example"),
        encoding="utf-8",
    )
    return target


def test_s14_writer_refuses_to_blank_a_filled_prior_file(tmp_path: Path):
    target = _filled_prior_file(tmp_path)
    before = target.read_bytes()
    with pytest.raises(prior_mod.TransportPriorTemplateError, match="already carries filled"):
        prior_mod.write_prior_scaffold(target)
    assert target.read_bytes() == before, "the refusal must not have written anything"


def test_s14_writer_blanks_a_filled_prior_file_only_on_explicit_force(tmp_path: Path):
    target = _filled_prior_file(tmp_path)
    prior_mod.write_prior_scaffold(target, force=True)
    assert "mean_log: -1.2" not in target.read_text()


def test_s14_writer_re_emits_a_blank_scaffold_without_force(tmp_path: Path):
    """The one legitimate overwrite: nothing was filled, so nothing can be destroyed."""
    target = tmp_path / "blank.yaml"
    prior_mod.write_prior_scaffold(target)
    prior_mod.write_prior_scaffold(target)


def test_s14_rejects_a_misspelled_key_rather_than_ignoring_it(tmp_path: Path):
    """`citaton:` must not pass for a citation — theta's own message names this hazard."""
    target = tmp_path / "typo.yaml"
    target.write_text(
        "alpha_prior:\n  mean_log: -1.0\n  sigma_log: 0.5\n  citaton: doi:10.1/x\n"
        "  assumed: false\nk_sink_prior:\n  mean_log: -2.0\n  sigma_log: 0.5\n"
        "  citation: doi:10.1/y\n  assumed: false\n",
        encoding="utf-8",
    )
    with pytest.raises(TransportPriorError, match="unknown key"):
        TransportPrior.load(target)


def test_neither_transport_writer_judges_the_other_schema_blank(tmp_path: Path):
    """Each writer used to treat the OTHER's FILLED file as empty and destroy it.

    Measured 2026-11-08, both directions: theta's check reads `doc.get("theta")`, so a
    prior file (top level `alpha_prior:`) scored blank; the prior's check looks for
    `mean_log`/`sigma_log`/`citation` per entry, so a theta file (`value:`/`unit:`) scored
    blank. Each then overwrote the other's literature work with no error — defect 22's
    failure mode reached through the sibling's schema rather than through a re-emit.
    """
    prior_file = _filled_prior_file(tmp_path)
    with pytest.raises(ThetaTemplateError):
        theta_mod.write_theta_scaffold(prior_file)
    assert "mean_log: -1.2" in prior_file.read_text()

    theta_file = tmp_path / "theta.yaml"
    theta_mod.write_theta_scaffold(theta_file)
    theta_file.write_text(
        theta_file.read_text()
        .replace("value:", "value: 3.4")
        .replace("citation:", "citation: doi:10.1234/other"),
        encoding="utf-8",
    )
    with pytest.raises(prior_mod.TransportPriorTemplateError):
        prior_mod.write_prior_scaffold(theta_file)
    assert "value: 3.4" in theta_file.read_text()
