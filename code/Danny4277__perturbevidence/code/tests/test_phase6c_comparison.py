"""Phase 6C: comparing two verified predictions.

The metric tests use hand-calculated expected values, written out in each test's comment, so
that they check the arithmetic rather than agreeing with whatever the implementation
produces. Nothing here contacts a provider, a search service or a model.
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from scripts import phase6a_fixtures as fx  # noqa: E402
from scripts import phase6c_examples  # noqa: E402

from src.pipelines.prediction_artifacts import PredictionRegistry  # noqa: E402
from src.pipelines.prediction_comparison import (  # noqa: E402
    COMPARISON_VERSION,
    NOT_APPLICABLE,
    NOT_RECORDED,
    ComparisonConfig,
    ComparisonError,
    RankedToken,
    Unavailable,
    comparability_fields,
    compare_fields,
    compare_selections,
    schema_quantity,
    token_metrics,
)
from src.pipelines.prediction_selection import (  # noqa: E402
    PredictionSelectionError,
    artifact_selection,
    select_prediction,
)


def tokens(*pairs) -> tuple[RankedToken, ...]:
    """``tokens(("+A", 1), ("-B", 2))`` -> ranked tokens, so a test reads like its list."""
    return tuple(
        RankedToken(symbol=s[1:], direction="up" if s[0] == "+" else "down", rank=rank)
        for s, rank in pairs
    )


# ----------------------------------------------------------- hand-calculated metrics

#: The worked example used by several tests below.
#:   left:  +A(1) +B(2) +C(3) -D(4) -E(5)
#:   right: +C(1) +A(2) -F(3) -D(4) +G(5)
#: shared {A, C, D} = 3; union {A,B,C,D,E,F,G} = 7; Jaccard 3/7.
LEFT = tokens(("+A", 1), ("+B", 2), ("+C", 3), ("-D", 4), ("-E", 5))
RIGHT = tokens(("+C", 1), ("+A", 2), ("-F", 3), ("-D", 4), ("+G", 5))


def test_shared_and_unique_symbols_are_hand_checked():
    m = token_metrics(LEFT, RIGHT)
    assert m.shared == ("A", "C", "D")
    assert m.unique_left == ("B", "E")
    assert m.unique_right == ("F", "G")
    assert m.shared_count == 3
    assert (m.left_length, m.right_length) == (5, 5)


def test_jaccard_is_three_sevenths():
    # |shared| / |union| = 3 / 7 = 0.428571...
    assert token_metrics(LEFT, RIGHT).jaccard == pytest.approx(3 / 7)


def test_top_k_overlap_denominators_are_hand_checked():
    # top-2: left {A,B} vs right {C,A} -> {A}, 1 of 2
    # top-3: left {A,B,C} vs right {C,A,F} -> {A,C}, 2 of 3
    # top-5: all five each -> {A,C,D}, 3 of 5
    m = token_metrics(LEFT, RIGHT, ComparisonConfig(top_k=(2, 3, 5)))
    assert [(o.requested_k, o.overlap, o.denominator) for o in m.top_k] == [
        (2, 1, 2),
        (3, 2, 3),
        (5, 3, 5),
    ]
    assert [o.shared for o in m.top_k] == [("A",), ("A", "C"), ("A", "C", "D")]
    assert not any(o.truncated for o in m.top_k)
    # Equal-length lists: both prefixes are the same depth, so nothing is asymmetric.
    assert [(o.left_prefix_length, o.right_prefix_length) for o in m.top_k] == [
        (2, 2),
        (3, 3),
        (5, 5),
    ]
    assert not any(o.asymmetric for o in m.top_k)


def test_signed_token_agreement_is_hand_checked():
    # A up/up, C up/up, D down/down -> 3 identical, 0 opposite, denominator 3.
    m = token_metrics(LEFT, RIGHT)
    assert (m.identical_signs, m.opposite_signs, m.shared_count) == (3, 0, 3)


def test_rank_differences_and_their_mean_are_hand_checked():
    # A 1->2 (+1), C 3->1 (-2), D 4->4 (0); mean |diff| = (1 + 2 + 0) / 3 = 1.0
    m = token_metrics(LEFT, RIGHT)
    assert [(d.symbol, d.difference) for d in m.rank_differences] == [
        ("A", 1),
        ("C", -2),
        ("D", 0),
    ]
    assert m.mean_absolute_rank_difference == pytest.approx(1.0)


def test_spearman_over_shared_genes_is_hand_checked():
    # Shared ranks: left A1 C3 D4 -> within-order [1,2,3]; right A2 C1 D4 -> [2,1,3].
    # Pearson on those: means 2,2; cov = 0*0 + (-1)*(... ) worked out in the protocol:
    #   pairs (1,2) (2,1) (3,3) -> cov = (1-2)(2-2) + (2-2)(1-2) + (3-2)(3-2) = 0 + 0 + 1 = 1
    #   var = 2 each -> rho = 1 / sqrt(2*2) = 0.5
    assert token_metrics(LEFT, RIGHT).spearman == pytest.approx(0.5)


def test_opposite_signs_at_identical_ranks():
    # Same symbols, same ranks, every sign flipped: 0 identical, 5 opposite, rho 1.0,
    # mean |rank difference| 0. Sign agreement and rank agreement are independent.
    flipped = tokens(("-A", 1), ("-B", 2), ("-C", 3), ("+D", 4), ("+E", 5))
    m = token_metrics(LEFT, flipped)
    assert (m.identical_signs, m.opposite_signs) == (0, 5)
    assert m.spearman == pytest.approx(1.0)
    assert m.mean_absolute_rank_difference == 0
    assert m.jaccard == pytest.approx(1.0)


def test_identical_inputs_give_perfect_agreement():
    m = token_metrics(LEFT, LEFT)
    assert m.jaccard == 1.0
    assert (m.identical_signs, m.opposite_signs) == (5, 0)
    assert m.mean_absolute_rank_difference == 0
    assert m.spearman == pytest.approx(1.0)
    assert m.unique_left == () and m.unique_right == ()


def test_unequal_lengths_shrink_the_denominator_and_do_not_pad():
    # left 5, right 3; shared {A, D}. top-5 can only be 2 of min(5, 5, 3) = 3, and the two
    # prefixes are 5 and 3 long: there is no single depth at which it was measured.
    short = tokens(("+A", 1), ("-D", 2), ("+Z", 3))
    m = token_metrics(LEFT, short, ComparisonConfig(top_k=(5,)))
    overlap = m.top_k[0]
    assert (overlap.requested_k, overlap.denominator, overlap.overlap) == (5, 3, 2)
    assert (overlap.left_prefix_length, overlap.right_prefix_length) == (5, 3)
    assert overlap.truncated and overlap.asymmetric
    exported = overlap.as_dict()
    assert exported["asymmetric_prefixes"] is True
    assert "left 5, right 3" in exported["note"]
    assert "not padded" in exported["note"]
    assert "effective_k" not in exported, "a single effective k would imply one depth"
    assert exported["fraction"] == pytest.approx(2 / 3)


def test_an_asymmetric_prefix_overlap_differs_from_an_equal_depth_one():
    """Hand-calculated, and the reason both prefix lengths are reported.

    left:  +A(1) +B(2) +C(3) +D(4) +E(5)     right: +X(1) +E(2) +Y(3)

    At k=5 the prefixes are left[:5] (all five) and right[:3] (all three), so E is in both:
    overlap 1 over a denominator of min(5, 5, 3) = 3.
    An equal-depth comparison at that same denominator -- left[:3] = {A, B, C} against
    right[:3] = {X, E, Y} -- shares nothing: overlap 0.
    One number for "the" depth cannot describe both, which is why the result reports the two
    prefix lengths instead of an effective k.
    """
    left = tokens(("+A", 1), ("+B", 2), ("+C", 3), ("+D", 4), ("+E", 5))
    right = tokens(("+X", 1), ("+E", 2), ("+Y", 3))
    overlap = token_metrics(left, right, ComparisonConfig(top_k=(5,))).top_k[0]
    assert (overlap.left_prefix_length, overlap.right_prefix_length) == (5, 3)
    assert overlap.denominator == 3
    assert overlap.overlap == 1 and overlap.shared == ("E",)

    depth = overlap.denominator
    equal_depth = {t.symbol for t in left[:depth]} & {t.symbol for t in right[:depth]}
    assert equal_depth == set(), "the equal-depth overlap at the same denominator is 0"
    assert overlap.overlap != len(equal_depth)


# ----------------------------------------------------------- undefined is not zero


def test_disjoint_predictions_leave_per_gene_metrics_undefined():
    # Union is 10, so Jaccard is a defined 0.0. Everything per-gene has no denominator and
    # must be unavailable rather than 0.
    other = tokens(("+V", 1), ("+W", 2), ("+X", 3), ("-Y", 4), ("-Z", 5))
    m = token_metrics(LEFT, other)
    assert m.jaccard == 0.0
    for metric in (m.identical_signs, m.opposite_signs, m.mean_absolute_rank_difference):
        assert isinstance(metric, Unavailable)
        assert metric.kind == "undefined"
        assert "Not an agreement of 0" in metric.reason
    assert isinstance(m.spearman, Unavailable)
    assert m.spearman.kind == "insufficient_data"
    # The set metrics are still computed: a zero overlap is a real zero.
    assert [o.overlap for o in m.top_k] == [0, 0, 0]


def test_two_empty_predictions_leave_jaccard_undefined():
    m = token_metrics((), ())
    assert isinstance(m.jaccard, Unavailable)
    assert m.jaccard.kind == "undefined"
    assert "undefined, not a similarity of 0" in m.jaccard.reason
    assert isinstance(m.top_k, Unavailable)
    assert m.top_k.kind == "insufficient_data"


def test_one_empty_prediction_keeps_jaccard_but_drops_top_k():
    m = token_metrics((), RIGHT)
    assert m.jaccard == 0.0  # union is not empty, so the ratio is defined
    assert isinstance(m.top_k, Unavailable)
    assert "the left prediction is empty" in m.top_k.reason


def test_a_single_shared_gene_is_not_enough_for_a_correlation():
    one = tokens(("+A", 1), ("+Q", 2))
    m = token_metrics(LEFT, one)
    assert m.identical_signs == 1
    assert m.mean_absolute_rank_difference == 0
    assert isinstance(m.spearman, Unavailable)
    assert m.spearman.kind == "insufficient_data"
    assert "at least two shared genes and there is 1" in m.spearman.reason


def test_a_repeated_symbol_is_refused_rather_than_ranked_arbitrarily(tmp_path):
    registry, pid = _registered(tmp_path, "compare_base")
    selection = artifact_selection(registry, pid, allow_synthetic=True)
    doubled = list(selection.predictions.up)
    doubled.append(doubled[0].model_copy(update={"rank": 99}))
    broken = selection.predictions.model_copy(update={"up": doubled})
    with pytest.raises(ComparisonError, match="more than once"):
        compare_selections(
            selection, selection.__class__(**{**selection.__dict__, "predictions": broken})
        )


def test_comparing_something_that_is_not_a_verified_selection_is_refused(tmp_path):
    registry, pid = _registered(tmp_path, "compare_base")
    selection = artifact_selection(registry, pid, allow_synthetic=True)
    with pytest.raises(ComparisonError, match="not a verified PredictionSelection"):
        compare_selections(selection, {"prediction_id": "pretend"})


# ----------------------------------------------------------- comparability


def _registered(tmp_path, name: str):
    registry = PredictionRegistry(tmp_path)
    folder = fx.BUILDERS[name](tmp_path)
    entry = registry.register(folder, registered_utc="2026-12-21T00:00:00Z")
    return registry, entry.prediction_id


def _pair(tmp_path, left_name: str, right_name: str):
    """Two verified selections, each from its own registry.

    One registry per side on purpose: two artifacts may be the same fixture built twice --
    the case that shows equal representations still do not license a magnitude comparison --
    and a registry rightly refuses a repeated prediction id.
    """
    out = []
    for side, name in (("left", left_name), ("right", right_name)):
        root = tmp_path / side
        root.mkdir()
        registry = PredictionRegistry(root)
        folder = fx.BUILDERS[name](root)
        pid = registry.register(folder, registered_utc="2026-12-21T00:00:00Z").prediction_id
        out.append(artifact_selection(registry, pid, allow_synthetic=True))
    return tuple(out)


def test_matching_conditions_on_both_sides_reach_the_matched_class(tmp_path):
    """A chemical pair, because only a chemical perturbation records both a concentration and
    a duration: every field in the recorded-condition list is recorded on both sides."""
    left, right = _pair(tmp_path, "drug_perturbation", "drug_perturbation_twin")
    result = compare_selections(left, right)
    assert result.classification == "matched_conditions"
    unmatched = [f.field_name for f in result.fields if f.status != "match"]
    assert unmatched == ["gene_vocabulary"], unmatched
    assert left.identity != right.identity


def test_the_matched_class_claims_only_that_the_listed_fields_match(tmp_path):
    """It is not a finding of experimental reproducibility, and the reason says so."""
    left, right = _pair(tmp_path, "drug_perturbation", "drug_perturbation_twin")
    reason = compare_selections(left, right).classification_reason
    assert "That is all this class asserts" in reason
    assert "not independently established experimental reproducibility" in reason
    assert "nobody recorded" in reason
    assert "no difference between the two token lists can be attributed" in reason


def test_an_unrecorded_genetic_duration_keeps_a_pair_out_of_the_matched_class(tmp_path):
    """Two identical genetic fixtures are *not* matched: neither records how long after
    transduction the prediction applies, and that is unknown rather than inapplicable."""
    left, right = _pair(tmp_path, "compare_base", "compare_identical")
    result = compare_selections(left, right)
    assert result.classification == "descriptive_only"
    duration = next(f for f in result.fields if f.field_name == "exposure_duration")
    assert (duration.left, duration.right) == (NOT_RECORDED, NOT_RECORDED)
    assert duration.status == "unknown"
    assert "also has a duration between perturbation and readout" in duration.note
    assert "exposure_duration" in result.classification_reason


def test_a_different_cell_line_is_a_cross_context_comparison(tmp_path):
    left, right = _pair(tmp_path, "compare_base", "compare_other_cell_line")
    result = compare_selections(left, right)
    assert result.classification == "cross_context"
    assert "cell_line" in result.classification_reason
    cell_line = next(f for f in result.fields if f.field_name == "cell_line")
    assert (cell_line.left, cell_line.right, cell_line.status) == ("K562", "HepG2", "differ")
    # Identical tokens across two cell lines: the overlap is perfect and says nothing.
    assert result.metrics.jaccard == 1.0


def test_an_unrecorded_field_is_unknown_on_both_sides_not_a_match(tmp_path):
    """Two silences are not an agreement, and the gene vocabulary is always one of them."""
    left, right = _pair(tmp_path, "compare_base", "compare_identical")
    vocabulary = next(f for f in compare_fields(left, right) if f.field_name == "gene_vocabulary")
    assert (vocabulary.left, vocabulary.right) == (NOT_RECORDED, NOT_RECORDED)
    assert vocabulary.status == "unknown"
    assert "no field for the gene vocabulary" in vocabulary.note


def test_the_reference_run_reports_its_recorded_control_cell_from_the_sidecar():
    """The provenance sidecar records the control cell's barcode. Reporting "not recorded"
    for it was wrong: the value exists, beside the run, in a file this repository checksums."""
    fields = comparability_fields(select_prediction())
    control = fields["control_cell"]
    assert control.value == "GGGACCTGTCATGGCC-1 (cell_index 0)"
    assert control.establishment == "recorded"
    assert "provenance sidecar" in control.note


def test_the_reference_model_revision_is_documented_not_verified():
    """The notebook states it and the sidecar carries it, while saying it is not verifiable
    from the run files. A documented value can show a difference; it cannot show a match."""
    revision = comparability_fields(select_prediction())["model_revision"]
    assert revision.value == "6212145e0131d3744171739ea5232afc6aaa7c76"
    assert revision.establishment == "documented"
    assert revision.can_establish_a_match is False
    assert "not verifiable from the run files" in revision.note


def test_the_reference_generation_settings_are_partial():
    """run_info.json records the decoding flags; the sidecar lists what was not recorded. A
    partially unknown setting cannot establish fully matched conditions."""
    settings = comparability_fields(select_prediction())["generation_settings"]
    assert settings.establishment == "partial"
    assert settings.can_establish_a_match is False
    assert "do_sample" in settings.value and "max_new_tokens" in settings.value
    assert "not recorded" in settings.note


def test_the_reference_organism_stays_unknown():
    """The sidecar records no organism, and nothing fills it in from what K562 obviously is."""
    fields = comparability_fields(select_prediction())
    assert fields["organism"].value == NOT_RECORDED
    assert fields["organism"].establishment == "not_recorded"
    assert fields["cell_line"].value == "K562"
    assert fields["perturbation_target"].value == "MYC"


def test_reading_the_sidecar_modifies_nothing():
    """It is read for provenance and never written, and no manifest is manufactured for the
    reference run."""
    import hashlib

    sidecar = ROOT / "benchmarks" / "gpu_reference" / "provenance.json"
    before = hashlib.sha256(sidecar.read_bytes()).hexdigest()
    comparability_fields(select_prediction())
    compare_selections(select_prediction(), select_prediction())
    assert hashlib.sha256(sidecar.read_bytes()).hexdigest() == before
    assert select_prediction().manifest is None, "the reference run has no manifest and gets none"
    assert not list((ROOT / "benchmarks" / "gpu_reference").glob("**/manifest.json"))


def test_two_equal_but_documented_values_do_not_make_a_match():
    """A self-comparison of the reference: the model revision is the same string on both
    sides and still unknown, because neither side's copy is verifiable."""
    reference = select_prediction()
    revision = next(
        f for f in compare_fields(reference, reference) if f.field_name == "model_revision"
    )
    assert revision.left == revision.right
    assert revision.status == "unknown"
    assert "not established well enough to call it a match" in revision.note


def test_a_drug_concentration_is_inapplicable_to_a_genetic_perturbation(tmp_path):
    """A CRISPRi knockdown has no concentration, and the recorded kind says so. This is the
    one field where absence is inapplicability rather than a missing value."""
    left, right = _pair(tmp_path, "compare_base", "compare_identical")
    fields = {f.field_name: f for f in compare_fields(left, right)}
    assert fields["drug_concentration"].left == NOT_APPLICABLE
    assert fields["drug_concentration"].left_establishment == "not_applicable"
    assert fields["drug_concentration"].status == "match"
    assert "no drug concentration" in fields["drug_concentration"].note


def test_a_chemical_perturbation_differs_from_a_genetic_one_on_concentration(tmp_path):
    left, right = _pair(tmp_path, "compare_base", "drug_perturbation")
    fields = {f.field_name: f for f in compare_fields(left, right)}
    assert fields["drug_concentration"].left == NOT_APPLICABLE
    assert fields["drug_concentration"].right != NOT_APPLICABLE
    assert fields["drug_concentration"].status == "differ"
    assert fields["perturbation_kind"].status == "differ"


def test_two_concentrations_that_print_alike_are_not_the_same_concentration(tmp_path):
    """The defect this closes: amounts were compared after %g formatting, which prints
    0.5 uM and 0.5000001 uM identically, so two different doses matched."""
    left, right = _pair(tmp_path, "drug_perturbation", "drug_near_duplicate_dose")
    assert f"{0.5:g}" == f"{0.5000001:g}" == "0.5", "the premise: they format alike"
    fields = {f.field_name: f for f in compare_fields(left, right)}
    dose = fields["drug_concentration"]
    assert dose.left == "0.5 uM"
    assert dose.right == "0.5000001 uM"
    assert dose.status == "differ"
    assert compare_selections(left, right).classification == "cross_context"
    # The duration is identical in both, so the concentration is the only difference.
    assert fields["exposure_duration"].status == "match"


def test_a_concentration_and_a_duration_are_separate_fields(tmp_path):
    left, right = _pair(tmp_path, "drug_perturbation", "drug_perturbation_twin")
    fields = {f.field_name: f for f in compare_fields(left, right)}
    assert fields["drug_concentration"].left == "0.5 uM"
    assert fields["exposure_duration"].left == "6.0 hours"
    assert "dose" not in fields and "exposure" not in fields


def test_an_amount_without_units_cannot_establish_a_match(tmp_path):
    """1 of an unrecorded unit is not 1 uM, so the value is partial and cannot match."""
    from src.pipelines.prediction_comparison import _amount

    value = _amount(1.0, None, applicable=True)
    assert value.value == "1.0 (units not recorded)"
    assert value.establishment == "partial"
    assert value.can_establish_a_match is False


def test_the_reference_compared_with_itself_is_not_a_matched_comparison():
    """Identical numbers, identical everything, and still not "matched": the conditions it
    does not record are unknown on both sides."""
    reference = select_prediction()
    result = compare_selections(reference, reference)
    assert result.classification == "descriptive_only"
    assert "Unknown is not a match" in result.classification_reason
    assert any("same prediction" in line for line in result.limitations)


# ----------------------------------------------------------- safeguards


def test_magnitude_comparison_is_refused_even_for_matching_representations(tmp_path):
    """Equal representation strings do not make two arrays comparable: units and
    normalization have no manifest field, so the requirement cannot be met."""
    left, right = _pair(tmp_path, "lfc_perturbation", "lfc_perturbation")
    result = compare_selections(left, right)
    assert not result.magnitude_available
    unmet = {r.name for r in result.magnitude if not r.satisfied}
    assert "documented units" in unmet
    assert "documented normalization" in unmet
    exported = result.as_dict()["quantitative_magnitude_comparison"]
    assert exported["available"] is False
    assert exported["kind"] == "not_licensed"
    assert "documented units" in exported["reason"]


def test_incompatible_representations_name_the_quantity_that_differs(tmp_path):
    left, right = _pair(tmp_path, "genetic_perturbation", "lfc_perturbation")
    result = compare_selections(left, right)
    quantity = next(r for r in result.magnitude if r.name == "same quantity")
    assert not quantity.satisfied
    assert "expression" in quantity.detail and "log2_fold_change" in quantity.detail


def test_a_signed_token_only_artifact_has_no_magnitude_to_compare(tmp_path):
    left, right = _pair(tmp_path, "compare_base", "lfc_perturbation")
    result = compare_selections(left, right)
    decoded = next(r for r in result.magnitude if r.name == "decoded values recorded on both sides")
    assert not decoded.satisfied
    assert "signed tokens only" in decoded.detail


def test_biological_directional_agreement_is_never_reported(tmp_path):
    """Phase 6B's blocking requirement, enforced here rather than documented."""
    left, right = _pair(tmp_path, "compare_base", "compare_identical")
    result = compare_selections(left, right)
    exported = result.metrics.as_dict()["biological_directional_agreement"]
    assert exported["available"] is False
    assert exported["kind"] == "not_licensed"
    assert "independently established" in exported["reason"]
    assert "A manifest asserting a direction reference is not evidence of one" in exported["reason"]
    # Signed-token agreement is reported, and says what it is.
    signed = result.metrics.as_dict()["signed_token_agreement"]
    assert signed["identical"]["value"] == 5
    assert "Not biological directional agreement" in signed["note"]


def test_token_semantics_are_not_inferred_from_the_decoded_representation(tmp_path):
    """An artifact declaring log2_fold_change has said what is in a file, not what a token's
    sign means. Nothing in the result upgrades the one into the other."""
    left, right = _pair(tmp_path, "lfc_perturbation", "lfc_perturbation")
    blob = compare_selections(left, right).to_json()
    assert "log2_fold_change" in blob
    assert blob.count('"available": true') > 0
    directional = json.loads(blob)["metrics"]["biological_directional_agreement"]
    assert directional["available"] is False


def test_a_synthetic_side_labels_the_whole_comparison(tmp_path):
    left, right = _pair(tmp_path, "compare_base", "compare_identical")
    result = compare_selections(left, right)
    assert any("SYNTHETIC FIXTURE" in line for line in result.limitations)
    assert result.left["synthetic"] is True
    assert result.left["synthetic_note"]


def test_the_standing_limitations_are_on_every_result():
    result = compare_selections(select_prediction(), select_prediction())
    joined = " ".join(result.limitations)
    for claim in (
        "not experimental validation",
        "not a causal mechanism",
        "not statistical significance",
        "not therapeutic effectiveness",
    ):
        assert claim in joined


def test_a_synthetic_fixture_cannot_be_selected_without_the_opt_in(tmp_path):
    """The Phase 6A/6B containment is untouched: comparison does not open a side door."""
    registry, pid = _registered(tmp_path, "compare_base")
    with pytest.raises(PredictionSelectionError):
        artifact_selection(registry, pid)


def test_the_comparison_module_imports_nothing_that_reaches_outside():
    source = (ROOT / "src" / "pipelines" / "prediction_comparison.py").read_text(encoding="utf-8")
    for forbidden in ("europe_pmc", "requests", "httpx", "urllib", "llm", "embeddings", "socket"):
        assert forbidden not in source, forbidden


# ----------------------------------------------------------- export and reproducibility


def test_the_result_is_reproducible_byte_for_byte(tmp_path):
    left, right = _pair(tmp_path, "compare_base", "compare_partial_overlap")
    first = compare_selections(left, right).to_json()
    second = compare_selections(left, right).to_json()
    assert first == second
    # Nothing time-dependent leaked into it.
    assert "created" not in first.lower().replace("created_utc", "")


def test_the_export_carries_both_identities_contexts_and_definitions(tmp_path):
    left, right = _pair(tmp_path, "compare_base", "compare_partial_overlap")
    data = json.loads(compare_selections(left, right).to_json())
    assert data["comparison_version"] == COMPARISON_VERSION
    assert data["protocol"] == "docs/phase6c/comparison-protocol.md"
    assert data["configuration"]["top_k"] == [5, 10, 25]
    assert set(data["metric_definitions"]) >= {"jaccard_similarity", "top_k_overlap"}
    for side in ("left", "right"):
        assert data[side]["identity"]
        assert data[side]["cache_digest"]
        assert data[side]["experimental_context"]["cell_line"] == "K562"
        assert data[side]["ranked_tokens"]
        assert data[side]["provenance"]["model_id"]
    assert data["left"]["identity"] != data["right"]["identity"]
    assert data["metrics"]["shared_symbols"] == ["GATA1", "HBZ", "WDR43"]
    assert data["context_differences"]
    assert data["limitations"]


# ----------------------------------------------------------- the CLI


def _cli(*args, expect: int = 0):
    result = subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "compare_predictions.py"), *args],
        capture_output=True,
        text=True,
        cwd=ROOT,
    )
    assert result.returncode == expect, result.stderr
    return result


def test_the_cli_compares_two_fixtures_and_writes_the_full_result(tmp_path):
    registry = PredictionRegistry(tmp_path / "reg")
    ids = []
    for name in ("compare_base", "compare_partial_overlap"):
        folder = fx.BUILDERS[name](tmp_path / "reg")
        ids.append(registry.register(folder, registered_utc="2026-12-21T00:00:00Z").prediction_id)
    out = tmp_path / "result.json"
    result = _cli(
        "--registry",
        str(tmp_path / "reg"),
        "--allow-synthetic",
        "--left",
        ids[0],
        "--right",
        ids[1],
        "--json",
        str(out),
    )
    assert "SYNTHETIC FIXTURE" in result.stdout
    assert "shared (3): GATA1, HBZ, WDR43" in result.stdout
    assert "Spearman rho: 0.5000" in result.stdout
    assert "not experimental validation" in result.stdout
    data = json.loads(out.read_text(encoding="utf-8"))
    assert data["metrics"]["jaccard_similarity"]["value"] == pytest.approx(3 / 7)


def test_the_cli_refuses_a_synthetic_fixture_without_the_opt_in(tmp_path):
    registry = PredictionRegistry(tmp_path)
    folder = fx.BUILDERS["compare_base"](tmp_path)
    pid = registry.register(folder, registered_utc="2026-12-21T00:00:00Z").prediction_id
    result = _cli("--registry", str(tmp_path), "--left", pid, expect=1)
    assert "cannot select a prediction" in result.stderr


def test_the_cli_fails_closed_on_an_unknown_prediction(tmp_path):
    result = _cli("--registry", str(tmp_path), "--left", "not-registered", expect=1)
    assert "cannot select a prediction" in result.stderr


def test_the_cli_compares_the_reference_with_itself_by_default():
    result = _cli()
    assert "reference-myc-k562-greedy" in result.stdout
    assert "same prediction" in result.stdout
    assert "class: descriptive_only" in result.stdout


def test_the_cli_rejects_a_nonsense_top_k():
    """The CLI turns text into a configuration and reports what the library refused, so the
    two cannot disagree about what is valid."""
    assert "whole numbers" in _cli("--top-k", "five", expect=2).stderr
    assert "must be at least 1" in _cli("--top-k", "0", expect=2).stderr
    assert "repeats a cut-off" in _cli("--top-k", "5,5", expect=2).stderr


def test_the_cli_lists_selectable_predictions_without_comparing():
    out = _cli("--list").stdout
    assert "reference-myc-k562-greedy" in out
    assert "Comparison (" not in out


# ----------------------------------------------------------- the committed examples


def test_the_committed_examples_match_the_current_code():
    """They are generated, deterministic and committed, so drift is a test failure."""
    assert phase6c_examples.main(["--check"]) == 0


def test_every_committed_example_is_labelled_synthetic():
    directory = ROOT / "docs" / "phase6c" / "examples"
    texts = sorted(directory.glob("*.txt"))
    blobs = sorted(directory.glob("*.json"))
    assert len(texts) == len(blobs) == len(phase6c_examples.EXAMPLES)
    for path in texts:
        body = path.read_text(encoding="utf-8")
        assert "SYNTHETIC FIXTURE" in body
        assert "evidence about no gene" in body
    for path in blobs:
        data = json.loads(path.read_text(encoding="utf-8"))
        assert data["left"]["synthetic"] is True and data["right"]["synthetic"] is True
        assert data["quantitative_magnitude_comparison"]["available"] is False
        assert data["metrics"]["biological_directional_agreement"]["available"] is False


def test_the_examples_cover_every_required_scenario():
    required = {
        "identical-signatures",
        "partial-overlap",
        "opposite-token-signs",
        "disjoint-genes",
        "unequal-lengths",
        "different-cell-lines",
        "incompatible-representations",
    }
    assert required <= set(phase6c_examples.EXAMPLES)


def test_no_fixture_artifact_is_committed_with_the_examples():
    directory = ROOT / "docs" / "phase6c"
    assert not list(directory.glob("**/manifest.json"))
    assert not list(directory.glob("**/*.npy"))


# ----------------------------------------------------------- 4. magnitude diagnostics


def test_a_recorded_absolute_expression_never_reaches_the_prediction_schema(tmp_path):
    """Decoded values present in the artifact are not the same thing as a quantity the
    schema represents: expression with no baseline is neither a fold change nor a residual,
    so the recorded numbers never arrive, and the requirement says which side lost them."""
    left, right = _pair(tmp_path, "expression_without_baseline", "lfc_perturbation")
    assert left.decoded_values_available is True
    assert schema_quantity(left) == ("", "absolute expression")
    result = compare_selections(left, right)
    recorded = next(
        r for r in result.magnitude if r.name == "decoded values recorded on both sides"
    )
    assert recorded.satisfied, "both manifests do record decoded values"
    reaches = next(
        r for r in result.magnitude if r.name == "the recorded values reach the prediction schema"
    )
    assert not reaches.satisfied
    assert "absolute expression" in reaches.detail
    assert "an absolute level is neither" in reaches.detail
    assert "never reach this comparison" in reaches.detail
    assert result.left["schema_quantity"]["represented_in_schema"] is False


def test_expression_with_a_baseline_reaches_the_schema_as_a_residual(tmp_path):
    left, _right = _pair(tmp_path, "genetic_perturbation", "lfc_perturbation")
    assert schema_quantity(left) == ("residual", "expression minus recorded baseline (residual)")


def test_two_different_decoders_fail_the_decoder_requirement(tmp_path):
    """Everything else recorded is identical, so this isolates the decoder: numbers from two
    decoders are not on one scale whatever their representation strings say."""
    left, right = _pair(tmp_path, "lfc_perturbation", "other_decoder_identity")
    result = compare_selections(left, right)
    decoder = next(r for r in result.magnitude if r.name == "same decoder")
    assert not decoder.satisfied
    assert "synthetic/test-decoder" in decoder.detail
    assert "synthetic/test-decoder-mk2" in decoder.detail
    assert "differ" in decoder.detail
    fields = {f.field_name: f for f in result.fields}
    assert fields["decoder_name"].status == "differ"
    assert fields["decoder_revision"].status == "differ"
    # Same quantity, and still not comparable.
    assert fields["decoded_values_representation"].status == "match"
    assert not result.magnitude_available


def test_the_same_decoder_satisfies_that_requirement_and_magnitude_is_still_refused(tmp_path):
    """The decoder check is a real check, not a formality: it passes here, and the comparison
    is still refused on units and normalization. Nothing in Phase 6C can satisfy all of it."""
    left, right = _pair(tmp_path, "lfc_perturbation", "lfc_perturbation")
    result = compare_selections(left, right)
    decoder = next(r for r in result.magnitude if r.name == "same decoder")
    assert decoder.satisfied
    assert not result.magnitude_available
    assert {"documented units", "documented normalization"} <= {
        r.name for r in result.magnitude if not r.satisfied
    }


def test_the_schema_quantity_rule_matches_the_application(tmp_path):
    """One rule, two readers. If the app's Prediction tab and this module ever disagree about
    what a decoded array becomes, one of them is mislabelling a column."""
    from app import view_models as vm

    for name in (
        "genetic_perturbation",
        "lfc_perturbation",
        "expression_without_baseline",
        "compare_base",
        "drug_perturbation",
    ):
        root = tmp_path / name
        root.mkdir()
        registry = PredictionRegistry(root)
        folder = fx.BUILDERS[name](root)
        pid = registry.register(folder, registered_utc="2026-12-21T00:00:00Z").prediction_id
        selection = artifact_selection(registry, pid, allow_synthetic=True)
        field_name, label = schema_quantity(selection)
        quantity = vm.decoded_quantity(selection)
        assert field_name == quantity.field, name
        if field_name:
            assert label == quantity.label, name


def test_every_pair_in_this_phase_is_refused_a_magnitude_comparison(tmp_path):
    """Not a claim about these fixtures: units and normalization have no manifest field, so
    no pair can satisfy the list."""
    pairs = [
        ("lfc_perturbation", "other_decoder_identity"),
        ("genetic_perturbation", "lfc_perturbation"),
        ("drug_perturbation", "drug_perturbation_twin"),
        ("compare_base", "compare_identical"),
        ("expression_without_baseline", "lfc_perturbation"),
    ]
    for index, (left_name, right_name) in enumerate(pairs):
        root = tmp_path / f"pair{index}"
        root.mkdir()
        left, right = _pair(root, left_name, right_name)
        result = compare_selections(left, right)
        assert not result.magnitude_available, (left_name, right_name)
        exported = result.as_dict()
        assert exported["quantitative_magnitude_comparison"]["available"] is False
        assert exported["metrics"]["biological_directional_agreement"]["available"] is False


# ----------------------------------------------------------- 5. the library boundary


@pytest.mark.parametrize(
    "kwargs, message",
    [
        ({"top_k": ()}, "non-empty tuple"),
        ({"top_k": (5, 0)}, "must be at least 1"),
        ({"top_k": (-1,)}, "must be at least 1"),
        ({"top_k": (5, "10")}, "not a whole number"),
        ({"top_k": (5, True)}, "not a whole number"),
        ({"top_k": [5]}, "non-empty tuple"),
        ({"top_k": (5, 5)}, "repeats a cut-off"),
        ({"small_sample_shared": -1}, "cannot be negative"),
        ({"small_sample_shared": 1.5}, "whole number"),
    ],
)
def test_the_configuration_is_validated_in_the_library(kwargs, message):
    """Not only in the CLI: a caller using the module directly must not be able to ask for a
    cut-off that is quietly dropped."""
    with pytest.raises(ComparisonError, match=message):
        ComparisonConfig(**kwargs)


def test_an_invalid_cut_off_is_refused_rather_than_filtered_out():
    """The old behaviour silently skipped k <= 0, so a caller asking for top-0 and top-5 got
    one cut-off back and no word about the other."""
    with pytest.raises(ComparisonError):
        token_metrics(LEFT, RIGHT, ComparisonConfig(top_k=(0, 5)))


@pytest.mark.parametrize(
    "bad, message",
    [
        ((("+A", 1), ("+A", 2)), "more than once"),
        ((("+A", 1), ("+B", 1)), "more than once"),
        ((("+A", 0),), "1-based"),
        ((("+A", -3),), "1-based"),
    ],
)
def test_a_malformed_token_list_is_refused_by_the_metric_function(bad, message):
    """Passed straight to ``token_metrics``, not only through a selection. A repeated symbol
    used to be overwritten in a dictionary, which is how a rank silently became arbitrary."""
    with pytest.raises(ComparisonError, match=message):
        token_metrics(tokens(*bad), RIGHT)
    with pytest.raises(ComparisonError, match=message):
        token_metrics(RIGHT, tokens(*bad))


def test_a_token_list_of_the_wrong_type_is_refused():
    with pytest.raises(ComparisonError, match="not a RankedToken"):
        token_metrics(({"symbol": "A", "direction": "up", "rank": 1},), RIGHT)
    with pytest.raises(ComparisonError, match="not a whole number"):
        token_metrics((RankedToken("A", "up", 1.5),), RIGHT)
    with pytest.raises(ComparisonError, match="blank symbol"):
        token_metrics((RankedToken("  ", "up", 1),), RIGHT)


def test_a_configuration_of_the_wrong_type_is_refused():
    with pytest.raises(ComparisonError, match="not a ComparisonConfig"):
        token_metrics(LEFT, RIGHT, {"top_k": (5,)})
    with pytest.raises(ComparisonError, match="not a ComparisonConfig"):
        compare_selections(select_prediction(), select_prediction(), {"top_k": (5,)})


def test_invalid_input_and_an_undefined_metric_stay_distinct():
    """An undefined metric is a well-formed comparison with no value; invalid input is a
    caller's mistake. One returns, the other raises, and neither looks like the other."""
    undefined = token_metrics((), ())
    assert isinstance(undefined.jaccard, Unavailable)
    assert undefined.jaccard.kind == "undefined"
    with pytest.raises(ComparisonError):
        token_metrics(tokens(("+A", 1), ("+A", 2)), ())
    # The empty-input case above is valid input, so it must not have raised.
    assert undefined.shared == ()


# ------------------------------------------------- unknown imported metadata stays unknown


def test_two_missing_datasets_do_not_establish_matched_conditions(tmp_path):
    """A selection fills an absent dataset in with the words "not recorded" so a reader sees
    something. Comparing those two filled-in strings turned two silences into a match."""
    left, right = _pair(tmp_path, "signed_tokens_only", "signed_tokens_only_twin")
    assert left.manifest.context.dataset is None
    assert right.manifest.context.dataset is None
    assert left.context.dataset == NOT_RECORDED, "the display value is still filled in"
    fields = {f.field_name: f for f in compare_fields(left, right)}
    dataset = fields["dataset"]
    assert dataset.left_establishment == "not_recorded"
    assert dataset.status == "unknown"
    result = compare_selections(left, right)
    assert result.classification == "descriptive_only"
    assert "dataset" in result.classification_reason


def test_a_recorded_dataset_is_unaffected():
    """The correction must not make a dataset that *is* recorded look unknown."""
    dataset = comparability_fields(select_prediction())["dataset"]
    assert dataset.establishment == "recorded"
    assert "controls_sample.json" in dataset.value


def test_two_partial_generation_configurations_do_not_establish_matched_conditions(tmp_path):
    """``temperature: null`` beside ``do_sample: false``: the key is recorded and the value
    is not, so the set is partially unknown however it serialises."""
    left, right = _pair(tmp_path, "partial_generation_settings", "partial_generation_settings_twin")
    fields = {f.field_name: f for f in compare_fields(left, right)}
    settings = fields["generation_settings"]
    assert settings.left == settings.right, "the two serialise identically"
    assert settings.left_establishment == "partial"
    assert "temperature" in settings.note
    assert settings.status == "unknown"
    assert "not established well enough to call it a match" in settings.note
    result = compare_selections(left, right)
    assert result.classification == "descriptive_only"
    assert "generation_settings" in result.classification_reason


def test_fully_recorded_generation_settings_still_match(tmp_path):
    """The partial rule is about missing values, not about the field as a whole."""
    left, right = _pair(tmp_path, "drug_perturbation", "drug_perturbation_twin")
    settings = {f.field_name: f for f in compare_fields(left, right)}["generation_settings"]
    assert settings.left_establishment == "recorded"
    assert settings.status == "match"


def test_an_empty_generation_configuration_is_unrecorded():
    from src.pipelines.prediction_comparison import _generation_settings

    assert _generation_settings({}).establishment == "not_recorded"
    assert _generation_settings(None).establishment == "not_recorded"
    assert _generation_settings({"k": ""}).establishment == "partial"


def test_an_unspecified_perturbation_kind_leaves_the_concentration_unknown(tmp_path):
    """``other`` names no mechanism: it establishes neither that a concentration exists nor
    that none does. Calling it inapplicable would be a conclusion from no evidence."""
    left, right = _pair(tmp_path, "other_kind_perturbation", "other_kind_perturbation")
    fields = {f.field_name: f for f in compare_fields(left, right)}
    concentration = fields["drug_concentration"]
    assert concentration.left == NOT_RECORDED
    assert concentration.left_establishment == "not_recorded"
    assert concentration.status == "unknown"
    assert "names no mechanism" in concentration.note
    assert compare_selections(left, right).classification == "descriptive_only"


def test_a_genetic_kind_still_establishes_inapplicability(tmp_path):
    """Only an unspecified kind is unknown; a recorded genetic kind still settles it."""
    left, right = _pair(tmp_path, "compare_base", "compare_identical")
    concentration = {f.field_name: f for f in compare_fields(left, right)}["drug_concentration"]
    assert concentration.left == NOT_APPLICABLE
    assert concentration.left_establishment == "not_applicable"
    assert concentration.status == "match"


# ------------------------------------------------- signed-token input validation


@pytest.mark.parametrize("direction", ["sideways", "UP", "", None, 1])
def test_a_direction_other_than_up_or_down_is_refused(direction):
    """Through the metric function directly. An unrecognised sign would be counted as
    neither identical nor opposite, and the two counts would quietly stop adding up."""
    bad = (RankedToken("A", direction, 1),)
    with pytest.raises(ComparisonError, match="'up' or 'down'"):
        token_metrics(bad, RIGHT)
    with pytest.raises(ComparisonError, match="'up' or 'down'"):
        token_metrics(RIGHT, bad)


@pytest.mark.parametrize("symbol", [7, None, ("A",), 3.5])
def test_a_symbol_that_is_not_text_is_refused(symbol):
    """A number compared against gene symbols would silently never match."""
    bad = (RankedToken(symbol, "up", 1),)
    with pytest.raises(ComparisonError, match="not text"):
        token_metrics(bad, RIGHT)
    with pytest.raises(ComparisonError, match="not text"):
        token_metrics(RIGHT, bad)


def test_every_malformed_token_raises_the_same_error_type(tmp_path):
    """One exception type for invalid input, whatever is wrong with it, so a caller can tell
    a refusal from an unavailable metric without inspecting the message."""
    malformed = [
        (RankedToken("A", "up", 1), RankedToken("A", "down", 2)),
        (RankedToken("A", "up", 1), RankedToken("B", "up", 1)),
        (RankedToken("A", "up", 0),),
        (RankedToken("A", "sideways", 1),),
        (RankedToken(7, "up", 1),),
        (RankedToken("   ", "up", 1),),
        ({"symbol": "A"},),
    ]
    for tokens_in in malformed:
        with pytest.raises(ComparisonError):
            token_metrics(tokens_in, RIGHT)


def test_a_valid_direction_pair_still_computes():
    """The validation must not reject the ordinary case."""
    metrics = token_metrics(tokens(("+A", 1), ("-B", 2)), tokens(("-A", 1), ("-B", 2)))
    assert metrics.identical_signs == 1
    assert metrics.opposite_signs == 1
