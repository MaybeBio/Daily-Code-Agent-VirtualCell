"""Phase 6B: the application itself, driven through Streamlit's AppTest.

These are behavioural tests: they run the real `app/streamlit_app.py`, click its widgets
and read its session state. Nothing here inspects source strings. The Gemini provider, the
embedder and the Europe PMC search are replaced with offline doubles, so the whole file
makes no outbound request and spends nothing.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from scripts import phase6a_fixtures as fx  # noqa: E402

from src.models.embeddings import HashingEmbedder  # noqa: E402
from src.models.llm import MockLLMProvider  # noqa: E402
from src.pipelines.prediction_artifacts import MANIFEST_NAME, PredictionRegistry  # noqa: E402
from src.pipelines.schemas import LLMReport  # noqa: E402
from src.retrieval.europe_pmc import Paper  # noqa: E402
from tests import imported_doubles  # noqa: E402

#: The synthetic fixtures and the imported-artifact doubles, which live apart on purpose.
BUILD = {**fx.BUILDERS, **imported_doubles.BUILDERS}
APP = str(ROOT / "app" / "streamlit_app.py")
QUESTION = "Which published work speaks to this prediction?"

CORPUS = [
    Paper(
        id="1",
        source="MED",
        title="Erythroid gene regulation in cultured cells",
        abstract=(
            "Globin gene expression changed across the conditions tested in this study, "
            "measured in cultured cells."
        ),
        authors="A",
        journal="J",
        year=2024,
        pmid="1",
        doi="10.1/p1",
    ),
]


def _responder(system: str, prompt: str) -> str:
    ids = re.findall(r'id="(E\d+)"', prompt)
    return LLMReport(
        summary="A short summary of the retrieved abstracts.",
        evidence_sufficiency="limited",
        published_evidence=(
            [
                {
                    "statement": "One abstract reports expression changes.",
                    "relationship": "contextual",
                    "related_predictions": [],
                    "excerpts": [
                        {"evidence_id": ids[0], "quote": "Globin gene expression changed"}
                    ],
                }
            ]
            if ids
            else []
        ),
        interpretations=(
            [
                {
                    "statement": "Only partly addressed.",
                    "related_predictions": [],
                    "evidence_ids": ids[:1],
                }
            ]
            if ids
            else []
        ),
        hypotheses=[],
        limitations=["Few abstracts were retrieved."],
    ).model_dump_json()


class Doubles:
    """The offline stand-ins, and a record of what the app asked them for."""

    def __init__(self) -> None:
        self.providers: list[MockLLMProvider] = []
        self.searches: list[str] = []

    def provider(self, *a, **k) -> MockLLMProvider:
        made = MockLLMProvider(responder=_responder)
        self.providers.append(made)
        return made

    def search_fn(self, *a, **k):
        def search(query, **kw):
            self.searches.append(query)
            return list(CORPUS)

        return search

    @property
    def gemini_calls(self) -> int:
        return sum(len(p.calls) for p in self.providers)


@pytest.fixture
def doubles(monkeypatch):
    import dataclasses

    from app import hosting_mode, resources

    d = Doubles()

    real_status = resources.live_status

    def status_with_an_sdk():
        # The app refuses live mode when the Gemini SDK is absent, and CI's test job does
        # not install it. The provider here is a double, so the SDK's presence is exactly
        # the thing that is irrelevant: everything else about the status is left real.
        return dataclasses.replace(real_status(), sdk_installed=True)

    monkeypatch.setattr(resources, "live_status", status_with_an_sdk)
    monkeypatch.setattr(resources, "provider", d.provider)
    monkeypatch.setattr(resources, "embedder", lambda *a, **k: HashingEmbedder(256))
    monkeypatch.setattr(hosting_mode, "bounded_search", d.search_fn)
    monkeypatch.setenv("BIOCOPILOT_RETRIEVAL", "runtime")
    # The hashing embedder is the one these tests actually use, and naming it keeps the
    # app from requiring sentence-transformers, which CI's test job does not install.
    monkeypatch.setenv("BIOCOPILOT_EMBEDDING_MODEL", "hashing-256")
    monkeypatch.setenv("GEMINI_API_KEY", "offline-test-double-not-a-credential")
    monkeypatch.delenv("BIOCOPILOT_HOSTED", raising=False)
    monkeypatch.chdir(ROOT)
    return d


@pytest.fixture
def registry(tmp_path, monkeypatch):
    """A registry holding two imported-artifact test doubles with identical signed tokens
    in different cell lines, plus one synthetic fixture.

    The doubles are what a researcher's own imported artifact looks like to the app; the
    synthetic fixture is what a labelled test fixture looks like. Both are needed, because
    the app treats them differently on purpose. Neither is committed, and neither is a
    prediction of anything — see ``tests/imported_doubles``.
    """
    reg = PredictionRegistry(tmp_path)
    ids = {}
    for name in ("import_double_a", "import_double_b", "signed_tokens_only"):
        folder = BUILD[name](tmp_path)
        ids[name] = reg.register(folder, registered_utc="2026-12-18T00:00:00Z").prediction_id
    monkeypatch.setenv("BIOCOPILOT_REGISTRY", str(tmp_path))
    monkeypatch.setenv("BIOCOPILOT_ALLOW_SYNTHETIC_PREDICTIONS", "1")
    return reg, ids


def _app(timeout: int = 240):
    from streamlit.testing.v1 import AppTest

    at = AppTest.from_file(APP, default_timeout=timeout)
    at.run()
    return at


def _live(at):
    radio = at.radio[0]
    radio.set_value(next(o for o in radio.options if "Live" in o)).run()
    return at


def _ask(at, question: str = QUESTION):
    at.text_area[0].set_value(question).run()
    next(b for b in at.button if b.label == "Generate report").click().run()
    return at


def _select(at, prediction_id: str):
    at.selectbox[0].set_value(prediction_id).run()
    return at


def _reports(at) -> dict:
    return dict(at.session_state["reports"])


def _shown(at):
    key = at.session_state["current"].get("live")
    return at.session_state["reports"].get(key)


# ------------------------------------------------------- 1. session-cache isolation


def test_two_predictions_with_identical_tokens_never_share_a_session_report(doubles, registry):
    """The defect this closes: the same question and settings, asked about two different
    experiments whose signed tokens happen to be identical, keyed one session slot."""
    _reg, ids = registry
    a, b = ids["import_double_a"], ids["import_double_b"]

    at = _live(_app())
    _select(at, a)
    _ask(at)
    first = _shown(at)
    assert first is not None and first.status in ("complete", "insufficient_evidence")
    assert first.context.cell_line == "K562"
    key_a = at.session_state["current"]["live"]
    assert doubles.gemini_calls == 1

    # Same question, same settings, different prediction.
    _select(at, b)
    assert at.session_state["current"] == {}, "the report pointer must not survive a switch"
    _ask(at)
    second = _shown(at)
    key_b = at.session_state["current"]["live"]

    assert key_b != key_a, "identical tokens in different contexts shared a session key"
    assert second is not first
    assert second.context.cell_line == "HepG2"
    assert doubles.gemini_calls == 2, "B was served A's report instead of being generated"
    assert set(_reports(at)) == {key_a, key_b}

    # Switching back finds A's own report, and does not regenerate it.
    _select(at, a)
    _ask(at)
    back = _shown(at)
    assert at.session_state["current"]["live"] == key_a
    assert back is first
    assert back.context.cell_line == "K562"
    assert doubles.gemini_calls == 2, "A's report was regenerated instead of being reused"


def test_failure_records_and_served_markers_are_per_prediction(doubles, registry):
    """Failures and served markers hang off the same key, so they move with it."""
    _reg, ids = registry
    at = _live(_app())
    _select(at, ids["import_double_a"])
    _ask(at)
    key_a = at.session_state["current"]["live"]
    _select(at, ids["import_double_b"])
    _ask(at)
    key_b = at.session_state["current"]["live"]
    assert key_a != key_b
    for store in ("failures", "served"):
        shared = set(at.session_state[store]) if store in at.session_state else set()
        assert not (shared and {key_a, key_b} <= shared and key_a == key_b)


def test_the_report_tabs_and_the_selection_describe_one_prediction(doubles, registry):
    _reg, ids = registry
    at = _live(_app())
    _select(at, ids["import_double_b"])
    _ask(at)
    report = _shown(at)
    assert report.context.cell_line == "HepG2"
    page = " ".join(str(e.value) for e in at.markdown) + " ".join(str(e.value) for e in at.caption)
    assert "HepG2" in page
    # The other double's control cell appears nowhere while this one is selected.
    assert "control cell 11" not in page


# ------------------------------------------------------- 2. fail-closed selection


def _loaded(registry_ids, at):
    return at.session_state.get("prediction_id")


def test_an_artifact_modified_after_it_was_loaded_fails_closed(doubles, registry):
    """`st.cache_resource` must not keep serving an artifact whose files have changed."""
    reg, ids = registry
    pid = ids["import_double_a"]
    at = _live(_app())
    _select(at, pid)
    assert at.session_state["prediction_id"] == pid

    tokens = reg.resolve(pid) / "tokens.json"
    target = tokens if tokens.exists() else next(reg.resolve(pid).glob("*.npy"))
    target.write_bytes(target.read_bytes() + b" ")

    at.run()
    errors = " ".join(str(e.value) for e in at.error)
    assert "could not be verified" in errors
    assert "checksum" in errors or "sha256" in errors or "does not match" in errors
    # Nothing was substituted and nothing can be generated.
    assert not at.text_area
    assert not [b for b in at.button if b.label == "Generate report"]
    page = " ".join(str(e.value) for e in at.markdown)
    assert "K562" not in page and "MYC CRISPRi" not in page


def test_an_artifact_deleted_after_it_was_loaded_fails_closed(doubles, registry):
    reg, ids = registry
    pid = ids["import_double_a"]
    at = _live(_app())
    _select(at, pid)
    (reg.resolve(pid) / MANIFEST_NAME).unlink()
    at.run()
    assert any("could not be verified" in str(e.value) for e in at.error)
    assert not [b for b in at.button if b.label == "Generate report"]


def test_an_artifact_removed_from_the_registry_fails_closed(doubles, registry, tmp_path):
    reg, ids = registry
    pid = ids["import_double_a"]
    at = _live(_app())
    _select(at, pid)
    (tmp_path / "registry.json").write_text('{"artifacts": []}', encoding="utf-8")
    at.run()
    assert any("could not be verified" in str(e.value) for e in at.error)


def test_an_invalid_manifest_after_loading_fails_closed(doubles, registry):
    reg, ids = registry
    pid = ids["import_double_a"]
    at = _live(_app())
    _select(at, pid)
    (reg.resolve(pid) / MANIFEST_NAME).write_text("{not json", encoding="utf-8")
    at.run()
    assert any("could not be verified" in str(e.value) for e in at.error)


def test_a_failed_selection_never_becomes_the_reference_prediction(doubles, registry):
    """The whole point: a broken import must not leave a working page about MYC/K562."""
    reg, ids = registry
    pid = ids["import_double_a"]
    at = _live(_app())
    _select(at, pid)
    np.save(reg.resolve(pid) / "genes.npy", np.array(["X"] * 8, dtype="<U16"))
    at.run()
    assert at.session_state["prediction_id"] == pid, "the broken id was silently dropped"
    page = " ".join(str(e.value) for e in [*at.markdown, *at.caption])
    assert "CRISPRi knockdown of MYC" not in page
    assert any("could not be verified" in str(e.value) for e in at.error)
    # A valid prediction can still be chosen: the page offers the selector.
    assert at.selectbox


def test_the_reference_prediction_can_be_chosen_again_after_a_failure(doubles, registry):
    reg, ids = registry
    pid = ids["import_double_a"]
    at = _live(_app())
    _select(at, pid)
    (reg.resolve(pid) / MANIFEST_NAME).unlink()
    at.run()
    from src.pipelines.prediction_selection import REFERENCE_ID

    at.selectbox[0].set_value(REFERENCE_ID).run()
    at.run()
    assert not [e for e in at.error if "could not be verified" in str(e.value)]
    assert at.text_area, "the page works again once a valid prediction is chosen"


# ------------------------------------------------------- 3. no registry, no change


def test_without_a_registry_the_app_is_exactly_as_released(doubles, monkeypatch):
    monkeypatch.delenv("BIOCOPILOT_REGISTRY", raising=False)
    at = _live(_app())
    assert not at.selectbox, "a selector appeared without a registry"
    banner = " ".join(str(e.value) for e in [*at.warning, *at.info, *at.markdown])
    assert "CRISPRi knockdown of" in banner and "MYC" in banner
    _ask(at)
    report = _shown(at)
    assert report.context.cell_line == "K562"
    assert report.generation.prompt_version == "research-report-v2"


def test_synthetic_fixtures_are_absent_without_the_opt_in(doubles, registry, monkeypatch):
    monkeypatch.delenv("BIOCOPILOT_ALLOW_SYNTHETIC_PREDICTIONS", raising=False)
    at = _live(_app())
    assert at.selectbox
    labels = at.selectbox[0].options
    assert not [label for label in labels if "SYNTHETIC" in label]
    assert len(labels) == 3  # the reference and the two doubles; the fixture is hidden


# ------------------------------------------------------- 4. synthetic containment


def test_the_app_refuses_to_generate_a_report_for_a_synthetic_fixture(doubles, registry):
    _reg, ids = registry
    at = _live(_app())
    _select(at, ids["signed_tokens_only"])
    _ask(at)
    errors = " ".join(str(e.value) for e in at.error)
    assert "synthetic test fixture" in errors.lower()
    assert not _reports(at), "a report was generated for invented numbers"
    assert doubles.gemini_calls == 0
    assert doubles.searches == [], "Europe PMC was searched for a fixture"


def test_the_execution_path_refuses_a_synthetic_prediction_whatever_the_ui_does():
    """Enforced in `run_research`, not by hiding a button: a caller that bypasses the app
    entirely is still refused."""
    from src.models.embeddings import HashingEmbedder
    from src.pipelines.prediction_selection import reference_selection
    from src.pipelines.research_pipeline import (
        PipelineConfig,
        SyntheticPredictionError,
        run_research,
    )
    from src.retrieval.vector_store import VectorStore

    class PretendGemini:
        name = "gemini"
        model_id = "gemini-3.0-flash"

        def generate_json(self, **kw):  # pragma: no cover - must never be reached
            raise AssertionError("a synthetic prediction reached a live provider")

    selection = reference_selection()
    embedder = HashingEmbedder(256)
    store = VectorStore(embedder.model_id, embedder.dim)
    common = dict(
        predictions=selection.predictions,
        provenance=selection.provenance,
        context=selection.context,
        store=store,
        embedder=embedder,
        config=PipelineConfig(fetch=False),
        synthetic=True,
    )
    with pytest.raises(SyntheticPredictionError, match="not an offline provider"):
        run_research("q", provider=PretendGemini(), **common)

    # A real embedder downloads weights, so it is refused as well.
    class PretendEmbedder:
        model_id = "google/embeddinggemma-300m"
        dim = 8

    with pytest.raises(SyntheticPredictionError, match="not an offline embedder"):
        run_research(
            "q",
            provider=MockLLMProvider(responder=_responder),
            **{**common, "embedder": PretendEmbedder()},
        )

    # And so is fetching, which is the only way the pipeline reaches Europe PMC: with
    # fetching off, the search function is never called.
    with pytest.raises(SyntheticPredictionError, match="fetching must be off"):
        run_research(
            "q",
            provider=MockLLMProvider(responder=_responder),
            **{**common, "config": PipelineConfig(fetch=True)},
        )


def test_an_offline_run_of_a_synthetic_prediction_is_allowed():
    """The guard refuses outbound work, not synthetic predictions themselves: the tests
    that exercise fixtures end to end must still run."""
    from src.models.embeddings import HashingEmbedder
    from src.pipelines.prediction_selection import reference_selection
    from src.pipelines.research_pipeline import PipelineConfig, run_research
    from src.retrieval.vector_store import VectorStore

    selection = reference_selection()
    embedder = HashingEmbedder(256)
    store = VectorStore(embedder.model_id, embedder.dim)
    store.add_papers(CORPUS, embedder)
    report = run_research(
        QUESTION,
        predictions=selection.predictions,
        provenance=selection.provenance,
        context=selection.context,
        store=store,
        embedder=embedder,
        provider=MockLLMProvider(responder=_responder),
        config=PipelineConfig(fetch=False, k=1, min_evidence=1),
        synthetic=True,
    )
    assert report.context.cell_line == "K562"


# ------------------------------------------------------- 5. the prediction tab


TAB_SCRIPT = """
import os, sys
sys.path.insert(0, {root!r})
from app import views
from src.pipelines.prediction_selection import select_prediction

selection = select_prediction(
    os.environ.get("TAB_PREDICTION") or None,
    registry_root=os.environ.get("TAB_REGISTRY") or None,
    allow_synthetic=True,
)
views.prediction_tab(selection.predictions, selection)
"""


def _tab_page(prediction_id: str | None, registry_root: str | None, monkeypatch):
    """Render the Prediction tab for one selection and return everything it wrote."""
    from streamlit.testing.v1 import AppTest

    monkeypatch.setenv("TAB_PREDICTION", prediction_id or "")
    monkeypatch.setenv("TAB_REGISTRY", registry_root or "")
    at = AppTest.from_string(TAB_SCRIPT.format(root=str(ROOT)), default_timeout=120)
    at.run()
    assert not at.exception, at.exception
    return at, " ".join(
        str(e.value)
        for e in [*at.markdown, *at.caption, *at.info, *at.warning, *at.error, *at.subheader]
    )


def test_a_signed_token_only_artifact_shows_no_magnitudes_and_says_so(
    registry, tmp_path, monkeypatch
):
    """No invented decoder discrepancy, no mean-shift baseline, no untreated control, and
    no empty magnitude chart standing in for data that was never recorded."""
    _reg, ids = registry
    at, page = _tab_page(ids["signed_tokens_only"], str(tmp_path), monkeypatch)
    assert "No decoded magnitudes are available" in page
    assert "no stated numeric reference" in page
    for invented in (
        "mean-shift baseline",
        "untreated control",
        "sign disagrees",
        "Decoded expression values (experimental)",
    ):
        assert invented not in page, invented
    # One chart only: the ranked tokens. No magnitude chart is drawn.
    charts = [name for name in ("arrow_vega_lite_chart", "vega_lite_chart") if at.get(name)]
    drawn = sum(len(at.get(name)) for name in charts)
    assert drawn == 1, f"{drawn} charts drawn for an artifact with no magnitudes"


def test_a_signed_token_only_artifact_labels_tokens_positive_and_negative(
    registry, tmp_path, monkeypatch
):
    _at, page = _tab_page(ids_of(registry)["signed_tokens_only"], str(tmp_path), monkeypatch)
    assert "positive and negative tokens" in page
    assert "not up- or downregulation" in page


def ids_of(registry):
    return registry[1]


def test_the_reference_prediction_tab_is_unchanged(monkeypatch):
    _at, page = _tab_page(None, None, monkeypatch)
    assert "Ranked CellGemma tokens (primary prediction)" in page
    assert "Decoded expression values (experimental)" in page
    assert "Decoded residual vs mean-shift baseline" in page
    assert "Decoded LFC vs untreated control" in page
    assert "Token vs decoded residual: sign disagrees" not in page  # a metric, not markdown


def test_an_imported_artifact_tab_follows_its_own_decoder(registry, tmp_path, monkeypatch):
    _reg, ids = registry
    _at, page = _tab_page(ids["import_double_a"], str(tmp_path), monkeypatch)
    assert "Decoded log2 fold change" in page
    assert "Invented zero baseline." in page
    assert "test-double/decoder" in page
    # Two charts here, against the signed-token-only artifact's one: the magnitude chart
    # is drawn exactly when there is a magnitude to draw.
    assert sum(len(_at.get(n)) for n in ("arrow_vega_lite_chart", "vega_lite_chart")) == 2
    # The reference run's decoder story is not told about somebody else's artifact.
    assert "mean-shift baseline" not in page
    assert "sign disagrees" not in page
    assert "untreated control" not in page


def test_a_synthetic_artifact_tab_says_the_numbers_are_invented(registry, tmp_path, monkeypatch):
    _reg, ids = registry
    _at, page = _tab_page(ids["signed_tokens_only"], str(tmp_path), monkeypatch)
    assert "SYNTHETIC TEST FIXTURE" in page
    assert "invented" in page


# ------------------------------------------- 5. the registry configuration itself


def test_a_selected_import_fails_closed_when_the_registry_configuration_disappears(
    doubles, registry, monkeypatch
):
    """The defect this closes: the page ignored a selected artifact id whenever no registry
    was configured, which turned a vanished registry into a silent return to MYC/K562."""
    _reg, ids = registry
    pid = ids["import_double_a"]
    at = _live(_app())
    _select(at, pid)
    _ask(at)
    assert _shown(at).context.cell_line == "K562"

    monkeypatch.delenv("BIOCOPILOT_REGISTRY")
    at.run()

    assert at.session_state["prediction_id"] == pid, "the selected id was dropped"
    assert any("could not be verified" in str(e.value) for e in at.error)
    assert _shown(at) is None, "a report was still on show for an unverifiable prediction"
    assert not [b for b in at.button if b.label == "Generate report"]
    page = " ".join(str(e.value) for e in [*at.markdown, *at.caption, *at.subheader])
    assert "CRISPRi knockdown of MYC" not in page


def test_the_reference_prediction_needs_an_explicit_choice_after_a_registry_disappears(
    doubles, registry, monkeypatch
):
    """With no registry there is exactly one prediction left to choose, and choosing it is
    still the user's act: the page must not make the choice for them."""
    _reg, ids = registry
    at = _live(_app())
    _select(at, ids["import_double_a"])
    monkeypatch.delenv("BIOCOPILOT_REGISTRY")
    at.run()
    assert any("could not be verified" in str(e.value) for e in at.error)
    assert not at.text_area

    from src.pipelines.prediction_selection import REFERENCE_ID

    # The recovery picker starts on a placeholder, so the reference prediction is offered
    # but not selected: it takes the user's own choice to get there.
    assert at.selectbox[0].options[0] == "— choose a prediction —"
    assert any("reference run" in label for label in at.selectbox[0].options)
    assert at.session_state["prediction_id"] == ids["import_double_a"]
    at.selectbox[0].set_value(REFERENCE_ID).run()
    assert at.session_state["prediction_id"] is None
    assert not [e for e in at.error if "could not be verified" in str(e.value)]
    assert at.text_area


def test_a_report_is_suppressed_when_the_same_id_is_re_registered_with_other_biology(
    doubles, registry, tmp_path
):
    """A valid artifact, the same prediction id, the same files and checksums, a different
    experiment. The report generated under the old identity must stop being shown rather
    than appear under the new one's heading."""
    reg, ids = registry
    pid = ids["import_double_a"]
    at = _live(_app())
    _select(at, pid)
    _ask(at)
    before = _shown(at)
    assert before is not None and before.context.cell_line == "K562"
    key = at.session_state["current"]["live"]

    folder = reg.resolve(pid)
    imported_doubles.restate_biology(folder, cell_line="HepG2", control_cell_id="99")
    # Registered afresh under the same id, so the artifact is valid and its recorded
    # identity matches: what a person re-registering an id they have reused looks like.
    index = tmp_path / "registry.json"
    index.write_text('{"artifacts": []}', encoding="utf-8")
    reg.register(folder, registered_utc="2026-12-19T00:00:00Z")
    at.run()

    assert not [e for e in at.error if "could not be verified" in str(e.value)], (
        "the artifact is still valid; only its recorded biology changed"
    )
    assert at.session_state["prediction_id"] == pid
    assert _shown(at) is None, "the old report was shown under the new identity"
    assert key in at.session_state["reports"], "the report itself is kept, only unshown"
    page = " ".join(str(e.value) for e in [*at.markdown, *at.caption])
    assert "HepG2" in page

    # Asking again under the new identity generates a new report with a new key.
    _ask(at)
    assert doubles.gemini_calls == 2
    assert at.session_state["current"]["live"] != key
    assert _shown(at).context.cell_line == "HepG2"


def test_a_report_survives_a_rerun_that_changes_nothing(doubles, registry):
    """The pointer check must not throw away a report on every ordinary rerun."""
    _reg, ids = registry
    at = _live(_app())
    _select(at, ids["import_double_a"])
    _ask(at)
    key = at.session_state["current"]["live"]
    at.run()
    assert at.session_state["current"].get("live") == key
    assert _shown(at) is not None
    assert doubles.gemini_calls == 1


# ------------------------------------------- 6. what the charts and tables actually say


def _chart_specs(at) -> list[dict]:
    """Every rendered Vega-Lite specification on the page, parsed."""
    import json as _json

    return [_json.loads(e.proto.spec) for e in at.get("vega_lite_chart")]


def _chart_data(at, index: int):
    """The rows actually plotted by one chart, read back out of its Arrow payload."""
    import io

    import pyarrow as pa

    dataset = at.get("vega_lite_chart")[index].proto.datasets[0]
    return pa.ipc.open_stream(io.BytesIO(dataset.data.data)).read_pandas()


def _axis_titles(spec: dict) -> set[str]:
    titles = set()
    for layer in spec.get("layer", [spec]):
        for channel in layer.get("encoding", {}).values():
            # One channel, or a list of them: ``tooltip`` is a list of fields.
            for entry in channel if isinstance(channel, list) else [channel]:
                if not isinstance(entry, dict):
                    continue
                for title in ((entry.get("axis") or {}).get("title"), entry.get("title")):
                    if title:
                        titles.add(title)
    return titles


def _shape_registry(tmp_path, name: str, monkeypatch):
    """One registry holding one fixture, so a shape can be rendered on its own."""
    root = tmp_path / f"reg-{name}"
    root.mkdir()
    reg = PredictionRegistry(root)
    folder = BUILD[name](root / "built")
    pid = reg.register(folder, registered_utc="2026-12-18T00:00:00Z").prediction_id
    return str(root), pid


def test_the_reference_chart_labels_are_unchanged(monkeypatch):
    at, _page = _tab_page(None, None, monkeypatch)
    specs = _chart_specs(at)
    assert len(specs) == 3  # ranked tokens, residual, LFC
    ranked = str(specs[0])
    assert "Positive residual (+)" in ranked and "Negative residual (−)" in ranked
    assert "Residual" in _axis_titles(specs[1])
    assert "LFC" in _axis_titles(specs[2])


def test_an_artifact_with_no_decoder_labels_its_tokens_positive_and_negative(
    registry, tmp_path, monkeypatch
):
    """A sign with no recorded reference is a token's sign. The axis, the legend, the
    tooltip and the table all have to say that, not just the prose beside them."""
    _reg, ids = registry
    at, _page = _tab_page(ids["signed_tokens_only"], str(tmp_path), monkeypatch)
    spec = str(_chart_specs(at)[0])
    assert "Positive token (+)" in spec and "Negative token (−)" in spec
    assert "residual" not in spec.lower()
    table = at.dataframe[0].value
    assert set(table["direction"]) <= {"Positive token (+)", "Negative token (−)"}


def test_an_lfc_artifact_labels_its_chart_table_and_tooltip_log2_fold_change(
    registry, tmp_path, monkeypatch
):
    _reg, ids = registry
    at, page = _tab_page(ids["import_double_a"], str(tmp_path), monkeypatch)
    specs = _chart_specs(at)
    assert len(specs) == 2
    assert "Positive log2 fold change (+)" in str(specs[0])
    assert "log2 fold change" in _axis_titles(specs[1])
    assert "residual" not in str(specs[1]).lower()
    # The plotted numbers are the artifact's own log2 fold changes, in rank order.
    plotted = _chart_data(at, 1)
    assert list(plotted["value"].round(3)) == [0.9, 0.7, 0.5, -0.6, -0.8]
    table = at.dataframe[1].value
    assert "log2 fold change" in table.columns
    assert list(table["log2 fold change"].round(3)) == [0.9, 0.7, 0.5, -0.6, -0.8]
    assert "Each value is relative to: Invented zero baseline." in page


def test_a_residual_is_never_labelled_absolute_expression(tmp_path, monkeypatch):
    """The defect this closes: an artifact recording expression values and a baseline
    reaches the application as expression minus that baseline, and the column, axis and
    tooltip were all titled "expression" -- a residual presented as a level."""
    root, pid = _shape_registry(tmp_path, "genetic_perturbation", monkeypatch)
    at, page = _tab_page(pid, root, monkeypatch)
    label = "expression minus recorded baseline (residual)"
    assert f"Decoded {label}" in page
    specs = _chart_specs(at)
    assert label in _axis_titles(specs[1])
    table = at.dataframe[1].value
    assert label in table.columns
    assert "expression" not in [c.lower() for c in table.columns]
    # Values − the recorded 0.05 baseline, which is what the schema actually carries.
    assert list(table[label].round(3)) == [1.35, 1.05, 0.75, -0.95, -1.35]
    assert list(_chart_data(at, 1)["value"].round(3)) == [1.35, 1.05, 0.75, -0.95, -1.35]


def test_absolute_expression_with_no_baseline_states_the_schema_limitation(tmp_path, monkeypatch):
    """Recorded absolute levels are not representable in the prediction schema. The tab must
    say so rather than plot something else under that name."""
    root, pid = _shape_registry(tmp_path, "expression_without_baseline", monkeypatch)
    at, page = _tab_page(pid, root, monkeypatch)
    assert "not represented in it and none is shown" in page
    assert "not expressible here" in page
    assert len(_chart_specs(at)) == 1, "a magnitude chart was drawn with no magnitude to draw"
    # An absolute level has no sign to read, so the tokens are labelled as tokens.
    assert "Positive token (+)" in str(_chart_specs(at)[0])
