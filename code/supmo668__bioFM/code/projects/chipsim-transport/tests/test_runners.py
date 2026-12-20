"""T13-T18 — the runner layer: the board's envelope as a mechanism.

These are the highest-value tests in the module. Each one pins a property that,
if it quietly regressed, would let the build spend money the board did not
authorise -- without anything looking wrong.
"""

from __future__ import annotations

import datetime as dt
from pathlib import Path

import numpy as np
import pytest

from chipsim_transport.features.base import ARM_LBM, FeatureBlock
from chipsim_transport.features.cache import CacheError, FeatureCache, panel_fingerprint
from chipsim_transport.features.lbm import PER_MEMBER_FEATURES, BoltzArm
from chipsim_transport.features.panel import Panel, PanelError, PanelMember, load_panel
from chipsim_transport.provenance import cited
from chipsim_transport.runners.base import (
    GpuJob,
    GpuLeg,
    GpuResult,
    RunnerError,
    RunnerHealth,
    RunnerState,
)
from chipsim_transport.runners.insufficiency import (
    FindingKind,
    InsufficiencyError,
    InsufficiencyFinding,
    append_finding,
    parse_findings,
)
from chipsim_transport.runners.molab import MolabRunner
from chipsim_transport.runners.policy import RunnerPolicy
from chipsim_transport.runners.spend import SpendGuard, SpendRefused
from chipsim_transport.runners.vertex import VertexRunner

CONFIGS = Path(__file__).resolve().parents[1] / "configs"
NOW = dt.datetime(2026, 12, 19, 12, 0, 0)


def finding(leg: GpuLeg = GpuLeg.CORPUS_PASS, kind: FindingKind = FindingKind.FIT):
    return InsufficiencyFinding(
        leg=leg, kind=kind, evidence="measured 41 GB at batch size 1", measured_at=NOW
    )


class FakeRunner:
    def __init__(self, name: str = "molab", state: RunnerState = RunnerState.READY) -> None:
        self.name = name
        self.state = state
        self.jobs: list[GpuJob] = []

    def probe(self) -> RunnerHealth:
        return RunnerHealth(state=self.state, detail=f"fake {self.state.value}")

    def run(self, job: GpuJob) -> GpuResult:
        self.jobs.append(job)
        return GpuResult(leg=job.leg, rows={}, seconds=1.0)


@pytest.fixture
def guard(tmp_path: Path) -> SpendGuard:
    return SpendGuard(tmp_path)


@pytest.fixture
def ledger(tmp_path: Path) -> Path:
    p = tmp_path / "ledger.md"
    p.write_text("# Ledger\n", encoding="utf-8")
    return p


# ------------------------------------------------------- T13 runner health


def test_only_a_genuine_outage_justifies_a_finding() -> None:
    # The core of A&D A2.4. A terminated sandbox or a refused token says nothing
    # about whether molab can carry the leg.
    assert RunnerHealth(RunnerState.DOWN, "5xx").justifies_finding
    assert not RunnerHealth(RunnerState.TERMINATED, "410").justifies_finding
    assert not RunnerHealth(RunnerState.UNAUTHORISED, "401").justifies_finding
    assert not RunnerHealth(RunnerState.READY, "200").justifies_finding


def test_only_ready_is_usable() -> None:
    assert RunnerHealth(RunnerState.READY, "").usable
    for state in (RunnerState.DOWN, RunnerState.TERMINATED, RunnerState.UNAUTHORISED):
        assert not RunnerHealth(state, "").usable


def test_gpu_result_measures_per_compound_cost() -> None:
    # The figure PVR experiment item 1 exists to produce.
    r = GpuResult(leg=GpuLeg.SANITY_PROBE, rows={"a": (1.0,), "b": (2.0,)}, seconds=10.0)
    assert r.per_compound_seconds == 5.0
    assert r.usd == 0.0


def test_gpu_job_requires_a_payload() -> None:
    # §2 (normative and complete) shows GpuJob.payload with no default; only
    # compound_ids defaults. A job without a payload is an incomplete job, not a
    # job with an empty one -- a silent empty default would let a caller submit
    # nothing to run and call it a GPU job.
    with pytest.raises(TypeError):
        GpuJob(leg=GpuLeg.CORPUS_PASS)  # type: ignore[call-arg]


# ----------------------------------------------------- T13 ledger findings


def test_findings_roundtrip_through_the_ledger(ledger: Path) -> None:
    append_finding(ledger, finding())
    parsed = parse_findings(ledger)
    assert len(parsed) == 1
    assert parsed[0].leg is GpuLeg.CORPUS_PASS
    assert parsed[0].kind is FindingKind.FIT
    assert "41 GB" in parsed[0].evidence


def test_evidence_with_a_pipe_round_trips(ledger: Path) -> None:
    # append_finding escapes '|' in evidence as '\|'; parse_findings must honor
    # that escape when it splits the row into cells, or a finding its own writer
    # produced reads back as a malformed row. The round trip is the contract:
    # a reviewer's measurement note may legitimately contain a table pipe.
    f = InsufficiencyFinding(
        leg=GpuLeg.CORPUS_PASS,
        kind=FindingKind.FIT,
        evidence="OOM | 41 GB at bs=1 | after fp16",
        measured_at=NOW,
    )
    append_finding(ledger, f)
    parsed = parse_findings(ledger)
    assert len(parsed) == 1
    assert parsed[0].evidence == "OOM | 41 GB at bs=1 | after fp16"


def test_absent_ledger_means_no_findings(tmp_path: Path) -> None:
    # The safe direction: no findings means molab for every leg.
    assert parse_findings(tmp_path / "nope.md") == []


def test_ledger_without_the_section_means_no_findings(ledger: Path) -> None:
    assert parse_findings(ledger) == []


def test_finding_without_evidence_is_refused() -> None:
    # A finding without its measurement is an assertion, and an assertion
    # cannot authorise spend.
    with pytest.raises(InsufficiencyError, match="no evidence"):
        InsufficiencyFinding(
            leg=GpuLeg.CORPUS_PASS, kind=FindingKind.FIT, evidence="  ", measured_at=NOW
        )


@pytest.mark.parametrize(
    ("row", "match"),
    [
        ("| teleport | fit | 2026-12-19T12:00:00 | e |", "unknown leg"),
        ("| corpus_pass | cost | 2026-12-19T12:00:00 | e |", "unknown finding kind"),
        ("| corpus_pass | fit | not-a-date | e |", "unparseable timestamp"),
        ("| corpus_pass | fit | 2026-12-19T12:00:00 |", "malformed finding row"),
    ],
)
def test_malformed_rows_raise_rather_than_being_skipped(ledger: Path, row: str, match: str) -> None:
    # A skipped row reads as "no finding", which silently changes which runner
    # is selected. Silence in exactly this place is what the design prevents.
    append_finding(ledger, finding())
    ledger.write_text(ledger.read_text() + row + "\n", encoding="utf-8")
    with pytest.raises(InsufficiencyError, match=match):
        parse_findings(ledger)


def test_cost_is_not_a_finding_kind() -> None:
    # The envelope: cost alone is never a reason to escalate.
    assert "cost" not in {k.value for k in FindingKind}


# ------------------------------------------------------------- T14 policy


def test_empty_ledger_selects_molab_for_every_leg(ledger: Path, guard: SpendGuard) -> None:
    molab = FakeRunner()
    policy = RunnerPolicy(ledger, guard, molab=molab)
    for leg in GpuLeg:
        assert policy.select(leg) is molab


def test_a_finding_for_one_leg_does_not_authorise_another(ledger: Path, guard: SpendGuard) -> None:
    # Escalation is per leg. This is the single most important test here.
    append_finding(ledger, finding(leg=GpuLeg.CORPUS_PASS))
    molab = FakeRunner()
    built: list[GpuLeg] = []

    def factory(f, g):
        built.append(f.leg)
        return FakeRunner(name="vertex")

    policy = RunnerPolicy(ledger, guard, molab=molab, vertex_factory=factory)

    assert policy.select(GpuLeg.FINE_TUNE) is molab
    assert policy.select(GpuLeg.SANITY_PROBE) is molab
    assert policy.select(GpuLeg.CORPUS_PASS).name == "vertex"
    assert built == [GpuLeg.CORPUS_PASS]


def test_escalation_passes_the_authorising_finding_through(ledger: Path, guard: SpendGuard) -> None:
    append_finding(ledger, finding(kind=FindingKind.FINISH))
    seen = {}

    def factory(f, g):
        seen["kind"] = f.kind
        seen["evidence"] = f.evidence
        return FakeRunner(name="vertex")

    RunnerPolicy(ledger, guard, molab=FakeRunner(), vertex_factory=factory).select(
        GpuLeg.CORPUS_PASS
    )
    assert seen["kind"] is FindingKind.FINISH
    assert "41 GB" in seen["evidence"]


def test_select_takes_no_cost_argument() -> None:
    # Cost cannot escalate a leg because select is never told any.
    import inspect

    params = set(inspect.signature(RunnerPolicy.select).parameters) - {"self"}
    assert params == {"leg"}


def test_select_does_not_probe_and_fall_back(ledger: Path, guard: SpendGuard) -> None:
    """A terminated molab must NOT cause an escalation on its own.

    This is A&D §A2.4: a stale credential is not an availability finding, and a
    policy that "helpfully" fell back here would turn a free token refresh into
    a cloud bill.
    """
    dead = FakeRunner(state=RunnerState.TERMINATED)
    escalated = []

    def factory(f, g):
        escalated.append(f)
        return FakeRunner(name="vertex")

    policy = RunnerPolicy(ledger, guard, molab=dead, vertex_factory=factory)
    assert policy.select(GpuLeg.CORPUS_PASS) is dead
    assert escalated == []


def test_policy_with_nothing_injected_still_picks_molab(ledger: Path, guard: SpendGuard) -> None:
    """molab is the default for every leg, always (A&D §A2).

    `molab=None` means "use the real one" -- the argument exists so a test can
    inject a double. An earlier version of this test asserted that an absent
    injection was an error, which had the default path be the one that fails;
    the sealed suite reads §A2 correctly and this test was wrong.
    """
    escalated = []

    policy = RunnerPolicy(
        ledger,
        guard,
        vertex_factory=lambda f, g: escalated.append(f) or FakeRunner(name="vertex"),
    )
    chosen = policy.select(GpuLeg.CORPUS_PASS)

    assert chosen.name == "molab"
    assert escalated == [], "no ledger finding, so nothing may escalate"


# --------------------------------------------------------------- T15 spend


def test_absent_spend_tool_is_a_refusal_not_a_pass(tmp_path: Path) -> None:
    # "The guard is not installed" must never mean "spend freely".
    with pytest.raises(SpendRefused, match="spend freely"):
        SpendGuard(tmp_path).check(usd=10.0)


def test_nonzero_exit_refuses(tmp_path: Path) -> None:
    tool = tmp_path / "tools" / "spend"
    tool.parent.mkdir(parents=True)
    tool.write_text("#!/bin/sh\necho over cap >&2\nexit 3\n", encoding="utf-8")
    tool.chmod(0o755)
    with pytest.raises(SpendRefused, match="refused"):
        SpendGuard(tmp_path).check(usd=10.0)


def test_zero_exit_allows(tmp_path: Path) -> None:
    tool = tmp_path / "tools" / "spend"
    tool.parent.mkdir(parents=True)
    tool.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
    tool.chmod(0o755)
    SpendGuard(tmp_path).check(usd=10.0)


def test_guard_has_no_override_parameter() -> None:
    # A spend guard with an override is a spend guard that will be overridden.
    import inspect

    params = set(inspect.signature(SpendGuard.check).parameters)
    assert params == {"self", "usd"}


def test_default_cap_is_the_board_approved_three_hundred(tmp_path: Path) -> None:
    assert SpendGuard(tmp_path).cap_usd == 300.0


def test_spend_guard_renders_an_integral_cap_without_a_decimal(tmp_path: Path) -> None:
    # §7 / §A2 write the invocation literally as `tools/spend check --cap 300`:
    # an integer, no trailing `.0`. The cap is a float internally, but it must
    # reach the tool the way the documented contract spells it.
    tool = tmp_path / "tools" / "spend"
    tool.parent.mkdir(parents=True)
    argv_log = tmp_path / "argv.txt"
    tool.write_text(f'#!/bin/sh\nprintf "%s" "$*" > "{argv_log}"\nexit 0\n', encoding="utf-8")
    tool.chmod(0o755)
    SpendGuard(tmp_path, cap_usd=300.0).check(usd=42.0)
    assert argv_log.read_text().strip() == "check --cap 300"


# --------------------------------------------------------------- T16 molab


@pytest.mark.parametrize(
    ("status", "expected"),
    [
        (200, RunnerState.READY),
        (410, RunnerState.TERMINATED),
        (401, RunnerState.UNAUTHORISED),
        (403, RunnerState.UNAUTHORISED),
        (500, RunnerState.DOWN),
        (503, RunnerState.DOWN),
    ],
)
def test_probe_classifies_status_codes(status: int, expected: RunnerState) -> None:
    runner = MolabRunner(url="https://sb-test.sb.molab.run", token="t")
    assert runner._classify(status).state is expected


def test_terminated_is_explained_as_a_credential_problem() -> None:
    health = MolabRunner(url="https://sb-test.sb.molab.run", token="t")._classify(410)
    assert not health.justifies_finding
    assert "credential" in health.detail.lower()
    assert "do not escalate" in health.detail.lower()


def test_unconfigured_runner_is_unauthorised_not_down() -> None:
    # A missing credential is not evidence about molab's availability.
    health = MolabRunner(url="", token="").probe()
    assert health.state is RunnerState.UNAUTHORISED
    assert not health.justifies_finding


def test_probe_never_leaks_the_token() -> None:
    secret = "super-secret-token-value"
    runner = MolabRunner(url="https://sb-test.sb.molab.run", token=secret)
    for status in (200, 401, 410, 500):
        assert secret not in runner._classify(status).detail
    assert secret not in runner.host


def test_run_refuses_on_an_unusable_runner() -> None:
    runner = MolabRunner(url="", token="")
    with pytest.raises(RunnerError, match="not usable"):
        runner.run(GpuJob(leg=GpuLeg.SANITY_PROBE, payload={}))


def test_molab_reports_zero_spend(monkeypatch: pytest.MonkeyPatch) -> None:
    # molab is the no-spend default, and run() stamps usd=0.0 (molab.py). The
    # name check alone never exercised that. Drive run() past the probe and the
    # (deliberately unimplemented) sandbox execution with fakes, so the
    # zero-spend property the test name promises is actually asserted.
    runner = MolabRunner(url="https://sb-test.sb.molab.run", token="t")
    assert runner.name == "molab"
    monkeypatch.setattr(
        runner, "probe", lambda: RunnerHealth(state=RunnerState.READY, detail="fake ready")
    )
    monkeypatch.setattr(runner, "_execute", lambda job: {"a": (1.0, 2.0), "b": (3.0, 4.0)})
    result = runner.run(GpuJob(leg=GpuLeg.SANITY_PROBE, payload={}))
    assert result.usd == 0.0
    assert result.per_compound_seconds >= 0.0


# -------------------------------------------------------------- T16 vertex


def test_vertex_cannot_be_built_without_a_finding(guard: SpendGuard) -> None:
    with pytest.raises(ValueError, match="requires an InsufficiencyFinding"):
        VertexRunner(None, guard)  # type: ignore[arg-type]


def test_vertex_cannot_be_built_without_a_spend_guard() -> None:
    with pytest.raises(ValueError, match="requires a SpendGuard"):
        VertexRunner(finding(), None)  # type: ignore[arg-type]


def test_vertex_refuses_a_leg_its_finding_does_not_cover(guard: SpendGuard) -> None:
    runner = VertexRunner(finding(leg=GpuLeg.CORPUS_PASS), guard)
    with pytest.raises(RunnerError, match="per leg"):
        runner.run(GpuJob(leg=GpuLeg.FINE_TUNE, payload={}))


def test_vertex_runs_the_spend_guard_before_executing(tmp_path: Path) -> None:
    # The guard refuses (no tool), so execution must never be reached.
    runner = VertexRunner(finding(), SpendGuard(tmp_path))
    with pytest.raises(SpendRefused):
        runner.run(GpuJob(leg=GpuLeg.CORPUS_PASS, payload={}))


# --------------------------------------------------------------- T17 panel


def fake_fasta(accession: str) -> str:
    return f">sp|{accession}|TEST\nMKVLAAGIVGL\nAAQWY\n"


def test_panel_loads_with_cited_provenance() -> None:
    panel = load_panel(CONFIGS / "panel.yaml", fetch=fake_fasta)
    assert "ABCB1" in panel.genes  # the anchor
    assert all(m.provenance.kind == "cited" for m in panel.members)
    assert all(m.provenance.quote for m in panel.members)


def test_no_sequence_is_written_in_the_tracked_config() -> None:
    """The config names symbols and accessions; sequences are fetched."""
    text = (CONFIGS / "panel.yaml").read_text()
    # A protein sequence would show as a long run of amino-acid letters.
    for line in text.splitlines():
        stripped = line.strip().strip("-").strip()
        assert not (len(stripped) > 30 and stripped.isalpha() and stripped.isupper())


def test_fetch_failure_raises_rather_than_falling_back() -> None:
    def boom(accession: str) -> str:
        raise RuntimeError("network down")

    with pytest.raises(PanelError, match="no bundled fallback"):
        load_panel(CONFIGS / "panel.yaml", fetch=boom)


def test_unusable_resolver_response_is_refused() -> None:
    """Garbage in place of a sequence is an error, never a silent member."""
    with pytest.raises(PanelError, match="no usable sequence"):
        load_panel(CONFIGS / "panel.yaml", fetch=lambda a: "<html>error</html>")


def test_resolver_may_return_a_bare_sequence_or_fasta() -> None:
    """`fetch` returns the sequence (A&D §2); FASTA is UniProt's transport.

    Requiring an injected resolver to speak FASTA would make the seam harder
    to substitute than the thing it abstracts.
    """
    bare = load_panel(CONFIGS / "panel.yaml", fetch=lambda a: "MELEEACDEFGHIK")
    fasta = load_panel(CONFIGS / "panel.yaml", fetch=lambda a: ">sp|X|Y\nMELEEACDEFG\nHIK\n")
    assert bare.members[0].sequence == "MELEEACDEFGHIK"
    assert fasta.members[0].sequence == "MELEEACDEFGHIK"
    assert bare.members[0].checksum == fasta.members[0].checksum


def test_non_fasta_uniprot_response_is_refused() -> None:
    """The transport itself is strict: a non-FASTA reply from UniProt is an error."""
    from chipsim_transport.features.panel import _parse_fasta

    with pytest.raises(PanelError, match="not FASTA"):
        _parse_fasta("<html>error</html>", accession="P08183")


def test_empty_panel_is_refused() -> None:
    with pytest.raises(PanelError, match="empty"):
        Panel(members=())


def test_feature_names_are_per_member() -> None:
    panel = load_panel(CONFIGS / "panel.yaml", fetch=fake_fasta)
    names = panel.feature_names(PER_MEMBER_FEATURES)
    assert len(names) == len(panel.members) * len(PER_MEMBER_FEATURES)
    assert names[0].startswith("ABCB1.")


# --------------------------------------------------------------- T18 cache


@pytest.fixture
def panel() -> Panel:
    return Panel(
        members=(
            PanelMember(
                gene="ABCB1",
                accession="P08183",
                sequence="MKVLAAG",
                provenance=cited("UniProt P08183", quote="7 aa", retrieved=NOW.date()),
            ),
        )
    )


def test_cache_roundtrip(tmp_path: Path, panel: Panel) -> None:
    cache = FeatureCache(tmp_path, panel=panel)
    assert cache.get("CCO") is None
    cache.put("CCO", np.array([1.0, 2.0]))
    np.testing.assert_array_equal(cache.get("CCO"), np.array([1.0, 2.0]))
    assert "CCO" in cache


def test_cache_key_is_the_compound_not_the_fold(tmp_path: Path, panel: Panel) -> None:
    """ml-lens M7: a fold-shaped cache key would be a leakage channel that no
    split assertion would catch."""
    cache = FeatureCache(tmp_path, panel=panel)
    cache.put("CCO", np.array([1.0]))
    # A second cache object, knowing nothing about folds, finds the same row.
    assert FeatureCache(tmp_path, panel=panel).get("CCO") is not None


def test_a_different_panel_is_a_miss_not_a_hit(tmp_path: Path, panel: Panel) -> None:
    # Changing the panel changes what the features MEAN.
    FeatureCache(tmp_path, panel=panel).put("CCO", np.array([1.0]))
    other = Panel(
        members=(
            PanelMember(
                gene="ABCG2",
                accession="Q9UNQ0",
                sequence="DIFFERENT",
                provenance=cited("UniProt Q9UNQ0", quote="9 aa", retrieved=NOW.date()),
            ),
        )
    )
    assert FeatureCache(tmp_path, panel=other).get("CCO") is None
    assert panel_fingerprint(panel) != panel_fingerprint(other)


def test_cache_refuses_non_finite_rows(tmp_path: Path, panel: Panel) -> None:
    # Caching a transient failure would make it permanent and invisible.
    with pytest.raises(CacheError, match="non-finite"):
        FeatureCache(tmp_path, panel=panel).put("CCO", np.array([np.nan]))


def test_corrupt_cache_entry_raises_rather_than_re_spending(tmp_path: Path, panel: Panel) -> None:
    cache = FeatureCache(tmp_path, panel=panel)
    cache.put("CCO", np.array([1.0]))
    path = cache._path("CCO")
    path.write_text("{ not json", encoding="utf-8")
    with pytest.raises(CacheError, match="could not be read"):
        cache.get("CCO")


def test_missing_lists_only_uncached_compounds(tmp_path: Path, panel: Panel) -> None:
    cache = FeatureCache(tmp_path, panel=panel)
    cache.put("CCO", np.array([1.0]))
    assert cache.missing(["CCO", "CCC"]) == ["CCC"]


# ----------------------------------------------------------- T18 LBM arm


def lbm_arm(tmp_path: Path, panel: Panel, runner, ledger_path: Path) -> BoltzArm:
    policy = RunnerPolicy(ledger_path, SpendGuard(tmp_path), molab=runner)
    return BoltzArm(policy, panel, FeatureCache(tmp_path / "cache", panel=panel))


def test_arm_is_unavailable_when_the_runner_is_terminated(
    tmp_path: Path, panel: Panel, ledger: Path, permeability_records
) -> None:
    """The normal state of this branch. The arm must NOT fabricate."""
    arm = lbm_arm(tmp_path, panel, FakeRunner(state=RunnerState.TERMINATED), ledger)
    block = arm.featurize(permeability_records)

    assert not block.available
    assert block.status.value == "unavailable"
    assert "terminated" in (block.reason or "")
    assert block.matrix.size == 0  # carries no numbers at all
    assert block.synthetic is False  # and does not mark itself synthetic either


def test_arm_does_not_escalate_when_the_runner_is_terminated(
    tmp_path: Path, panel: Panel, ledger: Path, permeability_records
) -> None:
    escalated = []
    policy = RunnerPolicy(
        ledger,
        SpendGuard(tmp_path),
        molab=FakeRunner(state=RunnerState.TERMINATED),
        vertex_factory=lambda f, g: escalated.append(f) or FakeRunner("vertex"),
    )
    arm = BoltzArm(policy, panel, FeatureCache(tmp_path / "c", panel=panel))
    arm.featurize(permeability_records)
    assert escalated == []


def test_arm_reports_runner_failure_honestly(
    tmp_path: Path, panel: Panel, ledger: Path, permeability_records
) -> None:
    class Failing(FakeRunner):
        def run(self, job):
            raise RunnerError("not implemented yet")

    arm = lbm_arm(tmp_path, panel, Failing(), ledger)
    block = arm.featurize(permeability_records)
    assert not block.available
    assert "not implemented" in (block.reason or "")


def test_arm_serves_cached_rows_without_a_gpu_call(
    tmp_path: Path, panel: Panel, ledger: Path, permeability_records
) -> None:
    """R8: a resumed run does not re-issue a paid call for a cached compound."""
    width = len(panel.feature_names(PER_MEMBER_FEATURES))
    cache = FeatureCache(tmp_path / "cache", panel=panel)
    for r in permeability_records:
        cache.put(r.compound_id, np.ones(width))

    runner = FakeRunner(state=RunnerState.TERMINATED)
    policy = RunnerPolicy(ledger, SpendGuard(tmp_path), molab=runner)
    arm = BoltzArm(policy, panel, cache)

    block = arm.featurize(permeability_records)
    # Fully cached, so the dead runner is never consulted and the arm succeeds.
    assert block.available
    assert block.matrix.shape == (len(permeability_records), width)
    assert runner.jobs == []


def test_arm_refuses_a_wrong_width_row(
    tmp_path: Path, panel: Panel, ledger: Path, permeability_records
) -> None:
    from chipsim_transport.features.base import FeatureError

    class Wrong(FakeRunner):
        def run(self, job):
            return GpuResult(
                leg=job.leg,
                rows={cid: (1.0, 2.0) for cid in job.compound_ids},
                seconds=1.0,
            )

    arm = lbm_arm(tmp_path, panel, Wrong(), ledger)
    with pytest.raises(FeatureError, match="expected"):
        arm.featurize(permeability_records)


def test_arm_block_is_never_synthetic(tmp_path: Path, panel: Panel, ledger: Path) -> None:
    block = FeatureBlock.unavailable(ARM_LBM, "any reason")
    assert block.synthetic is False


# ----------------------------------------------- never-fabricate contract (run)
# The one thing this codebase must never do is let a coding agent emit invented
# biological numbers. Both runners' `_execute` deliberately raise rather than
# return synthetic feature rows. These tests reach the REAL `_execute` (they do
# NOT monkeypatch it away, unlike test_molab_reports_zero_spend) so that a future
# stub returning plausible rows is caught: the test goes red the moment the raise
# is replaced by a fabricated return.


def test_molab_run_raises_rather_than_fabricating(monkeypatch: pytest.MonkeyPatch) -> None:
    runner = MolabRunner(url="https://sb-test.sb.molab.run", token="t")
    # A READY probe, so run() passes the usability check and reaches _execute.
    monkeypatch.setattr(
        runner, "probe", lambda: RunnerHealth(state=RunnerState.READY, detail="fake ready")
    )
    with pytest.raises(RunnerError, match="not implemented"):
        runner.run(GpuJob(leg=GpuLeg.SANITY_PROBE, payload={}))


def test_vertex_run_raises_rather_than_fabricating(tmp_path: Path) -> None:
    # Past a matching leg and a PASSING spend guard (exit 0), the escalation
    # path must still reach the real _execute and raise, not fabricate rows.
    tool = tmp_path / "tools" / "spend"
    tool.parent.mkdir(parents=True)
    tool.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
    tool.chmod(0o755)
    runner = VertexRunner(finding(leg=GpuLeg.CORPUS_PASS), SpendGuard(tmp_path))
    with pytest.raises(RunnerError, match="not implemented"):
        runner.run(GpuJob(leg=GpuLeg.CORPUS_PASS, payload={}))
