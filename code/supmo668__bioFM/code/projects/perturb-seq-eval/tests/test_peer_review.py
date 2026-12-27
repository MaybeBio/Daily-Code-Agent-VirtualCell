"""Unit tests of the peer-review checker (C9) and the citation collector (C8).

Spec: airdlc/context/perturb-seq-peer-review/AND.md (Per-requirement spec) and PLAN.md phase 1.
Each test builds a small fixture repository in tmp_path (a git repo with the project layout and a
`v0.6.3` tag), so no test depends on the real repository's history.
"""

from __future__ import annotations

import datetime as dt
import gzip as _gzip
import hashlib
import html as _html
import importlib.util
import io as _io
import json
import math
import os
import re
import shutil
import subprocess
import sys
import zipfile as _zipfile
from pathlib import Path

import pytest
import requests
import yaml

ROOT = Path(__file__).resolve().parents[1]
FIXTURES = Path(__file__).resolve().parent / "fixtures" / "peer_review"
PROJ = "projects/perturb-seq-eval"
PR_REL = f"{PROJ}/paper/peer_review"
APPROVALS_REL = "airdlc/context/perturb-seq-peer-review/approvals.md"


def _load(rel: str, name: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / rel)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    try:
        spec.loader.exec_module(mod)
    finally:
        sys.modules.pop(name, None)
    return mod


check = _load("scripts/peer_review/check.py", "peer_review_check")


def _git(repo: Path, *args: str) -> str:
    return subprocess.run(
        ["git", "-C", str(repo), *args], check=True, capture_output=True, text=True
    ).stdout


@pytest.fixture(scope="session")
def repo_template(tmp_path_factory) -> Path:
    """A fixture repository: the project layout, every locked path, approvals rows 6, 12 and 14,
    committed and tagged `v0.6.3`. Built once; each test gets a copy."""
    r = tmp_path_factory.mktemp("template") / "repo"
    p = r / PROJ
    for rel in (
        "paper/PREREGISTRATION.md",
        "artifacts/v0.6.0/results.json",
        "configs/runs/run.yaml",
        "scripts/paper/fill_v060_numbers.py",
        "scripts/paper/fill_v060_exploratory.py",
        "scripts/paper/make_v060_figures.py",
        "paper/sections/generated_numbers.tex",
        "paper/sections/generated_exploratory.tex",
        "paper/sections/intro.tex",
        "paper/SUBMISSION.md",
    ):
        f = p / rel
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text(f"{rel}\n")
    (p / "tests").mkdir(parents=True)
    (p / "tests" / "test_fill_v060_numbers.py").write_text(
        "def test_a():\n    assert 1\n    assert 2\n"
    )
    (p / "tests" / "test_fill_v060_exploratory.py").write_text("def test_b():\n    assert 1\n")
    (p / "paper" / "peer_review").mkdir(parents=True)
    (p / "paper" / "peer_review" / ".gitkeep").write_text("")
    appr = r / APPROVALS_REL
    appr.parent.mkdir(parents=True)
    appr.write_text((FIXTURES / "approvals.md").read_text())
    _git(r.parent, "init", "-q", str(r))
    _git(r, "config", "user.email", "t@example.org")
    _git(r, "config", "user.name", "t")
    _git(r, "add", "-A")
    _git(r, "commit", "-q", "-m", "base")
    _git(r, "tag", "v0.6.3")
    return r


@pytest.fixture
def repo(repo_template: Path, tmp_path: Path) -> Path:
    r = tmp_path / "repo"
    shutil.copytree(repo_template, r, symlinks=True)
    return r


def run(repo: Path, deliverable: str, today: str = "2026-12-17") -> tuple[int, list[str]]:
    lines: list[str] = []
    code = check.main([deliverable, "--root", str(repo), "--today", today], out=lines.append)
    return code, lines


def pr(repo: Path) -> Path:
    return repo / PR_REL


def write_yaml(path: Path, data) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yaml.safe_dump(data, sort_keys=False))


# ---------------------------------------------------------------- 1.1 lock check, stopped, all


def test_all_on_empty_peer_review_dir_exits_0(repo):
    code, lines = run(repo, "all")
    assert code == 0, lines
    assert lines == []


@pytest.mark.parametrize(
    "rel",
    [
        "paper/PREREGISTRATION.md",
        "artifacts/v0.6.0/results.json",
        "configs/runs/run.yaml",
        "scripts/paper/fill_v060_numbers.py",
        "scripts/paper/fill_v060_exploratory.py",
        "scripts/paper/make_v060_figures.py",
        "paper/sections/generated_numbers.tex",
        "paper/sections/generated_exploratory.tex",
    ],
)
def test_lock_fails_on_a_change_to_any_locked_path(repo, rel):
    (repo / PROJ / rel).write_text("changed\n")
    _git(repo, "commit", "-qam", "edit")
    code, lines = run(repo, "lock")
    assert code == 1
    assert any(rel in ln for ln in lines), lines


def test_lock_fails_on_an_uncommitted_or_new_locked_file(repo):
    (repo / PROJ / "configs/runs/new.yaml").write_text("x\n")
    code, lines = run(repo, "lock")
    assert code == 1
    assert any("configs/runs/new.yaml" in ln for ln in lines)


def test_lock_passes_with_a_change_outside_the_locked_paths(repo):
    (repo / PROJ / "paper/sections/intro.tex").write_text("reworded\n")
    _git(repo, "commit", "-qam", "edit")
    code, lines = run(repo, "lock")
    assert code == 0, lines


@pytest.mark.parametrize("change", ["ruled", "other", "more", "uncommitted", "base"])
def test_lock_passes_only_the_exact_ruled_change(repo, monkeypatch, change):
    """A ruled change passes on its two pinned blobs; any other content of that file still fails."""
    rel = "scripts/paper/fill_v060_numbers.py"
    path = repo / PROJ / rel
    before = _git(repo, "rev-parse", f"v0.6.3:{PROJ}/{rel}").strip()
    path.write_text("ruled\n")
    after = _git(repo, "hash-object", str(path)).strip()
    pin = ("0" * 40 if change == "base" else before, after, "test")
    monkeypatch.setattr(check, "RULED_LOCK_CHANGES", {rel: pin})
    if change in ("other", "more"):
        path.write_text("other\n" if change == "other" else "ruled\nmore\n")
    _git(repo, "commit", "-qam", "edit")
    if change == "uncommitted":
        path.write_text("ruled\nmore\n")
    code, lines = run(repo, "lock")
    assert code == (0 if change == "ruled" else 1), lines
    assert any(rel in ln for ln in lines) == (change != "ruled"), lines


def test_lock_fails_when_a_reproduction_test_loses_an_assert(repo):
    (repo / PROJ / "tests/test_fill_v060_numbers.py").write_text("def test_a():\n    assert 1\n")
    _git(repo, "commit", "-qam", "edit")
    code, lines = run(repo, "lock")
    assert code == 1
    assert any("test_a" in ln for ln in lines), lines


def test_lock_allows_a_changed_expected_string_with_the_same_asserts(repo):
    (repo / PROJ / "tests/test_fill_v060_numbers.py").write_text(
        "def test_a():\n    assert 'new'\n    assert 2\n"
    )
    _git(repo, "commit", "-qam", "edit")
    assert run(repo, "lock")[0] == 0


def test_lock_fails_without_the_base_tag(repo):
    _git(repo, "tag", "-d", "v0.6.3")
    code, lines = run(repo, "lock")
    assert code == 1
    assert any("v0.6.3" in ln for ln in lines)


def _stopped(raised: str, since: str, card: str = "K1") -> dict:
    return {"stopped": {"card": card, "raised": raised, "since": since}}


@pytest.mark.parametrize(
    "since,ok", [("2026-12-30", False), ("2026-12-31", True), ("2027-01-20", True)]
)
def test_stopped_needs_14_days_after_raised(since, ok):
    errs = check.check_stopped(_stopped("2026-12-17", since)["stopped"], "venues.yaml: chosen")
    assert (errs == []) is ok, errs


@pytest.mark.parametrize("card", ["K1", "K1b", "K2", "K3", "K4"])
def test_stopped_accepted_on_the_no_answer_cards(card):
    assert check.check_stopped(_stopped("2026-12-01", "2026-12-15", card)["stopped"], "x") == []


@pytest.mark.parametrize("card", ["K5", "K9", ""])
def test_stopped_refused_on_k5_or_an_unknown_card(card):
    assert check.check_stopped(_stopped("2026-12-01", "2026-12-15", card)["stopped"], "x")


@pytest.mark.parametrize("missing", ["card", "raised", "since"])
def test_stopped_needs_card_raised_and_since(missing):
    s = _stopped("2026-12-01", "2026-12-15")["stopped"]
    del s[missing]
    assert check.check_stopped(s, "x")


def test_unknown_deliverable_is_a_usage_error(repo):
    with pytest.raises(SystemExit):
        run(repo, "nonsense")


# ---------------------------------------------------------------- 1.2 venues (T3.1 to T3.6, T3.4b)


def capture(repo: Path, slug: str, kind: str, host: str) -> dict:
    rel = f"evidence/{slug}/{kind}-2026-12-17.html"
    f = pr(repo) / rel
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(f"<html>{slug} {kind}</html>")
    return {
        "url": f"https://{host}/{kind}",
        "captured_at": "2026-12-17T10:00:00Z",
        "file": rel,
        "sha256": hashlib.sha256(f.read_bytes()).hexdigest(),
    }


def venue(repo: Path, slug: str, **over) -> dict:
    host = f"{slug}.example.org"
    v = {
        "slug": slug,
        "name": f"Venue {slug}",
        "domains": [host],
        "type": "journal",
        "fit": "fits",
        "fee": "none",
        "prior_publication": "allows",
        "prior_publication_source": f"https://{host}/policy",
        "preprint_policy": "preprints allowed",
        "anonymised_copy_with_public_version": "n/a",
        "first_decision_time": "6 weeks",
        "next_deadline": "rolling",
        "indexing": "Scopus",
        "blind": "single",
        "proof": {
            "peer_review": capture(repo, slug, "peer_review", f"www.{host}"),
            "editorial_board": capture(repo, slug, "editorial_board", host),
        },
    }
    v.update(over)
    return v


def venues_doc(repo: Path, n: int = 5, **over) -> dict:
    d = {
        "shortlist": [venue(repo, f"v{i}") for i in range(n)],
        "excluded": [{"name": "Venue X", "reason": "scope"}],
        "recommended_by_author": [],
        "history": [],
    }
    d["shortlist"][0]["first_decision_time"] = "not read"  # unread fields are allowed until chosen
    d.update(over)
    return d


def run_venues(repo: Path, doc: dict) -> tuple[int, list[str]]:
    write_yaml(pr(repo) / "venues.yaml", doc)
    return run(repo, "venues")


def test_venues_five_counting_venues_pass(repo):
    code, lines = run_venues(repo, venues_doc(repo))
    assert code == 0, lines


def test_venues_missing_file_fails(repo):
    code, lines = run(repo, "venues")
    assert code == 1 and any("venues.yaml" in ln for ln in lines)


def test_venues_four_counting_venues_fail(repo):
    code, lines = run_venues(repo, venues_doc(repo, n=4))
    assert code == 1 and any("at least 5" in ln for ln in lines), lines


def test_venues_a_venue_with_an_empty_field_does_not_count(repo):
    d = venues_doc(repo)
    d["shortlist"][0]["fee"] = ""
    code, lines = run_venues(repo, d)
    assert code == 1 and any("v0" in ln and "fee" in ln for ln in lines), lines


def test_venues_wrong_sha256_fails(repo):
    d = venues_doc(repo)
    d["shortlist"][1]["proof"]["peer_review"]["sha256"] = "0" * 64
    code, lines = run_venues(repo, d)
    assert code == 1 and any("sha256" in ln for ln in lines), lines


def test_venues_missing_capture_file_fails(repo):
    d = venues_doc(repo)
    (pr(repo) / d["shortlist"][2]["proof"]["editorial_board"]["file"]).unlink()
    code, _ = run_venues(repo, d)
    assert code == 1


@pytest.mark.parametrize(
    "url",
    [
        "https://evil.example.com/board",
        "https://v3.example.org.evil.com/x",
        "http://v3.example.org/x",
    ],
)
def test_venues_capture_from_a_foreign_host_or_plain_http_fails(repo, url):
    d = venues_doc(repo)
    d["shortlist"][3]["proof"]["editorial_board"]["url"] = url
    code, lines = run_venues(repo, d)
    assert code == 1 and any("v3" in ln for ln in lines), lines


def test_venues_unread_proof_does_not_count(repo):
    d = venues_doc(repo)
    d["shortlist"][0]["proof"]["editorial_board"] = "not read"
    code, _ = run_venues(repo, d)
    assert code == 1


def test_venues_predatory_venue_in_shortlist_fails(repo):
    d = venues_doc(repo, n=6)
    d["shortlist"][5]["predatory_signals"] = ["guaranteed acceptance"]
    code, lines = run_venues(repo, d)
    assert code == 1 and any("predatory" in ln for ln in lines), lines


def test_venues_a_name_in_both_shortlist_and_excluded_fails(repo):
    d = venues_doc(repo)
    d["excluded"].append({"name": "Venue v0", "reason": "x"})
    assert run_venues(repo, d)[0] == 1


def test_venues_exclusion_needs_a_reason(repo):
    d = venues_doc(repo)
    d["excluded"][0]["reason"] = ""
    assert run_venues(repo, d)[0] == 1


def test_venues_unplaced_recommended_outlet_fails(repo):
    d = venues_doc(repo, recommended_by_author=["Nowhere Journal"])
    code, lines = run_venues(repo, d)
    assert code == 1 and any("Nowhere Journal" in ln for ln in lines)


def test_venues_placed_recommended_outlets_pass(repo):
    d = venues_doc(repo, recommended_by_author=["Venue v1", "Venue X"])
    assert run_venues(repo, d)[0] == 0


@pytest.mark.parametrize("value", ["forbids", "not read"])
def test_venues_double_blind_needs_anonymised_copy_allowed(repo, value):
    d = venues_doc(repo)
    d["shortlist"][0].update(blind="double", anonymised_copy_with_public_version=value)
    code, lines = run_venues(repo, d)
    assert code == 1 and any("anonymised" in ln for ln in lines), lines


def test_venues_double_blind_with_allows_passes(repo):
    d = venues_doc(repo)
    d["shortlist"][0].update(blind="double", anonymised_copy_with_public_version="allows")
    assert run_venues(repo, d)[0] == 0


@pytest.mark.parametrize("value", ["forbids", "not read"])
def test_venues_prior_publication_must_allow(repo, value):
    d = venues_doc(repo)
    d["shortlist"][0]["prior_publication"] = value
    code, lines = run_venues(repo, d)
    assert code == 1 and any("prior_publication" in ln for ln in lines), lines


def test_venues_unread_blind_counts_but_cannot_be_chosen(repo):
    d = venues_doc(repo)
    d["shortlist"][1]["blind"] = "not read"
    code, lines = run_venues(repo, d)
    assert code == 0, lines
    d["chosen"] = {"slug": "v1", "approvals_row": 14, "date": "2026-12-20"}
    code, lines = run_venues(repo, d)
    assert code == 1 and any("blind" in ln for ln in lines), lines


def test_venues_unknown_blind_value_fails(repo):
    d = venues_doc(repo)
    d["shortlist"][1]["blind"] = "triple"
    assert run_venues(repo, d)[0] == 1


def test_venues_prior_publication_needs_a_source_url(repo):
    d = venues_doc(repo)
    d["shortlist"][0]["prior_publication_source"] = "not read"
    assert run_venues(repo, d)[0] == 1


def test_venues_chosen_with_an_existing_row_passes(repo):
    d = venues_doc(repo, chosen={"slug": "v1", "approvals_row": 14, "date": "2026-12-20"})
    code, lines = run_venues(repo, d)
    assert code == 0, lines


def test_venues_chosen_unknown_slug_or_row_fails(repo):
    assert (
        run_venues(
            repo, venues_doc(repo, chosen={"slug": "zz", "approvals_row": 14, "date": "2026-12-20"})
        )[0]
        == 1
    )
    assert (
        run_venues(
            repo, venues_doc(repo, chosen={"slug": "v1", "approvals_row": 99, "date": "2026-12-20"})
        )[0]
        == 1
    )


def test_venues_chosen_with_a_not_read_field_fails(repo):
    d = venues_doc(repo, chosen={"slug": "v0", "approvals_row": 14, "date": "2026-12-20"})
    code, lines = run_venues(repo, d)  # v0 has first_decision_time: not read
    assert code == 1 and any("first_decision_time" in ln for ln in lines), lines


def test_venues_chosen_stopped_follows_t01(repo):
    ok = {"stopped": {"card": "K1", "raised": "2026-12-17", "since": "2026-12-31"}}
    bad = {"stopped": {"card": "K1", "raised": "2026-12-17", "since": "2026-12-30"}}
    assert run_venues(repo, venues_doc(repo, chosen=ok))[0] == 0
    assert run_venues(repo, venues_doc(repo, chosen=bad))[0] == 1


def test_venues_archive_timing_only_before_or_after_for_double_blind(repo):
    d = venues_doc(
        repo,
        chosen={"slug": "v1", "approvals_row": 14, "date": "2026-12-20"},
        archive_timing="after",
    )
    assert run_venues(repo, d)[0] == 1  # v1 is single-blind
    d["shortlist"][1].update(blind="double", anonymised_copy_with_public_version="allows")
    assert run_venues(repo, d)[0] == 0
    d["archive_timing"] = "later"
    assert run_venues(repo, d)[0] == 1


def test_all_runs_venues_when_present(repo):
    write_yaml(pr(repo) / "venues.yaml", venues_doc(repo, n=4))
    assert run(repo, "all")[0] == 1


# ---------------------------------------------------------------- 1.5 review report (T1.1 to T1.3)

SECTIONS = ["findings_support", "statistics", "limits", "references", "language"]
MANUSCRIPT = {"version": "0.6.3", "tag": "v0.6.3", "doi": "10.5281/zenodo.24519260"}


def finding(i: int, section: str, **over) -> dict:
    f = {
        "id": f"F{i:02d}",
        "section": section,
        "location": "sec. 4.2, para 3",
        "severity": "minor",
        "finding": "unclear",
        "proposed_fix": "reword",
        "status": "open",
    }
    f.update(over)
    return f


def report(**over) -> dict:
    d = {
        "manuscript": dict(MANUSCRIPT),
        "sections": list(SECTIONS),
        "findings": [finding(i + 1, s) for i, s in enumerate(SECTIONS)],
    }
    d.update(over)
    return d


def run_review(repo: Path, doc: dict, changes: dict | None = None) -> tuple[int, list[str]]:
    write_yaml(pr(repo) / "review_report.yaml", doc)
    if changes is not None:
        write_yaml(pr(repo) / "change_list.yaml", changes)
    return run(repo, "review")


def test_review_complete_report_passes(repo):
    code, lines = run_review(repo, report())
    assert code == 0, lines


def test_review_missing_section_fails(repo):
    d = report(sections=SECTIONS[:4])
    code, lines = run_review(repo, d)
    assert code == 1 and any("language" in ln for ln in lines), lines


def test_review_section_without_findings_fails_unless_none_found(repo):
    d = report()
    d["findings"] = [f for f in d["findings"] if f["section"] != "references"]
    code, lines = run_review(repo, d)
    assert code == 1 and any("references" in ln for ln in lines), lines
    d["none_found"] = ["references"]
    assert run_review(repo, d)[0] == 0


@pytest.mark.parametrize("severity", ["critical", "", None])
def test_review_bad_severity_fails(repo, severity):
    d = report()
    d["findings"][0]["severity"] = severity
    assert run_review(repo, d)[0] == 1


@pytest.mark.parametrize("field", ["location", "proposed_fix", "finding"])
def test_review_finding_needs_location_fix_and_text(repo, field):
    d = report()
    d["findings"][1][field] = ""
    assert run_review(repo, d)[0] == 1


@pytest.mark.parametrize("bad_id", ["F1", "X01", "F01"])
def test_review_ids_are_f_two_digits_and_unique(repo, bad_id):
    d = report()
    d["findings"][1]["id"] = bad_id  # F01 duplicates the first finding
    assert run_review(repo, d)[0] == 1


def test_review_out_of_scope_needs_a_ticket(repo):
    d = report()
    d["findings"][0]["status"] = "out_of_scope"
    code, lines = run_review(repo, d)
    assert code == 1 and any("ticket" in ln for ln in lines), lines
    d["findings"][0]["ticket"] = "CONA-170"
    assert run_review(repo, d)[0] == 0


def test_review_a_finding_needing_an_experiment_must_be_out_of_scope(repo):
    d = report()
    d["findings"][0]["needs_new_experiment_or_locked_change"] = True
    assert run_review(repo, d)[0] == 1
    d["findings"][0].update(status="out_of_scope", ticket="CONA-170")
    assert run_review(repo, d)[0] == 0


def test_review_a_locked_generator_wording_finding_may_be_not_changed(repo):
    d = report()
    d["findings"][4].update(
        needs_new_experiment_or_locked_change=True,
        status="not_changed",
        reason="locked generator output",
    )
    assert run_review(repo, d)[0] == 0


def test_review_change_pointing_at_out_of_scope_finding_fails(repo):
    d = report()
    d["findings"][0].update(status="out_of_scope", ticket="CONA-170")
    changes = {
        "base": "v0.6.3",
        "changes": [
            {
                "id": "CH01",
                "finding": "F01",
                "location": "x",
                "files": ["paper/paper.tex"],
                "commit": "abc1234",
            }
        ],
    }
    code, lines = run_review(repo, d, changes)
    assert code == 1 and any("CH01" in ln for ln in lines), lines


def test_review_fixed_needs_change_ids_and_not_changed_needs_reason(repo):
    d = report()
    d["findings"][0]["status"] = "fixed"
    assert run_review(repo, d)[0] == 1
    d = report()
    d["findings"][0]["status"] = "not_changed"
    assert run_review(repo, d)[0] == 1


def test_review_blocking_not_changed_needs_an_existing_accepted_row_or_stopped(repo):
    d = report()
    d["findings"][0].update(severity="blocking", status="not_changed", reason="r")
    assert run_review(repo, d)[0] == 1
    d["findings"][0]["accepted_row"] = 99
    assert run_review(repo, d)[0] == 1
    d["findings"][0]["accepted_row"] = 14
    assert run_review(repo, d)[0] == 0
    del d["findings"][0]["accepted_row"]
    d["findings"][0]["stopped"] = {"card": "K2", "raised": "2027-01-01", "since": "2027-01-15"}
    assert run_review(repo, d)[0] == 0


def test_review_manuscript_must_be_the_perturb_seq_paper(repo):
    d = report(manuscript={"version": "1.0", "tag": "x", "doi": "10.1101/caltech.2026"})
    assert run_review(repo, d)[0] == 1


# ---------------------------------------------------------------- 1.4 citation log (T8.1 to T8.4)

# CR8: the paper's DOI set, written out from AND.md (not read from check.py): the Zenodo concept
# DOI, the nine Zenodo version DOIs v1 to v9, and Figshare 32086920 with .v1 to .v9.
PAPER_DOIS = [
    "10.5281/zenodo.19716140",
    *(
        f"10.5281/zenodo.{n}"
        for n in (19716141, 19721470, 19748260, 20060974, 20074427, 23422745, 24430429, 24518637, 24519260)
    ),
    "10.6084/m9.figshare.32086920",
    *(f"10.6084/m9.figshare.32086920.v{i}" for i in range(1, 10)),
]  # fmt: skip
TRACKED = [
    {
        "key": "perturb-seq",
        "title": "Does Multi-Agent Confidence Predict Task Difficulty, "
        "or Only React to It? A Pre-registered Test on Perturb-seq",
        "dois": list(PAPER_DOIS),
    }
]


def source(name: str = "openalex", count=3, **over) -> dict:
    s = {"source": name, "count": count, "verify_url": f"https://api.{name}.org/x"}
    s.update(over)
    return s


def entry(month: str, made_at: str, **over) -> dict:
    e = {
        "month": month,
        "paper": "perturb-seq",
        "made_at": made_at,
        "sources": [source(), source("datacite", "not read")],
    }
    e.update(over)
    return e


def citations_doc(entries=None, **over) -> dict:
    d = {"tracked": [dict(t, dois=list(t["dois"])) for t in TRACKED], "entries": entries or []}
    d.update(over)
    return d


def run_cit(repo: Path, doc: dict, today: str = "2026-12-17") -> tuple[int, list[str]]:
    write_yaml(pr(repo) / "citations.yaml", doc)
    return run(repo, "citations", today=today)


def test_citations_tracked_only_with_a_partial_current_month_passes(repo):
    """CR4: the delivery month is the month check.py runs in; its entry may be partial."""
    d = citations_doc([entry("2026-12", "2026-12-17T10:00:00Z", partial=True)])
    code, lines = run_cit(repo, d)
    assert code == 0, lines


def test_citations_no_entry_for_the_current_month_fails(repo):
    code, lines = run_cit(repo, citations_doc())
    assert code == 1 and any("no entry for 2026-12" in ln for ln in lines), lines


def test_citations_tracked_must_list_every_doi(repo):
    d = citations_doc()
    d["tracked"][0]["dois"].remove("10.5281/zenodo.24519260")
    code, lines = run_cit(repo, d)
    assert code == 1 and any("24519260" in ln for ln in lines), lines


def test_citations_full_months_pass(repo):
    d = citations_doc(
        [
            entry("2026-12", "2026-12-31T23:00:00Z"),
            entry("2027-01", "2027-01-31T08:00:00Z"),
            entry("2027-02", "2027-02-03T08:00:00Z", partial=True),
        ]
    )
    code, lines = run_cit(repo, d, today="2027-02-03")
    assert code == 0, lines


def test_citations_missing_month_fails(repo):
    d = citations_doc(
        [entry("2026-12", "2026-12-31T23:00:00Z"), entry("2027-02", "2027-02-28T08:00:00Z")]
    )
    code, lines = run_cit(repo, d, today="2027-03-02")
    assert code == 1 and any("2027-01" in ln for ln in lines), lines


def test_citations_a_completed_month_without_entry_fails(repo):
    code, lines = run_cit(repo, citations_doc(), today="2027-01-02")
    assert code == 1 and any("2026-12" in ln for ln in lines), lines


def test_citations_entry_before_month_end_fails(repo):
    d = citations_doc([entry("2026-12", "2026-12-30T23:59:00Z")])
    code, lines = run_cit(repo, d, today="2026-12-31")
    assert code == 1 and any("made_at" in ln for ln in lines), lines


def test_citations_partial_only_in_the_delivery_month(repo):
    """CR4: partial is allowed only for the month check.py runs in."""
    d = citations_doc(
        [
            entry("2026-12", "2026-12-31T10:00:00Z"),
            entry("2027-01", "2027-01-20T10:00:00Z", partial=True),
        ]
    )
    code, lines = run_cit(repo, d, today="2027-01-21")
    assert code == 0, lines
    code, lines = run_cit(repo, d, today="2027-02-02")
    assert code == 1 and any("partial" in ln and "2027-01" in ln for ln in lines), lines


def test_citations_delivery_month_field_is_not_part_of_the_contract(repo):
    d = citations_doc(
        [entry("2026-12", "2026-12-17T10:00:00Z", partial=True)], delivery_month="2027-03"
    )
    code, lines = run_cit(repo, d)
    assert code == 0, lines  # ignored: the month check.py runs in decides (CR4)


def test_citations_google_scholar_count_needs_a_capture(repo):
    e = entry("2026-12", "2026-12-31T10:00:00Z")
    e["sources"].append(source("google_scholar", 2))
    code, lines = run_cit(repo, citations_doc([e]), today="2026-12-31")
    assert code == 1 and any("google_scholar" in ln for ln in lines), lines
    cap = pr(repo) / "evidence/citations/scholar-2026-12.html"
    cap.parent.mkdir(parents=True, exist_ok=True)
    cap.write_text("profile")
    e["sources"][-1]["capture_file"] = "evidence/citations/scholar-2026-12.html"
    assert run_cit(repo, citations_doc([e]), today="2026-12-31")[0] == 0
    e["sources"][-1] = source("google_scholar", "not read")
    assert run_cit(repo, citations_doc([e]), today="2026-12-31")[0] == 0


@pytest.mark.parametrize(
    "bad", [{"count": -1}, {"count": "many"}, {"verify_url": ""}, {"verify_url": "http://x.org"}]
)
def test_citations_source_needs_count_or_not_read_and_https_verify_url(repo, bad):
    e = entry("2026-12", "2026-12-31T10:00:00Z")
    e["sources"][0].update(bad)
    assert run_cit(repo, citations_doc([e]), today="2026-12-31")[0] == 1


def test_citations_duplicate_month_entry_fails(repo):
    d = citations_doc(
        [entry("2026-12", "2026-12-31T10:00:00Z"), entry("2026-12", "2026-12-31T11:00:00Z")]
    )
    assert run_cit(repo, d, today="2026-12-31")[0] == 1


def test_citations_stopped_k5_fails(repo):
    e = entry("2026-12", "2026-12-31T10:00:00Z")
    e["sources"].append(
        {
            "source": "google_scholar",
            "stopped": {"card": "K5", "raised": "2026-12-01", "since": "2026-12-20"},
        }
    )
    assert run_cit(repo, citations_doc([e]), today="2026-12-31")[0] == 1


# ---------------------------------------------------------------- 1.3 Caltech left out (T6.1, T6.2)


def test_caltech_passes_on_the_fixture(repo):
    code, lines = run(repo, "caltech")
    assert code == 0, lines


def test_caltech_approvals_without_row_6_fails(repo):
    appr = repo / APPROVALS_REL
    appr.write_text(
        "\n".join(ln for ln in appr.read_text().splitlines() if not ln.startswith("| 6 |"))
    )
    code, lines = run(repo, "caltech")
    assert code == 1 and any("row 6" in ln for ln in lines), lines
    assert run(repo, "all")[0] == 1


def test_caltech_second_tracked_paper_fails(repo):
    d = citations_doc()
    d["tracked"].append(
        {"key": "caltech", "title": "Another paper", "dois": ["10.1101/2026.01.01.000001"]}
    )
    write_yaml(pr(repo) / "citations.yaml", d)
    code, lines = run(repo, "caltech")
    assert code == 1 and any("caltech" in ln.lower() for ln in lines), lines


def test_caltech_foreign_doi_in_tracked_paper_fails(repo):
    d = citations_doc()
    d["tracked"][0]["dois"].append("10.1101/2026.01.01.000001")
    write_yaml(pr(repo) / "citations.yaml", d)
    assert run(repo, "caltech")[0] == 1


def test_caltech_review_or_change_file_about_another_manuscript_fails(repo):
    write_yaml(
        pr(repo) / "review_report.yaml", report(manuscript={"doi": "10.1101/2026.01.01.000001"})
    )
    assert run(repo, "caltech")[0] == 1
    write_yaml(pr(repo) / "review_report.yaml", report())
    assert run(repo, "caltech")[0] == 0
    write_yaml(
        pr(repo) / "change_list.yaml",
        {"base": "v0.6.3", "manuscript": {"doi": "10.1101/x"}, "changes": []},
    )
    assert run(repo, "caltech")[0] == 1


def test_caltech_board_capture_naming_caltech_passes(repo):
    f = pr(repo) / "evidence/tmlr/editorial_board-2026-12-17.html"
    f.parent.mkdir(parents=True)
    f.write_text("Action editor: A. Person, Caltech (California Institute of Technology)")
    assert run(repo, "caltech")[0] == 0


# ---------------------------------------------------------------- 1.4 citation collector (T8.4)

citations = _load("scripts/peer_review/citations.py", "peer_review_citations")


@pytest.fixture
def cit_file(tmp_path: Path) -> Path:
    f = tmp_path / "citations.yaml"
    write_yaml(f, citations_doc())
    return f


def _fake_sources(monkeypatch, **fns):
    monkeypatch.setattr(citations, "SOURCES", dict(fns))
    monkeypatch.setattr(citations.time, "sleep", lambda s: None)


def test_collect_a_raising_source_is_not_read_and_exits_0(monkeypatch, cit_file):
    def boom(doi, session):
        raise RuntimeError("network down")

    _fake_sources(
        monkeypatch, openalex=lambda doi, session: (2, "https://api.openalex.org/x"), datacite=boom
    )
    out: list[str] = []
    code = citations.main(
        ["collect", "--month", "2026-12", "--file", str(cit_file), "--now", "2026-12-31T23:00:00Z"],
        out=out.append,
    )
    assert code == 0
    e = yaml.safe_load(cit_file.read_text())["entries"][0]
    by = {s["source"]: s for s in e["sources"]}
    assert by["datacite"]["count"] == "not read"
    assert by["openalex"]["count"] == 2 * len(PAPER_DOIS)
    assert by["datacite"]["verify_url"].startswith("https://")
    assert e["month"] == "2026-12" and e["paper"] == "perturb-seq"


def test_collect_dry_run_prints_without_writing(monkeypatch, cit_file):
    _fake_sources(monkeypatch, openalex=lambda doi, session: (1, "https://api.openalex.org/x"))
    before = cit_file.read_text()
    out: list[str] = []
    code = citations.main(
        ["collect", "--month", "2026-12", "--file", str(cit_file), "--dry-run"], out=out.append
    )
    assert code == 0 and cit_file.read_text() == before
    assert any("openalex" in ln for ln in out)


def test_collect_retries_at_most_three_times(monkeypatch, cit_file):
    calls = []

    def flaky(doi, session):
        calls.append(doi)
        raise citations.Retryable("429")

    _fake_sources(monkeypatch, semantic_scholar=flaky)
    citations.main(
        ["collect", "--month", "2026-12", "--file", str(cit_file), "--dry-run"], out=lambda s: None
    )
    assert len(calls) == 3  # gives up on the first DOI after three tries; the source is not read


def test_collect_a_doi_unknown_to_a_source_counts_zero_but_all_unknown_is_not_read(
    monkeypatch, cit_file
):
    _fake_sources(monkeypatch, crossref=lambda doi, session: None)
    out: list[str] = []
    citations.main(
        ["collect", "--month", "2026-12", "--file", str(cit_file), "--now", "2026-12-31T23:00:00Z"],
        out=out.append,
    )
    s = yaml.safe_load(cit_file.read_text())["entries"][0]["sources"][0]
    assert s["count"] == "not read"


def test_collect_refuses_a_second_entry_for_the_month(monkeypatch, cit_file):
    _fake_sources(monkeypatch, openalex=lambda doi, session: (1, "https://api.openalex.org/x"))
    args = [
        "collect",
        "--month",
        "2026-12",
        "--file",
        str(cit_file),
        "--now",
        "2026-12-31T23:00:00Z",
    ]
    assert citations.main(args, out=lambda s: None) == 0
    assert citations.main(args, out=lambda s: None) == 1


def test_collect_google_scholar_is_not_read_without_a_capture(monkeypatch, cit_file):
    _fake_sources(monkeypatch)
    citations.main(
        ["collect", "--month", "2026-12", "--file", str(cit_file), "--now", "2026-12-31T23:00:00Z"],
        out=lambda s: None,
    )
    by = {s["source"]: s for s in yaml.safe_load(cit_file.read_text())["entries"][0]["sources"]}
    assert by["google_scholar"]["count"] == "not read"


# ---------------------------------------------------------------- Markdown pages (D2)

render = _load("scripts/peer_review/render.py", "peer_review_render")


def test_render_venues_lists_every_venue_and_its_unread_fields(repo):
    md = render.render_venues(venues_doc(repo))
    assert "Venue v4" in md and "Venue X" in md
    assert "| first_decision_time |" in md  # v0's unread field is shown, not hidden


def test_render_review_counts_by_section_and_shows_none_found():
    d = report(none_found=["language"])
    d["findings"] = d["findings"][:4]
    md = render.render_review(d)
    assert "| statistics | 0 | 0 | 1 |" in md
    assert "No finding (none_found)." in md


def test_collect_drops_citations_by_the_papers_own_records(monkeypatch, cit_file):
    """DataCite lists the paper's own Figshare versions as citations of the Zenodo concept DOI;
    a citing record that is one of the tracked paper's DOIs (or a Figshare .vN of one) is not a
    citation."""

    def dc(doi, session):
        if doi == "10.5281/zenodo.19716140":
            return (
                4,
                "https://api.datacite.org/x",
                [
                    "10.6084/m9.figshare.32086920.v4",
                    "10.6084/M9.FIGSHARE.32086920",
                    "10.1234/other.paper",
                    "10.5281/zenodo.24519260",
                ],
            )
        return 0, "https://api.datacite.org/x", []

    _fake_sources(monkeypatch, datacite=dc)
    citations.main(
        ["collect", "--month", "2026-12", "--file", str(cit_file), "--now", "2026-12-31T23:00:00Z"],
        out=lambda s: None,
    )
    s = yaml.safe_load(cit_file.read_text())["entries"][0]["sources"][0]
    assert s["count"] == 1


# ---------------------------------------------------------------- quality-gate findings (pr-prep)


def test_q01_collect_counts_one_work_once_across_its_dois(monkeypatch, cit_file):
    """OpenAlex maps every DOI of the paper to one work: one citation must count once."""
    _fake_sources(
        monkeypatch, openalex=lambda doi, session: (1, "https://api.openalex.org/x", "W1")
    )
    citations.main(
        ["collect", "--month", "2026-12", "--file", str(cit_file), "--now", "2026-12-31T23:00:00Z"],
        out=lambda s: None,
    )
    s = yaml.safe_load(cit_file.read_text())["entries"][0]["sources"][0]
    assert s["count"] == 1


def test_q01_datacite_counts_the_union_of_citing_records(monkeypatch, cit_file):
    def dc(doi, session):
        return 2, "https://api.datacite.org/x", ["10.1234/a", "10.1234/b"]

    _fake_sources(monkeypatch, datacite=dc)
    citations.main(
        ["collect", "--month", "2026-12", "--file", str(cit_file), "--now", "2026-12-31T23:00:00Z"],
        out=lambda s: None,
    )
    assert yaml.safe_load(cit_file.read_text())["entries"][0]["sources"][0]["count"] == 2


def test_q02_collect_keeps_the_files_comments(monkeypatch, cit_file):
    cit_file.write_text(
        "# header comment\n"
        + cit_file.read_text().replace(
            "- 10.5281/zenodo.19716140", "- 10.5281/zenodo.19716140  # concept"
        )
    )
    _fake_sources(monkeypatch)
    citations.main(
        ["collect", "--month", "2026-12", "--file", str(cit_file), "--now", "2026-12-31T23:00:00Z"],
        out=lambda s: None,
    )
    text = cit_file.read_text()
    assert "# header comment" in text and "# concept" in text
    assert yaml.safe_load(text)["entries"][0]["month"] == "2026-12"


@pytest.mark.parametrize(
    "args", [["--month", "2026-13"], ["--month", "2026-12", "--now", "banana"]]
)
def test_q03_collect_refuses_a_bad_month_or_time(monkeypatch, cit_file, args):
    _fake_sources(monkeypatch)
    before = cit_file.read_text()
    assert citations.main(["collect", "--file", str(cit_file), *args], out=lambda s: None) == 2
    assert cit_file.read_text() == before


def test_q03_collect_a_paper_without_dois_does_not_crash(monkeypatch, tmp_path):
    f = tmp_path / "c.yaml"
    write_yaml(f, {"tracked": [{"key": "p", "title": "t", "dois": []}], "entries": []})
    _fake_sources(monkeypatch, openalex=lambda doi, session: (1, "https://x.org", "W"))
    assert (
        citations.main(
            ["collect", "--month", "2026-12", "--file", str(f), "--dry-run"], out=lambda s: None
        )
        == 0
    )


def test_q04_render_venues_with_an_unread_proof(repo):
    d = venues_doc(repo)
    d["shortlist"][0]["proof"] = "not read"
    md = render.render_venues(d)
    assert "- **proof:** not read" in md
    assert "| first_decision_time, proof |" in md  # listed among the unread fields


@pytest.mark.parametrize(
    "made_at,ok",
    [
        ("2026-12-31T08:00:00+09:00", False),
        ("2027-01-01T00:30:00+01:00", True),
        ("2026-12-31T23:00:00Z", True),
    ],
)
def test_q05_made_at_is_compared_in_utc(repo, made_at, ok):
    code, lines = run_cit(repo, citations_doc([entry("2026-12", made_at)]), today="2026-12-31")
    assert (code == 0) is ok, lines


def test_q05_unquoted_yaml_datetime_is_accepted(repo):
    f = pr(repo) / "citations.yaml"
    write_yaml(f, citations_doc([entry("2026-12", "PLACEHOLDER")]))
    f.write_text(
        f.read_text()
        .replace("PLACEHOLDER", "2026-12-31T23:00:00Z")
        .replace("'2026-12-31T23:00:00Z'", "2026-12-31T23:00:00Z")
    )
    code, lines = run(repo, "citations", today="2026-12-31")
    assert code == 0, lines


def test_q06_fixed_finding_needs_a_change_that_names_it(repo):
    d = report()
    d["findings"][0].update(status="fixed", change_ids=["CH01"])
    changes = {
        "base": "v0.6.3",
        "changes": [
            {
                "id": "CH01",
                "finding": "F02",
                "location": "x",
                "files": ["paper/paper.tex"],
                "commit": "abc1234",
            }
        ],
    }
    code, lines = run_review(repo, d, changes)
    assert code == 1 and any("F01" in ln and "CH01" in ln for ln in lines), lines


def test_q07_sections_must_be_a_list(repo):
    d = report(sections=" ".join(SECTIONS))
    code, lines = run_review(repo, d)
    assert code == 1 and any("sections" in ln for ln in lines), lines


def test_q07_none_found_true_per_section_is_accepted(repo):
    d = report()
    d["findings"] = [f for f in d["findings"] if f["section"] != "references"]
    d["sections"] = [
        s if s != "references" else {"name": "references", "none_found": True} for s in SECTIONS
    ]
    code, lines = run_review(repo, d)
    assert code == 0, lines


@pytest.mark.parametrize("value", [True, "references", 3])
def test_q07_top_level_none_found_must_be_a_list_of_sections(repo, value):
    d = report(none_found=value)
    code, lines = run_review(repo, d)
    assert code == 1 and any("none_found" in ln for ln in lines), lines


def test_q07_none_found_contradicted_by_a_finding_fails(repo):
    d = report(none_found=["references"])
    code, lines = run_review(repo, d)
    assert code == 1 and any("none_found" in ln and "references" in ln for ln in lines), lines


def test_q07_render_says_none_found_only_when_set():
    d = report()
    d["findings"] = d["findings"][:4]
    assert "No finding (none_found)." not in render.render_review(d)
    d["none_found"] = ["language"]
    assert "No finding (none_found)." in render.render_review(d)


MALFORMED = [
    ("venues.yaml", {"shortlist": [], "excluded": [{"name": ["x"], "reason": "r"}]}),
    ("venues.yaml", {"shortlist": [{"slug": ["a"]}], "excluded": []}),
    ("venues.yaml", {"shortlist": [], "excluded": [], "recommended_by_author": 5}),
    ("venues.yaml", {"shortlist": [], "excluded": [], "recommended_by_author": [{"a": 1}]}),
    ("venues.yaml", {"shortlist": [], "excluded": [], "history": 3}),
    (
        "venues.yaml",
        {
            "shortlist": [],
            "excluded": [],
            "chosen": {"slug": "x", "approvals_row": [1], "date": "2026-12-20"},
        },
    ),
    ("review_report.yaml", {"manuscript": MANUSCRIPT, "sections": SECTIONS, "findings": 3}),
    ("citations.yaml", {"tracked": [{"key": ["a"], "title": "t", "dois": ["x"]}], "entries": []}),
    ("citations.yaml", {"tracked": 5, "entries": []}),
]


@pytest.mark.parametrize("name,doc", MALFORMED)
def test_q09_malformed_input_is_a_violation_not_a_crash(repo, name, doc):
    write_yaml(pr(repo) / name, doc)
    code, lines = run(repo, "all")
    assert code == 1 and lines


def test_q09_reproduction_test_with_a_syntax_error_is_a_lock_violation(repo):
    (repo / PROJ / "tests/test_fill_v060_numbers.py").write_text("def test_a(:\n")
    code, lines = run(repo, "lock")
    assert code == 1 and any("test_fill_v060_numbers.py" in ln for ln in lines), lines


def test_q10_userinfo_in_a_capture_url_is_not_the_venues_host(repo):
    d = venues_doc(repo)
    d["shortlist"][3]["proof"]["editorial_board"]["url"] = (
        "https://v3.example.org:x@evil.example/page"
    )
    code, lines = run_venues(repo, d)
    assert code == 1 and any("v3" in ln for ln in lines), lines


@pytest.mark.parametrize("cap", ["/etc/hostname", "../../../../../../etc/hostname"])
def test_q11_scholar_capture_must_stay_in_the_peer_review_dir(repo, cap):
    e = entry("2026-12", "2026-12-31T10:00:00Z")
    e["sources"].append(source("google_scholar", 2, capture_file=cap))
    code, lines = run_cit(repo, citations_doc([e]), today="2026-12-31")
    assert code == 1 and any("google_scholar" in ln and "capture_file" in ln for ln in lines), lines


def test_q12_chosen_stopped_must_be_the_k1_card(repo):
    bad = {"stopped": {"card": "K4", "raised": "2026-12-01", "since": "2026-12-15"}}
    code, lines = run_venues(repo, venues_doc(repo, chosen=bad))
    assert code == 1 and any("K4" in ln for ln in lines), lines


def test_q12_blocking_finding_stopped_must_be_the_k2_card(repo):
    d = report()
    d["findings"][0].update(
        severity="blocking",
        status="not_changed",
        reason="r",
        stopped={"card": "K1", "raised": "2027-01-01", "since": "2027-01-15"},
    )
    code, lines = run_review(repo, d)
    assert code == 1 and any("K1" in ln for ln in lines), lines


def test_q13_history_row_needs_a_venue(repo):
    d = venues_doc(repo, history=[{"date": "2026-12-01", "reason": "desk reject"}])
    code, lines = run_venues(repo, d)
    assert code == 1 and any("history" in ln for ln in lines), lines


def test_q14_approvals_row_must_be_an_integer(repo):
    d = venues_doc(repo, chosen={"slug": "v1", "approvals_row": True, "date": "2026-12-20"})
    code, lines = run_venues(repo, d)
    assert code == 1 and any("approvals_row" in ln for ln in lines), lines


def test_q29_venue_capture_outside_the_peer_review_dir_fails(repo, tmp_path):
    outside = tmp_path / "outside.html"
    outside.write_text("x")
    d = venues_doc(repo)
    rel = "../../../../../" + outside.relative_to(tmp_path).as_posix()
    assert (pr(repo) / rel).resolve() == outside.resolve()
    d["shortlist"][0]["proof"]["peer_review"].update(
        file=rel, sha256=hashlib.sha256(b"x").hexdigest()
    )
    code, lines = run_venues(repo, d)
    assert code == 1 and any(
        "proof.peer_review" in ln and "not found under" in ln for ln in lines
    ), lines


def test_q30_k5_stopped_alone_is_refused(repo):
    e = entry("2026-12", "2026-12-31T10:00:00Z")
    e["sources"].append(
        {
            "source": "google_scholar",
            "count": "not read",
            "verify_url": "https://scholar.google.com/x",
            "stopped": {"card": "K5", "raised": "2026-12-01", "since": "2026-12-20"},
        }
    )
    code, lines = run_cit(repo, citations_doc([e]), today="2026-12-31")
    assert code == 1 and lines == [ln for ln in lines if "K5" in ln] and lines, lines


def test_q31_duplicate_finding_id_is_reported_as_such(repo):
    d = report()
    d["findings"].append(finding(1, "statistics"))
    code, lines = run_review(repo, d)
    assert code == 1 and any("F01" in ln and "duplicate id" in ln for ln in lines), lines


@pytest.mark.parametrize("card,since", [("K2", "2027-01-10"), ("K5", "2027-01-20")])
def test_q32_blocking_not_changed_with_an_invalid_stopped_fails(repo, card, since):
    d = report()
    d["findings"][0].update(
        severity="blocking",
        status="not_changed",
        reason="r",
        stopped={"card": card, "raised": "2027-01-01", "since": since},
    )
    code, lines = run_review(repo, d)
    assert code == 1 and any(ln.startswith("review_report.yaml: F01") for ln in lines), lines


def test_q33_two_tracked_papers_fail_even_with_perturb_seq_dois(repo):
    d = citations_doc()
    d["tracked"].append({"key": "caltech", "title": "x", "dois": [PAPER_DOIS[0]]})
    write_yaml(pr(repo) / "citations.yaml", d)
    code, lines = run(repo, "caltech")
    assert code == 1 and any("tracks 2 papers" in ln for ln in lines), lines


def test_q34_deleted_reproduction_test_fails_the_lock(repo):
    _git(repo, "rm", "-q", f"{PROJ}/tests/test_fill_v060_numbers.py")
    _git(repo, "commit", "-qm", "rm")
    code, lines = run(repo, "lock")
    assert code == 1 and any("deleted (reproduction test)" in ln for ln in lines), lines


# ---------------------------------------------------------------- CTO contract readings CR1-CR5 (AND.md)


@pytest.mark.parametrize(
    "where",
    ["shortlist", "excluded", "finding_minor", "entry"],
)
def test_cr5_stopped_on_a_field_that_is_not_a_card_answer_fails(repo, where):
    stop = {"card": "K1", "raised": "2026-12-01", "since": "2026-12-15"}
    if where == "shortlist":
        d = venues_doc(repo)
        d["shortlist"][1]["stopped"] = stop
        code, lines = run_venues(repo, d)
    elif where == "excluded":
        d = venues_doc(repo)
        d["excluded"][0]["stopped"] = stop
        code, lines = run_venues(repo, d)
    elif where == "finding_minor":
        d = report()
        d["findings"][0]["stopped"] = dict(stop, card="K2")
        code, lines = run_review(repo, d)
    else:
        e = entry("2026-12", "2026-12-17T10:00:00Z", partial=True)
        e["stopped"] = dict(stop, card="K4")
        code, lines = run_cit(repo, citations_doc([e]))
    assert code == 1 and any("stopped" in ln for ln in lines), lines


def test_cr2_unquoted_dates_and_times_are_accepted(repo):
    d = venues_doc(repo, chosen={"stopped": {"card": "K1", "raised": "R", "since": "S"}})
    write_yaml(pr(repo) / "venues.yaml", d)
    f = pr(repo) / "venues.yaml"
    f.write_text(
        f.read_text()
        .replace("raised: R", "raised: 2026-12-17")
        .replace("since: S", "since: 2026-12-31")
        .replace("captured_at: '2026-12-17T10:00:00Z'", "captured_at: 2026-12-17T10:00:00Z")
    )
    assert "captured_at: 2026-12-17T10:00:00Z" in f.read_text()
    code, lines = run(repo, "venues")
    assert code == 0, lines


def test_a_malformed_url_does_not_hide_the_files_other_violations(repo):
    d = venues_doc(repo, n=4)
    d["shortlist"][0]["proof"]["peer_review"]["url"] = "https://[::1/"
    code, lines = run_venues(repo, d)
    assert code == 1
    assert any("at least 5" in ln for ln in lines), lines
    assert not any("malformed input" in ln for ln in lines), lines


def test_collect_a_full_entry_replaces_the_months_partial_one(monkeypatch, cit_file):
    _fake_sources(
        monkeypatch, openalex=lambda doi, session: (1, "https://api.openalex.org/x", "W1")
    )
    base = ["collect", "--month", "2026-12", "--file", str(cit_file)]
    assert (
        citations.main([*base, "--partial", "--now", "2026-12-17T10:00:00Z"], out=lambda s: None)
        == 0
    )
    assert citations.main([*base, "--now", "2026-12-31T23:00:00Z"], out=lambda s: None) == 0
    entries = yaml.safe_load(cit_file.read_text())["entries"]
    assert len(entries) == 1 and "partial" not in entries[0]
    assert entries[0]["made_at"] == "2026-12-31T23:00:00Z"
    assert citations.main([*base, "--now", "2026-12-31T23:30:00Z"], out=lambda s: None) == 1


def test_findings_not_a_list_with_a_stopped_is_reported_not_a_crash(repo):
    d = report(findings={0: {"stopped": {"card": "K2"}}})
    code, lines = run_review(repo, d)
    assert code == 1
    assert any("findings must be a list" in ln for ln in lines), lines
    assert not any("malformed input" in ln for ln in lines), lines


# ---------------------------------------------------------------- CR8: one DOI set for T6.2 and T8.1


def test_cr8_the_set_has_twenty_dois():
    assert len(PAPER_DOIS) == len(set(PAPER_DOIS)) == 20


@pytest.mark.parametrize("doi", PAPER_DOIS)
def test_cr8_caltech_accepts_every_paper_doi(repo, doi):
    d = citations_doc()
    d["tracked"][0]["dois"] = [doi]
    write_yaml(pr(repo) / "citations.yaml", d)
    write_yaml(pr(repo) / "review_report.yaml", report(manuscript={"doi": doi}))
    code, lines = run(repo, "caltech")
    assert code == 0, lines


@pytest.mark.parametrize(
    "doi",
    [
        "10.6084/m9.figshare.32086920.v10",  # a Figshare version not in the set
        "10.6084/m9.figshare.32086920.v0",
        "10.5281/zenodo.24519260.v1",  # a version suffix on a Zenodo DOI
        "10.5281/zenodo.24519261",
        "10.1101/2026.01.01.000001",
    ],
)
def test_cr8_caltech_fails_on_any_other_doi(repo, doi):
    d = citations_doc()
    d["tracked"][0]["dois"].append(doi)
    write_yaml(pr(repo) / "citations.yaml", d)
    code, lines = run(repo, "caltech")
    assert code == 1 and any(doi in ln for ln in lines), lines


@pytest.mark.parametrize("doi", PAPER_DOIS)
def test_cr8_citations_fails_when_tracked_lacks_any_doi(repo, doi):
    d = citations_doc([entry("2026-12", "2026-12-17T10:00:00Z", partial=True)])
    d["tracked"][0]["dois"].remove(doi)
    code, lines = run_cit(repo, d)
    assert code == 1 and any(doi in ln and "T8.1" in ln for ln in lines), lines


def test_cr8_caltech_and_citations_read_one_set(repo):
    """The set paper_dois returns is CR8's; that both checks use it is tested per DOI above."""
    assert check.paper_dois(repo / PROJ) == set(PAPER_DOIS)


def _state(
    repo: Path, name: str, zenodo: str, baseline: int, published: bool = True, **extra
) -> None:
    """A publish state file in the shape submit_to_venues.py writes: Figshare holds only the base
    DOI and the public version it revised (public_baseline[0]); Zenodo holds its version DOI."""
    import json

    doc = {
        "figshare": {
            "article_id": 32086920,
            "doi": "10.6084/m9.figshare.32086920",
            "public_baseline": [baseline, []],
            "published": published,
        },
        "zenodo": {"deposit_id": 1, "doi": zenodo, "published": published},
        **extra,
    }
    (repo / PROJ / name).write_text(json.dumps(doc))


def test_cr8_a_later_version_from_publish_state_v064_joins_the_set(repo):
    """CR8: when 0.6.4 is archived, its new Zenodo DOI and its new Figshare version (.v10, the
    public version after public_baseline 9) join the set."""
    _state(repo, "publish.state.v064.json", "10.5281/zenodo.99999999", 9)
    new = {"10.5281/zenodo.99999999", "10.6084/m9.figshare.32086920.v10"}
    assert check.paper_dois(repo / PROJ) == set(PAPER_DOIS) | new
    d = citations_doc([entry("2026-12", "2026-12-17T10:00:00Z", partial=True)])
    d["tracked"][0]["dois"] += sorted(new)
    write_yaml(pr(repo) / "citations.yaml", d)
    assert run(repo, "caltech")[0] == 0
    assert run(repo, "citations")[0] == 0


@pytest.mark.parametrize("doi", ["10.5281/zenodo.99999999", "10.6084/m9.figshare.32086920.v10"])
def test_cr8_citations_fails_when_tracked_lacks_a_v064_doi(repo, doi):
    """T8.1 reads the same set as T6.2, the v064 additions included."""
    _state(repo, "publish.state.v064.json", "10.5281/zenodo.99999999", 9)
    d = citations_doc([entry("2026-12", "2026-12-17T10:00:00Z", partial=True)])
    d["tracked"][0]["dois"] += [
        x for x in ("10.5281/zenodo.99999999", "10.6084/m9.figshare.32086920.v10") if x != doi
    ]
    code, lines = run_cit(repo, d)
    assert code == 1 and any(doi in ln and "T8.1" in ln for ln in lines), lines


def test_cr8_an_unpublished_v064_adds_no_figshare_version(repo):
    _state(repo, "publish.state.v064.json", "10.5281/zenodo.99999999", 9, published=False)
    assert "10.6084/m9.figshare.32086920.v10" not in check.paper_dois(repo / PROJ)


@pytest.mark.parametrize(
    "name", ["publish.state.json", "publish.state.v063.json", "publish.state.v060.json"]
)
def test_cr8_state_files_up_to_063_add_nothing(repo, name):
    _state(repo, name, "10.5281/zenodo.88888888", 20)
    assert check.paper_dois(repo / PROJ) == set(PAPER_DOIS)
    d = citations_doc()
    d["tracked"][0]["dois"].append("10.5281/zenodo.88888888")
    write_yaml(pr(repo) / "citations.yaml", d)
    code, lines = run(repo, "caltech")
    assert code == 1 and any("88888888" in ln for ln in lines), lines


def test_cr8_only_the_zenodo_and_figshare_records_join(repo):
    """A DOI elsewhere in a later state file (an OSF deposit, a related identifier) is not the
    paper's archive DOI and does not join the set."""
    _state(
        repo,
        "publish.state.v064.json",
        "10.5281/zenodo.99999999",
        9,
        osf={"doi": "10.17605/osf.io/abcde"},
        related={"doi": "10.1101/2026.01.01.000001"},
    )
    got = check.paper_dois(repo / PROJ)
    assert "10.17605/osf.io/abcde" not in got and "10.1101/2026.01.01.000001" not in got


def test_cr8_the_shipped_citations_yaml_tracks_exactly_the_set():
    doc = yaml.safe_load((ROOT / "paper" / "peer_review" / "citations.yaml").read_text())
    (paper,) = doc["tracked"]
    assert sorted(map(str, paper["dois"])) == sorted(PAPER_DOIS)


# ---------------------------------------------------------------- CR9: collect --sources


def test_cr9_sources_limits_the_open_sources_and_always_writes_google_scholar(
    monkeypatch, cit_file
):
    _fake_sources(
        monkeypatch,
        openalex=lambda doi, session: (1, "https://api.openalex.org/x"),
        datacite=lambda doi, session: (1, "https://api.datacite.org/x"),
    )
    code = citations.main(
        [
            "collect",
            "--month",
            "2026-12",
            "--file",
            str(cit_file),
            "--sources",
            "openalex",
            "--now",
            "2026-12-31T23:00:00Z",
        ],
        out=lambda s: None,
    )
    assert code == 0
    e = yaml.safe_load(cit_file.read_text())["entries"][0]
    assert [s["source"] for s in e["sources"]] == ["openalex", "google_scholar"]
    assert e["sources"][1]["count"] == "not read"


def test_cr9_two_failing_named_sources_write_three_not_read_and_exit_0(monkeypatch, cit_file):
    def boom(doi, session):
        raise RuntimeError("down")

    _fake_sources(monkeypatch, openalex=boom, crossref=boom, datacite=boom)
    code = citations.main(
        [
            "collect",
            "--month",
            "2026-12",
            "--file",
            str(cit_file),
            "--sources",
            "openalex,crossref",
            "--now",
            "2026-12-31T23:00:00Z",
        ],
        out=lambda s: None,
    )
    assert code == 0
    e = yaml.safe_load(cit_file.read_text())["entries"][0]
    assert {s["source"]: s["count"] for s in e["sources"]} == {
        "openalex": "not read",
        "crossref": "not read",
        "google_scholar": "not read",
    }


def test_cr9_google_scholar_takes_the_k5_capture_when_given(monkeypatch, cit_file):
    _fake_sources(monkeypatch, openalex=lambda doi, session: (0, "https://api.openalex.org/x"))
    code = citations.main(
        [
            "collect",
            "--month",
            "2026-12",
            "--file",
            str(cit_file),
            "--sources",
            "openalex",
            "--scholar-count",
            "4",
            "--scholar-capture",
            "evidence/scholar/2026-12.html",
            "--now",
            "2026-12-31T23:00:00Z",
        ],
        out=lambda s: None,
    )
    assert code == 0
    gs = yaml.safe_load(cit_file.read_text())["entries"][0]["sources"][-1]
    assert gs == {
        "source": "google_scholar",
        "count": 4,
        "verify_url": "https://scholar.google.com/scholar?q=10.5281/zenodo.19716140",
        "capture_file": "evidence/scholar/2026-12.html",
    }


def test_cr9_google_scholar_is_not_read_with_half_a_k5_capture(monkeypatch, cit_file):
    _fake_sources(monkeypatch, openalex=lambda doi, session: (0, "https://api.openalex.org/x"))
    code = citations.main(
        [
            "collect",
            "--month",
            "2026-12",
            "--file",
            str(cit_file),
            "--sources",
            "openalex",
            "--scholar-count",
            "4",
            "--now",
            "2026-12-31T23:00:00Z",
        ],
        out=lambda s: None,
    )
    assert code == 0
    gs = yaml.safe_load(cit_file.read_text())["entries"][0]["sources"][-1]
    assert gs["count"] == "not read" and "capture_file" not in gs


@pytest.mark.parametrize("names", ["opnealex", "openalex,crosref", "openalex,"])
def test_cr9_an_unknown_source_name_is_a_usage_error_and_writes_nothing(
    monkeypatch, cit_file, names
):
    _fake_sources(
        monkeypatch,
        openalex=lambda doi, session: (1, "https://api.openalex.org/x"),
        crossref=lambda doi, session: (1, "https://api.crossref.org/x"),
    )
    before = cit_file.read_text()
    out: list[str] = []
    code = citations.main(
        [
            "collect",
            "--month",
            "2026-12",
            "--file",
            str(cit_file),
            "--sources",
            names,
            "--now",
            "2026-12-31T23:00:00Z",
        ],
        out=out.append,
    )
    assert code == 2 and cit_file.read_text() == before
    assert any("--sources" in ln for ln in out), out


def test_cr9_naming_google_scholar_writes_it_once(monkeypatch, cit_file):
    _fake_sources(monkeypatch, openalex=lambda doi, session: (1, "https://api.openalex.org/x"))
    code = citations.main(
        [
            "collect",
            "--month",
            "2026-12",
            "--file",
            str(cit_file),
            "--sources",
            "openalex,google_scholar",
            "--now",
            "2026-12-31T23:00:00Z",
        ],
        out=lambda s: None,
    )
    assert code == 0
    e = yaml.safe_load(cit_file.read_text())["entries"][0]
    assert [s["source"] for s in e["sources"]] == ["openalex", "google_scholar"]


# ---------------------------------------------------------------- CR11: T6.2's subject rule, file by file

FULL_TITLE = (
    "Does Multi-Agent Confidence Predict Task Difficulty, "
    "or Only React to It? A Pre-registered Test on Perturb-seq"
)
FOREIGN_DOI = "10.1101/2026.01.01.000001"


def _caltech_lines(repo) -> tuple[int, list[str]]:
    return run(repo, "caltech")


def test_cr11_citations_tracking_no_paper_fails(repo):
    write_yaml(pr(repo) / "citations.yaml", citations_doc(tracked=[]))
    code, lines = _caltech_lines(repo)
    assert code == 1 and any("exactly one" in ln for ln in lines), lines


def test_cr11_citations_tracked_title_must_start_with_the_paper_title(repo):
    d = citations_doc()
    d["tracked"][0]["title"] = "Another paper"
    write_yaml(pr(repo) / "citations.yaml", d)
    code, lines = _caltech_lines(repo)
    assert code == 1 and any("title" in ln for ln in lines), lines
    d["tracked"][0]["title"] = FULL_TITLE + " (preprint)"
    write_yaml(pr(repo) / "citations.yaml", d)
    assert _caltech_lines(repo)[0] == 0


def test_cr11_citations_entry_for_another_paper_key_fails(repo):
    e = entry("2026-12", "2026-12-17T10:00:00Z", partial=True)
    write_yaml(pr(repo) / "citations.yaml", citations_doc([e]))
    assert _caltech_lines(repo)[0] == 0
    e["paper"] = "caltech"
    write_yaml(pr(repo) / "citations.yaml", citations_doc([e]))
    code, lines = _caltech_lines(repo)
    assert code == 1 and any("entries[0]" in ln for ln in lines), lines


def test_cr11_review_report_manuscript_block_is_required(repo):
    d = report()
    del d["manuscript"]
    write_yaml(pr(repo) / "review_report.yaml", d)
    code, lines = _caltech_lines(repo)
    assert code == 1 and any("review_report.yaml" in ln for ln in lines), lines


def test_cr11_block_with_neither_doi_nor_title_fails(repo):
    write_yaml(pr(repo) / "review_report.yaml", report(manuscript={"version": "0.6.3"}))
    assert _caltech_lines(repo)[0] == 1
    write_yaml(pr(repo) / "change_list.yaml", {"base": "v0.6.3", "manuscript": {}, "changes": []})
    write_yaml(pr(repo) / "review_report.yaml", report())
    assert _caltech_lines(repo)[0] == 1


def test_cr11_paper_title_with_a_doi_outside_cr8_fails(repo):
    """The gap the CTO found: a DOI that is given must be in CR8, even when the title matches."""
    m = {"title": FULL_TITLE, "doi": FOREIGN_DOI}
    write_yaml(pr(repo) / "review_report.yaml", report(manuscript=m))
    code, lines = _caltech_lines(repo)
    assert code == 1 and any(FOREIGN_DOI in ln for ln in lines), lines
    assert run(repo, "review")[0] == 1


def test_cr11_paper_doi_with_a_foreign_title_fails(repo):
    m = {"title": "Another paper", "doi": PAPER_DOIS[0]}
    write_yaml(pr(repo) / "review_report.yaml", report(manuscript=m))
    assert _caltech_lines(repo)[0] == 1


def test_cr11_title_alone_or_doi_alone_names_the_paper(repo):
    write_yaml(pr(repo) / "review_report.yaml", report(manuscript={"title": FULL_TITLE}))
    assert _caltech_lines(repo)[0] == 0
    write_yaml(pr(repo) / "review_report.yaml", report(manuscript={"doi": PAPER_DOIS[-1]}))
    assert _caltech_lines(repo)[0] == 0
    # The short form of the title is not the paper's title.
    short = {"title": "Does Multi-Agent Confidence Predict Task Difficulty"}
    write_yaml(pr(repo) / "review_report.yaml", report(manuscript=short))
    assert _caltech_lines(repo)[0] == 1


def test_cr11_title_comes_from_citation_cff(repo):
    (repo / PROJ / "CITATION.cff").write_text(
        "cff-version: 1.2.0\ntitle: >-\n  A Renamed\n  Paper\n"
    )
    write_yaml(pr(repo) / "review_report.yaml", report(manuscript={"title": "A Renamed Paper"}))
    assert _caltech_lines(repo)[0] == 0
    write_yaml(pr(repo) / "review_report.yaml", report(manuscript={"title": FULL_TITLE}))
    assert _caltech_lines(repo)[0] == 1


def test_cr11_preprint_manuscript_is_optional_and_its_own_doi_is_not_checked(repo):
    pp = {
        "server": "arxiv",
        "status": "posted",
        "doi": "10.48550/arXiv.2701.00001",
        "url": "https://arxiv.org/abs/2701.00001",
    }
    write_yaml(pr(repo) / "preprint.yaml", pp)
    assert _caltech_lines(repo)[0] == 0
    write_yaml(pr(repo) / "preprint.yaml", dict(pp, manuscript={"doi": PAPER_DOIS[9]}))
    assert _caltech_lines(repo)[0] == 0
    write_yaml(pr(repo) / "preprint.yaml", dict(pp, manuscript={"doi": FOREIGN_DOI}))
    code, lines = _caltech_lines(repo)
    assert code == 1 and any("preprint.yaml" in ln for ln in lines), lines


def test_cr11_every_package_receipt_is_checked_and_each_breach_reported(repo):
    rec = {"manuscript_number": "TMLR-1", "date": "2027-01-10", "manuscript_version": "0.6.3"}
    for slug in ("tmlr", "icml", "plos-one"):
        (pr(repo) / "package" / slug).mkdir(parents=True)
    write_yaml(pr(repo) / "package/tmlr/receipt.yaml", rec)
    write_yaml(
        pr(repo) / "package/plos-one/receipt.yaml", dict(rec, manuscript={"title": FULL_TITLE})
    )
    assert _caltech_lines(repo)[0] == 0
    write_yaml(pr(repo) / "package/tmlr/receipt.yaml", dict(rec, manuscript={"doi": FOREIGN_DOI}))
    write_yaml(pr(repo) / "package/icml/receipt.yaml", dict(rec, manuscript={"title": "x"}))
    code, lines = _caltech_lines(repo)
    assert code == 1, lines
    assert any("package/tmlr/receipt.yaml" in ln for ln in lines), lines
    assert any("package/icml/receipt.yaml" in ln for ln in lines), lines


def test_cr11_change_list_without_manuscript_passes(repo):
    write_yaml(pr(repo) / "change_list.yaml", {"base": "v0.6.3", "changes": []})
    assert _caltech_lines(repo)[0] == 0


def test_cr11_optional_file_with_an_empty_manuscript_block_fails(repo):
    """QG Q1: a `manuscript` key that is present but empty is a block with neither (CR11);
    only a file with no `manuscript` key at all skips the rule."""
    for name in ("change_list.yaml", "preprint.yaml", "package/tmlr/receipt.yaml"):
        (pr(repo) / name).parent.mkdir(parents=True, exist_ok=True)
        (pr(repo) / name).write_text("base: v0.6.3\nmanuscript:\n")
    code, lines = _caltech_lines(repo)
    assert code == 1, lines
    for name in ("change_list.yaml", "preprint.yaml", "package/tmlr/receipt.yaml"):
        assert any(f"caltech: {name}:" in ln for ln in lines), (name, lines)


def test_cr11_citations_tracked_title_missing_or_empty_fails(repo):
    """QG Q2."""
    for title in (None, ""):
        d = citations_doc()
        if title is None:
            del d["tracked"][0]["title"]
        else:
            d["tracked"][0]["title"] = title
        write_yaml(pr(repo) / "citations.yaml", d)
        code, lines = _caltech_lines(repo)
        assert code == 1 and any("title" in ln for ln in lines), (title, lines)


def test_cr11_citations_dois_or_entries_not_a_list_is_one_error_and_the_rest_still_checked(repo):
    """QG Q3: a wrong shape is reported once, and a breach in another file is still reported."""
    (pr(repo) / "package/icml").mkdir(parents=True)
    write_yaml(pr(repo) / "package/icml/receipt.yaml", {"manuscript": {"title": "x"}})
    for over in ({"dois": 5}, {"dois": PAPER_DOIS[0]}):
        d = citations_doc()
        d["tracked"][0].update(over)
        write_yaml(pr(repo) / "citations.yaml", d)
        code, lines = _caltech_lines(repo)
        assert code == 1, lines
        assert sum("dois" in ln for ln in lines) == 1, lines
        assert any("package/icml/receipt.yaml" in ln for ln in lines), lines
    for entries in (3, "x", {"a": 1}):
        d = citations_doc()
        d["entries"] = entries
        write_yaml(pr(repo) / "citations.yaml", d)
        code, lines = _caltech_lines(repo)
        assert code == 1, lines
        assert sum("entries" in ln for ln in lines) == 1, (entries, lines)
        assert any("package/icml/receipt.yaml" in ln for ln in lines), lines


def test_cr11_citations_tracked_paper_without_a_key_fails(repo):
    """QG Q4: with no key, an entry with no `paper` must not pass as "that paper's"."""
    e = entry("2026-12", "2026-12-17T10:00:00Z", partial=True)
    e.pop("paper", None)
    d = citations_doc([e])
    del d["tracked"][0]["key"]
    write_yaml(pr(repo) / "citations.yaml", d)
    code, lines = _caltech_lines(repo)
    assert code == 1 and any("key" in ln for ln in lines), lines


# ---------------------------------------------------------------- phase 2 (CONA-183)
# The CONA-168 Reviewer's below-threshold findings (comment of 2026-12-17 08:47), numbered as there,
# the K1 record in venues.yaml and the TMLR venue addendum in review_report.yaml.


# #1: T3.1's host match is on a dot boundary, so a host that only ends with a venue domain is foreign.
def test_p2_capture_host_must_match_on_a_dot_boundary(repo):
    d = venues_doc(repo)
    d["shortlist"][3]["proof"]["editorial_board"]["url"] = "https://evilv3.example.org/x"
    code, lines = run_venues(repo, d)
    assert code == 1 and any("evilv3.example.org" in ln for ln in lines), lines


# #2: T6.1 row 6 needs its date and its card id.
def _row6(repo: Path, row: str) -> None:
    f = repo / APPROVALS_REL
    kept = [ln for ln in f.read_text().splitlines() if not ln.startswith("| 6 |")]
    f.write_text("\n".join([*kept, row]) + "\n")


@pytest.mark.parametrize(
    "row,needle",
    [
        (
            (
                "| 6 |  | Q1: the Caltech paper is left out | principal | Human | session: paperclip "
                "interaction eebb5707-133c-41a6-b340-e9f9fab9f8e4 on CONA-146 |  |"
            ),
            "no date",
        ),
        (
            (
                '| 6 | 2026-12-15 | Q1: the Caltech paper is left out | principal | Human | quote: "Leave '
                'it out for now" |  |'
            ),
            "card id",
        ),
    ],
)
def test_p2_caltech_row_6_needs_its_date_and_card_id(repo, row, needle):
    _row6(repo, row)
    code, lines = run(repo, "caltech")
    assert code == 1 and any(needle in ln for ln in lines), lines


# #3: citations.py's HTTP helper and the OpenCitations and DataCite parsers, tested directly.
class _Resp:
    def __init__(self, status: int, body=None):
        self.status_code, self._body = status, body

    def json(self):
        return self._body

    def raise_for_status(self):
        if self.status_code >= 400:
            raise requests.HTTPError(str(self.status_code))


class _Session:
    def __init__(self, resp: _Resp):
        self.resp, self.urls = resp, []

    def get(self, url, timeout):
        self.urls.append(url)
        return self.resp


def test_p2_get_404_is_unknown_429_and_5xx_retry_and_other_errors_raise():
    assert citations._get(_Session(_Resp(404)), "https://api.example.org/x") is None
    for status in (429, 500, 503):
        with pytest.raises(citations.Retryable):
            citations._get(_Session(_Resp(status)), "https://api.example.org/x")
    with pytest.raises(requests.HTTPError):
        citations._get(_Session(_Resp(403)), "https://api.example.org/x")
    assert citations._get(_Session(_Resp(200, {"a": 1})), "https://api.example.org/x") == {"a": 1}


def test_p2_opencitations_parser_takes_the_citing_doi_else_the_first_id_else_the_oci():
    body = [
        {"citing": "omid:br/1 doi:10.1/a pmid:9", "oci": "o1"},
        {"citing": "omid:br/2", "oci": "o2"},
        {"citing": "", "oci": "o3"},
    ]
    s = _Session(_Resp(200, body))
    n, url, citing = citations.opencitations("10.5281/zenodo.1", s)
    assert (n, citing) == (3, ["10.1/a", "omid:br/2", "o3"])
    assert url == s.urls[0] and url.startswith("https://api.opencitations.net/")
    assert citations.opencitations("10.5281/zenodo.1", _Session(_Resp(404))) is None


def test_p2_datacite_parser_reads_the_count_and_the_citing_ids():
    rel = {"citations": {"data": [{"id": "10.1/a"}, {"id": "10.1/b"}]}}
    body = {"data": {"attributes": {"citationCount": 5}, "relationships": rel}}
    n, url, citing = citations.datacite("10.5281/zenodo.1", _Session(_Resp(200, body)))
    assert (n, citing) == (5, ["10.1/a", "10.1/b"])  # the count, not len(citing)
    assert url.startswith("https://api.datacite.org/")
    bare = {"data": {"attributes": {"citationCount": None}}}
    assert citations.datacite("10.5281/zenodo.1", _Session(_Resp(200, bare)))[::2] == (0, [])
    assert citations.datacite("10.5281/zenodo.1", _Session(_Resp(404))) is None


# #4: T3.1 asks that at least five venues count; a sixth that does not count is not a failure,
# but the chosen venue must count, and T3.5 and T3.6 still fail beside five counting venues.
def test_p2_t31_a_sixth_venue_that_does_not_count_passes(repo):
    d = venues_doc(repo, n=6)
    d["shortlist"][5]["fee"] = ""
    code, lines = run_venues(repo, d)
    assert code == 0, lines


def test_p2_t31_the_chosen_venue_must_count(repo):
    d = venues_doc(repo, n=6, chosen={"slug": "v5", "approvals_row": 14, "date": "2026-12-20"})
    d["shortlist"][5]["fee"] = ""
    code, lines = run_venues(repo, d)
    assert code == 1 and any("v5" in ln and "fee" in ln for ln in lines), lines


@pytest.mark.parametrize(
    "over",
    [
        {"prior_publication": "forbids"},
        {"blind": "double", "anonymised_copy_with_public_version": "forbids"},
        {"prior_publication_source": "http://v5.example.org/policy"},
        {"prior_publication_source": "not read"},
        {"predatory_signals": ["guaranteed acceptance"]},
    ],
)
def test_p2_t35_t36_still_fail_beside_five_counting_venues(repo, over):
    d = venues_doc(repo, n=6)
    d["shortlist"][5].update(over)
    code, lines = run_venues(repo, d)
    assert code == 1 and any("v5" in ln for ln in lines), lines


# #5: CR4's default clock, CR5's K2 stopped on a blocking finding, and a stopped archive_timing.
def test_p2_cr4_without_today_the_delivery_month_is_the_utc_month_now(repo):
    today = dt.datetime.now(dt.timezone.utc).date()
    current = today.strftime("%Y-%m")
    if current < "2026-12":
        pytest.skip("the log starts in 2026-12")
    months, m = [], "2026-12"
    while m <= current:
        months.append(m)
        m = check._month_add(m, 1)
    entries = [entry(m, f"{check.month_last_day(m)}T23:00:00Z") for m in months[:-1]]
    entries.append(entry(current, f"{today}T00:00:00Z", partial=True))
    write_yaml(pr(repo) / "citations.yaml", citations_doc(entries))
    lines: list[str] = []
    assert check.main(["citations", "--root", str(repo)], out=lines.append) == 0, lines
    nxt = check.month_last_day(current) + dt.timedelta(days=1)
    assert run(repo, "citations", today=str(nxt))[0] == 1  # a month later, the partial is stale


def test_p2_cr5_a_valid_k2_stopped_stands_in_for_a_blocking_findings_acceptance(repo):
    d = report()
    d["findings"][0].update(
        severity="blocking",
        status="not_changed",
        reason="r",
        stopped={"card": "K2", "raised": "2027-01-01", "since": "2027-01-15"},
    )
    code, lines = run_review(repo, d)
    assert code == 0, lines


@pytest.mark.parametrize(
    "stopped,ok",
    [
        ({"card": "K1", "raised": "2026-12-17", "since": "2026-12-31"}, True),
        ({"card": "K1", "raised": "2026-12-17", "since": "2026-12-30"}, False),
        ({"card": "K2", "raised": "2026-12-17", "since": "2026-12-31"}, False),
    ],
)
def test_p2_archive_timing_stopped_follows_t01_on_k1(repo, stopped, ok):
    d = venues_doc(repo, chosen={"slug": "v1", "approvals_row": 14, "date": "2026-12-20"})
    d["shortlist"][1].update(blind="double", anonymised_copy_with_public_version="allows")
    d["archive_timing"] = {"stopped": stopped}
    code, lines = run_venues(repo, d)
    assert (code == 0) is ok, lines


# #6: an entry for a month after the delivery month is named, and the range does not stretch to it.
def test_p2_t82_an_entry_after_the_delivery_month_is_named(repo):
    d = citations_doc(
        [
            entry("2026-12", "2026-12-17T10:00:00Z", partial=True),
            entry("2027-02", "2027-02-28T10:00:00Z"),
        ]
    )
    code, lines = run_cit(repo, d)
    assert code == 1 and any("2027-02" in ln and "after the delivery month" in ln for ln in lines)
    assert not any("no entry for 2027-01" in ln for ln in lines), lines


# #7 (CR2): a date with no time reads the same quoted or unquoted.
@pytest.mark.parametrize(
    "made_at,ok",
    [
        ("2026-12-31", True),
        (dt.date(2026, 12, 31), True),
        ("2026-12-30", False),
        (dt.date(2026, 12, 30), False),
    ],
)
def test_p2_cr2_a_date_made_at_reads_the_same_quoted_or_unquoted(repo, made_at, ok):
    d = citations_doc(
        [entry("2026-12", made_at), entry("2027-01", "2027-01-05T00:00:00Z", partial=True)]
    )
    code, lines = run_cit(repo, d, today="2027-01-05")
    assert (code == 0) is ok, lines


# The Markdown pages name the K1 record and the venue addendum.
def test_p2_render_venues_names_the_chosen_venue_and_the_archive_timing(repo):
    d = venues_doc(
        repo,
        chosen={"slug": "v1", "approvals_row": 14, "date": "2026-12-20"},
        archive_timing="after",
    )
    md = render.render_venues(d)
    assert "Chosen: Venue v1 (`v1`), approvals row 14, 2026-12-20." in md
    assert "Archive timing: after." in md
    stopped = {"stopped": {"card": "K1", "raised": "2026-12-17", "since": "2026-12-31"}}
    md = render.render_venues(venues_doc(repo, chosen=stopped))
    assert "Chosen: stopped (K1 raised 2026-12-17, no answer since 2026-12-31)." in md


def test_p2_render_review_lists_the_venue_addendum():
    d = report()
    d["findings"][0]["venue_criteria"] = ["EC1"]
    d["venue_addendum"] = {
        "venue": "tmlr",
        "criteria": [
            {"id": "EC1", "kind": "criterion", "wording": "Claims supported?", "findings": ["F01"]},
            {"id": "SR3", "kind": "submission_rule", "wording": "CC BY 4.0", "none_found": True,
             "note": "already CC BY"},
        ],
    }  # fmt: skip
    md = render.render_review(d)
    assert "## Venue addendum: tmlr" in md
    assert "| EC1 | criterion | Claims supported? | F01 |" in md
    assert "| SR3 | submission_rule | CC BY 4.0 | none found: already CC BY |" in md


# The committed deliverables: the pages match their data, the checks pass on them, and every capture
# the K1 record and the addendum cite matches its file and quotes it word for word (CONA-168 #13).
REAL_ROOT = ROOT.parents[1]
REAL_PR = ROOT / "paper" / "peer_review"


def _real_ctx():
    return check.Ctx(
        root=REAL_ROOT,
        project=ROOT,
        pr_dir=REAL_PR.resolve(),
        approvals=(REAL_ROOT / APPROVALS_REL).resolve(),
        today=dt.date(2026, 12, 17),
    )


def _page_text(path: Path) -> str:
    raw = path.read_text(encoding="utf-8", errors="replace")
    raw = re.sub(r"(?s)<(script|style).*?</\1>", " ", raw)
    text = _html.unescape(re.sub(r"<[^>]+>", " ", raw)).replace("’", "'")
    return re.sub(r"\s+([?.,;:])", r"\1", re.sub(r"\s+", " ", text))


@pytest.mark.parametrize("what", ["venues", "review"])
def test_p2_committed_pages_match_their_data(what):
    src, dst, fn = render.RENDERERS[what]
    assert (REAL_PR / dst).read_text() == fn(yaml.safe_load((REAL_PR / src).read_text()))


@pytest.mark.parametrize("deliverable", ["venues", "review", "caltech"])
def test_p2_committed_deliverables_pass_their_checks(deliverable):
    lines: list[str] = []
    code = check.main([deliverable, "--root", str(REAL_ROOT)], out=lines.append)
    assert code == 0, lines


def test_p3_committed_change_list_passes_its_check():
    """The committed change list and review report pass `changes` (T2.1, T2.3) on the real repo."""
    if subprocess.run(
        ["git", "-C", str(REAL_ROOT), "rev-parse", "--verify", "-q", "v0.6.3^{commit}"],
        capture_output=True,
        check=False,
    ).returncode:
        pytest.skip("no v0.6.3 tag in this clone")
    lines: list[str] = []
    code = check.main(["changes", "--root", str(REAL_ROOT)], out=lines.append)
    assert code == 0, lines


def test_p2_k1_is_recorded_for_tmlr_with_field_captures():
    doc = yaml.safe_load((REAL_PR / "venues.yaml").read_text())
    assert doc["chosen"]["slug"] == "tmlr" and doc["chosen"]["approvals_row"] == 14
    assert doc["archive_timing"] == "after"
    tmlr = next(v for v in doc["shortlist"] if v["slug"] == "tmlr")
    caps = tmlr["field_captures"]
    assert {f for c in caps for f in c["fields"]} == {"fee", "indexing"}
    for c in caps:
        assert check.check_capture(_real_ctx(), c, "tmlr field capture", tmlr["domains"]) == []


def test_p2_venue_addendum_quotes_its_captures_and_names_real_findings():
    doc = yaml.safe_load((REAL_PR / "review_report.yaml").read_text())
    venues = yaml.safe_load((REAL_PR / "venues.yaml").read_text())
    add = doc["venue_addendum"]
    assert add["venue"] == venues["chosen"]["slug"]
    domains = next(v for v in venues["shortlist"] if v["slug"] == add["venue"])["domains"]
    ids = {f["id"]: f for f in doc["findings"]}
    for c in add["criteria"]:
        assert check.check_capture(_real_ctx(), c["source"], c["id"], domains) == []
        wording = re.sub(r"\s+", " ", c["wording"]).strip()
        assert wording in _page_text(REAL_PR / c["source"]["file"]), c["id"]
        assert (c.get("none_found") is True) != bool(c.get("findings")), c["id"]
        if c.get("none_found"):
            assert c.get("note"), c["id"]
        for fid in c.get("findings") or []:
            assert fid in ids, (c["id"], fid)
    for f in ids.values():  # a finding the addendum added points back at its criterion
        for crit in f.get("venue_criteria") or []:
            assert f["id"] in next(c for c in add["criteria"] if c["id"] == crit)["findings"]


def _capture_records(node):
    """Every capture record ({url, file, sha256, ...}) anywhere in a YAML document."""
    if isinstance(node, dict):
        if {"url", "file", "sha256"} <= node.keys():
            yield node
        for v in node.values():
            yield from _capture_records(v)
    elif isinstance(node, list):
        for v in node:
            yield from _capture_records(v)


def test_p2_every_tmlr_capture_is_recorded_and_its_quotes_are_in_it():
    """QG Q2: a committed capture has a record (url, time, sha256), and the addendum's
    other captures hold the sentences their `quoted_by` entries quote."""
    docs = [
        yaml.safe_load((REAL_PR / f).read_text()) for f in ("venues.yaml", "review_report.yaml")
    ]
    recorded = {c["file"] for d in docs for c in _capture_records(d)}
    # index.yaml is the evidence index (C5, 4.3), not a capture. The captures it lists are the ones
    # venues.yaml and review_report.yaml record, and the submission form's source (CONA-221), which
    # only the index records: its item gives the url, the time and a sha256 that matches.
    index = yaml.safe_load((REAL_PR / "evidence" / "tmlr" / "index.yaml").read_text())
    for it in index["items"]:
        if it["file"] not in recorded:
            assert check.parse_datetime(it["captured_at"]), it
            assert it["source_url"].startswith("https://"), it
            digest = hashlib.sha256((REAL_PR / it["file"]).read_bytes()).hexdigest()
            assert digest == it["sha256"], it["file"]
            recorded.add(it["file"])
    on_disk = {
        f"evidence/tmlr/{p.name}"
        for p in (REAL_PR / "evidence" / "tmlr").iterdir()
        if p.name != "index.yaml"
    }
    assert on_disk <= recorded, sorted(on_disk - recorded)
    add = docs[1]["venue_addendum"]
    domains = next(v for v in docs[0]["shortlist"] if v["slug"] == add["venue"])["domains"]
    for cap in add["captures"]:
        assert check.check_capture(_real_ctx(), cap, cap["file"], domains) == []
        page = _page_text(REAL_PR / cap["file"])
        for q in cap["quotes"]:
            assert re.sub(r"\s+", " ", q).strip() in page, q


# ---------------------------------------------------------------- 3.1 change list (T2.1 to T2.3)


def commit_files(repo: Path, files: dict[str, str], msg: str = "edit") -> str:
    """Write project-relative files in the fixture repo and commit them; return the full sha."""
    for rel, text in files.items():
        f = repo / PROJ / rel
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text(text)
    _git(repo, "add", "-A")
    _git(repo, "commit", "-q", "-m", msg)
    return _git(repo, "rev-parse", "HEAD").strip()


def change(i: int, finding_id: str, sha: str, files: list[str], **over) -> dict:
    c = {
        "id": f"CH{i:02d}",
        "finding": finding_id,
        "location": "sec. 4.2, para 3",
        "files": files,
        "commit": sha,
    }
    c.update(over)
    return c


def change_doc(*changes: dict) -> dict:
    return {"base": "v0.6.3", "changes": list(changes)}


def run_changes(repo: Path, rep: dict, changes: dict | None) -> tuple[int, list[str]]:
    write_yaml(pr(repo) / "review_report.yaml", rep)
    if changes is not None:
        write_yaml(pr(repo) / "change_list.yaml", changes)
    return run(repo, "changes")


def test_t21_an_open_major_or_blocking_finding_fails(repo):
    for severity in ("major", "blocking"):
        rep = report()
        rep["findings"][1].update(severity=severity)
        code, lines = run_changes(repo, rep, change_doc())
        assert code == 1 and any("F02" in ln and "T2.1" in ln for ln in lines), lines


def test_t21_an_open_minor_finding_and_closed_major_findings_pass(repo):
    sha = commit_files(repo, {"paper/paper.tex": "fixed\n"})
    rep = report()
    rep["findings"][0].update(severity="major", status="fixed", change_ids=["CH01"])
    rep["findings"][1].update(severity="major", status="not_changed", reason="already said")
    rep["findings"][2].update(severity="major", status="out_of_scope", ticket="CONA-172")
    code, lines = run_changes(repo, rep, change_doc(change(1, "F01", sha, ["paper/paper.tex"])))
    assert code == 0, lines


def test_t21_a_fixed_finding_with_no_change_fails(repo):
    rep = report()
    rep["findings"][0].update(severity="major", status="fixed")
    write_yaml(pr(repo) / "change_list.yaml", change_doc())
    write_yaml(pr(repo) / "review_report.yaml", rep)
    code, lines = run(repo, "all")
    assert code == 1 and any("F01" in ln and "change" in ln for ln in lines), lines


def test_t21_is_not_checked_by_all_while_no_change_list_exists(repo):
    """CR16: T2.1 binds once `change_list.yaml` exists; before that `all` does not check it."""
    rep = report()
    rep["findings"][1].update(severity="major", status="open")
    write_yaml(pr(repo) / "review_report.yaml", rep)
    code, lines = run(repo, "all")
    assert (code, lines) == (0, []), lines
    # the same report fails `all` on T2.1 once the change list exists
    write_yaml(pr(repo) / "change_list.yaml", change_doc())
    code, lines = run(repo, "all")
    assert code == 1, lines
    assert any("F02" in ln and "open" in ln and "T2.1" in ln for ln in lines), lines


@pytest.mark.parametrize("text", ["base: [\n", yaml.safe_dump([1, 2])])
def test_t21_is_not_reported_while_the_change_list_does_not_load(repo, text):
    """CR16: a change list that does not load, or is not a mapping, fails on that error and T2.1
    is not reported until it is fixed."""
    rep = report()
    rep["findings"][1].update(severity="major", status="open")
    write_yaml(pr(repo) / "review_report.yaml", rep)
    (pr(repo) / "change_list.yaml").write_text(text)
    for deliverable in ("all", "changes"):
        code, lines = run(repo, deliverable)
        assert code == 1 and any("change_list.yaml" in ln for ln in lines), lines
        assert not any("T2.1" in ln for ln in lines), lines
    write_yaml(pr(repo) / "change_list.yaml", change_doc())
    code, lines = run(repo, "changes")
    assert code == 1 and any("F02" in ln and "T2.1" in ln for ln in lines), lines


def test_changes_named_without_a_change_list_fails(repo):
    write_yaml(pr(repo) / "review_report.yaml", report())
    code, lines = run(repo, "changes")
    assert code == 1 and any("change_list.yaml missing" in ln for ln in lines), lines


@pytest.mark.parametrize(
    "rel",
    [
        "paper/paper.tex",
        "paper/sections/intro.tex",
        "paper/references.bib",
        "paper/figures/fig1.pdf",
        "paper/tables/t1.tex",
        "tests/test_fill_v060_numbers.py",
        "tests/test_fill_v060_exploratory.py",
    ],
)
def test_t23_an_unlisted_manuscript_commit_fails(repo, rel):
    text = (
        "def test_a():\n    assert 1\n    assert 2\n    assert 3\n"
        if rel.endswith(".py")
        else "x\n"
    )
    sha = commit_files(repo, {rel: text})
    code, lines = run_changes(repo, report(), change_doc())
    assert code == 1 and any(sha[:8] in ln and "T2.3" in ln for ln in lines), lines
    # `all` runs the commit rule even with no change list at all
    (pr(repo) / "change_list.yaml").unlink()
    code, lines = run(repo, "all")
    assert code == 1 and any(sha[:8] in ln and "T2.3" in ln for ln in lines), lines


@pytest.mark.parametrize(
    "rel",
    [
        "paper/peer_review/notes.md",
        "paper/SUBMISSION.md",
        "paper/README.md",
        "paper/arxiv.toml",
        "paper/data/table.csv",
    ],
)
def test_t23_a_commit_outside_the_manuscript_source_needs_no_change(repo, rel):
    commit_files(repo, {rel: "outside the rule\n"})
    code, lines = run_changes(repo, report(), change_doc())
    assert code == 0, lines


def test_t23_a_listed_commit_touching_an_unnamed_file_fails(repo):
    sha = commit_files(repo, {"paper/paper.tex": "a\n", "paper/references.bib": "b\n"})
    rep = report()
    rep["findings"][0].update(status="fixed", change_ids=["CH01"])
    code, lines = run_changes(repo, rep, change_doc(change(1, "F01", sha, ["paper/paper.tex"])))
    assert code == 1 and any("references.bib" in ln and "T2.3" in ln for ln in lines), lines


@pytest.mark.parametrize(
    "rel",
    [
        "paper/peer_review/notes.md",
        "paper/SUBMISSION.md",
        "paper/README.md",
        "paper/arxiv.toml",
        "paper/data/table.csv",
    ],
)
def test_t23_a_listed_commit_may_also_touch_a_path_outside_the_rule(repo, rel):
    """CR15: "touches only the files its entry names" counts manuscript-source paths only."""
    sha = commit_files(repo, {"paper/paper.tex": "a\n", rel: "outside the rule\n"})
    rep = report()
    rep["findings"][0].update(status="fixed", change_ids=["CH01"])
    code, lines = run_changes(repo, rep, change_doc(change(1, "F01", sha, ["paper/paper.tex"])))
    assert code == 0, lines


def test_t23_a_listed_commit_may_also_touch_a_path_outside_the_project(repo):
    """CR15: a repo path outside the module (it keeps its repo-relative name) is outside the rule."""
    outside = repo / "workstreams" / "x.md"
    outside.parent.mkdir(parents=True, exist_ok=True)
    outside.write_text("notes\n")
    sha = commit_files(repo, {"paper/paper.tex": "a\n"})
    assert "workstreams/x.md" in _git(repo, "show", "--name-only", "--format=", sha)
    rep = report()
    rep["findings"][0].update(status="fixed", change_ids=["CH01"])
    code, lines = run_changes(repo, rep, change_doc(change(1, "F01", sha, ["paper/paper.tex"])))
    assert code == 0, lines
    assert not any("workstreams/" in ln for ln in lines), lines


def test_t23_a_listed_commit_with_an_unnamed_reproduction_test_still_fails(repo):
    sha = commit_files(
        repo,
        {
            "paper/paper.tex": "a\n",
            "tests/test_fill_v060_numbers.py": "def test_a():\n    assert 1\n    assert 2\n    assert 3\n",
        },
    )
    rep = report()
    rep["findings"][0].update(status="fixed", change_ids=["CH01"])
    code, lines = run_changes(repo, rep, change_doc(change(1, "F01", sha, ["paper/paper.tex"])))
    assert code == 1, lines
    assert any("test_fill_v060_numbers.py" in ln and "T2.3" in ln for ln in lines), lines


@pytest.mark.parametrize("name", ["résumé.tex", 'a"b.tex', "tab\tname.tex"])
def test_t23_an_unnamed_manuscript_file_with_a_quoted_name_still_fails(repo, name):
    """git quotes such a path in its default output; the checker must still see it as source."""
    rel = f"paper/sections/{name}"
    sha = commit_files(repo, {"paper/paper.tex": "a\n", rel: "b\n"})
    rep = report()
    rep["findings"][0].update(status="fixed", change_ids=["CH01"])
    code, lines = run_changes(repo, rep, change_doc(change(1, "F01", sha, ["paper/paper.tex"])))
    assert code == 1, lines
    assert any(rel in ln and "T2.3" in ln for ln in lines), lines
    # and unlisted, the same commit is reported as touching the manuscript source
    code, lines = run_changes(repo, report(), change_doc())
    assert code == 1 and any(rel in ln and "no change lists it" in ln for ln in lines), lines


def test_t23_an_unnamed_manuscript_file_whose_name_is_not_utf8_still_fails(repo):
    """With -z git prints a name's raw bytes; one that is not UTF-8 is reported, not a crash."""
    raw = os.fsencode(repo / PROJ / "paper/sections") + b"/r\xe9.tex"
    with open(raw, "wb") as fh:
        fh.write(b"b\n")
    sha = commit_files(repo, {"paper/paper.tex": "a\n"})
    rep = report()
    rep["findings"][0].update(status="fixed", change_ids=["CH01"])
    code, lines = run_changes(repo, rep, change_doc(change(1, "F01", sha, ["paper/paper.tex"])))
    assert code == 1, lines
    assert not any("malformed input" in ln for ln in lines), lines
    assert any("paper/sections/r\\xe9.tex" in ln and "T2.3" in ln for ln in lines), lines


def test_t23_a_generated_file_in_a_listed_commit_is_left_to_the_lock_check(repo):
    """T2.3: the generated files are covered by the lock check (T2.4), not by the commit rule."""
    gen = "paper/sections/generated_numbers.tex"
    sha = commit_files(repo, {"paper/paper.tex": "a\n", gen: "changed\n"})
    rep = report()
    rep["findings"][0].update(status="fixed", change_ids=["CH01"])
    code, lines = run_changes(repo, rep, change_doc(change(1, "F01", sha, ["paper/paper.tex"])))
    assert code == 0, lines
    code, lines = run(repo, "lock")
    assert code == 1 and any(gen in ln and "locked path" in ln for ln in lines), lines


def test_t23_a_listed_commit_with_an_unnamed_manuscript_file_still_fails_beside_outside_paths(
    repo,
):
    sha = commit_files(
        repo,
        {
            "paper/paper.tex": "a\n",
            "paper/SUBMISSION.md": "outside\n",
            "paper/sections/intro.tex": "b\n",
        },
    )
    rep = report()
    rep["findings"][0].update(status="fixed", change_ids=["CH01"])
    code, lines = run_changes(repo, rep, change_doc(change(1, "F01", sha, ["paper/paper.tex"])))
    assert code == 1, lines
    assert any("paper/sections/intro.tex" in ln and "T2.3" in ln for ln in lines), lines
    assert not any("SUBMISSION.md" in ln for ln in lines), lines


def test_t23_two_entries_of_one_finding_may_share_a_commit(repo):
    sha = commit_files(repo, {"paper/paper.tex": "a\n", "paper/references.bib": "b\n"})
    rep = report()
    rep["findings"][0].update(status="fixed", change_ids=["CH01", "CH02"])
    doc = change_doc(
        change(1, "F01", sha[:10], ["paper/paper.tex"]),
        change(2, "F01", sha, ["paper/references.bib"]),
    )
    code, lines = run_changes(repo, rep, doc)
    assert code == 0, lines


def test_t23_one_commit_for_two_findings_fails(repo):
    sha = commit_files(repo, {"paper/paper.tex": "a\n", "paper/references.bib": "b\n"})
    rep = report()
    rep["findings"][0].update(status="fixed", change_ids=["CH01"])
    rep["findings"][1].update(status="fixed", change_ids=["CH02"])
    doc = change_doc(
        change(1, "F01", sha, ["paper/paper.tex"]),
        change(2, "F02", sha, ["paper/references.bib"]),
    )
    code, lines = run_changes(repo, rep, doc)
    assert code == 1 and any("one finding" in ln for ln in lines), lines


@pytest.mark.parametrize("missing", ["location", "finding", "files", "commit"])
def test_t23_a_change_names_location_finding_files_and_commit(repo, missing):
    sha = commit_files(repo, {"paper/paper.tex": "a\n"})
    c = change(1, "F01", sha, ["paper/paper.tex"])
    c.pop(missing)
    rep = report()
    rep["findings"][0].update(status="fixed", change_ids=["CH01"])
    code, lines = run_changes(repo, rep, change_doc(c))
    assert code == 1 and any("CH01" in ln and missing in ln for ln in lines), lines


@pytest.mark.parametrize("commit", ["0123456789abcdef0123456789abcdef01234567", "BASE"])
def test_t23_a_change_commit_must_be_in_the_range(repo, commit):
    if commit == "BASE":
        commit = _git(repo, "rev-parse", "v0.6.3^{commit}").strip()
    rep = report()
    rep["findings"][0].update(status="fixed", change_ids=["CH01"])
    code, lines = run_changes(repo, rep, change_doc(change(1, "F01", commit, ["paper/paper.tex"])))
    assert code == 1 and any("CH01" in ln and "v0.6.3..HEAD" in ln for ln in lines), lines


@pytest.mark.parametrize("ref", ["HEAD", "SHORT6"])
def test_t23_a_change_commit_must_be_a_sha_not_a_ref(repo, ref):
    """A ref name or a too-short sha resolves to a commit in range, but does not pin one."""
    sha = commit_files(repo, {"paper/paper.tex": "a\n"})
    commit = sha[:6] if ref == "SHORT6" else ref
    rep = report()
    rep["findings"][0].update(status="fixed", change_ids=["CH01"])
    code, lines = run_changes(repo, rep, change_doc(change(1, "F01", commit, ["paper/paper.tex"])))
    assert code == 1 and any("CH01" in ln and "v0.6.3..HEAD" in ln for ln in lines), lines


def test_t23_repo_relative_file_names_are_accepted(repo):
    sha = commit_files(repo, {"paper/paper.tex": "a\n"})
    rep = report()
    rep["findings"][0].update(status="fixed", change_ids=["CH01"])
    doc = change_doc(change(1, "F01", sha, [f"{PROJ}/paper/paper.tex"]))
    code, lines = run_changes(repo, rep, doc)
    assert code == 0, lines


def test_t22_a_listed_reproduction_test_change_that_loses_an_assert_fails(repo):
    sha = commit_files(repo, {"tests/test_fill_v060_numbers.py": "def test_a():\n    assert 1\n"})
    rep = report()
    rep["findings"][0].update(status="fixed", change_ids=["CH01"])
    write_yaml(
        pr(repo) / "change_list.yaml",
        change_doc(change(1, "F01", sha, ["tests/test_fill_v060_numbers.py"])),
    )
    write_yaml(pr(repo) / "review_report.yaml", rep)
    code, lines = run(repo, "all")
    assert code == 1 and any("test_a has 1 asserts" in ln for ln in lines), lines


def test_t23_the_real_range_passes():
    """The real `v0.6.3..HEAD`: its three post-archive SUBMISSION.md commits need no change, and
    every manuscript commit is listed in the committed change list."""
    if subprocess.run(
        ["git", "-C", str(REAL_ROOT), "rev-parse", "--verify", "-q", "v0.6.3^{commit}"],
        capture_output=True,
        check=False,
    ).returncode:
        pytest.skip("no v0.6.3 tag in this clone")
    ctx = _real_ctx()
    cl = REAL_PR / "change_list.yaml"
    changes = (yaml.safe_load(cl.read_text()) or {}).get("changes", []) if cl.is_file() else []
    assert check.check_commits(ctx, changes) == []
    for sha in ("e680e642", "f7175101", "80f2944f"):
        assert _git(REAL_ROOT, "merge-base", "--is-ancestor", "v0.6.3", sha) == ""


# ---------------------------------------------------------------- 4 (CONA-192 carry): T2.3 sees merges


def _merge(repo: Path, side: dict[str, str], ours: dict[str, str], resolved: dict[str, str] | None):
    """Branch from HEAD, commit `side` there and `ours` on the trunk, then merge the side branch.
    With `resolved`, the merge stops (a conflict, or --no-commit) and those files are its content.
    Returns (side sha, ours sha, merge sha)."""
    trunk = _git(repo, "rev-parse", "--abbrev-ref", "HEAD").strip()
    _git(repo, "checkout", "-q", "-b", "side")
    side_sha = commit_files(repo, side, "side")
    _git(repo, "checkout", "-q", trunk)
    ours_sha = commit_files(repo, ours, "ours")
    if resolved is None:
        _git(repo, "merge", "-q", "--no-edit", "side")
    else:
        subprocess.run(
            ["git", "-C", str(repo), "merge", "-q", "--no-commit", "side"],
            capture_output=True,
            check=False,
        )
        commit_files(repo, resolved, "merge side")
    merge_sha = _git(repo, "rev-parse", "HEAD").strip()
    assert len(_git(repo, "rev-list", "--parents", "-n", "1", merge_sha).split()) == 3
    return side_sha, ours_sha, merge_sha


TEX = "".join(f"line {i}\n" for i in range(1, 9))


def _listed(*pairs: tuple[str, str]) -> tuple[dict, dict]:
    """A report with F01.. fixed, and a change per (finding id, sha) naming paper/paper.tex."""
    rep = report()
    changes = []
    for i, (fid, sha) in enumerate(pairs, start=1):
        f = next(f for f in rep["findings"] if f["id"] == fid)
        f.update(status="fixed", change_ids=[*f.get("change_ids", []), f"CH{i:02d}"])
        changes.append(change(i, fid, sha, ["paper/paper.tex"]))
    return rep, change_doc(*changes)


def test_t23_a_merge_whose_resolution_edits_the_manuscript_and_is_unlisted_fails(repo):
    """CONA-192 carry: a conflict resolution that edits paper/*.tex inside a merge is seen."""
    commit_files(repo, {"paper/paper.tex": TEX})
    base_sha = _git(repo, "rev-parse", "HEAD").strip()
    side, ours, merge = _merge(
        repo,
        {"paper/paper.tex": TEX.replace("line 1", "side 1")},
        {"paper/paper.tex": TEX.replace("line 1", "ours 1")},
        {"paper/paper.tex": TEX.replace("line 1", "resolved anew 1")},
    )
    rep, doc = _listed(("F01", base_sha), ("F02", side), ("F03", ours))
    code, lines = run_changes(repo, rep, doc)
    assert code == 1, lines
    assert any(merge[:8] in ln and "paper/paper.tex" in ln and "T2.3" in ln for ln in lines), lines


def test_t23_a_merge_resolution_edit_listed_in_a_change_passes(repo):
    commit_files(repo, {"paper/paper.tex": TEX})
    base_sha = _git(repo, "rev-parse", "HEAD").strip()
    side, ours, merge = _merge(
        repo,
        {"paper/paper.tex": TEX.replace("line 1", "side 1")},
        {"paper/paper.tex": TEX.replace("line 1", "ours 1")},
        {"paper/paper.tex": TEX.replace("line 1", "resolved anew 1")},
    )
    rep, doc = _listed(("F01", base_sha), ("F02", side), ("F03", ours), ("F04", merge))
    code, lines = run_changes(repo, rep, doc)
    assert code == 0, lines


def test_t23_an_evil_merge_that_adds_a_manuscript_line_is_seen(repo):
    """A merge with no conflict whose result holds a line neither parent has is an edit too."""
    commit_files(repo, {"paper/paper.tex": TEX})
    base_sha = _git(repo, "rev-parse", "HEAD").strip()
    side, ours, merge = _merge(
        repo,
        {"paper/paper.tex": TEX.replace("line 1", "side 1")},
        {"paper/paper.tex": TEX.replace("line 8", "ours 8")},
        {
            "paper/paper.tex": TEX.replace("line 1", "side 1").replace("line 8", "ours 8")
            + "extra\n"
        },
    )
    rep, doc = _listed(("F01", base_sha), ("F02", side), ("F03", ours))
    code, lines = run_changes(repo, rep, doc)
    assert code == 1 and any(merge[:8] in ln and "T2.3" in ln for ln in lines), lines


def test_t23_a_clean_merge_of_listed_commits_needs_no_change(repo):
    """A merge whose result takes each hunk from one parent edits nothing itself."""
    commit_files(repo, {"paper/paper.tex": TEX})
    base_sha = _git(repo, "rev-parse", "HEAD").strip()
    side, ours, merge = _merge(
        repo,
        {"paper/paper.tex": TEX.replace("line 1", "side 1")},
        {"paper/paper.tex": TEX.replace("line 8", "ours 8")},
        None,
    )
    rep, doc = _listed(("F01", base_sha), ("F02", side), ("F03", ours))
    code, lines = run_changes(repo, rep, doc)
    assert code == 0, lines
    assert not any(merge[:8] in ln for ln in lines), lines


def test_t23_a_merge_resolution_that_takes_one_side_needs_no_change(repo):
    commit_files(repo, {"paper/paper.tex": TEX})
    base_sha = _git(repo, "rev-parse", "HEAD").strip()
    side, ours, _ = _merge(
        repo,
        {"paper/paper.tex": TEX.replace("line 1", "side 1")},
        {"paper/paper.tex": TEX.replace("line 1", "ours 1")},
        {"paper/paper.tex": TEX.replace("line 1", "ours 1")},
    )
    rep, doc = _listed(("F01", base_sha), ("F02", side), ("F03", ours))
    code, lines = run_changes(repo, rep, doc)
    assert code == 0, lines


def test_t23_a_merge_resolution_outside_the_manuscript_source_needs_no_change(repo):
    commit_files(repo, {"paper/SUBMISSION.md": TEX})
    _merge(
        repo,
        {"paper/SUBMISSION.md": TEX.replace("line 1", "side 1")},
        {"paper/SUBMISSION.md": TEX.replace("line 1", "ours 1")},
        {"paper/SUBMISSION.md": TEX.replace("line 1", "resolved anew 1")},
    )
    code, lines = run_changes(repo, report(), change_doc())
    assert code == 0, lines


# ---------------------------------------------------------------- 4.1 anonymised build (T4.3, C7)

ANON_CFF = """cff-version: 1.2.0
title: "Does Multi-Agent Confidence Predict Task Difficulty, or Only React to It?"
authors:
  - family-names: "Example"
    given-names: "Ada-Lou"
    affiliation: "Fictional Institute of Testing"
    email: "ada@fictional.example"
    orcid: "https://orcid.org/0000-0002-1825-0097"
repository-code: "https://github.com/ada-handle/some-repo"
"""
CLEAN_TEXT = (
    "Anonymous authors\nPaper under double-blind review\nAbstract\nWe test a claim.\n\fReferences\n"
)


def _fake_tools(tmp_path: Path, monkeypatch, text: str, meta: str = "Title: x\nAuthor:\n") -> Path:
    """A PATH holding fake `pdftotext` and `pdfinfo` that print the given text and metadata."""
    bindir = tmp_path / "fakebin"
    bindir.mkdir(exist_ok=True)
    (tmp_path / "fake.txt").write_text(text)
    (tmp_path / "fake.meta").write_text(meta)
    for tool, src in (("pdftotext", "fake.txt"), ("pdfinfo", "fake.meta")):
        exe = bindir / tool
        exe.write_text(f"#!/bin/sh\ncat '{tmp_path / src}'\n")
        exe.chmod(0o755)
    monkeypatch.setenv("PATH", f"{bindir}{os.pathsep}/usr/bin{os.pathsep}/bin")
    return bindir


def run_anon(repo: Path, tmp_path: Path, monkeypatch, text: str, meta: str = "Author:\n"):
    (repo / PROJ / "CITATION.cff").write_text(ANON_CFF)
    pdf = tmp_path / "anon.pdf"
    pdf.write_bytes(b"%PDF-1.5 fake")
    _fake_tools(tmp_path, monkeypatch, text, meta)
    lines: list[str] = []
    code = check.main(["anon", "--root", str(repo), "--pdf", str(pdf)], out=lines.append)
    return code, lines


def test_t43_a_clean_anonymised_text_passes(repo, tmp_path, monkeypatch):
    code, lines = run_anon(repo, tmp_path, monkeypatch, CLEAN_TEXT)
    assert (code, lines) == (0, []), lines


@pytest.mark.parametrize(
    "leak",
    [
        "Ada-Lou Example",
        "Ada-\nLou\nExample",  # broken over lines by pdftotext
        "ADA-LOU EXAMPLE",
        "Example, Ada-Lou",
        "Fictional Institute of\nTesting",
        "ada@fictional.example",
        "0000-0002-1825-0097",
        "github.com/ada-handle",
        "https://github.com/ada-handle/some-repo",
        "ada-handle",
        "doi:10.5281/zenodo.19716140",
        "https://doi.org/10.5281/zenodo.24519260",
        "10.6084/m9.fig-\nshare.32086920",
    ],
)
def test_t43_a_pdf_text_naming_the_author_or_a_paper_doi_fails(repo, tmp_path, monkeypatch, leak):
    code, lines = run_anon(repo, tmp_path, monkeypatch, CLEAN_TEXT + f"Code at {leak} here\n")
    assert code == 1 and any("T4.3" in ln for ln in lines), lines


def test_t43_metadata_naming_the_author_fails(repo, tmp_path, monkeypatch):
    code, lines = run_anon(repo, tmp_path, monkeypatch, CLEAN_TEXT, "Author: Ada-Lou Example\n")
    assert code == 1 and any("metadata" in ln and "T4.3" in ln for ln in lines), lines


def test_t43_a_word_that_merely_contains_a_short_family_name_passes(repo, tmp_path, monkeypatch):
    """Only the full name is a term: the family name alone would match ordinary words."""
    code, lines = run_anon(repo, tmp_path, monkeypatch, CLEAN_TEXT + "An example, and Lou Reed.\n")
    assert (code, lines) == (0, []), lines


def _utf16_octal(s: str) -> bytes:
    """A PDF literal string body in UTF-16BE with the byte-order mark, every byte written as an
    octal escape (as hyperref writes the Info dictionary and the bookmarks)."""
    return b"".join(b"\\%03o" % b for b in b"\xfe\xff" + s.encode("utf-16-be"))


def _anon_pdf_with(tmp_path: Path, obj: bytes, flate: bool = False) -> Path:
    """A PDF whose one object is `obj` (an Info dictionary), or with flate=True a FlateDecode
    stream holding it; the faked pdftotext and pdfinfo print nothing of it."""
    import zlib

    if flate:
        body = zlib.compress(obj)
        obj = b"<< /Length %d /Filter /FlateDecode >>\nstream\n" % len(body) + body + b"\nendstream"
    pdf = tmp_path / "anon.pdf"
    pdf.write_bytes(b"%PDF-1.5\n1 0 obj\n" + obj + b"\nendobj\n%%EOF\n")
    return pdf


def run_anon_pdf(repo: Path, tmp_path: Path, monkeypatch, obj: bytes, flate: bool = False):
    (repo / PROJ / "CITATION.cff").write_text(ANON_CFF)
    pdf = _anon_pdf_with(tmp_path, obj, flate)
    _fake_tools(tmp_path, monkeypatch, CLEAN_TEXT)
    lines: list[str] = []
    code = check.main(["anon", "--root", str(repo), "--pdf", str(pdf)], out=lines.append)
    return code, lines


def _streams_fail(code: int, lines: list[str]) -> bool:
    return code == 1 and any("objects and streams" in ln and "T4.3" in ln for ln in lines)


def test_t43_stream_pass_reads_a_hex_string(repo, tmp_path, monkeypatch):
    """CONA-212: an author term written as a PDF hex string is found by the stream pass."""
    obj = b"<< /Author <" + b"Ada-Lou Example".hex().upper().encode() + b"> >>"
    code, lines = run_anon_pdf(repo, tmp_path, monkeypatch, obj)
    assert _streams_fail(code, lines), lines


def test_t43_stream_pass_reads_a_utf16_string(repo, tmp_path, monkeypatch):
    """CONA-212: an author term written as a UTF-16BE literal string (BOM FEFF) is found."""
    obj = b"<< /Author (" + _utf16_octal("Ada-Lou Example") + b") >>"
    code, lines = run_anon_pdf(repo, tmp_path, monkeypatch, obj)
    assert _streams_fail(code, lines), lines


_UTF16_NAME = "Ada-Lou Example".encode("utf-16-be")
_UTF16_AFF = _utf16_octal("Fictional Institute of Testing")


@pytest.mark.parametrize(
    "obj, flate",
    [
        # UTF-16BE inside a hex string, split by whitespace, lower case
        (b"<< /Author <feff " + _UTF16_NAME.hex(" ", 3).encode() + b"> >>", False),
        # odd digit count (the last digit takes an implied 0), closing a dictionary
        (b"<< /Title <" + b"by ada@fictional.example!".hex().encode()[:-1] + b">>>", False),
        # raw UTF-16BE bytes in a literal, with balanced unescaped parentheses
        (b"<< /Keywords (\xfe\xff\x00(" + _UTF16_NAME + b"\x00)) >>", False),
        # the name after a nested balanced pair, so the literal is read past its inner `)`
        (b"<< /Keywords (\xfe\xff\x00(\x00x\x00)\x00 " + _UTF16_NAME + b") >>", False),
        # UTF-16LE with its byte-order mark, as octal escapes
        (b"<< /Author (" + b"".join(b"\\%03o" % b for b in b"\xff\xfe" + "Ada-Lou Example".encode("utf-16-le")) + b") >>", False),
        # UTF-8 with its byte-order mark, in a hex string
        (b"<< /Author <efbbbf" + "Ada-Lou Example".encode().hex().encode() + b"> >>", False),
        # a backslash-newline continuation inside a UTF-16 literal, in a FlateDecode stream
        (b"<< /Subject (" + _UTF16_AFF[:40] + b"\\\n" + _UTF16_AFF[40:] + b") >>", True),
        # a hex string in a content stream
        (b"[<" + b"0000-0002-1825-0097".hex().encode() + b">] TJ", True),
    ],
)
def test_t43_stream_pass_reads_hex_and_utf16_variants(repo, tmp_path, monkeypatch, obj, flate):
    code, lines = run_anon_pdf(repo, tmp_path, monkeypatch, obj, flate)
    assert _streams_fail(code, lines), lines


@pytest.mark.parametrize(
    "obj, flate",
    [
        # an ASCII letter written as an octal escape
        (b"<< /Author (Ada-Lou Ex\\141mple) >>", False),
        # the space written as an octal escape, in a content stream
        (b"[(Ada-Lou\\040Example)] TJ", True),
        # a needless escape before a letter (the backslash is dropped)
        (b"<< /Subject (Fictional Institute of \\Testing) >>", False),
    ],
)
def test_t43_stream_pass_reads_escaped_plain_literals(repo, tmp_path, monkeypatch, obj, flate):
    """CONA-212 review: a plain literal (no BOM) whose term is broken by an escape is decoded."""
    code, lines = run_anon_pdf(repo, tmp_path, monkeypatch, obj, flate)
    assert _streams_fail(code, lines), lines


def test_t43_stream_pass_reads_a_non_ascii_name_in_octal_escapes(repo, tmp_path, monkeypatch):
    """CONA-212 review: a PDFDocEncoding name written as octal escapes (Jos\\351) is found."""
    cff = ANON_CFF.replace('"Ada-Lou"', '"Jos\u00e9"').replace('"Example"', '"M\u00fcller"')
    (repo / PROJ / "CITATION.cff").write_text(cff)
    pdf = _anon_pdf_with(tmp_path, b"<< /Author (Jos\\351 M\\374ller) >>")
    _fake_tools(tmp_path, monkeypatch, CLEAN_TEXT)
    lines: list[str] = []
    code = check.main(["anon", "--root", str(repo), "--pdf", str(pdf)], out=lines.append)
    assert _streams_fail(code, lines), lines


def test_t43_stream_pass_reads_each_utf16_literal_byte_once():
    """CONA-212 QG SEC-1: many unclosed UTF-16 literals do not each re-read the bytes after them,
    so a small crafted PDF cannot make the pass quadratic in time and memory."""
    data = b"%PDF-1.5\n" + b"(\xfe\xff" * 3000 + b"\n%%EOF\n"
    text, bad = check.pdf_streams_text(data)
    assert bad == []
    assert len(text) < 4 * len(data), len(text)


def test_t43_stream_pass_passes_hex_and_utf16_strings_without_a_term(repo, tmp_path, monkeypatch):
    obj = (
        b"<< /Author <"
        + b"Anonymous".hex().encode()
        + b"> /Title ("
        + _utf16_octal("Does confidence predict difficulty?")
        + b") /ID [<00ff> <ab12>] >>"
    )
    code, lines = run_anon_pdf(repo, tmp_path, monkeypatch, obj)
    assert (code, lines) == (0, []), lines


def test_t43_stream_pass_finds_nothing_in_the_committed_manuscript():
    """CONA-212 QG TEST-3: the hex, UTF-16 and escape decoders add no false positive on the
    committed TMLR manuscript (pdftotext is not needed for the stream pass)."""
    pdf = ROOT / "paper" / "peer_review" / "package" / "tmlr" / "manuscript.pdf"
    text, bad = check.pdf_streams_text(pdf.read_bytes())
    assert bad == []
    assert check.anon_violations(text, "manuscript", check.anon_terms(ROOT)) == []


def test_t43_missing_pdftotext_fails_closed_and_names_it(repo, tmp_path, monkeypatch):
    (repo / PROJ / "CITATION.cff").write_text(ANON_CFF)
    pdf = tmp_path / "anon.pdf"
    pdf.write_bytes(b"%PDF-1.5 fake")
    empty = tmp_path / "empty"
    empty.mkdir()
    monkeypatch.setenv("PATH", str(empty))
    lines: list[str] = []
    code = check.main(["anon", "--root", str(repo), "--pdf", str(pdf)], out=lines.append)
    assert code == 1 and any("pdftotext" in ln and "not found" in ln for ln in lines), lines


def test_t43_named_without_the_manuscript_pdf_fails(repo, tmp_path, monkeypatch):
    (repo / PROJ / "CITATION.cff").write_text(ANON_CFF)
    write_yaml(pr(repo) / "venues.yaml", {"chosen": {"slug": "tmlr"}})
    _fake_tools(tmp_path, monkeypatch, CLEAN_TEXT)
    code, lines = run(repo, "anon")
    assert code == 1 and any("package/tmlr/manuscript.pdf" in ln for ln in lines), lines


def test_t43_reads_the_chosen_venues_package_manuscript_by_default(repo, tmp_path, monkeypatch):
    (repo / PROJ / "CITATION.cff").write_text(ANON_CFF)
    write_yaml(pr(repo) / "venues.yaml", {"chosen": {"slug": "tmlr"}})
    pdf = pr(repo) / "package" / "tmlr" / "manuscript.pdf"
    pdf.parent.mkdir(parents=True)
    pdf.write_bytes(b"%PDF-1.5 fake")
    _fake_tools(tmp_path, monkeypatch, CLEAN_TEXT + "by Ada-Lou Example\n")
    code, lines = run(repo, "anon")
    assert code == 1 and any("manuscript.pdf" in ln and "T4.3" in ln for ln in lines), lines


def test_t43_all_skips_anon_while_no_package_manuscript_exists(repo, monkeypatch, tmp_path):
    empty = tmp_path / "empty"
    empty.mkdir()
    monkeypatch.setenv("PATH", f"{empty}{os.pathsep}/usr/bin{os.pathsep}/bin")
    _, lines = run(repo, "all")
    assert not any("T4.3" in ln or "pdftotext" in ln for ln in lines), lines


def test_t43_real_terms_come_from_citation_cff():
    """The real terms are read from CITATION.cff (no name is typed into the checker)."""
    terms = check.anon_terms(ROOT)
    cff = yaml.safe_load((ROOT / "CITATION.cff").read_text())
    a = cff["authors"][0]
    assert f"{a['given-names']} {a['family-names']}" in terms
    assert cff["repository-code"] in terms
    assert "10.5281/zenodo.19716140" in terms and "10.6084/m9.figshare.32086920" in terms


class _Lazy:
    """The build script, loaded on first use so a missing script fails its tests, not the file."""

    mod = None

    def __getattr__(self, name):
        if _Lazy.mod is None:
            _Lazy.mod = _load("scripts/paper/build_anon.py", "build_anon")
        return getattr(_Lazy.mod, name)


build_anon = _Lazy()


def test_c7_wrapper_sets_the_switch_and_the_venue_style():
    tex = build_anon.wrapper_tex("tmlr")
    assert r"\def\paperanon{}" in tex
    assert r"\usepackage{tmlr}" in tex and r"\bibliographystyle{tmlr}" not in tex
    assert r"\def\venuebst{tmlr}" in tex
    assert tex.rstrip().endswith(r"\input{paper}")


def test_c7_paper_tex_reads_the_switch_and_drops_the_author_block():
    src = (ROOT / "paper" / "paper.tex").read_text()
    assert r"\ifdefined\paperanon\anontrue\else\anonfalse\fi" in src
    # The author block is the \ifanon that opens a line and is followed by \author; other \ifanon
    # uses (\anonhash, the code-and-data paragraph) are inline and are not the author block.
    author = src[src.index("\n\\ifanon\n\\author{") + 1 :]
    anon_branch = author[: author.index(r"\else")]
    assert r"\author{" in anon_branch and "ORCID" not in anon_branch and "@" not in anon_branch
    assert r"\ifdefined\venuepreamble\venuepreamble\else" in src
    assert r"\ifdefined\venuebst\bibliographystyle{\venuebst}\else" in src


@pytest.mark.parametrize(
    "text, pages",
    [
        ("Title\nIntro\n\fMore\n\fConclusion ends\nReferences\nA. B. 2020.\n\fAppendix\n", 3),
        ("Title\n\fReferences\n", 2),
        ("Title\nSee the References below.\n\fConclusion\n\f References \n", 3),
        ("No bibliography here\n\fAt all\n", None),
    ],
)
def test_c7_references_page_is_the_page_where_the_references_begin(text, pages):
    assert build_anon.references_page(text) == pages
    assert not hasattr(_Lazy.mod, "main_body_pages")  # the CONA-200 name measured nothing


def _bbox(*pages: list[tuple[str, float]], height: float = 792.0) -> str:
    """pdftotext -bbox-layout output: one page per argument, each a list of (line text, yMin).
    Every page carries the running header and a page number, as the TMLR stylefile sets them."""
    out = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        (
            '<!DOCTYPE html PUBLIC "-//W3C//DTD XHTML 1.0 Transitional//EN" '
            '"http://www.w3.org/TR/xhtml1/DTD/xhtml1-transitional.dtd">'
        ),
        '<html xmlns="http://www.w3.org/1999/xhtml"><head><title></title></head><body><doc>',
    ]
    for n, lines in enumerate(pages, start=1):
        out.append(f'<page width="612.0" height="{height}"><flow><block>')
        for text, y in [("Under review as submission to TMLR", 40.0), *lines, (str(n), 740.0)]:
            words = "".join(
                f'<word xMin="100" yMin="{y}" xMax="140" yMax="{y + 10}">{w}</word>'
                for w in text.split()
            )
            out.append(f'<line xMin="100" yMin="{y}" xMax="500" yMax="{y + 10}">{words}</line>')
        out.append("</block></flow></page>")
    out.append("</doc></body></html>")
    return "\n".join(out)


FULL = [("Body text first line", 90.0), ("Body text last line", 690.0)]


@pytest.mark.parametrize(
    "pages, expected",
    [
        # The References open page 3 at the top of the text area: two full pages of main body.
        ((FULL, FULL, [("References", 90.0), ("A. B. 2020.", 110.0)]), (3, 0.0)),
        # They begin partway down page 3. The text area is measured on a full body page, from the
        # top of its first line (90) to the foot of its last (700), header and page number left out.
        ((FULL, FULL, [("Conclusion ends", 90.0), ("References", 390.0)]), (3, 300 / 610)),
        # Near the foot of page 2.
        ((FULL, [("Text", 90.0), ("References", 660.0)]), (2, 570 / 610)),
        # A line that only mentions the References is not the heading.
        ((FULL, [("See the References below.", 300.0)]), None),
    ],
)
def test_c7_references_position_is_the_page_and_the_fraction_of_it_above_the_heading(
    pages, expected
):
    got = build_anon.references_position(_bbox(*pages))
    if expected is None:
        assert got is None
    else:
        assert got[0] == expected[0] and got[1] == pytest.approx(expected[1], abs=0.01)


@pytest.mark.parametrize(
    "page, fraction, length, tmlr_pages",
    [
        (13, 0.0, 12.0, 12),  # References open page 13: 12 pages, within TMLR's 12
        (13, 0.4, 12.4, 13),  # they begin 40% down page 13: the main content runs onto page 13
        (13, 0.01, 12.0, 12),  # a heading a line below the top margin is not a page of text
        (1, 0.5, 0.5, 1),
        (1, 0.0, 0.0, 1),  # a page that opens with the References still counts as one page
    ],
)
def test_c7_main_body_measure_counts_only_the_part_of_the_references_page_above_them(
    page, fraction, length, tmlr_pages
):
    got = build_anon.main_body_measure(page, fraction)
    assert got["pages"] == pytest.approx(length, abs=0.01)
    assert got["tmlr_pages"] == tmlr_pages
    assert got["references_page"] == page
    assert got["within_12"] is (tmlr_pages <= 12)


def test_c7_references_position_reads_output_that_is_not_well_formed_xml():
    """pdftotext writes word text as it finds it: a control character or a bare "&" in a word
    must not lose the measure (CI run 50372393923 reported "not measured" on the real build)."""
    bbox = _bbox(FULL, [("A & B \x0b ok", 90.0), ("References", 390.0)])
    got = build_anon.references_position(bbox)
    assert got is not None and got[0] == 2 and got[1] == pytest.approx(300 / 610, abs=0.01)


@pytest.mark.parametrize(
    "pages, expected",
    [
        # T1: References open page 1; a single page's running header is still left out.
        (([("References", 90.0), ("x", 110.0)],), (1, 0.0)),
        (
            ([("Title", 90.0), ("Body", 300.0), ("References", 390.0), ("End", 690.0)],),
            (1, 300 / 610),
        ),
        # T11: the page before holds only margin lines: the frame comes from the other body pages.
        ((FULL, [], [("Text", 90.0), ("References", 390.0)]), (3, 300 / 610)),
        # C6: a short page (a float page with one caption) before the References page does not
        # set the frame; the median body page does.
        ((FULL, FULL, [("Caption", 300.0)], [("References", 390.0)]), (4, 300 / 610)),
        # The clamp: a heading above the frame's first line is the top of the page.
        ((FULL, [("References", 70.0)]), (2, 0.0)),
        # C4: a body line that is exactly "References" before the bibliography heading does not
        # end the main body; the last such heading does.
        (
            (FULL, [("References", 200.0), ("Text", 300.0)], [("x", 90.0), ("References", 390.0)]),
            (3, 300 / 610),
        ),
    ],
)
def test_c7_references_position_edge_cases(pages, expected):
    got = build_anon.references_position(_bbox(*pages))
    assert got is not None and got[0] == expected[0]
    assert got[1] == pytest.approx(expected[1], abs=0.002)


def test_c7_a_non_recurring_margin_line_is_kept_in_the_frame():
    """T12: a title in the top tenth of page 1 only is body text, not a running header; the
    frame starts at it (y=60), so the heading at 390 sits 330/640 down."""
    pages = ([("Title", 60.0), ("Body text last line", 690.0)], [("References", 390.0)])
    got = build_anon.references_position(_bbox(*pages))
    assert got == (2, pytest.approx(330 / 640, abs=0.002))


def test_c7_bbox_attributes_in_any_order_and_negative_coordinates():
    """C5: yMax may come before yMin, and a coordinate may be negative."""
    bbox = _bbox(FULL, [("Text", 90.0), ("References", 390.0)])
    swapped = re.sub(
        r'<line xMin="100" yMin="([\d.]+)" xMax="500" yMax="([\d.]+)">',
        r'<line yMax="\2" xMax="500" yMin="\1" xMin="-3.5">',
        bbox,
    )
    assert swapped != bbox
    got = build_anon.references_position(swapped)
    assert got is not None and got[0] == 2 and got[1] == pytest.approx(300 / 610, abs=0.002)


def test_c7_page_report_measured_line_and_measure():
    """T10: the measured branch of page_report."""
    line, m = build_anon.page_report("", _bbox(FULL, FULL, [("x", 90.0), ("References", 390.0)]))
    assert m["tmlr_pages"] == 3 and m["within_12"] is True
    assert "main body: 3 pages" in line and "within TMLR's 12" in line and "49%" in line
    long = [FULL] * 13 + [[("x", 90.0), ("References", 390.0)]]
    line, m = build_anon.page_report("", _bbox(*long))
    assert m["tmlr_pages"] == 14 and "over TMLR's 12" in line
    line, m = build_anon.page_report("x\n\fReferences\n", None)
    assert m is None and "not measured on the page" in line


def test_c7_end_to_end_writes_the_page_count_and_the_bbox(tmp_path, monkeypatch, capsys):
    """T10: with a stand-in pdftotext that answers -bbox-layout, the build writes the measure to
    page_count.json and keeps the bbox output; when -bbox-layout fails, neither is measured."""
    bbox = _bbox(FULL, [("x", 90.0), ("References", 390.0)])
    _stand_in_build(tmp_path, monkeypatch, "Anonymous\n\fReferences\n")
    (tmp_path / "fake.bbox").write_text(bbox)
    pt = tmp_path / "fakebin" / "pdftotext"
    pt.write_text(
        '#!/bin/sh\ncase "$*" in *-bbox-layout*) '
        f"cat '{tmp_path / 'fake.bbox'}';; *) cat '{tmp_path / 'fake.txt'}';; esac\n"
    )
    out = tmp_path / "out"
    assert build_anon.main(["--out", str(out)]) == 0, capsys.readouterr().out
    m = json.loads((out / "page_count.json").read_text())
    assert m["references_page"] == 2 and m["tmlr_pages"] == 2
    assert (out / "paper.bbox.html").read_text() == bbox
    pt.write_text(
        '#!/bin/sh\ncase "$*" in *-bbox-layout*) exit 4;; *) '
        f"cat '{tmp_path / 'fake.txt'}';; esac\n"
    )
    out2 = tmp_path / "out2"
    assert build_anon.main(["--out", str(out2)]) == 0
    assert json.loads((out2 / "page_count.json").read_text()) is None
    assert not (out2 / "paper.bbox.html").exists()
    assert "not measured on the page" in capsys.readouterr().out


def test_c7_unparseable_bbox_output_is_no_position():
    assert build_anon.references_position("References\n") is None
    assert build_anon.references_position("") is None


def test_c7_missing_tectonic_or_pdftotext_stops_and_names_each(tmp_path, monkeypatch, capsys):
    empty = tmp_path / "empty"
    empty.mkdir()
    monkeypatch.setenv("PATH", str(empty))
    code = build_anon.main(["--out", str(tmp_path / "out")])
    err = capsys.readouterr().out
    assert code == 2
    for tool in ("tectonic", "pdftotext", "pdfinfo"):
        assert tool in err
    assert not (tmp_path / "out").exists()


def test_c7_end_to_end_with_stand_in_tools(tmp_path, monkeypatch, capsys):
    """With stand-ins for tectonic and the poppler tools, the build writes build/anon/paper.pdf,
    its text, runs T4.3 on it and reports the main-body page count."""
    bindir = _fake_tools(tmp_path, monkeypatch, "Anonymous\n\fBody\n\fReferences\n")
    tec = bindir / "tectonic"
    tec.write_text(
        '#!/bin/sh\nfor a; do last="$a"; done\nprintf "%%PDF-1.5" > "${last%.tex}.pdf"\n'
    )
    tec.chmod(0o755)
    out = tmp_path / "out"
    code = build_anon.main(["--out", str(out)])
    msg = capsys.readouterr().out
    assert code == 0, msg
    assert (out / "paper.pdf").read_bytes().startswith(b"%PDF")
    assert (out / "src" / "paper_anon.tex").is_file() and (out / "src" / "tmlr.sty").is_file()
    # The stand-in pdftotext prints plain text for -bbox-layout too, so the position on the page
    # is not measured and the report says so rather than counting the References page as body.
    assert "main body: not measured on the page" in msg and "References begin on page 3" in msg
    assert "main body: 3 pages" not in msg


def test_c7_tmlr_stylefile_is_vendored_unedited():
    d = ROOT / "paper" / "styles" / "tmlr"
    src = yaml.safe_load((d / "SOURCE.yaml").read_text())
    assert src["url"].startswith("https://github.com/JmlrOrg/tmlr-style-file/")
    assert re.fullmatch(r"[0-9a-f]{40}", src["commit"])
    for name, digest in src["files"].items():
        assert hashlib.sha256((d / name).read_bytes()).hexdigest() == digest, name
    assert {"tmlr.sty", "tmlr.bst", "fancyhdr.sty"} <= set(src["files"])


# ---------------------------------------------------------------- 4.2 package (T4.1, T4.2)

STATEMENT_KEYS = (
    "data_and_code_availability",
    "prior_versions",
    "preregistration",
    "language_model_assistance",
    "competing_interests",
)
PACKAGE_FILES = (
    "manuscript.pdf",
    "cover_letter.md",
    "statements.yaml",
    "form_guide.md",
    "checklist.yaml",
)

# A paper.tex abstract with what the plain text drops or writes out (CONA-221): a citation, small
# capitals, a bare number in math, a generated number with and without `{}`, a tie, a comment.
FIXTURE_ABSTRACT_TEX = (
    "\\begin{abstract}\n"
    "\\textsc{CATTS}~\\citep{lee2026catts} gates compute on $41$ tasks; % a comment\n"
    "its $\\rho=\\resRho$ is low, and \\resTally{}.\n"
    "\\end{abstract}\n"
)
FIXTURE_GENERATED = (
    "\\newcommand{\\resRho}{0.286}\n\\newcommand{\\resTally}{four of five are supported}\n"
)
FIXTURE_ABSTRACT_TXT = (
    "CATTS gates compute on 41 tasks; its $\\rho=0.286$ is low, and four of five are supported."
)


def _chosen(repo: Path, slug: str = "tmlr", blind: str = "double") -> None:
    write_yaml(
        pr(repo) / "venues.yaml",
        {
            "shortlist": [
                {"slug": slug, "domains": ["jmlr.org", "openreview.net"], "blind": blind}
            ],
            "chosen": {"slug": slug, "approvals_row": 14, "date": "2026-12-17"},
        },
    )


def make_package(repo: Path, slug: str = "tmlr") -> Path:
    _chosen(repo, slug)
    d = pr(repo) / "package" / slug
    d.mkdir(parents=True, exist_ok=True)
    (d / "manuscript.pdf").write_bytes(b"%PDF-1.5 fake")
    (d / "cover_letter.md").write_text("Dear editors,\n")
    (d / "form_guide.md").write_text("| Field | Value |\n")
    paper = repo / PROJ / "paper"
    (paper / "paper.tex").write_text("\\documentclass{article}\n" + FIXTURE_ABSTRACT_TEX)
    (paper / "sections" / "generated_numbers.tex").write_text(FIXTURE_GENERATED)
    (d / "abstract.txt").write_text(FIXTURE_ABSTRACT_TXT + "\n")
    statements = {
        k: {"text": f"{k} text", "author_confirmation": "awaiting"} for k in STATEMENT_KEYS
    }
    statements["prior_versions"]["text"] = "Archived as 10.5281/zenodo.19716140 (concept DOI)."
    write_yaml(d / "statements.yaml", statements)
    write_yaml(
        d / "checklist.yaml",
        {
            "items": [
                {
                    "item": "PDF in the TMLR stylefile",
                    "source_url": "https://jmlr.org/tmlr/author-guide.html",
                    "met": True,
                },
                {
                    "item": "anonymised",
                    "source_url": "https://jmlr.org/tmlr/author-guide.html",
                    "met": True,
                },
            ]
        },
    )
    return d


def test_t41_a_complete_package_passes(repo):
    make_package(repo)
    code, lines = run(repo, "package")
    assert (code, lines) == (0, []), lines


@pytest.mark.parametrize("name", PACKAGE_FILES)
def test_t41_a_missing_package_file_fails(repo, name):
    d = make_package(repo)
    (d / name).unlink()
    code, lines = run(repo, "package")
    rule = "T4.2" if name == "checklist.yaml" else "T4.1"
    assert code == 1 and any(name in ln and rule in ln for ln in lines), lines


@pytest.mark.parametrize("key", STATEMENT_KEYS)
@pytest.mark.parametrize("how", ["missing", "empty"])
def test_t41_a_missing_or_empty_statement_key_fails(repo, key, how):
    d = make_package(repo)
    doc = yaml.safe_load((d / "statements.yaml").read_text())
    if how == "missing":
        del doc[key]
    else:
        doc[key] = {"text": "  ", "author_confirmation": "awaiting"}
    write_yaml(d / "statements.yaml", doc)
    code, lines = run(repo, "package")
    assert code == 1 and any(key in ln and "T4.1" in ln for ln in lines), lines


def test_t41_prior_versions_must_give_a_paper_doi(repo):
    d = make_package(repo)
    doc = yaml.safe_load((d / "statements.yaml").read_text())
    doc["prior_versions"] = {"text": "Archived on Zenodo.", "author_confirmation": "awaiting"}
    write_yaml(d / "statements.yaml", doc)
    code, lines = run(repo, "package")
    assert code == 1 and any("prior_versions" in ln and "DOI" in ln for ln in lines), lines


def test_t41_an_empty_cover_letter_fails(repo):
    d = make_package(repo)
    (d / "cover_letter.md").write_text("\n")
    code, lines = run(repo, "package")
    assert code == 1 and any("cover_letter.md" in ln for ln in lines), lines


@pytest.mark.parametrize("met", [False, None, "yes"])
def test_t42_an_item_not_met_fails(repo, met):
    d = make_package(repo)
    doc = yaml.safe_load((d / "checklist.yaml").read_text())
    if met is None:
        del doc["items"][1]["met"]
    else:
        doc["items"][1]["met"] = met
    write_yaml(d / "checklist.yaml", doc)
    code, lines = run(repo, "package")
    assert code == 1 and any("anonymised" in ln and "T4.2" in ln for ln in lines), lines


@pytest.mark.parametrize("url", [None, "http://jmlr.org/tmlr/x", "not a url"])
def test_t42_an_item_needs_an_https_source_url(repo, url):
    d = make_package(repo)
    doc = yaml.safe_load((d / "checklist.yaml").read_text())
    doc["items"][0]["source_url"] = url
    write_yaml(d / "checklist.yaml", doc)
    code, lines = run(repo, "package")
    assert code == 1 and any("source_url" in ln and "T4.2" in ln for ln in lines), lines


def test_t42_an_empty_checklist_fails(repo):
    d = make_package(repo)
    write_yaml(d / "checklist.yaml", {"items": []})
    code, lines = run(repo, "package")
    assert code == 1 and any("checklist.yaml" in ln and "T4.2" in ln for ln in lines), lines


def test_t41_the_abstract_text_is_paper_tex_as_plain_text(repo):
    """CONA-221: citations and small capitals go, bare numbers leave math, generated numbers are
    written out, formulas stay TeX (the form accepts it), white space is one space."""
    make_package(repo)
    assert check.abstract_plain_text(repo / PROJ) == FIXTURE_ABSTRACT_TXT


def test_t41_a_package_without_an_abstract_passes(repo):
    """CONA-221 (CTO decision): T4.1's required files are the four of the sealed contract;
    abstract.txt is checked only when the package has it."""
    d = make_package(repo)
    (d / "abstract.txt").unlink()
    code, lines = run(repo, "package")
    assert code == 0 and not any("abstract.txt" in ln for ln in lines), lines


def test_t41_a_package_without_an_abstract_does_not_read_paper_tex_abstract(repo):
    """With no abstract.txt, paper.tex's abstract is not checked: one it could not turn into
    plain text is not a package error."""
    d = make_package(repo)
    (d / "abstract.txt").unlink()
    (repo / PROJ / "paper" / "paper.tex").write_text("no abstract here\n")
    code, lines = run(repo, "package")
    assert code == 0 and not any("abstract" in ln for ln in lines), lines


def test_t41_an_empty_abstract_fails(repo):
    d = make_package(repo)
    (d / "abstract.txt").write_text("\n")
    code, lines = run(repo, "package")
    assert code == 1 and any("abstract.txt is empty (T4.1)" in ln for ln in lines), lines


def test_t41_an_abstract_that_differs_from_paper_tex_fails(repo):
    d = make_package(repo)
    (d / "abstract.txt").write_text(FIXTURE_ABSTRACT_TXT.replace("41", "51") + "\n")
    code, lines = run(repo, "package")
    assert code == 1 and any(
        "abstract.txt" in ln and "paper.tex" in ln and "character 24" in ln and "T4.1" in ln
        for ln in lines
    ), lines


def test_t41_an_abstract_behind_a_changed_generated_number_fails(repo):
    make_package(repo)
    gen = repo / PROJ / "paper" / "sections" / "generated_numbers.tex"
    gen.write_text(FIXTURE_GENERATED.replace("0.286", "0.301"))
    code, lines = run(repo, "package")
    assert code == 1 and any("abstract.txt" in ln and "T4.1" in ln for ln in lines), lines


def test_t41_an_abstract_over_the_forms_5000_characters_fails(repo):
    d = make_package(repo)
    long = "word " * 1001
    tex = repo / PROJ / "paper" / "paper.tex"
    tex.write_text(f"\\begin{{abstract}}\n{long}\n\\end{{abstract}}\n")
    (d / "abstract.txt").write_text(long.strip() + "\n")
    code, lines = run(repo, "package")
    assert code == 1 and any(
        "abstract.txt" in ln and "5,000" in ln and "5004" in ln for ln in lines
    ), lines


@pytest.mark.parametrize(
    "tex, says",
    [
        ("no abstract here\n", "paper/paper.tex has no abstract environment"),
        (
            "\\begin{abstract}\nA.\n\\end{abstract}\n\\begin{abstract}\nB.\n\\end{abstract}\n",
            "paper/paper.tex has 2 abstract environments, not one",
        ),
        (
            "\\begin{abstract}\nTwo \\emph{words}.\n\\end{abstract}\n",
            "paper/paper.tex's abstract keeps \\emph, {, } outside math",
        ),
        (
            "\\begin{abstract}\nA 5\\% rise.\n\\end{abstract}\n",
            "paper/paper.tex's abstract keeps \\% outside math",
        ),
        (
            "\\begin{abstract}\n$\\resMissing$ tasks.\n\\end{abstract}\n",
            "paper/paper.tex's abstract uses \\resMissing, which no generated section defines",
        ),
        (
            "\\begin{abstract}\nAs a tally, \\resMissing{}.\n\\end{abstract}\n",
            "paper/paper.tex's abstract uses \\resMissing, which no generated section defines",
        ),
    ],
)
def test_t41_an_abstract_that_cannot_be_written_as_plain_text_fails(repo, tex, says):
    """QG T1, C2, C3 (CONA-221): the reason is the one named, not a mismatch that happens to
    quote the same TeX; an undefined generated number is named as such even outside math, and a
    TeX escape or a brace outside math is not plain text."""
    make_package(repo)
    (repo / PROJ / "paper" / "paper.tex").write_text(tex)
    with pytest.raises(check.AbstractError) as exc:
        check.abstract_plain_text(repo / PROJ)
    assert str(exc.value).startswith(says), exc.value
    code, lines = run(repo, "package")
    assert code == 1 and any(
        "abstract.txt cannot be checked: " + says in ln and "T4.1" in ln for ln in lines
    ), lines
    assert not any("is not the abstract of" in ln for ln in lines), lines


def test_t41_an_abstract_with_no_paper_tex_cannot_be_checked(repo):
    make_package(repo)
    (repo / PROJ / "paper" / "paper.tex").unlink()
    code, lines = run(repo, "package")
    assert code == 1 and any(
        "abstract.txt cannot be checked: paper/paper.tex not found (T4.1)" in ln for ln in lines
    ), lines


def test_t41_a_negative_generated_number_is_written_out(repo):
    """QG C1: a negative generated number is written `\\ensuremath{-0.715}`; it is defined, and
    the plain text gives the number."""
    make_package(repo)
    (repo / PROJ / "paper" / "sections" / "generated_exploratory.tex").write_text(
        "\\newcommand{\\explNeg}{\\ensuremath{-0.715}}\n"
    )
    (repo / PROJ / "paper" / "paper.tex").write_text(
        "\\begin{abstract}\nRound 1 gives $\\rho=\\explNeg$.\n\\end{abstract}\n"
    )
    assert check.abstract_plain_text(repo / PROJ) == "Round 1 gives $\\rho=-0.715$."


def test_t41_package_without_a_chosen_venue_fails(repo):
    code, lines = run(repo, "package")
    assert code == 1 and any("chosen" in ln for ln in lines), lines


def test_t41_all_runs_package_only_once_its_directory_exists(repo):
    _chosen(repo)
    code, lines = run(repo, "all")
    assert not any("T4.1" in ln or "T4.2" in ln for ln in lines), lines
    (pr(repo) / "package" / "tmlr").mkdir(parents=True)
    code, lines = run(repo, "all")
    assert code == 1 and any("T4.1" in ln for ln in lines), lines


# ---------------------------------------------------------------- 4.3 evidence (T5.1, T5.2)


def evidence_item(repo: Path, kind: str, at: str, host: str = "jmlr.org", **over) -> dict:
    rel = f"evidence/tmlr/{kind}-{at.replace(':', '')}.html"
    f = pr(repo) / rel
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(f"<html>{kind} {at}</html>")
    item = {
        "kind": kind,
        "source_url": f"https://{host}/tmlr/{kind}.html",
        "captured_at": at,
        "file": rel,
        "sha256": hashlib.sha256(f.read_bytes()).hexdigest(),
    }
    item.update(over)
    return item


def run_evidence(repo: Path, items: list) -> tuple[int, list[str]]:
    _chosen(repo)
    write_yaml(pr(repo) / "evidence" / "tmlr" / "index.yaml", {"items": items})
    return run(repo, "evidence")


def test_t51_policy_and_board_items_pass(repo):
    items = [
        evidence_item(repo, "policy", "2026-12-17T02:13:47Z"),
        evidence_item(repo, "board", "2026-12-17T02:13:47Z"),
    ]
    code, lines = run_evidence(repo, items)
    assert (code, lines) == (0, []), lines


@pytest.mark.parametrize("missing", ["policy", "board"])
def test_t51_a_missing_policy_or_board_item_fails(repo, missing):
    kinds = [k for k in ("policy", "board") if k != missing]
    items = [evidence_item(repo, k, "2026-12-17T02:13:47Z") for k in kinds]
    code, lines = run_evidence(repo, items)
    assert code == 1 and any(missing in ln and "T5.1" in ln for ln in lines), lines


def test_t51_a_capture_whose_sha256_does_not_match_fails(repo):
    items = [
        evidence_item(repo, "policy", "2026-12-17T02:13:47Z", sha256="0" * 64),
        evidence_item(repo, "board", "2026-12-17T02:13:47Z"),
    ]
    code, lines = run_evidence(repo, items)
    assert code == 1 and any("sha256" in ln and "T5.1" in ln for ln in lines), lines


@pytest.mark.parametrize("field", ["source_url", "captured_at", "file"])
def test_t51_a_policy_item_needs_url_time_and_file(repo, field):
    p = evidence_item(repo, "policy", "2026-12-17T02:13:47Z")
    del p[field]
    items = [p, evidence_item(repo, "board", "2026-12-17T02:13:47Z")]
    code, lines = run_evidence(repo, items)
    assert code == 1 and any("T5.1" in ln for ln in lines), lines


def test_t51_a_capture_off_the_venues_domains_fails(repo):
    items = [
        evidence_item(repo, "policy", "2026-12-17T02:13:47Z", host="evil.example"),
        evidence_item(repo, "board", "2026-12-17T02:13:47Z"),
    ]
    code, lines = run_evidence(repo, items)
    assert code == 1 and any("evil.example" in ln for ln in lines), lines


def test_t52_venue_messages_in_date_order_pass(repo):
    items = [
        evidence_item(repo, "policy", "2026-12-17T02:13:47Z"),
        evidence_item(repo, "board", "2026-12-17T09:54:17Z"),
        evidence_item(
            repo, "receipt", "2027-01-05T10:00:00Z", host="openreview.net", date="2027-01-05"
        ),
        evidence_item(
            repo, "editor", "2027-01-12T10:00:00Z", host="openreview.net", date="2027-01-12"
        ),
    ]
    code, lines = run_evidence(repo, items)
    assert (code, lines) == (0, []), lines


def test_t52_items_out_of_date_order_fail(repo):
    items = [
        evidence_item(repo, "policy", "2026-12-17T02:13:47Z"),
        evidence_item(repo, "board", "2026-12-17T09:54:17Z"),
        evidence_item(
            repo, "editor", "2027-01-12T10:00:00Z", host="openreview.net", date="2027-01-12"
        ),
        evidence_item(
            repo, "receipt", "2027-01-05T10:00:00Z", host="openreview.net", date="2027-01-05"
        ),
    ]
    code, lines = run_evidence(repo, items)
    assert code == 1 and any("order" in ln and "T5.2" in ln for ln in lines), lines


def test_t52_a_venue_message_needs_its_date(repo):
    items = [
        evidence_item(repo, "policy", "2026-12-17T02:13:47Z"),
        evidence_item(repo, "board", "2026-12-17T09:54:17Z"),
        evidence_item(repo, "decision", "2027-03-01T10:00:00Z", host="openreview.net"),
    ]
    code, lines = run_evidence(repo, items)
    assert code == 1 and any("decision" in ln and "date" in ln and "T5.2" in ln for ln in lines), (
        lines
    )


def test_t52_an_unknown_kind_fails(repo):
    items = [
        evidence_item(repo, "policy", "2026-12-17T02:13:47Z"),
        evidence_item(repo, "board", "2026-12-17T09:54:17Z"),
        evidence_item(repo, "rumour", "2026-12-18T09:54:17Z"),
    ]
    code, lines = run_evidence(repo, items)
    assert code == 1 and any("rumour" in ln for ln in lines), lines


def test_t51_all_runs_evidence_once_the_index_exists(repo):
    _chosen(repo)
    code, lines = run(repo, "all")
    assert not any("T5.1" in ln for ln in lines), lines
    write_yaml(pr(repo) / "evidence" / "tmlr" / "index.yaml", {"items": []})
    code, lines = run(repo, "all")
    assert code == 1 and any("T5.1" in ln for ln in lines), lines


def test_p4_committed_tmlr_evidence_passes_its_check():
    lines: list[str] = []
    code = check.main(["evidence", "--root", str(REAL_ROOT)], out=lines.append)
    assert code == 0, lines


REAL_PACKAGE = REAL_PR / "package" / "tmlr"


def test_p4_committed_tmlr_package_fails_only_on_what_awaits_a_build_or_the_author():
    """The package is not complete, and says so: its check fails on the manuscript PDF (no TeX
    engine where it was made) and on checklist items recorded `met: false`; on nothing else. The
    competing-interests statement is the author's answer on card cf7ef6a7 (CONA-217), so an
    empty statement is no longer an expected failure."""
    lines: list[str] = []
    code = check.main(["package", "--root", str(REAL_ROOT)], out=lines.append)
    assert code == 1
    doc = yaml.safe_load((REAL_PACKAGE / "checklist.yaml").read_text())
    unmet = {it["item"] for it in doc["items"] if it["met"] is not True}
    for ln in lines:
        assert "manuscript.pdf missing" in ln or any(
            repr(item) in ln and "is not met" in ln for item in unmet
        ), ln


def test_p4_every_statement_records_the_authors_confirmation_state():
    """Every statement is in the author's name: each says whether the author has confirmed it."""
    doc = yaml.safe_load((REAL_PACKAGE / "statements.yaml").read_text())
    assert set(check.STATEMENT_KEYS) <= set(doc)
    for key, value in doc.items():
        assert value["author_confirmation"] in ("awaiting", "confirmed"), key


def test_p4_a_confirmed_statement_names_the_card_and_date_that_confirmed_it():
    """A statement marked confirmed says where the author confirmed it: a card and a date."""
    doc = yaml.safe_load((REAL_PACKAGE / "statements.yaml").read_text())
    for key, value in doc.items():
        if value["author_confirmation"] == "confirmed":
            by = value.get("confirmed_by")
            assert isinstance(by, str) and re.search(r"\bcard [0-9a-f]{8}\b", by), key
            day = re.search(r"\b\d{4}-\d{2}-\d{2}\b", by)
            assert day, key
            dt.date.fromisoformat(day.group())  # a real date, not just its shape


def test_p4_the_authors_answers_on_card_cf7ef6a7_are_recorded():
    """CONA-217: the author's answers are recorded as given; the parallel-submission statement,
    decided by the CTO on the author's delegation, still awaits the author."""
    doc = yaml.safe_load((REAL_PACKAGE / "statements.yaml").read_text())
    assert doc["competing_interests"]["text"] == "The author declares no competing interests."
    assert doc["funding"]["text"] == "This work received no external funding."
    for key in ("competing_interests", "funding", "broader_impact"):
        assert doc[key]["author_confirmation"] == "confirmed", key
        assert "cf7ef6a7" in doc[key]["confirmed_by"], key
    assert doc["language_model_assistance"]["author_confirmation"] == "confirmed"
    assert "a956ccd6" in doc["language_model_assistance"]["confirmed_by"]
    assert "no Broader Impact Statement" in doc["broader_impact"]["text"]
    parallel = doc["no_parallel_submission"]
    assert parallel["author_confirmation"] == "awaiting"
    assert "Zenodo" in parallel["text"] and "Figshare" in parallel["text"]
    assert doc["human_subjects"]["author_confirmation"] == "awaiting"


def test_p4_a_checklist_item_is_met_exactly_when_its_statements_are_confirmed():
    """The checklist and statements.yaml agree: an item backed by statements in the author's name
    is met when, and only when, every one of them is confirmed."""
    statements = yaml.safe_load((REAL_PACKAGE / "statements.yaml").read_text())
    items = yaml.safe_load((REAL_PACKAGE / "checklist.yaml").read_text())["items"]
    backed_by = {
        "Language-model use is stated": ("language_model_assistance",),
        "Funding and competing-interests information": ("funding", "competing_interests"),
        "Human-subjects reporting (IRB)": ("human_subjects",),
        "Broader Impact Statement": ("broader_impact",),
        "Original contribution, not submitted in parallel": ("no_parallel_submission",),
    }
    for prefix, keys in backed_by.items():
        (item,) = [it for it in items if it["item"].startswith(prefix)]
        confirmed = all(statements[k]["author_confirmation"] == "confirmed" for k in keys)
        assert item["met"] is confirmed, prefix


def test_p4_items_awaiting_the_author_stay_unmet():
    """Only the author's own word or account meets these items; none is met by the agent."""
    doc = yaml.safe_load((REAL_PACKAGE / "checklist.yaml").read_text())
    met = {it["item"]: it["met"] for it in doc["items"]}
    for prefix in (
        "All authors have complete and active OpenReview profiles",
        "Human-subjects reporting (IRB)",
        "Original contribution, not submitted in parallel",
        "Every author has authorship budget left",
    ):
        (name,) = [k for k in met if k.startswith(prefix)]
        assert met[name] is False, name


def test_p4_the_committed_abstract_is_the_papers_and_fits_the_form():
    """CONA-221: the abstract the author pastes is paper.tex's, with the generated numbers, and
    within the form's 5,000 characters."""
    # check.py does not require the file (CR22), so this test is what catches its deletion.
    assert (REAL_PACKAGE / "abstract.txt").is_file()
    text = (REAL_PACKAGE / "abstract.txt").read_text(encoding="utf-8")
    assert text.endswith("\n") and text.rstrip("\n") == check.abstract_plain_text(ROOT)
    assert len(text.rstrip("\n")) <= check.ABSTRACT_MAX_CHARS == 5000


def test_p4_the_form_texts_are_the_kits_and_start_with_n_a():
    """CONA-221: the two form fields the author fills are recorded as the kit gives them; both
    fields take "N/A", and both are read by the editors and authors only."""
    doc = yaml.safe_load((REAL_PACKAGE / "statements.yaml").read_text())
    assert doc["competing_interests"]["form_text"] == (
        "N/A. The author declares no competing interests."
    )
    assert doc["human_subjects"]["form_text"] == (
        "N/A. The work involves no human subjects. Its data are public Perturb-seq screens of the"
        " K562 cell line (Adamson et al. 2016; Norman et al. 2019)."
    )


def test_p4_the_form_guide_lists_every_form_field_with_its_source():
    """CONA-221: the form guide names each field of the pinned openreview-py form and its source,
    and no longer says the fields cannot be listed."""
    text = (REAL_PACKAGE / "form_guide.md").read_text()
    for field in (
        "Title",
        "Abstract",
        "Authors",
        "PDF",
        "Submission Type",
        "Supplementary Material",
        "Previous TMLR Submission URL",
        "Changes Since Last Submission",
        "Competing Interests",
        "Human Subjects Reporting",
    ):
        assert f"| {field}" in text, field
    assert re.search(r"openreview-py.*?\b[0-9a-f]{40}\b", text, re.DOTALL)
    assert "invitation.py" in text and "evidence/tmlr/" in text
    assert "no field is listed" not in text and "form field not read" not in text


@pytest.mark.parametrize("name", ["cover_letter.md", "form_guide.md", "abstract.txt"])
def test_p4_files_that_go_with_the_submission_are_anonymous(name):
    text = (REAL_PACKAGE / name).read_text()
    assert check.anon_violations(text, name, check.anon_terms(ROOT)) == []


# ---------------------------------------------------------------- quality gate (pr-prep) findings


def test_qg_s1_the_anonymised_build_withholds_every_commit_hash_macro():
    """A lock commit printed in the anonymised PDF can be searched to the named repository.

    The hash is withheld where it is printed, by a wrapper that is not a result macro: a result
    macro is defined only by the locked generator (test_fill_v060_numbers), never redefined.
    """
    gen = (ROOT / "paper" / "sections" / "generated_numbers.tex").read_text()
    commits = set(re.findall(r"\\newcommand\{\\(res\w*Commit)\}", gen))
    assert commits, "no commit macro found"
    src = (ROOT / "paper" / "paper.tex").read_text()
    assert re.search(
        r"\\newcommand\{\\anonhash\}\[1\]\{\\ifanon withheld for review\\else #1\\fi\}", src
    ), "paper.tex defines \\anonhash"
    assert not re.search(r"\\(re)?newcommand\{\\res", re.sub(r"(?<!\\)%.*", "", src))
    texts = [src] + [
        p.read_text()
        for p in (ROOT / "paper" / "sections").glob("*.tex")
        if not p.name.startswith("generated_")
    ]
    used = set()
    for text in texts:
        body = re.sub(r"(?<!\\)%.*", "", text)
        used |= set(re.findall(r"\\(res\w*Commit)\b", body))
        bare = re.findall(r"(?<!\\anonhash\{)\\(res\w*Commit)\b", body)
        assert not bare, bare
    assert used == commits, (sorted(commits - used), sorted(used - commits))


def test_qg_t4_anon_does_not_apply_to_a_single_blind_venue(repo, tmp_path, monkeypatch):
    (repo / PROJ / "CITATION.cff").write_text(ANON_CFF)
    _chosen(repo, blind="single")
    pdf = pr(repo) / "package" / "tmlr" / "manuscript.pdf"
    pdf.parent.mkdir(parents=True)
    pdf.write_bytes(b"%PDF-1.5 fake")
    _fake_tools(tmp_path, monkeypatch, CLEAN_TEXT + "by Ada-Lou Example\n")
    _, lines = run(repo, "all")
    assert not any("T4.3" in ln for ln in lines), lines
    # the same package for a double-blind venue fails T4.3 under `all`
    _chosen(repo, blind="double")
    _, lines = run(repo, "all")
    assert any("T4.3" in ln for ln in lines), lines


def test_qg_t4_anon_named_for_a_single_blind_venue_says_it_does_not_apply(
    repo, tmp_path, monkeypatch
):
    (repo / PROJ / "CITATION.cff").write_text(ANON_CFF)
    _chosen(repo, blind="single")
    _fake_tools(tmp_path, monkeypatch, CLEAN_TEXT)
    code, lines = run(repo, "anon")
    assert code == 0 and lines == [], lines


def test_qg_t1_a_clean_merge_across_a_rename_needs_no_change(repo):
    text = "".join(f"line {i}\n" for i in range(1, 30))
    commit_files(repo, {"paper/sections/a.tex": text})
    base_sha = _git(repo, "rev-parse", "HEAD").strip()
    trunk = _git(repo, "rev-parse", "--abbrev-ref", "HEAD").strip()
    _git(repo, "checkout", "-q", "-b", "side")
    _git(repo, "mv", f"{PROJ}/paper/sections/a.tex", f"{PROJ}/paper/sections/b.tex")
    side = commit_files(repo, {}, "rename")
    _git(repo, "checkout", "-q", trunk)
    ours = commit_files(repo, {"paper/sections/a.tex": text.replace("line 8", "L8")}, "edit")
    _git(repo, "merge", "-q", "--no-edit", "side")
    merge = _git(repo, "rev-parse", "HEAD").strip()
    rep = report()
    changes = []
    for i, (fid, sha, f) in enumerate(
        [
            ("F01", base_sha, "paper/sections/a.tex"),
            ("F02", side, "paper/sections/a.tex"),
            ("F03", ours, "paper/sections/a.tex"),
        ],
        start=1,
    ):
        rep["findings"][i - 1].update(status="fixed", change_ids=[f"CH{i:02d}"])
        files = [f, "paper/sections/b.tex"] if sha == side else [f]
        changes.append(change(i, fid, sha, files))
    code, lines = run_changes(repo, rep, change_doc(*changes))
    assert not any(merge[:8] in ln for ln in lines), lines
    assert code == 0, lines


def test_qg_s4_a_merge_that_reverts_the_manuscript_to_a_pre_base_parent_is_seen(repo):
    """A merge whose side parent is at or before v0.6.3 and whose result takes that parent's
    manuscript undoes in-range edits; the merge is charged with them."""
    old = _git(repo, "rev-parse", "v0.6.3").strip()
    sha = commit_files(repo, {"paper/sections/intro.tex": "edited\n"})
    # git will not merge an ancestor, so the merge commit is made by hand (commit-tree)
    (repo / PROJ / "paper/sections/intro.tex").write_text("paper/sections/intro.tex\n")
    _git(repo, "add", "-A")
    tree = _git(repo, "write-tree").strip()
    merge = _git(
        repo, "commit-tree", tree, "-p", "HEAD", "-p", old, "-m", "revert by merge"
    ).strip()
    _git(repo, "update-ref", "HEAD", merge)
    assert len(_git(repo, "rev-list", "--parents", "-n", "1", merge).split()) == 3
    rep = report()
    rep["findings"][0].update(status="fixed", change_ids=["CH01"])
    code, lines = run_changes(
        repo, rep, change_doc(change(1, "F01", sha, ["paper/sections/intro.tex"]))
    )
    assert code == 1 and any(merge[:8] in ln and "intro.tex" in ln for ln in lines), lines


@pytest.mark.parametrize("cff", ["", "cff-version: 1.2.0\nauthors: []\n"])
def test_qg_s3_anon_fails_closed_without_author_terms(repo, tmp_path, monkeypatch, cff):
    pdf = tmp_path / "anon.pdf"
    pdf.write_bytes(b"%PDF-1.5 fake")
    if cff:
        (repo / PROJ / "CITATION.cff").write_text(cff)
    _fake_tools(tmp_path, monkeypatch, CLEAN_TEXT + "by Ada-Lou Example\n")
    lines: list[str] = []
    code = check.main(["anon", "--root", str(repo), "--pdf", str(pdf)], out=lines.append)
    assert code == 1 and any("CITATION.cff" in ln and "T4.3" in ln for ln in lines), lines


def test_qg_t3_evidence_fails_when_the_chosen_venue_has_no_domains(repo):
    items = [
        evidence_item(repo, "policy", "2026-12-17T02:13:47Z", host="evil.example"),
        evidence_item(repo, "board", "2026-12-17T02:13:47Z", host="evil.example"),
    ]
    write_yaml(
        pr(repo) / "venues.yaml",
        {"shortlist": [{"slug": "other", "domains": ["x.org"]}], "chosen": {"slug": "tmlr"}},
    )
    write_yaml(pr(repo) / "evidence" / "tmlr" / "index.yaml", {"items": items})
    code, lines = run(repo, "evidence")
    assert code == 1 and any("domains" in ln and "T5.1" in ln for ln in lines), lines


@pytest.mark.parametrize("value", [["x"], 0, False, {"author_confirmation": "awaiting"}])
def test_qg_t10_a_statement_that_is_not_text_is_empty(repo, value):
    d = make_package(repo)
    doc = yaml.safe_load((d / "statements.yaml").read_text())
    doc["competing_interests"] = value
    write_yaml(d / "statements.yaml", doc)
    code, lines = run(repo, "package")
    assert code == 1 and any("competing_interests" in ln for ln in lines), lines


def test_qg_t10_statements_as_plain_strings_pass(repo):
    d = make_package(repo)
    doc = {k: f"{k} text" for k in STATEMENT_KEYS}
    doc["prior_versions"] = "Archived as 10.5281/ZENODO.19716140."
    write_yaml(d / "statements.yaml", doc)
    code, lines = run(repo, "package")
    assert (code, lines) == (0, []), lines


def test_qg_t9_prior_versions_with_only_another_works_doi_fails(repo):
    d = make_package(repo)
    doc = yaml.safe_load((d / "statements.yaml").read_text())
    doc["prior_versions"]["text"] = "Archived as 10.5281/zenodo.99999999."
    write_yaml(d / "statements.yaml", doc)
    code, lines = run(repo, "package")
    assert code == 1 and any("gives no DOI of the paper" in ln for ln in lines), lines


def _stand_in_build(tmp_path: Path, monkeypatch, text: str, tectonic_exit: int = 0):
    """build_anon against a minimal paper copy in tmp, with stand-in tectonic and poppler tools."""
    paper = tmp_path / "paper"
    shutil.copytree(ROOT / "paper" / "styles", paper / "styles")
    (paper / "paper.tex").write_text("\\documentclass{article}\n")
    assert build_anon.PAPER  # loads the module once
    monkeypatch.setattr(_Lazy.mod, "PAPER", paper)
    bindir = _fake_tools(tmp_path, monkeypatch, text)
    tec = bindir / "tectonic"
    body = (
        f"exit {tectonic_exit}"
        if tectonic_exit
        else ('for a; do last="$a"; done\nprintf "%%PDF-1.5" > "${last%.tex}.pdf"')
    )
    tec.write_text(f"#!/bin/sh\n{body}\n")
    tec.chmod(0o755)
    return paper


def test_qg_t5_a_clean_build_is_packaged(tmp_path, monkeypatch, capsys):
    paper = _stand_in_build(tmp_path, monkeypatch, "Anonymous\n\fReferences\n")
    code = build_anon.main(["--out", str(tmp_path / "out"), "--package", "tmlr"])
    msg = capsys.readouterr().out
    assert code == 0 and "T4.3: clean" in msg, msg
    assert (paper / "peer_review" / "package" / "tmlr" / "manuscript.pdf").is_file()


def test_qg_t5_a_build_that_names_the_author_is_not_packaged(tmp_path, monkeypatch, capsys):
    cff = yaml.safe_load((ROOT / "CITATION.cff").read_text())["authors"][0]
    name = f"{cff['given-names']} {cff['family-names']}"
    paper = _stand_in_build(tmp_path, monkeypatch, f"{name}\n\fReferences\n")
    code = build_anon.main(["--out", str(tmp_path / "out"), "--package", "tmlr"])
    msg = capsys.readouterr().out
    assert code == 1 and "nothing was packaged" in msg, msg
    assert not (paper / "peer_review" / "package").exists()


def test_qg_t5_a_failed_tectonic_run_or_unknown_style_stops(tmp_path, monkeypatch, capsys):
    _stand_in_build(tmp_path, monkeypatch, "x", tectonic_exit=3)
    assert build_anon.main(["--out", str(tmp_path / "out")]) == 1
    assert "tectonic failed" in capsys.readouterr().out
    assert build_anon.main(["--out", str(tmp_path / "out"), "--style", "nosuch"]) == 2
    assert "stylefile" in capsys.readouterr().out


def test_qg_t17_a_failing_pdftotext_fails_closed(repo, tmp_path, monkeypatch):
    (repo / PROJ / "CITATION.cff").write_text(ANON_CFF)
    pdf = tmp_path / "anon.pdf"
    pdf.write_bytes(b"%PDF-1.5 fake")
    bindir = _fake_tools(tmp_path, monkeypatch, CLEAN_TEXT)
    (bindir / "pdftotext").write_text("#!/bin/sh\nexit 3\n")
    lines: list[str] = []
    code = check.main(["anon", "--root", str(repo), "--pdf", str(pdf)], out=lines.append)
    assert code == 1 and any("pdftotext failed" in ln and "exit 3" in ln for ln in lines), lines


def test_qg_t8_a_listed_merge_whose_resolution_edits_an_unnamed_file_fails(repo):
    commit_files(repo, {"paper/paper.tex": TEX, "paper/sections/intro.tex": TEX})
    base_sha = _git(repo, "rev-parse", "HEAD").strip()
    side, ours, merge = _merge(
        repo,
        {"paper/paper.tex": TEX.replace("line 1", "side 1")},
        {"paper/paper.tex": TEX.replace("line 1", "ours 1")},
        {
            "paper/paper.tex": TEX.replace("line 1", "resolved anew 1"),
            "paper/sections/intro.tex": TEX + "added in the merge\n",
        },
    )
    rep, doc = _listed(("F01", base_sha), ("F02", side), ("F03", ours), ("F04", merge))
    doc["changes"][0]["files"].append("paper/sections/intro.tex")
    code, lines = run_changes(repo, rep, doc)
    assert code == 1, lines
    assert any(merge[:8] in ln and "intro.tex" in ln and "T2.3" in ln for ln in lines), lines


# ---------------------------------------------------------------- 4.x anonymised supplementary ZIP (CONA-206)


def _zip(path: Path, members: dict[str, bytes]) -> Path:
    with _zipfile.ZipFile(path, "w") as z:
        for name, data in members.items():
            z.writestr(name, data)
    return path


def run_supplement(repo: Path, zpath: Path) -> tuple[int, list[str]]:
    (repo / PROJ / "CITATION.cff").write_text(ANON_CFF)
    lines: list[str] = []
    code = check.main(["supplement", "--root", str(repo), "--zip", str(zpath)], out=lines.append)
    return code, lines


CLEAN_MEMBERS = {
    "supplementary/README.txt": b"Anonymised supplementary material.\n",
    "supplementary/src/a.py": b"print('hello')\n",
    "supplementary/paper/PREREGISTRATION.md": b"# Pre-registration\n",
}


def test_supp_a_clean_zip_passes(repo, tmp_path):
    code, lines = run_supplement(repo, _zip(tmp_path / "s.zip", CLEAN_MEMBERS))
    assert code == 0, lines


@pytest.mark.parametrize(
    "planted, label",
    [
        (b"# by Ada-Lou Example\n", "the author's name"),
        (b"contact: ada@fictional.example\n", "the e-mail"),
        (b"orcid 0000-0002-1825-0097\n", "the ORCID"),
        (b"see github.com/ada-handle for more\n", "the GitHub handle"),
        (b"url = 'https://github.com/ada-handle/some-repo'\n", "the repository URL"),
        (b"doi: 10.5281/zenodo.19716140\n", "a paper DOI"),
        (b"https://doi.org/10.6084/m9.figshare.32086920\n", "a paper DOI"),
    ],
)
def test_supp_a_planted_author_term_fails_with_its_label(repo, tmp_path, planted, label):
    members = {**CLEAN_MEMBERS, "supplementary/src/b.py": planted}
    code, lines = run_supplement(repo, _zip(tmp_path / "s.zip", members))
    assert code == 1
    assert any("src/b.py" in ln and label in ln for ln in lines), lines


def test_supp_a_git_directory_fails(repo, tmp_path):
    members = {**CLEAN_MEMBERS, "supplementary/.git/config": b"[core]\n"}
    code, lines = run_supplement(repo, _zip(tmp_path / "s.zip", members))
    assert code == 1 and any(".git" in ln for ln in lines), lines


def test_supp_a_term_in_a_member_name_fails(repo, tmp_path):
    members = {**CLEAN_MEMBERS, "supplementary/ada-handle/notes.txt": b"x\n"}
    code, lines = run_supplement(repo, _zip(tmp_path / "s.zip", members))
    assert code == 1 and any("name" in ln and "GitHub handle" in ln for ln in lines), lines


def test_supp_a_term_inside_a_gzip_member_or_a_nested_zip_fails(repo, tmp_path):
    inner = _io.BytesIO()
    with _zipfile.ZipFile(inner, "w") as z:
        z.writestr("deep.txt", "ada@fictional.example")
    members = {
        **CLEAN_MEMBERS,
        "supplementary/artifacts/log.txt.gz": _gzip.compress(b"Ada-Lou Example ran this\n"),
        "supplementary/artifacts/bundle.zip": inner.getvalue(),
    }
    code, lines = run_supplement(repo, _zip(tmp_path / "s.zip", members))
    assert code == 1
    assert any("log.txt.gz" in ln and "the author's name" in ln for ln in lines), lines
    assert any("bundle.zip" in ln and "the e-mail" in ln for ln in lines), lines


def test_supp_a_zip_over_100_mb_fails(repo, tmp_path, monkeypatch):
    monkeypatch.setattr(check, "SUPPLEMENT_MAX_BYTES", 10)
    code, lines = run_supplement(repo, _zip(tmp_path / "s.zip", CLEAN_MEMBERS))
    assert code == 1 and any("100 MB" in ln or "limit" in ln for ln in lines), lines


def test_supp_a_missing_zip_or_unreadable_zip_fails_closed(repo, tmp_path):
    code, lines = run_supplement(repo, tmp_path / "absent.zip")
    assert code == 1 and any("missing" in ln for ln in lines), lines
    bad = tmp_path / "bad.zip"
    bad.write_bytes(b"not a zip")
    code, lines = run_supplement(repo, bad)
    assert code == 1 and any("not a readable ZIP" in ln for ln in lines), lines


def test_supp_check_fails_closed_without_author_terms(repo, tmp_path):
    z = _zip(tmp_path / "s.zip", CLEAN_MEMBERS)
    (repo / PROJ / "CITATION.cff").write_text("cff-version: 1.2.0\n")
    lines: list[str] = []
    code = check.main(["supplement", "--root", str(repo), "--zip", str(z)], out=lines.append)
    assert code == 1 and any("names no author" in ln for ln in lines), lines


def _pdf(*streams: bytes, broken: bool = False) -> bytes:
    """A minimal PDF whose content streams are FlateDecode-compressed (or, with broken=True, a
    stream that claims FlateDecode and does not inflate)."""
    import zlib

    parts = [b"%PDF-1.5\n"]
    for i, data in enumerate(streams, start=1):
        body = b"not deflate data" if broken else zlib.compress(data)
        parts.append(
            b"%d 0 obj\n<< /Length %d /Filter /FlateDecode >>\nstream\n" % (i, len(body))
            + body
            + b"\nendstream\nendobj\n"
        )
    parts.append(b"%%EOF\n")
    return b"".join(parts)


def _nest(depth: int, inner_name: str, inner: bytes) -> bytes:
    """A ZIP nested `depth` deep, the innermost holding inner_name."""
    data, name = inner, inner_name
    for _ in range(depth):
        buf = _io.BytesIO()
        with _zipfile.ZipFile(buf, "w") as z:
            z.writestr(name, data)
        data, name = buf.getvalue(), "inner.zip"
    return data


def test_supp_rule_tag_is_t46(repo, tmp_path):
    members = {**CLEAN_MEMBERS, "supplementary/src/b.py": b"# Ada-Lou Example\n"}
    code, lines = run_supplement(repo, _zip(tmp_path / "s.zip", members))
    assert code == 1 and lines and all(ln.endswith("(T4.6)") for ln in lines), lines
    assert not any("T4.3" in ln for ln in lines), lines


def _short_hash(sha: str) -> str:
    """The shortest prefix of `sha` (7 characters or more) that commit_tokens counts as a hash:
    a prefix of digits only counts from 12 characters, so the fixture's random commit hash
    cannot make the short cases pass unreported."""
    n = 7
    while sha[:n].isdigit() and n < 12:
        n += 1
    return sha[:n]


def test_supp_short_hash_of_an_all_digit_prefix_is_still_found():
    """QG F1: a hash whose first 7 characters are digits is found from its first letter, or from
    12 digits; the 7-digit prefix alone is not taken for a hash."""
    for sha, short in (
        ("2018531" + "78c446eb0221b61bfd7d0fb5b1abbdf43", "201853178c"),
        ("123456789012" + "a" * 28, "123456789012"),
    ):
        assert _short_hash(sha) == short
        assert check.commit_tokens(f"amended in {sha[:7]}\n", {sha}) == []
        assert check.commit_tokens(f"amended in {short}\n", {sha}) == [short]
    assert _short_hash("623669b" + "0" * 33) == "623669b"  # a letter in the first 7: 7 characters


def test_supp_a_shallow_clone_cannot_be_checked(repo, tmp_path):
    """QG F5 (T4.6): a shallow clone hides commits, so the check fails instead of passing."""
    (repo / PROJ / "second.txt").write_text("2\n")
    _git(repo, "add", "-A")
    _git(repo, "commit", "-q", "-m", "second")
    shallow = tmp_path / "shallow"
    subprocess.run(
        ["git", "clone", "-q", "--depth", "1", f"file://{repo}", str(shallow)],
        check=True,
        capture_output=True,
    )
    assert _git(shallow, "rev-parse", "--is-shallow-repository").strip() == "true"
    code, lines = run_supplement(shallow, _zip(tmp_path / "s.zip", CLEAN_MEMBERS))
    assert code == 1 and any("shallow" in ln and "T4.6 cannot check" in ln for ln in lines), lines


def test_supp_a_root_that_is_not_a_repository_cannot_be_checked(repo, tmp_path, monkeypatch):
    """QG F5 (T4.6): when git cannot read the commits, the check fails."""
    bare = tmp_path / "notgit"
    shutil.copytree(repo, bare, ignore=shutil.ignore_patterns(".git"))
    monkeypatch.setenv("GIT_CEILING_DIRECTORIES", str(tmp_path))
    code, lines = run_supplement(bare, _zip(tmp_path / "s.zip", CLEAN_MEMBERS))
    assert code == 1 and any("could not be read" in ln for ln in lines), lines


def test_supp_a_commit_hash_of_the_repository_fails(repo, tmp_path):
    """S1: a commit hash resolves to the named repository on a public host."""
    sha = _git(repo, "rev-parse", "HEAD").strip()
    short = _short_hash(sha)
    for members in (
        {**CLEAN_MEMBERS, "supplementary/configs/run.json": f'{{"commit": "{sha}"}}'.encode()},
        {**CLEAN_MEMBERS, "supplementary/notes.md": f"amended in {short}\n".encode()},
        {**CLEAN_MEMBERS, f"supplementary/configs/runs/2026-{short}.json": b"{}"},
    ):
        code, lines = run_supplement(repo, _zip(tmp_path / "s.zip", members))
        assert code == 1 and any("a commit hash of the repository" in ln for ln in lines), lines
    # a hex string that is not one of the repository's commits is not a violation
    other = "0123456789abcdef0123456789abcdef01234567"
    assert not _git(repo, "rev-list", "--all").count(other)
    members = {**CLEAN_MEMBERS, "supplementary/x.json": f'{{"sha": "{other}"}}'.encode()}
    code, lines = run_supplement(repo, _zip(tmp_path / "s.zip", members))
    assert code == 0, lines


@pytest.mark.parametrize(
    "planted, label",
    [
        (b"see some-repo for details\n", "the repository name"),
        (b'{"probes_path": "/home/ada/projects/x/data.json"}\n', "a home-directory path"),
        (b"cd /Users/ada/work\n", "a home-directory path"),
    ],
)
def test_supp_repository_name_and_home_paths_fail(repo, tmp_path, planted, label):
    """S2: the repository's own name, and a local home-directory path."""
    members = {**CLEAN_MEMBERS, "supplementary/artifacts/r.json": planted}
    code, lines = run_supplement(repo, _zip(tmp_path / "s.zip", members))
    assert code == 1 and any(label in ln for ln in lines), lines


def _bz2(b: bytes) -> bytes:
    import bz2

    return bz2.compress(b)


def _tgz(name: str, data: bytes) -> bytes:
    import tarfile

    buf = _io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as t:
        info = tarfile.TarInfo(name)
        info.size = len(data)
        t.addfile(info, _io.BytesIO(data))
    return buf.getvalue()


NAME = b"Ada-Lou Example"


@pytest.mark.parametrize(
    "member, data, expect",
    [
        # C1/S3: content is read by what it is, not by its file name.
        ("run.npz", _nest(1, "arr.txt", NAME), "the author's name"),
        ("table.docx", _nest(1, "word/document.xml", NAME), "the author's name"),
        ("log.bz2", _bz2(NAME), "the author's name"),
        ("notes.txt", "Ada-Lou Example".encode("utf-16"), "the author's name"),
        ("fig.pdf", _pdf(b"BT (" + NAME + b") Tj ET"), "the author's name"),
        ("bundle.zip.gz", _gzip.compress(_nest(1, "a.txt", NAME)), "the author's name"),
        # Formats the check cannot read fail closed.
        ("archive.tgz", _tgz("a.txt", b"harmless"), "not read"),
        ("blob.bin", b"\x00\x01\x02\xff\xfe\x00\x9c", "not read"),
        ("fig.pdf", _pdf(b"x", broken=True), "could not be read"),
        # C2: a gzip that does not decode is a violation, not raw bytes.
        ("log.gz", _gzip.compress(NAME * 50)[:-12], "could not be read"),
        ("log2.gz", _gzip.compress(b"fine") + b"trailing garbage", "could not be read"),
    ],
)
def test_supp_content_is_read_by_kind_and_unreadable_content_fails(
    repo, tmp_path, member, data, expect
):
    members = {**CLEAN_MEMBERS, f"supplementary/artifacts/{member}": data}
    code, lines = run_supplement(repo, _zip(tmp_path / "s.zip", members))
    assert code == 1 and any(member in ln and expect in ln for ln in lines), lines


def test_supp_a_clean_pdf_member_passes(repo, tmp_path):
    members = {**CLEAN_MEMBERS, "supplementary/fig.pdf": _pdf(b"BT (Figure 1) Tj ET")}
    code, lines = run_supplement(repo, _zip(tmp_path / "s.zip", members))
    assert code == 0, lines


def test_supp_nesting_depth_and_git_inside_a_nested_zip(repo, tmp_path):
    """C3/T4/T5: a term two levels down is found; past the depth limit the member is a violation
    (not read), never passed; a .git directory inside a nested ZIP fails."""
    two = {**CLEAN_MEMBERS, "supplementary/b.zip": _nest(2, "deep.txt", b"ada@fictional.example")}
    code, lines = run_supplement(repo, _zip(tmp_path / "s.zip", two))
    assert any("b.zip!inner.zip!deep.txt" in ln and "the e-mail" in ln for ln in lines), lines
    deep = {**CLEAN_MEMBERS, "supplementary/b.zip": _nest(5, "deep.txt", b"harmless")}
    code, lines = run_supplement(repo, _zip(tmp_path / "s.zip", deep))
    assert code == 1 and any("nested deeper" in ln for ln in lines), lines
    git = {**CLEAN_MEMBERS, "supplementary/b.zip": _nest(1, ".git/config", b"[core]\n")}
    code, lines = run_supplement(repo, _zip(tmp_path / "s.zip", git))
    assert code == 1 and any(".git" in ln for ln in lines), lines


def test_supp_archive_and_member_comments_are_read(repo, tmp_path):
    z = tmp_path / "s.zip"
    with _zipfile.ZipFile(z, "w") as f:
        f.writestr("supplementary/a.txt", b"x")
        f.comment = b"built by Ada-Lou Example"
    code, lines = run_supplement(repo, z)
    assert code == 1 and any("comment" in ln and "the author's name" in ln for ln in lines)
    z2 = tmp_path / "s2.zip"
    with _zipfile.ZipFile(z2, "w") as f:
        info = _zipfile.ZipInfo("supplementary/a.txt")
        info.comment = b"ada@fictional.example"
        f.writestr(info, b"x")
    code, lines = run_supplement(repo, z2)
    assert code == 1 and any("comment" in ln and "the e-mail" in ln for ln in lines), lines


def test_supp_gzip_inflate_cap_and_member_size_cap(repo, tmp_path, monkeypatch):
    """T3/S7: a gzip member that inflates past the cap, and a member larger than the per-member
    cap, are violations; one exactly at the cap is read."""
    monkeypatch.setattr(check, "_SUPP_INFLATE_MAX", 100)
    big = {**CLEAN_MEMBERS, "supplementary/x.gz": _gzip.compress(b"a" * 1000)}
    code, lines = run_supplement(repo, _zip(tmp_path / "s.zip", big))
    assert code == 1 and any("x.gz" in ln and "inflates past" in ln for ln in lines), lines
    at = {**CLEAN_MEMBERS, "supplementary/x.gz": _gzip.compress(b"a" * 100)}
    code, lines = run_supplement(repo, _zip(tmp_path / "s.zip", at))
    assert code == 0, lines
    monkeypatch.setattr(check, "_SUPP_MEMBER_MAX", 10)
    code, lines = run_supplement(repo, _zip(tmp_path / "s.zip", CLEAN_MEMBERS))
    assert code == 1 and any("not read" in ln and "larger than" in ln for ln in lines), lines


def test_supp_all_runs_supplement_only_when_a_zip_is_named(repo, tmp_path):
    """D6/T6: `all` checks the ZIP named with --zip; a stale local build is not read."""
    (repo / PROJ / "CITATION.cff").write_text(ANON_CFF)
    bad = {**CLEAN_MEMBERS, "supplementary/b.py": b"# Ada-Lou Example\n"}
    default = repo / PROJ / "build" / "supplement" / "supplementary.zip"
    default.parent.mkdir(parents=True)
    _zip(default, bad)
    lines: list[str] = []
    assert check.main(["all", "--root", str(repo)], out=lines.append) == 0, lines
    z = _zip(tmp_path / "s.zip", bad)
    lines = []
    code = check.main(["all", "--root", str(repo), "--zip", str(z)], out=lines.append)
    assert code == 1 and any(ln.startswith("supplement:") for ln in lines), lines


def test_t43_reads_link_targets_and_compressed_streams_of_the_pdf(repo, tmp_path, monkeypatch):
    """S4: a link whose target is the repository URL renders as other text; T4.3 reads the PDF's
    inflated streams too, so it is found."""
    (repo / PROJ / "CITATION.cff").write_text(ANON_CFF)
    pdf = tmp_path / "anon.pdf"
    pdf.write_bytes(_pdf(b"<< /S /URI /URI (https://github.com/ada-handle/some-repo) >>"))
    _fake_tools(tmp_path, monkeypatch, CLEAN_TEXT)
    lines: list[str] = []
    code = check.main(["anon", "--root", str(repo), "--pdf", str(pdf)], out=lines.append)
    assert code == 1 and any("the repository URL" in ln for ln in lines), lines


def test_package_fails_when_the_manuscript_does_not_match_its_build_record(repo):
    """D5: the package manuscript is the bytes its build record names."""
    d = make_package(repo)
    good = hashlib.sha256((d / "manuscript.pdf").read_bytes()).hexdigest()
    write_yaml(d / "manuscript.provenance.yaml", {"sha256": good})
    code, lines = run(repo, "package")
    assert code == 0, lines
    write_yaml(d / "manuscript.provenance.yaml", {"sha256": "0" * 64})
    code, lines = run(repo, "package")
    assert code == 1 and any("manuscript.provenance.yaml" in ln for ln in lines), lines


@pytest.mark.parametrize(
    "body, says",
    [
        ("base: [\n", "not valid YAML"),
        ("- 1\n- 2\n", "is not a mapping"),
        ("run: x\n", "has no sha256"),
    ],
)
def test_package_fails_on_a_build_record_it_cannot_read(repo, body, says):
    """QG F4: a build record that does not load, is not a mapping or has no sha256 fails T4.1
    and says why, instead of comparing the PDF with None."""
    d = make_package(repo)
    (d / "manuscript.provenance.yaml").write_text(body)
    code, lines = run(repo, "package")
    hits = [ln for ln in lines if "manuscript.provenance.yaml" in ln]
    assert code == 1 and hits and all(ln.endswith("(T4.1)") for ln in hits), lines
    assert any(says in ln for ln in hits), lines


class _LazySupp:
    mod = None

    def __getattr__(self, name):
        if _LazySupp.mod is None:
            _LazySupp.mod = _load("scripts/paper/build_supplement.py", "build_supplement")
        return getattr(_LazySupp.mod, name)


build_supplement = _LazySupp()


def test_supp_select_keeps_code_runs_and_preregistration_and_gives_a_reason_for_each_left_out():
    paths = [
        "src/perturb_eval/a.py",
        "scripts/local/run.py",
        "configs/runs/r.json",
        "artifacts/v0.6.0/results.json",
        "tests/test_core.py",
        "pyproject.toml",
        "paper/PREREGISTRATION.md",
        "paper/paper.tex",
        "paper/peer_review/package/tmlr/manuscript.pdf",
        "CITATION.cff",
        "README.md",
        "CHANGELOG.md",
        "publish.yml",
        "publish.state.v063.json",
        "docs/DESIGN.md",
        "scripts/peer_review/check.py",
        "scripts/publish/build_deposit.py",
        "tests/test_peer_review.py",
        "tests/test_publish_deposit.py",
        "data/Adamson2016_pilot.h5ad",
    ]
    kept, left = build_supplement.select(paths)
    assert kept == [
        "src/perturb_eval/a.py",
        "scripts/local/run.py",
        "configs/runs/r.json",
        "artifacts/v0.6.0/results.json",
        "tests/test_core.py",
        "pyproject.toml",
        "paper/PREREGISTRATION.md",
    ]
    assert set(left) == set(paths) - set(kept)
    assert all(isinstance(r, str) and len(r) > 20 for r in left.values()), left


def _fake_project(tmp_path: Path) -> Path:
    root = tmp_path / "repo"
    proj = root / PROJ
    files = {
        "CITATION.cff": ANON_CFF,
        "README.md": "By Ada-Lou Example\n",
        "src/perturb_eval/a.py": "x = 1\n",
        "pyproject.toml": '[project]\nname = "x"\nlicense = { text = "Apache-2.0" }\n',
        "artifacts/v0.6.0/results.json": "{}\n",
        "paper/PREREGISTRATION.md": "# Pre-registration\n",
        "paper/paper.tex": "\\author{Ada-Lou Example}\n",
    }
    for rel, text in files.items():
        f = proj / rel
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text(text)
    _git(root, "init", "-q")
    _git(root, "add", "-A")
    return proj


def test_supp_build_writes_an_anonymous_reproducible_zip(tmp_path, capsys):
    proj = _fake_project(tmp_path)
    out = tmp_path / "out" / "s.zip"
    assert build_supplement.main(["--project", str(proj), "--out", str(out)]) == 0
    msg = capsys.readouterr().out
    with _zipfile.ZipFile(out) as z:
        names = z.namelist()
        readme = z.read("supplementary/README.txt").decode()
    # The paper says the supplement is under the Apache-2.0 licence: its README says so too.
    assert "Licence: Apache-2.0" in readme
    assert "supplementary/src/perturb_eval/a.py" in names
    assert "supplementary/paper/PREREGISTRATION.md" in names
    assert "supplementary/README.txt" in names
    assert not any("paper.tex" in n or "CITATION" in n or n.endswith("README.md") for n in names)
    assert "sha256" in msg and "left out" in msg and "CITATION.cff" in msg
    first = hashlib.sha256(out.read_bytes()).hexdigest()
    assert build_supplement.main(["--project", str(proj), "--out", str(out)]) == 0
    assert hashlib.sha256(out.read_bytes()).hexdigest() == first  # same files, same bytes


def test_supp_build_refuses_without_an_author_to_look_for(tmp_path, capsys):
    """T2: no author in CITATION.cff, no ZIP."""
    proj = _fake_project(tmp_path)
    (proj / "CITATION.cff").write_text("cff-version: 1.2.0\n")
    _git(proj.parents[1], "add", "-A")
    out = tmp_path / "out" / "s.zip"
    assert build_supplement.main(["--project", str(proj), "--out", str(out)]) == 1
    assert "names no author" in capsys.readouterr().out
    assert not out.exists()


@pytest.mark.parametrize(
    "pyproject, expected",
    [
        (None, None),
        ('[project]\nlicense = "MIT"\n', "MIT"),
        ('[project]\nlicense = { text = "Apache-2.0" }\n', "Apache-2.0"),
        ('[project]\nlicense = { file = "LICENSE" }\n', None),
        ('[project]\nlicense = ""\n', None),
    ],
)
def test_supp_licence_read_from_pyproject(tmp_path, pyproject, expected):
    """T7."""
    if pyproject is not None:
        (tmp_path / "pyproject.toml").write_text(pyproject)
    assert build_supplement.licence(tmp_path) == expected
    text = build_supplement.readme([], {}, expected)
    if expected is None:
        assert "Licence: not declared in pyproject.toml." in text and "None" not in text
    else:
        assert f"Licence: {expected} (pyproject.toml)." in text


def test_supp_build_ships_the_index_not_the_working_tree(tmp_path, capsys):
    """T8/C7: the ZIP holds the tracked files as git has them: an untracked file is not shipped,
    and an edit not added to git does not reach the ZIP (so its sha256 is the record's)."""
    proj = _fake_project(tmp_path)
    (proj / "src" / "perturb_eval" / "scratch.py").write_text("y = 2\n")  # untracked
    (proj / "src" / "perturb_eval" / "a.py").write_text("x = 'edited, not added'\n")
    out = tmp_path / "out" / "s.zip"
    assert build_supplement.main(["--project", str(proj), "--out", str(out)]) == 0
    with _zipfile.ZipFile(out) as z:
        assert "supplementary/src/perturb_eval/scratch.py" not in z.namelist()
        assert z.read("supplementary/src/perturb_eval/a.py") == b"x = 1\n"


def test_supp_build_bytes_do_not_depend_on_file_times_or_modes(tmp_path):
    """T9."""
    proj = _fake_project(tmp_path)
    out = tmp_path / "out" / "s.zip"
    assert build_supplement.main(["--project", str(proj), "--out", str(out)]) == 0
    first = hashlib.sha256(out.read_bytes()).hexdigest()
    for i, f in enumerate(sorted(proj.rglob("*"))):
        if f.is_file() and ".git" not in f.parts:
            os.utime(f, (1_700_000_000 + i * 977, 1_700_000_000 + i * 977))
    (proj / "src" / "perturb_eval" / "a.py").chmod(0o755)
    assert build_supplement.main(["--project", str(proj), "--out", str(out)]) == 0
    assert hashlib.sha256(out.read_bytes()).hexdigest() == first
    with _zipfile.ZipFile(out) as z:
        for info in z.infolist():
            assert info.date_time == (1980, 1, 1, 0, 0, 0)
            assert info.external_attr >> 16 == 0o644


def test_supp_build_replaces_the_repository_identifiers(tmp_path, capsys):
    """S1/S2: the shipped copy has the repository's commit hashes, its name and home-directory
    paths replaced, consistently in content and file names, and the check passes on it."""
    proj = _fake_project(tmp_path)
    root = proj.parents[1]
    _git(root, "-c", "user.name=t", "-c", "user.email=t@t", "commit", "-qm", "base")
    sha = _git(root, "rev-parse", "HEAD").strip()
    short = _short_hash(sha)
    files = {
        f"configs/runs/2026-{short}.json": f'{{"commit": "{sha}", "short": "{short}"}}\n',
        "artifacts/v0.6.0/paths.json": '{"p": "/home/ada/src/some-repo/projects/x/data.json"}\n',
        "src/perturb_eval/some_repo_tools.py": "import some_repo  # Some-Repo tools\n",
        "artifacts/v0.6.0/other.json": '{"sha": "0123456789abcdef0123456789abcdef01234567"}\n',
    }
    for rel, text in files.items():
        (proj / rel).parent.mkdir(parents=True, exist_ok=True)
        (proj / rel).write_text(text)
    _git(root, "add", "-A")
    out = tmp_path / "out" / "s.zip"
    code = build_supplement.main(["--project", str(proj), "--out", str(out)])
    msg = capsys.readouterr().out
    assert code == 0, msg
    with _zipfile.ZipFile(out) as z:
        names = z.namelist()
        body = {n: z.read(n).decode() for n in names}
    assert "supplementary/configs/runs/2026-anoncommit1.json" in names
    run = body["supplementary/configs/runs/2026-anoncommit1.json"]
    assert sha not in run and short not in run and run.count("anoncommit1") == 2
    paths = body["supplementary/artifacts/v0.6.0/paths.json"]
    assert "/home/ada" not in paths and "some-repo" not in paths
    assert (
        "0123456789abcdef0123456789abcdef01234567"
        in body["supplementary/artifacts/v0.6.0/other.json"]
    )  # not one of the repository's commits: left as it is
    readme = body["supplementary/README.txt"]
    assert "anoncommit" in readme and "anonrepo" in readme  # the README says what was replaced
    assert all("some-repo" not in t.lower() for t in body.values())


def test_supp_build_refuses_a_zip_that_names_the_author(tmp_path, capsys):
    proj = _fake_project(tmp_path)
    (proj / "src" / "perturb_eval" / "b.py").write_text("# Ada-Lou Example\n")
    _git(proj.parents[1], "add", "-A")
    out = tmp_path / "out" / "s.zip"
    assert build_supplement.main(["--project", str(proj), "--out", str(out)]) == 1
    msg = capsys.readouterr().out
    assert "b.py" in msg and "the author's name" in msg
    assert not out.exists()


TMLR_PKG = ROOT / "paper" / "peer_review" / "package" / "tmlr"


def test_supp_committed_manuscript_matches_its_build_record():
    """The committed manuscript.pdf is the bytes the CI run built: its sha256 and size are the
    ones manuscript.provenance.yaml records, with the run URL and the commit it built."""
    rec = yaml.safe_load((TMLR_PKG / "manuscript.provenance.yaml").read_text())
    pdf = (TMLR_PKG / "manuscript.pdf").read_bytes()
    assert pdf.startswith(b"%PDF")
    assert hashlib.sha256(pdf).hexdigest() == rec["sha256"]
    assert len(pdf) == rec["bytes"]
    assert re.fullmatch(r"https://github\.com/[^/]+/[^/]+/actions/runs/\d+", rec["run_url"])
    assert re.fullmatch(r"[0-9a-f]{40}", rec["commit"])
    assert rec["t4_3"] == "clean"
    pc = rec["main_body"]
    again = build_anon.main_body_measure(pc["references_page"], pc["fraction_of_references_page"])
    assert pc == again
    assert pc["references_page"] - 1 == math.floor(pc["pages"])


def test_supp_build_record_names_the_command_the_size_and_the_sha256():
    rec = yaml.safe_load((TMLR_PKG / "supplementary.yaml").read_text())
    assert "scripts/paper/build_supplement.py" in rec["command"]
    assert re.fullmatch(r"[0-9a-f]{64}", rec["sha256"])
    assert 0 < rec["bytes"] <= check.SUPPLEMENT_MAX_BYTES
    assert rec["check"] == "clean"
    assert re.fullmatch(r"https://github\.com/[^/]+/[^/]+/actions/runs/\d+", rec["run_url"])
    left = rec["left_out"]
    assert {e["path"] for e in left} == {p for p, _ in build_supplement.EXCLUDED}
    assert all(e["reason"] for e in left)
    assert not (TMLR_PKG / "supplementary.zip").exists()  # built, not committed


def test_supp_checklist_reports_the_main_body_as_the_build_record_does():
    doc = yaml.safe_load((TMLR_PKG / "checklist.yaml").read_text())
    rec = yaml.safe_load((TMLR_PKG / "manuscript.provenance.yaml").read_text())
    assert doc["main_body"]["tmlr_pages"] == rec["main_body"]["tmlr_pages"]
    assert doc["main_body"]["pages"] == rec["main_body"]["pages"]
