"""Own unit tests for ``chipsim.paper`` (the implementer's, not the sealed suite).

Every forbidden identifier below is BUILT, never written out, so this file is not itself a carrier
of the shapes the content check refuses.
"""

from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path

import pytest

from chipsim.paper import checks
from chipsim.paper.bundle import read_metadata
from chipsim.paper.claims import (
    CLAIM_KEYS,
    SINGULAR_SUBJECTS,
    SUBJECTS,
    Claim,
    ClaimsManifest,
    build_manifest,
    source_class,
)
from chipsim.paper.generate import breakable_tt, evidence_bar_table, render_all
from chipsim.paper.ledgers import (
    BAR_MEASURED,
    BAR_WRONG_SOURCE,
    LEDGER_DIR,
    REAUDIT_LEDGER,
    EvidenceBarRow,
    classify_status,
    evidence_bar_rows,
    load_ledger,
    load_ledgers,
)
from chipsim.paper.render import format_count, macro_name, render_macros

PROJECT_ROOT = Path(__file__).resolve().parents[2]
REPO_ROOT = PROJECT_ROOT.parents[1]
PAPER = PROJECT_ROOT / "paper"


def _manifest(**values: int) -> ClaimsManifest:
    return ClaimsManifest(
        tuple(Claim(k, values.get(k, 0), f"{k} things", "test", True) for k in CLAIM_KEYS)
    )


def _write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


# ------------------------------------------------------------------ manifest


def test_manifest_round_trips_and_refuses_unknown_key() -> None:
    m = _manifest(pgp_yes=4)
    assert ClaimsManifest.from_json(m.to_json()) == m
    doc = json.loads(m.to_json())
    doc["claims"][0]["key"] = "invented"
    with pytest.raises(ValueError, match="unknown key"):
        ClaimsManifest.from_json(json.dumps(doc))
    doc = json.loads(m.to_json())
    del doc["claims"][0]["subject"]
    with pytest.raises(ValueError, match="missing"):
        ClaimsManifest.from_json(json.dumps(doc))
    with pytest.raises(KeyError, match="nope"):
        m.get("nope")


def test_built_manifest_matches_its_own_inputs() -> None:
    m = build_manifest(PROJECT_ROOT)
    v = {c.key: c.value for c in m.claims}
    assert tuple(v) == CLAIM_KEYS
    assert v["pgp_yes"] + v["pgp_no"] + v["pgp_unknown"] == v["roster_searched"]
    lit = v["pgp_yes_literature"] + v["pgp_no_literature"] + v["pgp_unknown_literature"]
    assert lit == v["roster_searched"]
    assert v["pgp_yes"] - v["pgp_yes_regulatory"] == v["pgp_yes_literature"]
    assert v["pgp_no"] - v["pgp_no_regulatory"] == v["pgp_no_literature"]


def test_literature_only_counts_equal_the_pre_revision_adjudication() -> None:
    """The literature-only split reproduces the tracked file as it stood before row 6."""
    old = subprocess.run(
        [
            "git",
            "-C",
            str(REPO_ROOT),
            "show",
            "675e70f^:projects/lung-on-chipsim/configs/pgp_adjudication.csv",
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    if old.returncode != 0:
        pytest.skip("history before 675e70f is not available in this checkout")
    labels = [line.split(",")[1] for line in old.stdout.splitlines()[1:] if line]
    v = {c.key: c.value for c in build_manifest(PROJECT_ROOT).claims}
    assert labels.count("yes") == v["pgp_yes_literature"]
    assert labels.count("no") == v["pgp_no_literature"]
    assert labels.count("unknown") == v["pgp_unknown_literature"]


def test_source_class() -> None:
    assert source_class("FDA NDA000000") == "regulatory"
    assert source_class("10.1000/xyz") == "literature"
    assert source_class("  ") == "none"


# ------------------------------------------------------------------ render


def test_macro_carries_subject() -> None:
    assert macro_name("pgp_yes") == "\\claimPgpYes"
    with pytest.raises(ValueError):
        macro_name("bad1_key")
    claim = Claim("snapshot_rows", 12345, "rows", "s", True)
    assert format_count(claim) == "12,345 rows"
    tex = render_macros(_manifest())
    assert "\\newcommand{\\claimSnapshotRows}{0 snapshot_rows things}" not in tex  # escaped _
    assert "\\newcommand{\\claimSnapshotRowsValue}{0}" in tex


def test_count_of_one_takes_the_singular_subject() -> None:
    """HACA-524 defect 4: a count of one reads in the singular; any other count, zero included,
    in the plural. The numeral is the claim's value, never typed."""
    plural = SUBJECTS["pgp_yes_regulatory"]
    one = Claim("pgp_yes_regulatory", 1, plural, "s", True)
    assert format_count(one) == f"1 {SINGULAR_SUBJECTS[plural]}"
    assert format_count(one) == "1 compound adjudicated P-gp substrate on an FDA review document"
    for value in (0, 2, 1001):
        assert format_count(Claim("pgp_yes_regulatory", value, plural, "s", True)) == (
            f"{value:,} {plural}"
        )
    tex = render_macros(ClaimsManifest((one,)))
    assert (
        "\\newcommand{\\claimPgpYesRegulatory}"
        "{1 compound adjudicated P-gp substrate on an FDA review document}" in tex
    )
    assert "\\newcommand{\\claimPgpYesRegulatoryValue}{1}" in tex


def test_every_subject_has_a_singular_and_an_unregistered_one_is_refused() -> None:
    assert set(SUBJECTS.values()) <= set(SINGULAR_SUBJECTS)
    assert all(s and s != p for p, s in SINGULAR_SUBJECTS.items())
    with pytest.raises(ValueError, match="singular"):
        format_count(Claim("snapshot_rows", 1, "widgets", "s", True))


def test_real_macros_never_pair_one_with_a_plural_subject() -> None:
    manifest = build_manifest(PROJECT_ROOT)
    tex = (PAPER / "sections/generated_claims.tex").read_text(encoding="utf-8")
    for claim in manifest.claims:
        if claim.value == 1:
            assert f"{{1 {SINGULAR_SUBJECTS[claim.subject]}}}" in tex
            assert f"{{1 {claim.subject}}}" not in tex


# ------------------------------------------------------------------ numbers (R1)


def _results(tmp_path: Path, results: str, audit: str = "\\section{Audit}\n") -> Path:
    _write(tmp_path / "sections/results.tex", results)
    _write(tmp_path / "sections/audit.tex", audit)
    return tmp_path


def test_numbers_accepts_macros_and_names(tmp_path: Path) -> None:
    paper = _results(
        tmp_path,
        "\\section{Results}\nWe found \\claimPgpYes{} in Caco-2 cells (Table~\\ref{t:1}, "
        "Section 3) \\citep{a2001}.\\\\[2pt]\n",
    )
    assert checks.check_numbers(paper, _manifest()) == []


def test_numbers_refuses_bare_and_mismatched_numerals(tmp_path: Path) -> None:
    paper = _results(
        tmp_path, "x\nWe found 7 compounds.\nIt was 5 % claim: pgp_yes\nok 4 % claim: pgp_yes\n"
    )
    found = checks.check_numbers(paper, _manifest(pgp_yes=4))
    assert [(f.line, "pgp_yes" in f.message) for f in found] == [(2, False), (3, True)]


def test_numbers_refuses_value_macro_in_prose_but_not_in_table(tmp_path: Path) -> None:
    paper = _results(
        tmp_path,
        "\\claimPgpYesValue{} prose\n\\begin{tabular}{l}\n\\claimPgpYesValue \\\\\n\\end{tabular}\n",
    )
    found = checks.check_numbers(paper, _manifest())
    assert [f.line for f in found] == [1]


def test_numbers_missing_section_is_a_finding(tmp_path: Path) -> None:
    assert len(checks.check_numbers(tmp_path, _manifest())) == len(checks.RESULTS_SECTIONS)


# ------------------------------------------------------------------ references (R2)


def test_references(tmp_path: Path) -> None:
    repo = tmp_path / "repo"
    for rel in checks.EVIDENCE_FILES:
        _write(repo / rel, "evidence 10.1000/Known.1\n")
    paper = tmp_path / "paper"
    _write(
        paper / "references.bib",
        "@article{ok, doi = {https://doi.org/10.1000/known.1}}\n"
        "@article{nodoi, title = {x}}\n"
        "@article{stranger, doi = {10.9999/unknown}}\n",
    )
    _write(paper / "s.tex", "\\citep[p.~1]{ok,missing}\n% \\cite{commented}\n")
    messages = sorted(f.message for f in checks.check_references(paper, repo))
    assert len(messages) == 3
    assert any("'nodoi' has no doi" in m for m in messages)
    assert any("'stranger'" in m for m in messages)
    assert any("'missing' has no entry" in m for m in messages)


# ------------------------------------------------------------------ content (R3)


def test_content_names_file_and_line(tmp_path: Path) -> None:
    key = "A" * 14 + "-" + "B" * 10 + "-N"
    accession = "DB" + "0" * 5
    _write(tmp_path / "a.tex", f"fine\n{key}\n")
    _write(tmp_path / "sub/b.bib", f"{accession}\n")
    _write(tmp_path / "c.md", "see https://claude.ai/" + "artifact/x\n")
    (tmp_path / "d.pdf").write_bytes(b"%PDF\x00\xff")
    found = {(f.path, f.line) for f in checks.check_content(tmp_path)}
    assert found == {("a.tex", 2), ("sub/b.bib", 1), ("c.md", 1), ("d.pdf", None)}


def test_real_paper_tree_is_clean() -> None:
    assert checks.check_content(PAPER) == []


# ------------------------------------------------------------------ ledgers and labels (R4)


def test_classify_status() -> None:
    assert classify_status("DRAFTED — UNRATIFIED.") == "unratified"
    assert classify_status("UNRATIFIED, EXCEPT one row, which is RULED") == "partly_ratified"
    assert classify_status("RATIFIED at row 9") == "ratified"
    assert classify_status("DRAFTED") == "unratified"


def test_ledger_without_status_is_refused(tmp_path: Path) -> None:
    path = _write(tmp_path / "x.md", "---\ntype: findings-staging\n---\nbody\n")
    with pytest.raises(ValueError, match="status"):
        load_ledger(path)


def test_carried_ledgers_read_their_own_status() -> None:
    ledgers = {lg.slug: lg for lg in load_ledgers(REPO_ROOT / LEDGER_DIR)}
    assert len(ledgers) == 7
    assert all(lg.ratification != "ratified" for lg in ledgers.values())
    assert {s for s, lg in ledgers.items() if lg.exploratory} == {
        "2026-11-01-oct1-exploratory-pass1",
        "2026-11-02-oct1-exploratory-pass2",
    }


def test_labels(tmp_path: Path) -> None:
    led = tmp_path / "led"
    _write(led / "u.md", "---\nstatus: UNRATIFIED\n---\n")
    _write(led / "e.md", "---\nstatus: EXPLORATORY — UNRATIFIED\nexploratory: true\n---\n")
    _write(led / "r.md", "---\nstatus: RATIFIED\n---\n")
    ledgers = load_ledgers(led)
    paper = tmp_path / "paper"
    _write(paper / "good.tex", "\\section{A}\n\\unratified{x} Draws on \\ledger{u}. More.\n")
    _write(paper / "ratified.tex", "\\section{B}\nDraws on r.md.\n")
    _write(paper / "bad.tex", "\\section{C}\nFirst. Then \\ledger{u}.\n")
    _write(paper / "expl.tex", "\\section{Exploratory}\n\\unratified{y} See \\ledger{e}.\n")
    _write(paper / "expl_bad.tex", "\\section{D}\n\\unratified{y} See \\ledger{e}.\n")
    found = sorted(
        (f.path, "exploratory" in f.message) for f in checks.check_labels(paper, ledgers)
    )
    assert found == [("bad.tex", False), ("expl_bad.tex", True)]


def test_breakable_tt_keeps_every_character_and_breaks_after_separators() -> None:
    doi = "10.1002/(sici)1099-081x(199712)18:9<769::aid-bdd60>3.0.co;2-k"
    tex = breakable_tt(doi)
    assert tex.startswith("\\texttt{") and tex.endswith("}")
    pieces = re.findall(r"\\detokenize\{([^{}]*)\}", tex)
    assert "".join(pieces) == doi  # nothing dropped, nothing added
    assert len(pieces) > 1 and all(len(p) <= 12 for p in pieces)
    assert tex.count("\\allowbreak") == len(pieces) - 1
    assert breakable_tt("plain") == "\\texttt{\\detokenize{plain}}"


def test_evidence_bar_table_wraps_inside_the_text_block() -> None:
    """HACA-524 defect 1: every column is a fixed-width paragraph column summing to under the
    line width, the DOI may break, and each bar's full text and defect mark survive."""
    rows = (
        EvidenceBarRow("Alpha", "10.1000/a.b-c", BAR_MEASURED, False),
        EvidenceBarRow("Beta", "10.1000/x", BAR_WRONG_SOURCE, True),
    )
    tex = evidence_bar_table(rows)
    spec = re.search(r"\\begin\{tabular\}\{(.*)\}\n", tex).group(1)
    widths = [float(w) for w in re.findall(r"p\{([0-9.]+)\\linewidth\}", spec)]
    assert len(widths) == 3 and "l" not in spec.replace("linewidth", "")
    assert sum(widths) <= 0.93  # four inter-column gaps of 6pt fit in the rest
    assert spec.startswith("@{}") and spec.endswith("@{}")
    body = tex.split("\\midrule\n", 1)[1]
    assert "\\\\" not in body  # rows end in \tabularnewline, safe under \raggedright
    assert BAR_MEASURED in tex
    assert f"{BAR_WRONG_SOURCE}; wrong-source defect, retained by ruling, not by evidence" in tex
    assert "Beta$^\\dagger$" in tex and "Alpha$^\\dagger$" not in tex
    assert breakable_tt("10.1000/a.b-c") in tex


def test_evidence_bar_rows_match_the_roster_and_the_ruling() -> None:
    rows = evidence_bar_rows(REPO_ROOT / REAUDIT_LEDGER)
    v = {c.key: c.value for c in build_manifest(PROJECT_ROOT).claims}
    assert len(rows) == v["roster_compounds"]
    assert sum(r.bar == BAR_MEASURED for r in rows) == v["roster_measured_target_site"]
    assert sum(r.defect for r in rows) == v["roster_wrong_source_defects"]
    with pytest.raises(ValueError, match="roster"):
        evidence_bar_rows(REPO_ROOT / REAUDIT_LEDGER, roster=["Nothing"])


# ------------------------------------------------------------------ structure (R7)


def _structure_paper(tmp_path: Path, runs: int = 0, limitations: str | None = None) -> Path:
    _write(
        tmp_path / "data/claims.json",
        _manifest(simulation_runs=runs).to_json(),
    )
    _write(
        tmp_path / "sections/intro.tex",
        "\\section{Intro}\nThe claim concerns the literature, the FDA review documents and the "
        "method; it is not a claim about lung P-gp biology.\n",
    )
    _write(
        tmp_path / "sections/limitations.tex",
        limitations
        or "\\section{Limitations}\n\\paragraph{Runs.} \\claimSimulationRuns, \\claimFitRuns{} and "
        "\\claimEvaluationRuns.\n\\paragraph{Tissue.} Every regulatory determination is Caco-2 or "
        "transfected-cell: intestinal, off-tissue.\n",
    )
    return tmp_path


def test_structure_passes(tmp_path: Path) -> None:
    assert checks.check_structure(_structure_paper(tmp_path)) == []


def test_structure_refuses_nonzero_runs_and_missing_statements(tmp_path: Path) -> None:
    found = checks.check_structure(_structure_paper(tmp_path, runs=1))
    assert [f.message for f in found] == [
        "simulation_runs is 1, not zero: the limitations no longer hold"
    ]
    bare = _structure_paper(tmp_path / "b", limitations="\\section{Limitations}\nNone.\n")
    assert len(checks.check_structure(bare)) == len(checks.RUN_KEYS) + 3
    (tmp_path / "b/sections/intro.tex").write_text("\\section{Intro}\nNo scope.\n")
    assert any("scope" in f.message for f in checks.check_structure(tmp_path / "b"))


# ------------------------------------------------------------------ protected (R9)


def _git(repo: Path, *args: str) -> str:
    return subprocess.run(
        ["git", "-C", str(repo), *args], capture_output=True, text=True, check=True
    ).stdout.strip()


def _repo(tmp_path: Path) -> Path:
    repo = tmp_path / "r"
    repo.mkdir()
    _git(repo, "init", "-q", "-b", "main")
    _git(repo, "config", "user.email", "t@example.invalid")
    _git(repo, "config", "user.name", "t")
    _git(repo, "config", "commit.gpgsign", "false")
    _write(repo / "airdlc/context/lung-on-chipsim/qgr/r.md", "receipt\n")
    _write(repo / "projects/lung-on-chipsim/configs/poc_compounds.yaml", "a\n")
    _write(repo / "other.txt", "x\n")
    _git(repo, "add", "-A")
    _git(repo, "commit", "-q", "-m", "base")
    _git(repo, "branch", "base")
    return repo


def test_protected_unchanged_passes_and_other_changes_do_not_matter(tmp_path: Path) -> None:
    repo = _repo(tmp_path)
    _write(repo / "other.txt", "y\n")
    _git(repo, "commit", "-qam", "unrelated")
    assert checks.check_protected(repo, "base") == []


def test_protected_change_committed_or_not_is_a_finding(tmp_path: Path) -> None:
    repo = _repo(tmp_path)
    _write(repo / "airdlc/context/lung-on-chipsim/qgr/r.md", "edited\n")
    _git(repo, "commit", "-qam", "edit")
    _write(repo / "projects/lung-on-chipsim/configs/poc_compounds.yaml", "b\n")
    _write(repo / "airdlc/context/lung-on-chipsim/paper/new.md", "new\n")
    paths = {f.path for f in checks.check_protected(repo, "base")}
    assert paths == {
        "airdlc/context/lung-on-chipsim/qgr/r.md",
        "projects/lung-on-chipsim/configs/poc_compounds.yaml",
        "airdlc/context/lung-on-chipsim/paper/new.md",
    }


def test_unresolvable_base_is_a_finding(tmp_path: Path) -> None:
    found = checks.check_protected(_repo(tmp_path), "no-such-ref")
    assert len(found) == 1 and "does not resolve" in found[0].message


def test_ruled_transition_is_exact(tmp_path: Path) -> None:
    repo = _repo(tmp_path)
    _write(repo / "projects/lung-on-chipsim/configs/pgp_adjudication.csv", "any\n")
    _git(repo, "add", "-A")
    _git(repo, "commit", "-qm", "csv")
    found = checks.check_protected(repo, "base")
    assert [f.path for f in found] == ["projects/lung-on-chipsim/configs/pgp_adjudication.csv"]


OLD_QGR = "workstreams/lung-on-chipsim/qgr/"
NEW_QGR = "airdlc/context/lung-on-chipsim/qgr/"


def _relocation_repo(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """A repository whose base holds a two-file folder at the old path, pinned by its tree."""
    repo = tmp_path / "m"
    repo.mkdir()
    _git(repo, "init", "-q", "-b", "main")
    for key, value in (("user.email", "t@example.invalid"), ("user.name", "t")):
        _git(repo, "config", key, value)
    _git(repo, "config", "commit.gpgsign", "false")
    _write(repo / OLD_QGR / "r.md", "receipt\n")
    _write(repo / OLD_QGR / "evidence/e.txt", "evidence\n")
    _git(repo, "add", "-A")
    _git(repo, "commit", "-q", "-m", "base")
    _git(repo, "branch", "base")
    tree = _git(repo, "rev-parse", f"HEAD:{OLD_QGR.rstrip('/')}")
    monkeypatch.setattr(checks, "RULED_RELOCATIONS", {NEW_QGR: (OLD_QGR, tree, "test")})
    return repo


def _move(repo: Path) -> None:
    (repo / NEW_QGR).parent.mkdir(parents=True, exist_ok=True)
    _git(repo, "mv", OLD_QGR.rstrip("/"), NEW_QGR.rstrip("/"))


def test_ruled_relocation_of_the_identical_folder_passes(tmp_path, monkeypatch) -> None:
    repo = _relocation_repo(tmp_path, monkeypatch)
    _move(repo)
    _git(repo, "commit", "-qm", "move")
    assert checks.check_protected(repo, "base") == []
    monkeypatch.setattr(checks, "RULED_RELOCATIONS", {})
    assert len(checks.check_protected(repo, "base")) == 4


@pytest.mark.parametrize(
    "change", ["edit", "add", "drop", "copy", "uncommitted", "untracked", "untracked-old"]
)
def test_ruled_relocation_with_any_other_change_is_a_finding(tmp_path, monkeypatch, change) -> None:
    repo = _relocation_repo(tmp_path, monkeypatch)
    _move(repo)
    if change == "edit":
        _write(repo / NEW_QGR / "r.md", "edited\n")
    elif change == "add":
        _write(repo / NEW_QGR / "new.md", "new\n")
    elif change == "drop":
        (repo / NEW_QGR / "evidence/e.txt").unlink()
    elif change == "copy":
        _write(repo / OLD_QGR / "r.md", "receipt\n")
    _git(repo, "add", "-A")
    _git(repo, "commit", "-qm", "move and more")
    if change == "uncommitted":
        _write(repo / NEW_QGR / "r.md", "edited\n")
    elif change == "untracked":
        _write(repo / NEW_QGR / "new.md", "new\n")
    elif change == "untracked-old":
        _write(repo / OLD_QGR / "r.md", "receipt\n")
    # No part of the move is exempt: both folders are reported, not only the changed file.
    paths = {f.path for f in checks.check_protected(repo, "base")}
    assert {OLD_QGR + "evidence/e.txt", NEW_QGR + "r.md"} <= paths


def test_ruled_relocation_needs_the_pinned_folder_on_the_base(tmp_path, monkeypatch) -> None:
    """The base moved on from the pin, so arriving at the pinned tree would undo its change."""
    repo = _relocation_repo(tmp_path, monkeypatch)
    _write(repo / OLD_QGR / "r.md", "newer\n")
    _git(repo, "commit", "-qam", "newer receipt")
    _git(repo, "branch", "-f", "base")
    _write(repo / OLD_QGR / "r.md", "receipt\n")
    _git(repo, "commit", "-qam", "back to the pin")
    _move(repo)
    _git(repo, "commit", "-qm", "move")
    assert len(checks.check_protected(repo, "base")) == 4


@pytest.mark.parametrize("old_on_base", [True, False])
def test_ruled_relocation_needs_no_new_folder_on_the_base(
    tmp_path, monkeypatch, old_on_base
) -> None:
    """A base that already holds the new folder is past the move, whatever it still has at the old."""
    repo = _relocation_repo(tmp_path, monkeypatch)
    _move(repo)
    _write(repo / NEW_QGR / "r.md", "newer\n")
    if old_on_base:
        _write(repo / OLD_QGR / "r.md", "receipt\n")
        _write(repo / OLD_QGR / "evidence/e.txt", "evidence\n")
    _git(repo, "add", "-A")
    _git(repo, "commit", "-qm", "new folder on the base")
    _git(repo, "branch", "-f", "base")
    if old_on_base:
        _git(repo, "rm", "-rq", OLD_QGR.rstrip("/"))
    _write(repo / NEW_QGR / "r.md", "receipt\n")
    _git(repo, "add", "-A")
    _git(repo, "commit", "-qm", "back to the pin")
    paths = {f.path for f in checks.check_protected(repo, "base")}
    assert NEW_QGR + "r.md" in paths


def test_ruled_relocation_works_once(tmp_path, monkeypatch) -> None:
    """Once the base holds the new folder, an edit there and a move back are findings."""
    repo = _relocation_repo(tmp_path, monkeypatch)
    _move(repo)
    _git(repo, "commit", "-qm", "move")
    _git(repo, "branch", "-f", "base")
    assert checks.check_protected(repo, "base") == []
    _write(repo / NEW_QGR / "r.md", "edited\n")
    _git(repo, "commit", "-qam", "edit")
    assert [f.path for f in checks.check_protected(repo, "base")] == [NEW_QGR + "r.md"]
    _git(repo, "reset", "-q", "--hard", "base")
    (repo / OLD_QGR).parent.mkdir(parents=True, exist_ok=True)
    _git(repo, "mv", NEW_QGR.rstrip("/"), OLD_QGR.rstrip("/"))
    _git(repo, "commit", "-qm", "move back")
    assert len(checks.check_protected(repo, "base")) == 4


def test_ruled_relocations_pin_protected_folders() -> None:
    for new, (old, tree, ruling) in checks.RULED_RELOCATIONS.items():
        assert {old, new} <= set(checks.PROTECTED_PATHS)
        assert re.fullmatch(r"[0-9a-f]{40}", tree) and ruling


# ------------------------------------------------------------------ generate (R6) and bundle (R8)


def test_generate_is_deterministic_and_committed() -> None:
    first, second = render_all(PROJECT_ROOT), render_all(PROJECT_ROOT)
    assert first == second
    for rel, content in first.items():
        assert (PAPER / rel).read_text(encoding="utf-8") == content, rel


def test_bundle_metadata_resolves() -> None:
    meta = read_metadata(PAPER)
    assert meta.title and meta.abstract and meta.authors
    assert meta.categories[0] == "q-bio.QM"
    assert len(meta.abstract) <= 1920 and meta.abstract.isascii()


def test_bundle_names_every_missing_field(tmp_path: Path) -> None:
    _write(tmp_path / "arxiv.toml", 'root_tex = "p.tex"\n')
    _write(tmp_path / "p.tex", "x")
    with pytest.raises(ValueError) as exc:
        read_metadata(tmp_path)
    for field in ("title", "abstract", "authors", "categories.primary"):
        assert field in str(exc.value)


def test_the_paper_passes_its_own_check() -> None:
    findings = checks.run_all(PAPER, REPO_ROOT, "HEAD")
    assert findings == [], "\n".join(map(str, findings))


# ------------------------------------------------------------------ QG findings (HACA-414 pr-prep)


def test_references_match_whole_dois_not_prefixes(tmp_path: Path) -> None:
    """CODE-4: a truncated bibliography DOI must not pass because it prefixes a real one."""
    repo = tmp_path / "repo"
    for rel in checks.EVIDENCE_FILES:
        _write(repo / rel, "see https://doi.org/10.1000/Known.12345).\n")
    paper = tmp_path / "paper"
    _write(
        paper / "references.bib",
        "@article{whole, doi = {10.1000/KNOWN.12345}}\n@article{prefix, doi = {10.1000/known.1}}\n",
    )
    messages = [f.message for f in checks.check_references(paper, repo)]
    assert len(messages) == 1 and "'prefix'" in messages[0]


def test_numbers_checks_printed_arguments_of_exempt_commands(tmp_path: Path) -> None:
    """CODE-2: only an exempt command's own reference arguments are skipped, not printed text
    or a brace group that merely follows it."""
    paper = _results(
        tmp_path,
        "\\href{https://x.org/2}{26 compounds}\n"
        "\\scalebox{1}{99 rows}\n"
        "\\cite{k} {42 rows}\n"
        "\\href{https://x.org/v2}{the link} \\resizebox{0.5\\textwidth}{!}{x}\n"
        "\\setlength{\\tabcolsep}{4pt} \\cite[p.~3]{k2} \\newcommand{\\x}[1]{#1}\n",
    )
    assert [f.line for f in checks.check_numbers(paper, _manifest())] == [1, 2, 3]


def test_classify_status_reads_negated_ratification_as_unratified() -> None:
    """CODE-3: ratification is never implied, including by a negated RATIFIED/RULED."""
    for status in (
        "DRAFTED, not ratified",
        "pending ratification; NOT YET RULED",
        "awaiting RULED decision",
        "never ratified",
    ):
        assert classify_status(status) == "unratified", status
    assert classify_status("UNRATIFIED, EXCEPT one row, which is RULED") == "partly_ratified"
    assert classify_status("RULED at row 6; not superseded") == "ratified"


def _snapshot_project(tmp_path: Path, rows: list[str], pinned: tuple[int, int]) -> Path:
    import hashlib

    import pandas as pd

    from chipsim.paper import claims as c

    project = tmp_path / "project"
    parquet = project / c.SNAPSHOT_PARQUET
    parquet.parent.mkdir(parents=True)
    pd.DataFrame({"canonical_inchikey": rows}).to_parquet(parquet)
    digest = hashlib.sha256(parquet.read_bytes()).hexdigest()
    _write(project / c.SNAPSHOT_DIGEST, f"{digest}  drugbank_compounds.parquet\n")
    _write(
        project / c.SNAPSHOT_PIN_TEST,
        f"PUBLISHED_ROWS = {pinned[0]}\nPUBLISHED_DISTINCT_KEYS = {pinned[1]}\n",
    )
    return project


def test_snapshot_claims_do_not_depend_on_the_untracked_parquet(tmp_path: Path) -> None:
    """CODE-1: generated bytes must be the same with and without the (untracked) snapshot."""
    from chipsim.paper import claims as c

    project = _snapshot_project(tmp_path, ["k1", "k1", "k2"], (3, 2))
    with_parquet = c._snapshot_claims(project)
    (project / c.SNAPSHOT_PARQUET).unlink()
    assert with_parquet == c._snapshot_claims(project)


def test_snapshot_claims_refuse_a_parquet_that_disagrees_with_the_pins(tmp_path: Path) -> None:
    """CODE-1: a present, digest-matching snapshot still cross-checks the pins."""
    from chipsim.paper import claims as c

    project = _snapshot_project(tmp_path, ["k1", "k1", "k2"], (3, 3))
    with pytest.raises(ValueError, match="disagree"):
        c._snapshot_claims(project)


def _cff_abstract() -> str:
    import yaml

    return yaml.safe_load((PROJECT_ROOT / "CITATION.cff").read_text(encoding="utf-8"))["abstract"]


def test_citation_abstract_is_the_manuscript_abstract() -> None:
    """DES-2: the CFF abstract (pasted to arXiv) equals paper.tex's abstract, whitespace aside."""
    tex = (PAPER / "paper.tex").read_text(encoding="utf-8")
    body = tex.split("\\begin{abstract}", 1)[1].split("\\end{abstract}", 1)[0]
    assert " ".join(_cff_abstract().split()) == " ".join(body.split())


def test_ledger_paths_can_break_across_lines() -> None:
    """HACA-524 defects 2 and 3: a ledger path breaks after its slashes and hyphens (url's
    ``hyphens`` option, typeset through ``\\nolinkurl``) instead of running past the margin."""
    tex = (PAPER / "paper.tex").read_text(encoding="utf-8")
    assert re.search(r"^\\usepackage\[hyphens\]\{url\}", tex, re.MULTILINE)
    definition = re.search(r"^\\newcommand\{\\ledger\}\[1\]\{(.*)\}$", tex, re.MULTILINE)
    assert definition is not None
    assert (
        definition.group(1) == "\\nolinkurl{airdlc/context/lung-on-chipsim/findings-staging/#1.md}"
    )
    assert "\\detokenize" not in definition.group(1)


def _arxiv_package():
    import importlib.util

    spec = importlib.util.spec_from_file_location(
        "arxiv_package", REPO_ROOT / "scripts" / "arxiv_package.py"
    )
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules.setdefault(spec.name, module)  # its dataclasses resolve their own module
    spec.loader.exec_module(module)
    return sys.modules[spec.name]


_LOG = (
    "Overfull \\hbox (127.93071pt too wide) in paragraph at lines 7--39\n"
    "[]\\T1/lmr/m/n/10 x\n"
    "Overfull \\hbox (0.5pt too wide) in paragraph at lines 3--3\n"
    "Overfull \\hbox (1.0pt too wide) in alignment at lines 9--40\n"
)


def test_overfull_guard_reads_every_box_and_fails_only_above_the_threshold() -> None:
    """HACA-524 guard: a box wider than the paper's stated threshold fails the build; one at or
    under it does not. The threshold is the paper's own opt-in, so a paper without it is untouched."""
    ap = _arxiv_package()
    boxes = ap.overfull_boxes(_LOG)
    assert [b[0] for b in boxes] == [127.93071, 0.5, 1.0]
    assert boxes[2][1] == "in alignment at lines 9--40"
    over = ap.overfull_over(boxes, 1.0)
    assert [b[0] for b in over] == [127.93071]
    assert ap.overfull_over(boxes, 200.0) == []


def test_this_paper_opts_into_the_overfull_guard_and_perturb_seq_does_not() -> None:
    ap = _arxiv_package()
    assert ap.load_config(PAPER)["max_overfull_pt"] == 1.0
    perturb = REPO_ROOT / "projects" / "perturb-seq-eval" / "paper"
    assert "max_overfull_pt" not in ap.load_config(perturb)


def test_overfull_guard_fails_closed_on_a_missing_log_and_skips_a_paper_not_opted_in(
    tmp_path: Path,
) -> None:
    ap = _arxiv_package()
    assert ap.check_overfull(tmp_path, {"root_tex": "paper.tex", "max_overfull_pt": 1.0}) == 1
    _write(tmp_path / "paper.log", _LOG)
    assert ap.check_overfull(tmp_path, {"root_tex": "paper.tex", "max_overfull_pt": 1.0}) == 1
    assert ap.check_overfull(tmp_path, {"root_tex": "paper.tex", "max_overfull_pt": 200}) == 0
    assert ap.check_overfull(tmp_path, {"root_tex": "paper.tex"}) == 0


@pytest.mark.parametrize("value", ["nan", "inf", "-0.5", "true", '"1"'])
def test_overfull_threshold_must_be_a_finite_non_negative_number(
    tmp_path: Path, value: str
) -> None:
    """QG F1: a NaN threshold made every comparison false and silently passed any box."""
    ap = _arxiv_package()
    _write(tmp_path / "arxiv.toml", f'root_tex = "paper.tex"\nmax_overfull_pt = {value}\n')
    with pytest.raises(SystemExit, match="max_overfull_pt"):
        ap.load_config(tmp_path)
