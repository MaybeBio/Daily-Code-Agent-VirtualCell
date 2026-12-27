"""Own unit tests for ``chipsim.paper.deposit`` (the Zenodo/Figshare deposit, HACA-492).

Every forbidden identifier below is BUILT, never written out, so this file is not itself a carrier
of the shapes the deposit scan refuses.
"""

from __future__ import annotations

import csv
import io
import tarfile
from pathlib import Path

import pytest
import yaml

from chipsim.paper import deposit

PROJECT_ROOT = Path(__file__).resolve().parents[2]
REPO_ROOT = PROJECT_ROOT.parents[1]

#: An InChIKey-shaped string, built so this file carries none.
KEY = "A" * 14 + "-" + "B" * 10 + "-N"
KEY2 = "C" * 14 + "-" + "D" * 10 + "-N"
#: A real-range DrugBank-shaped accession and a synthetic-range one (DB9nnnn).
REAL_ACCESSION = "DB" + "00316"
SYNTHETIC_ACCESSION = "DB" + "90701"


# --------------------------------------------------------------------------- render


def _cff() -> dict:
    return yaml.safe_load((PROJECT_ROOT / "CITATION.cff").read_text())


def test_render_reads_title_abstract_and_author_from_citation_cff() -> None:
    cfg = yaml.safe_load(deposit.render_publish_yml(PROJECT_ROOT, REPO_ROOT))
    cff = _cff()
    assert cfg["title"] == " ".join(cff["title"].split())
    assert " ".join(cff["abstract"].split()) in cfg["description"]
    assert cfg["authors"] == [
        {"name": "Mo, Mang-yin", "orcid": "0009-0009-5233-3142"},
    ]
    assert cfg["keywords"] == cff["keywords"]


def test_render_description_states_the_title_page_status_first() -> None:
    cfg = yaml.safe_load(deposit.render_publish_yml(PROJECT_ROOT, REPO_ROOT))
    status = deposit.title_page_status(PROJECT_ROOT / "paper" / "paper.tex")
    assert "draft" in status
    assert "unratified until the author of record ratifies it" in status
    assert cfg["description"].index(status) < cfg["description"].index("We pre-registered")


def test_render_description_types_no_number_of_its_own() -> None:
    # Every character of the description comes from the title page or the CFF abstract: the
    # only digits allowed are the ones those two sources carry.
    cfg = yaml.safe_load(deposit.render_publish_yml(PROJECT_ROOT, REPO_ROOT))
    sources = deposit.title_page_status(PROJECT_ROOT / "paper" / "paper.tex") + _cff()["abstract"]
    extra_digits = {c for c in cfg["description"] if c.isdigit()} - {
        c for c in sources if c.isdigit()
    }
    assert extra_digits == set()


def test_render_is_a_preprint_and_zenodo_is_draft_only() -> None:
    cfg = yaml.safe_load(deposit.render_publish_yml(PROJECT_ROOT, REPO_ROOT))
    zenodo = cfg["venues"]["zenodo"]
    assert zenodo["enabled"] is True
    assert zenodo["upload_type"] == "publication"
    assert zenodo["publication_type"] == "preprint"
    assert zenodo["draft_only"] is True
    assert zenodo["zenodo_license"] == "cc-by-4.0"
    assert cfg["state_file"] == "publish.state.json"


def test_render_lists_the_staged_files_and_the_cited_ledgers() -> None:
    cfg = yaml.safe_load(deposit.render_publish_yml(PROJECT_ROOT, REPO_ROOT))
    names = [Path(a["path"]).name for a in cfg["artifacts"]]
    for required in (
        "paper.pdf",
        deposit.ARXIV_BUNDLE_NAME,
        "claims.json",
        "pgp_adjudication.csv",
        "poc_compounds.yaml",
        "approvals.md",
        deposit.SHA256SUMS,
    ):
        assert required in names
    cited = deposit.cited_ledgers(PROJECT_ROOT / "paper", REPO_ROOT)
    assert cited, "the paper cites at least one staged ledger"
    for ledger in cited:
        assert ledger.name in names
    assert len(names) == len(set(names)), "Zenodo keys files by name"
    for a in cfg["artifacts"]:
        assert a["path"].startswith(deposit.STAGE_DIR_REL + "/")
        assert a["description"]


def test_cited_ledgers_are_the_ledger_macros_that_name_a_file() -> None:
    cited = {p.name for p in deposit.cited_ledgers(PROJECT_ROOT / "paper", REPO_ROOT)}
    assert "2026-11-02-roster-26-reaudit.md" in cited
    # The macro's own definition (\ledger{#1}) and any placeholder slug name no file.
    assert all(name.endswith(".md") for name in cited)
    assert "slug.md" not in cited


def test_committed_publish_yml_is_the_render() -> None:
    committed = (PROJECT_ROOT / "publish.yml").read_text()
    assert committed == deposit.render_publish_yml(PROJECT_ROOT, REPO_ROOT), (
        "publish.yml drifted from CITATION.cff / paper.tex: "
        "rerun `python -m chipsim.paper deposit-render`"
    )


# --------------------------------------------------------------------------- scan


def test_scan_refuses_an_inchikey_and_a_real_accession() -> None:
    assert deposit.scan_text(f"x {KEY} y")
    assert deposit.scan_text(f"see {REAL_ACCESSION}")
    assert deposit.scan_text("nothing here") == []


def test_scan_allows_the_documented_synthetic_accession_range() -> None:
    assert deposit.scan_text(f"fixtures use {SYNTHETIC_ACCESSION}") == []


# --------------------------------------------------------------------------- redaction


def _roster(tmp: Path, rows: list[tuple[str, str]]) -> Path:
    body = {
        "compounds": [
            {
                "canonical_inchikey": k,
                "name": n,
                "evidence_doi": "10.1/x",
                "retrieved": "2026-09-20",
            }
            for k, n in rows
        ]
    }
    path = tmp / "poc_compounds.yaml"
    path.write_text("# header\n" + yaml.safe_dump(body))
    return path


def _adjudication(tmp: Path, rows: list[tuple[str, str]]) -> Path:
    path = tmp / "pgp_adjudication.csv"
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(
        [
            "canonical_inchikey",
            "adjudicated_label",
            "evidence_doi",
            "adjudicated_by",
            "adjudicated_on",
        ]
    )
    for k, label in rows:
        w.writerow([k, label, "", "someone", "2026-10-26"])
    path.write_text(buf.getvalue())
    return path


def test_redacted_adjudication_names_each_compound_and_carries_no_key(tmp_path: Path) -> None:
    roster = _roster(tmp_path, [(KEY, "Alpha"), (KEY2, "Beta")])
    adj = _adjudication(tmp_path, [(KEY2, "yes"), (KEY, "unknown")])
    text = deposit.redact_adjudication(adj, roster)
    assert deposit.scan_text(text) == []
    rows = list(csv.DictReader(io.StringIO(text)))
    assert [r["compound"] for r in rows] == ["Beta", "Alpha"]
    assert [r["adjudicated_label"] for r in rows] == ["yes", "unknown"]
    assert "canonical_inchikey" not in rows[0]


def test_redacted_adjudication_refuses_a_key_missing_from_the_roster(tmp_path: Path) -> None:
    roster = _roster(tmp_path, [(KEY, "Alpha")])
    adj = _adjudication(tmp_path, [(KEY2, "yes")])
    with pytest.raises(ValueError, match="not in the roster"):
        deposit.redact_adjudication(adj, roster)


def test_redacted_roster_keeps_names_and_citations_and_drops_keys(tmp_path: Path) -> None:
    roster = _roster(tmp_path, [(KEY, "Alpha"), (KEY2, "Beta")])
    text = deposit.redact_roster(roster)
    assert deposit.scan_text(text) == []
    doc = yaml.safe_load(text)
    assert [c["name"] for c in doc["compounds"]] == ["Alpha", "Beta"]
    assert all(set(c) == {"name", "evidence_doi", "retrieved"} for c in doc["compounds"])


def test_redacting_the_tracked_configs_leaves_every_row(tmp_path: Path) -> None:
    configs = PROJECT_ROOT / "configs"
    adj = deposit.redact_adjudication(
        configs / "pgp_adjudication.csv", configs / "poc_compounds.yaml"
    )
    roster = deposit.redact_roster(configs / "poc_compounds.yaml")
    assert deposit.scan_text(adj) == [] and deposit.scan_text(roster) == []
    n_adj = len((configs / "pgp_adjudication.csv").read_text().strip().splitlines())
    assert len(adj.strip().splitlines()) == n_adj
    n_roster = len(yaml.safe_load((configs / "poc_compounds.yaml").read_text())["compounds"])
    assert len(yaml.safe_load(roster)["compounds"]) == n_roster


# --------------------------------------------------------------------------- stage


def _pdf(
    *lines: str, pages: list[list[str]] | None = None, title: str = "", uri: str = ""
) -> bytes:
    """A minimal PDF whose text layer is ``lines`` (Helvetica, one line each, one page).

    ``pages`` gives several pages instead; ``title`` sets the document-info title and ``uri``
    puts a link annotation to that URI on the first page.
    """
    page_lines = pages if pages is not None else [list(lines)]
    n_pages = len(page_lines)
    # Object numbers: 1 catalog, 2 pages, 3 font, 4 info, 5 link, then page/content pairs.
    first_page = 6
    kids = " ".join(f"{first_page + 2 * i} 0 R" for i in range(n_pages)).encode()

    def esc(text: str) -> str:
        return text.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")

    objects: list[bytes] = [
        b"<< /Type /Catalog /Pages 2 0 R >>",
        b"<< /Type /Pages /Kids [" + kids + b"] /Count %d >>" % n_pages,
        b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>",
        f"<< /Title ({esc(title)}) >>".encode("latin-1"),
        (
            b"<< /Type /Annot /Subtype /Link /Rect [72 700 200 712] "
            + f"/A << /S /URI /URI ({esc(uri)}) >> >>".encode("latin-1")
        ),
    ]
    for i, text_lines in enumerate(page_lines):
        ops = ["BT", "/F1 10 Tf", "72 720 Td", "12 TL"]
        ops += [f"({esc(line)}) Tj T*" for line in text_lines]
        ops.append("ET")
        stream = "\n".join(ops).encode("latin-1")
        annots = b" /Annots [5 0 R]" if uri and i == 0 else b""
        objects.append(
            b"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] "
            b"/Resources << /Font << /F1 3 0 R >> >> /Contents %d 0 R"
            % (first_page + 2 * i + 1)
            + annots
            + b" >>"
        )
        objects.append(b"<< /Length %d >>\nstream\n" % len(stream) + stream + b"\nendstream")
    out = bytearray(b"%PDF-1.4\n")
    offsets = []
    for n, body in enumerate(objects, 1):
        offsets.append(len(out))
        out += b"%d 0 obj\n" % n + body + b"\nendobj\n"
    xref = len(out)
    out += b"xref\n0 %d\n0000000000 65535 f \n" % (len(objects) + 1)
    out += b"".join(b"%010d 00000 n \n" % o for o in offsets)
    info = b" /Info 4 0 R" if title else b""
    out += b"trailer\n<< /Size %d /Root 1 0 R%s >>\nstartxref\n%d\n%%%%EOF\n" % (
        len(objects) + 1,
        info,
        xref,
    )
    return bytes(out)


CLEAN_PDF = _pdf("A pre-print with no structure key.")


def _ci_artifact(
    tmp: Path, *, tex: str = "\\section{x}\n", bundles: int = 1, pdf: bytes = CLEAN_PDF
) -> Path:
    ci = tmp / "ci"
    (ci / "projects" / "lung-on-chipsim" / "paper").mkdir(parents=True)
    (ci / "projects" / "lung-on-chipsim" / "paper" / "paper.pdf").write_bytes(pdf)
    (ci / "dist" / "arxiv").mkdir(parents=True)
    for i in range(bundles):
        src = tmp / f"src{i}"
        src.mkdir()
        (src / "paper.tex").write_text(tex)
        with tarfile.open(
            ci / "dist" / "arxiv" / f"lung-on-chipsim-arxiv-2026121{i}.tar.gz", "w:gz"
        ) as tf:
            tf.add(src / "paper.tex", arcname="paper.tex")
    return ci


def test_stage_writes_every_rendered_artifact_and_their_checksums(tmp_path: Path) -> None:
    out = tmp_path / "deposit"
    staged = deposit.stage(PROJECT_ROOT, REPO_ROOT, _ci_artifact(tmp_path), out)
    cfg = yaml.safe_load(deposit.render_publish_yml(PROJECT_ROOT, REPO_ROOT))
    assert sorted(p.name for p in staged) == sorted(Path(a["path"]).name for a in cfg["artifacts"])
    sums = (out / deposit.SHA256SUMS).read_text()
    for p in staged:
        if p.name != deposit.SHA256SUMS:
            assert f"  {p.name}\n" in sums
    approvals = REPO_ROOT / "airdlc" / "context" / "lung-on-chipsim" / "approvals.md"
    assert (out / "approvals.md").read_bytes() == approvals.read_bytes()


def test_stage_refuses_a_bundle_carrying_an_inchikey(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="InChIKey"):
        deposit.stage(
            PROJECT_ROOT, REPO_ROOT, _ci_artifact(tmp_path, tex=f"{KEY}\n"), tmp_path / "d"
        )


def test_stage_refuses_an_ambiguous_ci_artifact(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="exactly one"):
        deposit.stage(PROJECT_ROOT, REPO_ROOT, _ci_artifact(tmp_path, bundles=2), tmp_path / "d")


def test_stage_refuses_a_pdf_that_is_not_a_pdf(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="not a PDF"):
        deposit.stage(
            PROJECT_ROOT, REPO_ROOT, _ci_artifact(tmp_path, pdf=b"<html>"), tmp_path / "d"
        )


def test_pdf_text_reads_the_text_layer(tmp_path: Path) -> None:
    pdf = tmp_path / "p.pdf"
    pdf.write_bytes(_pdf("first line", "second line"))
    text = deposit.pdf_text(pdf)
    assert "first line" in text and "second line" in text


def test_stage_refuses_a_pdf_carrying_an_inchikey(tmp_path: Path) -> None:
    ci = _ci_artifact(tmp_path, pdf=_pdf("clean", f"key {KEY} here"))
    with pytest.raises(ValueError, match=r"paper\.pdf: refused.*InChIKey"):
        deposit.stage(PROJECT_ROOT, REPO_ROOT, ci, tmp_path / "d")
    assert not (tmp_path / "d").exists()


def test_stage_refuses_a_pdf_carrying_a_real_accession(tmp_path: Path) -> None:
    ci = _ci_artifact(tmp_path, pdf=_pdf(f"see {REAL_ACCESSION}"))
    with pytest.raises(ValueError, match=r"paper\.pdf: refused.*accession"):
        deposit.stage(PROJECT_ROOT, REPO_ROOT, ci, tmp_path / "d")


def test_stage_refuses_an_inchikey_the_pdf_wraps_at_a_hyphen(tmp_path: Path) -> None:
    # A key set in a narrow column breaks after one of its hyphens; the scan joins it back.
    head, tail = KEY.split("-", 1)
    ci = _ci_artifact(tmp_path, pdf=_pdf(f"key {head}-", tail))
    with pytest.raises(ValueError, match="InChIKey"):
        deposit.stage(PROJECT_ROOT, REPO_ROOT, ci, tmp_path / "d")


def test_stage_scans_every_page_of_the_pdf(tmp_path: Path) -> None:
    pdf = _pdf(pages=[["page one"], ["page two"], [f"key {KEY}"]])
    assert "page two" in deposit.pdf_text(_write(tmp_path / "p.pdf", pdf))
    with pytest.raises(ValueError, match=r"paper\.pdf: refused.*InChIKey"):
        deposit.stage(PROJECT_ROOT, REPO_ROOT, _ci_artifact(tmp_path, pdf=pdf), tmp_path / "d")


@pytest.mark.parametrize(
    "lines",
    [
        # A wrap inside a block (\\seqsplit, \\url in a narrow column), no hyphen at the break.
        (f"key {KEY[:9]}", f"{KEY[9:]} here"),
        # A space from kerning inside a block, and around a hyphen.
        (f"key {KEY[:7]} {KEY[7:]}",),
        (f"key {KEY[:14]} -{KEY[15:]}",),
        # A wrap at the second hyphen, the break after it.
        (f"key {KEY[:26]}", KEY[26:]),
        # A wrap at a hyphen that starts the next line.
        (f"key {KEY[:14]}", KEY[14:]),
        # An accession split by a kerning space, or glued to an identifier.
        ("see DB 00316",),
        ("see id_" + REAL_ACCESSION,),
    ],
)
def test_stage_refuses_a_key_the_pdf_text_layer_splits(tmp_path: Path, lines) -> None:
    ci = _ci_artifact(tmp_path, pdf=_pdf(*lines))
    with pytest.raises(ValueError, match=r"paper\.pdf: refused"):
        deposit.stage(PROJECT_ROOT, REPO_ROOT, ci, tmp_path / "d")
    assert not (tmp_path / "d").exists()


def test_scan_pdf_text_reads_unicode_hyphens_as_hyphens() -> None:
    for dash in ("\u2010", "\u2011", "\u2013", "\u2212", "\u00ad-"):
        assert deposit.scan_pdf_text(f"key {KEY.replace('-', dash)}"), repr(dash)


def test_scan_pdf_text_passes_ordinary_hyphenated_prose() -> None:
    text = "a pre-\nregistered P-glycoprotein substrate, re-audit of the FDA-\nreviewed roster"
    assert deposit.scan_pdf_text(text) == []
    assert deposit.scan_pdf_text("synthetic " + SYNTHETIC_ACCESSION) == []


def test_stage_refuses_a_key_in_the_pdf_metadata(tmp_path: Path) -> None:
    ci = _ci_artifact(tmp_path, pdf=_pdf("clean body", title=f"Title {KEY}"))
    with pytest.raises(ValueError, match=r"paper\.pdf: refused"):
        deposit.stage(PROJECT_ROOT, REPO_ROOT, ci, tmp_path / "d")


def test_stage_refuses_an_accession_in_a_pdf_link(tmp_path: Path) -> None:
    uri = "https://go.drugbank.com/drugs/" + REAL_ACCESSION
    ci = _ci_artifact(tmp_path, pdf=_pdf("clean body", uri=uri))
    with pytest.raises(ValueError, match=r"paper\.pdf: refused"):
        deposit.stage(PROJECT_ROOT, REPO_ROOT, ci, tmp_path / "d")


def test_stage_passes_a_clean_pdf_with_metadata_and_a_link(tmp_path: Path) -> None:
    pdf = _pdf("clean body", title="A clean title", uri="https://doi.org/10.1000/x")
    deposit.stage(PROJECT_ROOT, REPO_ROOT, _ci_artifact(tmp_path, pdf=pdf), tmp_path / "d")


def _write(path: Path, raw: bytes) -> Path:
    path.write_bytes(raw)
    return path


def test_stage_fails_closed_on_a_pdf_it_cannot_read(tmp_path: Path) -> None:
    ci = _ci_artifact(tmp_path, pdf=b"%PDF-1.5\nnot a real body\n")
    with pytest.raises(ValueError, match="cannot be scanned"):
        deposit.stage(PROJECT_ROOT, REPO_ROOT, ci, tmp_path / "d")
    assert not (tmp_path / "d").exists()


def test_stage_fails_closed_on_a_pdf_with_no_text_layer(tmp_path: Path) -> None:
    ci = _ci_artifact(tmp_path, pdf=_pdf())
    with pytest.raises(ValueError, match="cannot be scanned"):
        deposit.stage(PROJECT_ROOT, REPO_ROOT, ci, tmp_path / "d")
    assert not (tmp_path / "d").exists()


def test_stage_fails_closed_without_a_pdf_extractor(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import sys

    monkeypatch.setitem(sys.modules, "pypdf", None)  # import pypdf -> ImportError
    with pytest.raises(ValueError, match="cannot be scanned"):
        deposit.stage(PROJECT_ROOT, REPO_ROOT, _ci_artifact(tmp_path), tmp_path / "d")
    assert not (tmp_path / "d").exists()


def test_stage_clears_a_stale_staging_directory(tmp_path: Path) -> None:
    out = tmp_path / "deposit"
    out.mkdir()
    (out / "leftover.txt").write_text("stale")
    deposit.stage(PROJECT_ROOT, REPO_ROOT, _ci_artifact(tmp_path), out)
    assert not (out / "leftover.txt").exists()


def test_render_guards_figshare_as_dry_run_only() -> None:
    # QG F1: Figshare is dry-run only until the CTO's word; the config enforces it.
    cfg = yaml.safe_load(deposit.render_publish_yml(PROJECT_ROOT, REPO_ROOT))
    assert cfg["venues"]["figshare"]["dry_run_only"] is True
