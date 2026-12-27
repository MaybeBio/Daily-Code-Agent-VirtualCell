"""The archive deposit of the pre-print (Zenodo first, Figshare as a mirror; HACA-492).

Two acts, both deterministic:

* :func:`render_publish_yml` writes ``publish.yml`` (the config ``scripts/publish/submit.py``
  reads) from ``CITATION.cff`` and the manuscript. Title, abstract, authors, keywords and licence
  are the CFF's; the description opens with the title page's ratification status. Nothing is
  retyped, so a number in the record is one the manuscript already carries (and the manuscript's
  numbers come from ``paper/data/claims.json``).
* :func:`stage` assembles the files the config lists under ``build/deposit/``: the compiled PDF
  and the arXiv bundle from the ``arxiv-package`` CI artifact, the claims manifest, the two
  configs, the approval log and the staged ledgers the paper cites, plus a SHA-256 list.

What is not deposited: the drug-database snapshot (not redistributable), and any InChIKey or
database accession. The roster and the adjudication are keyed by InChIKey, and whether a
name-to-key pairing may sit on a public surface is an open question (``poc_compounds.yaml``
header), so both are deposited as redacted copies keyed by compound name. Every staged text,
the arXiv bundle's members and the compiled PDF (its text layer, metadata, link targets and
outline) included, is scanned and the stage refuses on a hit. A PDF whose text cannot be
extracted (no ``pypdf``, an unreadable file, no text layer) is refused too: the stage fails
closed (HACA-520).
"""

from __future__ import annotations

import csv
import hashlib
import io
import re
import shutil
import tarfile
from pathlib import Path

import yaml

from chipsim.paper.checks import DRUGBANK_ACCESSION, INCHIKEY
from chipsim.paper.ledgers import LEDGER_DIR

#: Where :func:`stage` writes, relative to the repository root (``build/`` is gitignored).
STAGE_DIR_REL = "projects/lung-on-chipsim/build/deposit"
#: The fixed name the arXiv bundle is staged under (the CI names it by build date).
ARXIV_BUNDLE_NAME = "lung-on-chipsim-arxiv.tar.gz"
SHA256SUMS = "SHA256SUMS"
#: The deposit record, relative to ``publish.yml`` (written by ``submit.py``).
STATE_FILE = "publish.state.json"
APPROVALS = Path("airdlc/context/lung-on-chipsim/approvals.md")

#: Accessions in the documented synthetic range (``DB9nnnn``, used by test fixtures and named in
#: the approval log) identify no real database record.
_SYNTHETIC_ACCESSION = re.compile(r"\bDB9\d{4}\b")
_LEDGER_MACRO = re.compile(r"\\ledger\s*\{([^}#]*)\}")
_STATUS_BOX = re.compile(r"\\fbox\{\\parbox\{[^}]*\}\{(.*?)\}\}", re.DOTALL)
_STATUS_HEAD = re.compile(r"^\s*\\small\s*\\textbf\{[^}]*\}\s*")
#: A line break next to a hyphen: where a PDF wraps an InChIKey set in a narrow column.
_HYPHEN_WRAP = re.compile(r"\s*-\s*\n\s*|\s*\n\s*-\s*")
#: Dashes a PDF text layer can carry for an ASCII hyphen (U+2010-2015, minus sign).
_DASHES = re.compile("[\u2010-\u2015\u2212]")
#: The scan shapes without word boundaries, for text whose whitespace has been removed.
_INCHIKEY_BARE = re.compile(r"[A-Z]{14}-[A-Z]{10}-[A-Z]")
_ACCESSION_BARE = re.compile(r"DB\d{5}")
_SYNTHETIC_BARE = re.compile(r"DB9\d{4}")


# --------------------------------------------------------------------------- sources


def _words(text: str) -> str:
    return " ".join(str(text).split())


def title_page_status(paper_tex: Path) -> str:
    """The ratification statement of the title page, as plain text."""
    match = _STATUS_BOX.search(Path(paper_tex).read_text(encoding="utf-8"))
    if match is None:
        raise ValueError(f"{paper_tex}: no ratification-status box on the title page")
    body = _STATUS_HEAD.sub("", match.group(1))
    if "\\" in body or "{" in body:
        raise ValueError(f"{paper_tex}: the status box holds markup this reader does not strip")
    return _words(body)


def cited_ledgers(paper_dir: Path, repo_root: Path) -> list[Path]:
    """The staged ledgers the manuscript cites by ``\\ledger{<slug>}``, in slug order.

    A slug that names no file (the macro's own definition, a placeholder) is not a citation.
    """
    slugs: set[str] = set()
    for tex in sorted(Path(paper_dir).rglob("*.tex")):
        slugs.update(
            m.group(1).strip() for m in _LEDGER_MACRO.finditer(tex.read_text(encoding="utf-8"))
        )
    out = []
    for slug in sorted(s for s in slugs if s):
        path = Path(repo_root) / LEDGER_DIR / f"{slug}.md"
        if path.is_file():
            out.append(path)
    return out


def _cff(project_root: Path) -> dict:
    return yaml.safe_load((Path(project_root) / "CITATION.cff").read_text(encoding="utf-8"))


def _authors(cff: dict) -> list[dict[str, str]]:
    out = []
    for a in cff["authors"]:
        entry = {"name": f"{a['family-names']}, {a['given-names']}"}
        if a.get("orcid"):
            entry["orcid"] = str(a["orcid"]).rsplit("/", 1)[-1]
        if a.get("affiliation"):
            entry["affiliation"] = a["affiliation"]
        out.append(entry)
    return out


# --------------------------------------------------------------------------- render


def _artifacts(project_root: Path, repo_root: Path) -> list[dict[str, str]]:
    def at(name: str, description: str) -> dict[str, str]:
        return {"path": f"{STAGE_DIR_REL}/{name}", "description": description}

    rows = [
        at("paper.pdf", "The manuscript, compiled by the repository's arxiv-package CI job."),
        at(
            ARXIV_BUNDLE_NAME,
            "The arXiv source bundle (LaTeX sources and the generated .bbl) from the same CI job.",
        ),
        at(
            "claims.json",
            "The claims manifest: every count the manuscript states, derived from tracked files.",
        ),
        at(
            "pgp_adjudication.csv",
            "The P-gp substrate adjudication (configs/pgp_adjudication.csv), keyed by compound name; "
            "the structure-key column is not deposited.",
        ),
        at(
            "poc_compounds.yaml",
            "The compound roster (configs/poc_compounds.yaml): name, evidence DOI and date of record; "
            "the structure key is not deposited.",
        ),
        at(
            "approvals.md",
            "The workstream's decision record (airdlc/context/lung-on-chipsim/approvals.md).",
        ),
    ]
    for ledger in cited_ledgers(Path(project_root) / "paper", repo_root):
        rows.append(
            at(
                ledger.name,
                "A staged findings ledger the manuscript cites; its status is its own front matter.",
            )
        )
    rows.append(at(SHA256SUMS, "SHA-256 checksums of every other file in this deposit."))
    return rows


def render_publish_yml(project_root: Path, repo_root: Path) -> str:
    """The ``publish.yml`` text for ``scripts/publish/submit.py``."""
    project_root = Path(project_root)
    cff = _cff(project_root)
    status = title_page_status(project_root / "paper" / "paper.tex")
    abstract = _words(cff["abstract"])
    config = {
        "title": _words(cff["title"]),
        "description": f"<p><strong>Ratification status.</strong> {status}</p>\n<p>{abstract}</p>\n",
        "version": "draft",
        "license": cff["license"],
        "related_url": cff["repository-code"],
        "authors": _authors(cff),
        "keywords": list(cff.get("keywords", [])),
        "state_file": STATE_FILE,
        "artifacts": _artifacts(project_root, repo_root),
        "venues": {
            "zenodo": {
                "enabled": True,
                # A production run must use --draft: it reserves the DOI and stops. A published
                # record cannot be deleted; publishing waits for the delivery review.
                "draft_only": True,
                "upload_type": "publication",
                "publication_type": "preprint",
                "zenodo_license": str(cff["license"]).lower(),
                "related_identifiers": [
                    {
                        "identifier": f"{cff['repository-code']}/tree/main/projects/lung-on-chipsim",
                        "relation": "isSupplementedBy",
                        "resource_type": "software",
                    }
                ],
            },
            "figshare": {
                "enabled": True,
                # The mirror: dry-run only until the delivery review and the CTO's word.
                "dry_run_only": True,
                "defined_type": "preprint",
                # Bioinformatics and computational biology (n.e.c.), leaf category, as verified
                # for projects/perturb-seq-eval/publish.yml.
                "categories": [24208],
                "figshare_license_id": 1,  # CC BY 4.0
            },
            "osf": {"enabled": False},
        },
    }
    header = (
        "# GENERATED by `python -m chipsim.paper deposit-render` from CITATION.cff and\n"
        "# paper/paper.tex -- do not edit by hand. Read by scripts/publish/submit.py; the files are\n"
        "# staged by `python -m chipsim.paper deposit-stage` (research/PUBLISHING_RUNBOOK.md).\n"
    )
    return header + yaml.safe_dump(config, sort_keys=False, allow_unicode=True, width=100)


# --------------------------------------------------------------------------- scan + redaction


def scan_text(text: str) -> list[str]:
    """Each InChIKey-shaped string or real-range DrugBank accession in ``text``, named."""
    hits = [
        f"InChIKey-shaped string on line {n}"
        for n, line in enumerate(text.splitlines(), 1)
        if INCHIKEY.search(line)
    ]
    for n, line in enumerate(text.splitlines(), 1):
        if DRUGBANK_ACCESSION.search(_SYNTHETIC_ACCESSION.sub("", line)):
            hits.append(f"database accession on line {n}")
    return hits


def _roster_names(roster: Path) -> dict[str, str]:
    doc = yaml.safe_load(Path(roster).read_text(encoding="utf-8"))
    return {c["canonical_inchikey"]: c["name"] for c in doc["compounds"]}


def redact_adjudication(adjudication: Path, roster: Path) -> str:
    """The adjudication with its key column replaced by the roster's compound name."""
    names = _roster_names(roster)
    rows = list(csv.DictReader(io.StringIO(Path(adjudication).read_text(encoding="utf-8"))))
    if not rows:
        raise ValueError(f"{adjudication}: no rows")
    fields = ["compound"] + [f for f in rows[0] if f != "canonical_inchikey"]
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    for n, row in enumerate(rows, 2):
        key = row.pop("canonical_inchikey")
        if key not in names:
            raise ValueError(f"{adjudication}: line {n}: key not in the roster")
        writer.writerow({"compound": names[key], **row})
    return buf.getvalue()


def redact_roster(roster: Path) -> str:
    """The roster's entries without their structure key."""
    doc = yaml.safe_load(Path(roster).read_text(encoding="utf-8"))
    compounds = [
        {"name": c["name"], "evidence_doi": c["evidence_doi"], "retrieved": str(c["retrieved"])}
        for c in doc["compounds"]
    ]
    header = (
        "# The proof-of-concept compound roster (projects/lung-on-chipsim/configs/poc_compounds.yaml),\n"
        "# as deposited: each entry's structure key is not redistributed.\n"
    )
    return header + yaml.safe_dump({"compounds": compounds}, sort_keys=False, allow_unicode=True)


# --------------------------------------------------------------------------- stage


def _one(ci_dir: Path, pattern: str, what: str) -> Path:
    found = sorted(p for p in Path(ci_dir).rglob(pattern) if p.is_file())
    if len(found) != 1:
        raise ValueError(f"{ci_dir}: expected exactly one {what} ({pattern}), found {len(found)}")
    return found[0]


def _scan_or_refuse(name: str, text: str) -> None:
    hits = scan_text(text)
    if hits:
        raise ValueError(f"{name}: refused, it would deposit " + "; ".join(hits))


def _pdf_reader(pdf: Path):
    try:
        from pypdf import PdfReader
    except ImportError as exc:
        raise ValueError(
            f"{Path(pdf).name}: cannot be scanned, no PDF text extractor "
            "(install the dev group: `uv sync` brings pypdf)"
        ) from exc
    try:
        return PdfReader(pdf)
    except Exception as exc:  # any parse failure is a refusal, never a pass
        raise ValueError(f"{Path(pdf).name}: cannot be scanned, it cannot be read ({exc})") from exc


def pdf_text(pdf: Path) -> str:
    """The text layer of ``pdf``, page by page; :class:`ValueError` when it cannot be read.

    Fails closed: no extractor, an unreadable file and a PDF with no text at all each raise, so
    a PDF the scan cannot see is never staged.
    """
    try:
        text = "\n".join(page.extract_text() or "" for page in _pdf_reader(pdf).pages)
    except ValueError:
        raise
    except Exception as exc:  # any parse failure is a refusal, never a pass
        raise ValueError(
            f"{Path(pdf).name}: cannot be scanned, text extraction failed ({exc})"
        ) from exc
    if not text.strip():
        raise ValueError(f"{Path(pdf).name}: cannot be scanned, it has no text layer")
    return text


def pdf_extras(pdf: Path) -> str:
    """The PDF's text outside the page content: document info, XMP, link URIs and annotation
    contents, outline titles. A ``\\href`` target or a hyperref title lands here."""
    reader = _pdf_reader(pdf)
    parts: list[str] = []
    try:
        parts += [str(v) for v in (reader.metadata or {}).values()]
        xmp = reader.trailer["/Root"].get("/Metadata")
        if xmp is not None:
            parts.append(xmp.get_object().get_data().decode("utf-8", errors="replace"))
        for page in reader.pages:
            for annot in page.get("/Annots") or []:
                annot = annot.get_object()
                action = annot.get("/A")
                if action is not None:
                    parts.append(str(action.get_object().get("/URI", "")))
                parts.append(str(annot.get("/Contents", "")))

        def titles(items) -> None:
            for item in items:
                if isinstance(item, list):
                    titles(item)
                else:
                    parts.append(str(getattr(item, "title", "") or ""))

        titles(reader.outline)
    except Exception as exc:  # unreadable metadata is a refusal, never a pass
        raise ValueError(
            f"{Path(pdf).name}: cannot be scanned, metadata extraction failed ({exc})"
        ) from exc
    return "\n".join(parts)


def scan_pdf_text(text: str) -> list[str]:
    """:func:`scan_text` over a PDF text layer, robust to how extraction splits a key.

    The text is scanned as extracted, with line breaks next to a hyphen joined, and with dash
    variants read as hyphens, soft hyphens dropped and every whitespace removed (a kerning space
    or a wrap inside a block). The last form is matched without word boundaries.
    """
    hits = scan_text(text) + scan_text(_HYPHEN_WRAP.sub("-", text))
    bare = re.sub(r"\s+", "", _DASHES.sub("-", text.replace("\u00ad", "")))
    if _INCHIKEY_BARE.search(bare):
        hits.append("InChIKey-shaped string once whitespace is removed")
    if _ACCESSION_BARE.search(_SYNTHETIC_BARE.sub("", bare)):
        hits.append("database accession once whitespace is removed")
    return list(dict.fromkeys(hits))


def _scan_pdf(pdf: Path) -> None:
    hits = scan_pdf_text(pdf_text(pdf)) + scan_pdf_text(pdf_extras(pdf))
    if hits:
        raise ValueError("paper.pdf: refused, it would deposit " + "; ".join(dict.fromkeys(hits)))


def _scan_bundle(bundle: Path) -> None:
    with tarfile.open(bundle, "r:gz") as tf:
        for member in tf.getmembers():
            if not member.isfile():
                continue
            handle = tf.extractfile(member)
            raw = handle.read() if handle else b""
            _scan_or_refuse(f"{bundle.name}:{member.name}", raw.decode("utf-8", errors="replace"))


def stage(project_root: Path, repo_root: Path, ci_dir: Path, out_dir: Path) -> list[Path]:
    """Write every file ``publish.yml`` lists into ``out_dir`` (cleared first); return them.

    ``ci_dir`` is a downloaded ``arxiv-package`` artifact: exactly one ``paper.pdf`` and one
    ``*-arxiv-*.tar.gz``. The PDF's text layer and the bundle's sources are both scanned.
    """
    project_root, repo_root, out_dir = Path(project_root), Path(repo_root), Path(out_dir)
    pdf = _one(ci_dir, "paper.pdf", "compiled PDF")
    bundle = _one(ci_dir, "*-arxiv-*.tar.gz", "arXiv bundle")
    if not pdf.read_bytes().startswith(b"%PDF-"):
        raise ValueError(f"{pdf}: not a PDF")
    _scan_pdf(pdf)
    _scan_bundle(bundle)

    configs = project_root / "configs"
    files: dict[str, bytes] = {
        "claims.json": (project_root / "paper" / "data" / "claims.json").read_bytes(),
        "pgp_adjudication.csv": redact_adjudication(
            configs / "pgp_adjudication.csv", configs / "poc_compounds.yaml"
        ).encode("utf-8"),
        "poc_compounds.yaml": redact_roster(configs / "poc_compounds.yaml").encode("utf-8"),
        "approvals.md": (repo_root / APPROVALS).read_bytes(),
    }
    for ledger in cited_ledgers(project_root / "paper", repo_root):
        files[ledger.name] = ledger.read_bytes()
    for name, raw in files.items():
        _scan_or_refuse(name, raw.decode("utf-8"))

    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True)
    staged = [out_dir / "paper.pdf", out_dir / ARXIV_BUNDLE_NAME]
    shutil.copyfile(pdf, staged[0])
    shutil.copyfile(bundle, staged[1])
    for name, raw in files.items():
        path = out_dir / name
        path.write_bytes(raw)
        staged.append(path)
    sums = "".join(
        f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}\n" for p in sorted(staged)
    )
    (out_dir / SHA256SUMS).write_text(sums, encoding="utf-8")
    staged.append(out_dir / SHA256SUMS)
    return staged
