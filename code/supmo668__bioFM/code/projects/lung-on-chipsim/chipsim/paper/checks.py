"""The paper checks. Each returns findings; an empty list is a pass. Each fails closed.

A :class:`Finding` names the check, the file, the line (when there is one) and what was found,
so a failure points at the place to fix. :func:`run_all` is what ``python -m chipsim.paper
check`` and CI run.
"""

from __future__ import annotations

import re
import subprocess
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path

from chipsim.paper.claims import ClaimsManifest
from chipsim.paper.ledgers import Ledger
from chipsim.paper.render import macro_name

#: Manuscript sections whose numerals must each resolve to a manifest entry (R1).
RESULTS_SECTIONS: tuple[str, ...] = ("sections/results.tex", "sections/audit.tex")

#: Repository-relative paths no branch of this workstream may change (R9).
PROTECTED_PATHS: tuple[str, ...] = (
    "airdlc/context/lung-on-chipsim/qgr/",
    "airdlc/context/lung-on-chipsim/paper/",
    # The folders above before the move to the airdlc/ tree (CONA-266): nothing may come back there.
    "workstreams/lung-on-chipsim/qgr/",
    "workstreams/lung-on-chipsim/paper/",
    "projects/lung-on-chipsim/configs/poc_compounds.yaml",
    "projects/lung-on-chipsim/configs/pgp_adjudication.csv",
)

#: Changes to a protected path that a ruling made on this workstream, each pinned by its git blob
#: before and after. A protected path may differ from the base only by exactly this transition;
#: any other content, before or after, is still a finding. The one entry is the revised scope of
#: 2026-12-08 (decision card 85fa7539, lung-on-chipsim-preprint approvals row 6, commit 675e70f),
#: which moved the tracked verdicts on the principal's adjudication of three FDA review documents.
RULED_TRANSITIONS: dict[str, tuple[str, str, str]] = {
    "projects/lung-on-chipsim/configs/pgp_adjudication.csv": (
        "3bc81185237f63090f8e146773c7439ddb1b9302",
        "1fc3fb1c6291ddb2cd05f2fdab8ada8d4a3afca7",
        "lung-on-chipsim-preprint approvals row 6 (card 85fa7539, commit 675e70f)",
    ),
}

#: Protected folders a ruling moved, each pinned by its git tree hash: new folder -> (old folder,
#: tree hash, ruling). A tree hash covers every file's name, mode and content, so the move passes
#: only when the whole folder arrives unchanged. It works once: a base that already holds the new
#: folder never matches (CONA-266).
RULED_RELOCATIONS: dict[str, tuple[str, str, str]] = {
    "airdlc/context/lung-on-chipsim/qgr/": (
        "workstreams/lung-on-chipsim/qgr/",
        "2ed0f677b474ccadcc50166f3eaac83be38dec69",
        "CONA-266, move to the airdlc/ tree",
    ),
    "airdlc/context/lung-on-chipsim/paper/": (
        "workstreams/lung-on-chipsim/paper/",
        "b339ed44dce4d97181e3c70e87c392bc188675c6",
        "CONA-266, move to the airdlc/ tree",
    ),
}

#: Repository-relative files whose DOIs a bibliography entry may cite (R2).
EVIDENCE_FILES: tuple[str, ...] = (
    "projects/lung-on-chipsim/configs/poc_compounds.yaml",
    "projects/lung-on-chipsim/configs/pgp_adjudication.csv",
    "airdlc/context/lung-on-chipsim/approvals.md",
)

#: The run-count keys the limitations section must state (R7).
RUN_KEYS: tuple[str, ...] = ("simulation_runs", "fit_runs", "evaluation_runs")

#: Where the manifest the paper was generated from lives, relative to the paper directory.
MANIFEST_PATH = Path("data/claims.json")


@dataclass(frozen=True)
class Finding:
    """One failure of one check."""

    check: str
    path: str
    line: int | None
    message: str

    def __str__(self) -> str:
        where = f"{self.path}:{self.line}" if self.line is not None else self.path
        return f"[{self.check}] {where}: {self.message}"


# --------------------------------------------------------------------------- TeX helpers

_COMMENT = re.compile(r"(?<!\\)%.*$")


def strip_comment(line: str) -> str:
    r"""``line`` without its TeX comment (an escaped ``\%`` is kept)."""
    return _COMMENT.sub("", line)


def _tex_files(paper_dir: Path) -> list[Path]:
    return sorted(p for p in paper_dir.rglob("*.tex") if p.is_file())


def _rel(path: Path, root: Path) -> str:
    try:
        return path.relative_to(root).as_posix()
    except ValueError:
        return path.as_posix()


def _brace_end(text: str, start: int) -> int:
    """Index just past the group opening at ``text[start] == "{"``; ``len(text)`` if unclosed."""
    depth = 0
    i = start
    while i < len(text):
        ch = text[i]
        if ch == "\\":
            i += 2
            continue
        if ch == "{":
            depth += 1
        elif ch == "}":
            depth -= 1
            if depth == 0:
                return i + 1
        i += 1
    return len(text)


# --------------------------------------------------------------------------- R1 numbers

#: Commands whose arguments are references or lengths, not quantities, by how many mandatory
#: arguments are exempt. Only those are skipped (with any optional ``[...]`` between them): the
#: printed text of ``\\href``, the content of ``\\scalebox``/``\\resizebox`` and any brace group
#: that merely follows a command are still read for numerals.
_EXEMPT_ARITY: dict[int, tuple[str, ...]] = {
    1: (
        r"cite[a-zA-Z]*",
        "nocite",
        "ref",
        "eqref",
        "autoref",
        "cref",
        "Cref",
        "pageref",
        "label",
        "input",
        "include",
        "includegraphics",
        "url",
        "href",
        "ledger",
        "begin",
        "end",
        "usepackage",
        "documentclass",
        "hspace",
        "vspace",
        "scalebox",
    ),
    2: ("setlength", "addtolength", "rule", "resizebox", "newcommand", "renewcommand"),
}
_OPTIONAL = r"(?:\s*\[[^\]]*\])*"
_EXEMPT_ARGS = re.compile(
    "|".join(
        rf"\\(?:{'|'.join(names)})(?![A-Za-z])\*?(?:{_OPTIONAL}\s*\{{[^{{}}]*\}}){{{n}}}"
        for n, names in _EXEMPT_ARITY.items()
    )
)
_LENGTH = re.compile(
    r"-?\d+(?:\.\d+)?\s*(?:pt|em|ex|cm|mm|in|bp|sp|pc|dd|cc|mu)\b"
    r"|-?\d*\.?\d+\s*\\(?:textwidth|linewidth|columnwidth|textheight|baselineskip)"
)
_NUMBERING = re.compile(
    r"\b(?:Section|Sections|Sec\.|Table|Tables|Figure|Figures|Fig\.|Appendix|Eq\.|Equation)"
    r"[~\s]+\d+(?:\.\d+)*"
)
_ROW_SPACING = re.compile(r"\\\\\s*\[[^\]]*\]")
#: A numeral not glued to a word: ``Caco-2``, ``OCT1``, ``ABCB1`` and ``R03`` are names, not counts.
_NUMERAL = re.compile(
    r"(?<![A-Za-z\\\d])(?<![A-Za-z]-)\d{1,3}(?:,\d{3})+(?:\.\d+)?(?![A-Za-z\d])"
    r"|(?<![A-Za-z\\\d,.])(?<![A-Za-z]-)\d+(?:\.\d+)?(?![A-Za-z\d])"
)
#: ``% claim: key`` (or ``keys`` separated by commas) declares the line's numerals against keys.
_DECLARATION = re.compile(r"(?<!\\)%\s*claims?\s*:\s*([a-z_,\s]+)", re.IGNORECASE)
_VALUE_MACRO = re.compile(r"\\claim[A-Za-z]+Value(?![A-Za-z])")
_TABULAR = re.compile(r"\\(begin|end)\{(tabular\*?|tabularx|longtable)\}")


def _numerals(line: str) -> list[str]:
    text = strip_comment(line)
    text = _EXEMPT_ARGS.sub(" ", text)
    text = _LENGTH.sub(" ", text)
    text = _NUMBERING.sub(" ", text)
    text = _ROW_SPACING.sub(" ", text)
    return _NUMERAL.findall(text)


def _as_int(numeral: str) -> int | None:
    plain = numeral.replace(",", "")
    return int(plain) if plain.isdigit() else None


def check_numbers(paper_dir: Path, manifest: ClaimsManifest) -> list[Finding]:
    """R1 (U-001): every numeral in a results section is a manifest macro or equals a manifest
    value it is declared against; a manifest value differing from the written number fails and
    names the quantity; an unmanifested numeral fails and names the line.

    A line declares its numerals with a trailing ``% claim: <key>`` comment. A bare
    ``\\claim<Key>Value`` outside a table is a finding too (R5: prose names the subject).
    """
    paper_dir = Path(paper_dir)
    values = {c.key: c.value for c in manifest.claims}
    findings: list[Finding] = []
    for rel in RESULTS_SECTIONS:
        path = paper_dir / rel
        if not path.is_file():
            findings.append(Finding("numbers", rel, None, "results section is missing"))
            continue
        in_table = 0
        for lineno, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
            body = strip_comment(line)
            for match in _TABULAR.finditer(body):
                in_table += 1 if match.group(1) == "begin" else -1
            if not in_table:
                for macro in _VALUE_MACRO.findall(body):
                    findings.append(
                        Finding(
                            "numbers",
                            rel,
                            lineno,
                            f"{macro} is a bare value outside a table; prose uses the "
                            "subject-carrying macro",
                        )
                    )
            numerals = _numerals(line)
            if not numerals:
                continue
            declared = _DECLARATION.search(line)
            keys = (
                [k.strip() for k in declared.group(1).split(",") if k.strip()] if declared else []
            )
            unknown = [k for k in keys if k not in values]
            for key in unknown:
                findings.append(
                    Finding("numbers", rel, lineno, f"declared key {key!r} is not in the manifest")
                )
            known = [k for k in keys if k in values]
            for numeral in numerals:
                number = _as_int(numeral)
                if not known:
                    findings.append(
                        Finding(
                            "numbers",
                            rel,
                            lineno,
                            f"numeral {numeral!r} is not a manifest macro and is declared "
                            "against no manifest key",
                        )
                    )
                elif number is None or number not in {values[k] for k in known}:
                    expect = ", ".join(f"{k}={values[k]}" for k in known)
                    findings.append(
                        Finding(
                            "numbers",
                            rel,
                            lineno,
                            f"numeral {numeral!r} differs from the manifest ({expect})",
                        )
                    )
    return findings


# --------------------------------------------------------------------------- R2 references

_BIB_ENTRY = re.compile(r"@([A-Za-z]+)\s*\{\s*([^,\s]+)\s*,")
_BIB_DOI = re.compile(r"\bdoi\s*=\s*(?:\{([^{}]*)\}|\"([^\"]*)\")", re.IGNORECASE)
_CITE = re.compile(r"\\(?:no)?cite[a-zA-Z]*\*?(?:\s*\[[^\]]*\]){0,2}\s*\{([^}]*)\}")


def normalise_doi(doi: str) -> str:
    """Case-folded, with any ``https://doi.org/`` / ``doi:`` prefix and whitespace removed."""
    doi = doi.strip().casefold()
    for prefix in ("https://doi.org/", "http://doi.org/", "https://dx.doi.org/", "doi:"):
        doi = doi.removeprefix(prefix)
    return doi.strip()


#: A DOI as written in running text; trailing sentence punctuation is trimmed afterwards.
_DOI_IN_TEXT = re.compile(r"\b10\.\d{4,9}/[^\s\"'<>`{}|\\]+")


def evidence_dois(text: str) -> frozenset[str]:
    """Every DOI written in ``text``, normalised, as whole tokens (a bib DOI must equal one of
    them, never merely prefix one)."""
    return frozenset(
        normalise_doi(m.group(0)).rstrip(".,;:)]") for m in _DOI_IN_TEXT.finditer(text)
    )


def parse_bib(text: str) -> dict[str, tuple[int, str | None]]:
    """``key -> (line, doi or None)`` for every entry (``@comment``/``@string`` skipped)."""
    entries: dict[str, tuple[int, str | None]] = {}
    for match in _BIB_ENTRY.finditer(text):
        kind = match.group(1).lower()
        if kind in ("comment", "string", "preamble"):
            continue
        brace = text.index("{", match.start())
        body = text[brace : _brace_end(text, brace)]
        doi = _BIB_DOI.search(body)
        value = (doi.group(1) or doi.group(2) or "").strip() if doi else ""
        line = text.count("\n", 0, match.start()) + 1
        entries[match.group(2)] = (line, value or None)
    return entries


def check_references(paper_dir: Path, repo_root: Path) -> list[Finding]:
    """R2 (U-003): every bibliography entry has a DOI found in :data:`EVIDENCE_FILES`; every
    citation key used in the text has an entry."""
    paper_dir, repo_root = Path(paper_dir), Path(repo_root)
    findings: list[Finding] = []
    evidence_parts: list[str] = []
    for rel in EVIDENCE_FILES:
        path = repo_root / rel
        if not path.is_file():
            findings.append(Finding("references", rel, None, "evidence file is missing"))
            continue
        evidence_parts.append(path.read_text(encoding="utf-8"))
    evidence = evidence_dois("\n".join(evidence_parts))

    bib_path = paper_dir / "references.bib"
    entries: dict[str, tuple[int, str | None]] = {}
    if not bib_path.is_file():
        findings.append(Finding("references", "references.bib", None, "bibliography is missing"))
    else:
        entries = parse_bib(bib_path.read_text(encoding="utf-8"))
        for key, (line, doi) in sorted(entries.items()):
            if doi is None:
                findings.append(
                    Finding("references", "references.bib", line, f"entry {key!r} has no doi")
                )
            elif normalise_doi(doi) not in evidence:
                findings.append(
                    Finding(
                        "references",
                        "references.bib",
                        line,
                        f"entry {key!r}: doi {doi!r} occurs in no evidence file",
                    )
                )

    for path in _tex_files(paper_dir):
        rel = _rel(path, paper_dir)
        for lineno, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
            for match in _CITE.finditer(strip_comment(line)):
                for key in (k.strip() for k in match.group(1).split(",")):
                    if key and key != "*" and key not in entries:
                        findings.append(
                            Finding("references", rel, lineno, f"cited key {key!r} has no entry")
                        )
    return findings


# --------------------------------------------------------------------------- R3 content

INCHIKEY = re.compile(r"\b[A-Z]{14}-[A-Z]{10}-[A-Z]\b")
DRUGBANK_ACCESSION = re.compile(r"\bDB\d{5}\b")
ARTIFACT_URL = re.compile(r"claude\.ai/", re.IGNORECASE)
_FORBIDDEN = (
    (INCHIKEY, "InChIKey-shaped string"),
    (DRUGBANK_ACCESSION, "DrugBank accession"),
    (ARTIFACT_URL, "claude.ai artifact URL"),
)


def check_content(paper_dir: Path) -> list[Finding]:
    """R3 (U-004): no InChIKey-shaped string, DrugBank accession or ``claude.ai`` artifact URL in
    any file of the paper tree (text files; generated files included).

    A file that is not UTF-8 text is refused, not skipped, so nothing hides in a binary.
    """
    paper_dir = Path(paper_dir)
    findings: list[Finding] = []
    if not paper_dir.is_dir():
        return [Finding("content", str(paper_dir), None, "paper directory is missing")]
    for path in sorted(p for p in paper_dir.rglob("*") if p.is_file()):
        rel = _rel(path, paper_dir)
        raw = path.read_bytes()
        try:
            if b"\x00" in raw:
                raise UnicodeDecodeError("utf-8", raw, 0, 1, "NUL byte")
            text = raw.decode("utf-8")
        except UnicodeDecodeError:
            findings.append(
                Finding("content", rel, None, "binary file refused: its content cannot be checked")
            )
            continue
        for lineno, line in enumerate(text.splitlines(), 1):
            for pattern, what in _FORBIDDEN:
                if pattern.search(line):
                    findings.append(Finding("content", rel, lineno, f"{what} found"))
    return findings


# --------------------------------------------------------------------------- R4 labels

_LEVELS = {
    "part": 0,
    "chapter": 1,
    "section": 2,
    "subsection": 3,
    "subsubsection": 4,
    "paragraph": 5,
}
_HEADING = re.compile(r"\\(part|chapter|section|subsection|subsubsection|paragraph)\*?\s*(?=[\[{])")
_LEDGER_MACRO = re.compile(r"\\ledger\s*\{([^}]*)\}")
_SENTENCE_END = re.compile(r"[.!?](?=\s|$)")


@dataclass(frozen=True)
class Section:
    """One headed block of a ``.tex`` file (the text before the first heading is a block too)."""

    path: str
    line: int
    heading: str
    body: str
    level: int = 9

    def first_sentence(self) -> str:
        """The body up to its first sentence end outside braces (comments removed)."""
        text = self.body.lstrip()
        depth = 0
        i = 0
        while i < len(text):
            ch = text[i]
            if ch == "\\":
                i += 2
                continue
            if ch == "{":
                depth += 1
            elif ch == "}":
                depth -= 1
            elif depth <= 0 and _SENTENCE_END.match(text, i):
                return text[: i + 1]
            i += 1
        return text


def split_sections(path: Path, root: Path) -> list[Section]:
    """``path`` split at every heading command, comments removed, line numbers kept."""
    raw = path.read_text(encoding="utf-8")
    text = "\n".join(strip_comment(line) for line in raw.splitlines())
    rel = _rel(path, root)
    marks = list(_HEADING.finditer(text))
    out: list[Section] = []
    start_body = 0
    if not marks or text[: marks[0].start()].strip():
        end = marks[0].start() if marks else len(text)
        out.append(Section(rel, 1, "", text[:end]))
    for i, mark in enumerate(marks):
        j = mark.end()
        while j < len(text) and text[j] == "[":
            j = text.index("]", j) + 1 if "]" in text[j:] else len(text)
        if j < len(text) and text[j] == "{":
            close = _brace_end(text, j)
            heading = text[j + 1 : close - 1]
        else:
            close, heading = j, ""
        start_body = close
        end = marks[i + 1].start() if i + 1 < len(marks) else len(text)
        line = text.count("\n", 0, mark.start()) + 1
        level = _LEVELS[mark.group(1)]
        out.append(Section(rel, line, heading, text[start_body:end], level))
    return out


def block_text(sections: list[Section], index: int) -> str:
    """The section at ``index`` with the text of every subordinate heading (a ``\\paragraph``
    inside a ``\\section`` belongs to it), up to the next heading of the same or a higher level."""
    head = sections[index]
    parts = [head.body]
    for section in sections[index + 1 :]:
        if section.path != head.path or section.level <= head.level:
            break
        parts.append(section.heading + "\n" + section.body)
    return "\n".join(parts)


def _cites_ledger(section: Section, ledger: Ledger) -> bool:
    whole = section.heading + "\n" + section.body
    if ledger.path.name in whole:
        return True
    return any(slug.strip() == ledger.slug for slug in _LEDGER_MACRO.findall(whole))


def check_labels(paper_dir: Path, ledgers: Iterable[Ledger]) -> list[Finding]:
    """R4 (U-005): a section that cites an unratified ledger carries an in-place label; the
    exploratory OCT1 material says "exploratory" in its heading or first sentence.

    The label is ``\\unratified{...}`` in the heading or the first sentence. A partly ratified
    ledger needs it too: a reader must not take its unratified part for the ruled one.
    """
    paper_dir = Path(paper_dir)
    ledgers = tuple(ledgers)
    findings: list[Finding] = []
    for path in _tex_files(paper_dir):
        for section in split_sections(path, paper_dir):
            lead = section.heading + "\n" + section.first_sentence()
            for ledger in ledgers:
                if not _cites_ledger(section, ledger):
                    continue
                if ledger.ratification != "ratified" and "\\unratified" not in lead:
                    findings.append(
                        Finding(
                            "labels",
                            section.path,
                            section.line,
                            f"section {section.heading or '(untitled)'!r} cites {ledger.slug} "
                            f"({ledger.ratification}) with no \\unratified label in its heading "
                            "or first sentence",
                        )
                    )
                if ledger.exploratory and "exploratory" not in lead.casefold():
                    findings.append(
                        Finding(
                            "labels",
                            section.path,
                            section.line,
                            f"section {section.heading or '(untitled)'!r} draws on the "
                            f"exploratory {ledger.slug} and does not say 'exploratory' in its "
                            "heading or first sentence",
                        )
                    )
    return findings


# --------------------------------------------------------------------------- R7 structure

_LIMITATIONS = re.compile(r"limitations", re.IGNORECASE)
#: R7 (revised, approvals row 6): each regulatory determination is Caco-2 or transfected-cell, and
#: the limitations say it is off-tissue (or intestinal). Each tuple is alternatives.
_OFF_TISSUE = (("caco-2", "caco2"), ("transfected",), ("off-tissue", "off tissue", "intestinal"))
#: The scope statement's subjects: the literature, the FDA review documents, the method.
_SCOPE_TERMS = (("literature",), ("fda",), ("method",))
#: ...and what it is not about: lung (P-gp) biology, under a negation.
_SCOPE_NEGATION = re.compile(
    r"\b(?:not|no|nor|never|rather than|instead of|without|beyond|excludes?|outside|"
    r"out of scope)\b",
    re.IGNORECASE,
)
#: ``\newcommand{\claimXValue}{N}`` or ``\newcommand{\claimX}{N subject}``.
_VALUE_DEFINITION = re.compile(
    r"\\(?:re|provide)?(?:newcommand|command)\*?\{?\\(claim[A-Za-z]+?)(Value)?\}?\{\s*([\d,]+)\b"
)


def _load_manifest(paper_dir: Path) -> ClaimsManifest | None:
    path = paper_dir / MANIFEST_PATH
    if not path.is_file():
        return None
    return ClaimsManifest.from_json(path.read_text(encoding="utf-8"))


def _run_counts(
    paper_dir: Path, manifest: ClaimsManifest | None = None
) -> tuple[dict[str, int | None], str] | None:
    """The three run counts: from ``manifest`` when given, else ``data/claims.json``, else the
    ``\\claim<Key>[Value]`` definitions in the paper's ``.tex`` files; ``None`` when none exist."""
    if manifest is None:
        manifest = _load_manifest(paper_dir)
        source = MANIFEST_PATH.as_posix()
    else:
        source = "claims manifest"
    if manifest is not None:
        values = {c.key: c.value for c in manifest.claims}
        return {k: values.get(k) for k in RUN_KEYS}, source
    defined: dict[str, int] = {}
    source = ""
    for path in _tex_files(paper_dir):
        for name, _suffix, value in _VALUE_DEFINITION.findall(path.read_text(encoding="utf-8")):
            defined.setdefault(name, int(value.replace(",", "")))
            source = source or _rel(path, paper_dir)
    wanted = {k: macro_name(k).lstrip("\\") for k in RUN_KEYS}
    if not any(name in defined for name in wanted.values()):
        return None
    return {k: defined.get(name) for k, name in wanted.items()}, source


def _plain(text: str) -> str:
    """Prose with TeX line breaks and ties flattened, for phrase search."""
    return " ".join(text.replace("~", " ").split())


def _is_scope_statement(text: str) -> bool:
    low = _plain(text).casefold()
    if not all(any(t in low for t in terms) for terms in _SCOPE_TERMS):
        return False
    return "lung" in low and "biology" in low and bool(_SCOPE_NEGATION.search(low))


def check_structure(paper_dir: Path, manifest: ClaimsManifest | None = None) -> list[Finding]:
    """R7 (U-007): a limitations section states zero simulation, fit and evaluation runs; the
    scope statement says the claim concerns the literature and the method, not lung biology.

    Revised 2026-12-08 (decision card 85fa7539, approvals row 6): the limitations section also
    states that every regulatory P-gp determination is Caco-2 or transfected-cell (intestinal,
    off-tissue), and the scope statement names the FDA review documents beside the literature.
    The limitations section is any heading naming limitations (with its subordinate headings) or
    a ``limitations.tex`` file. The run counts are read from ``manifest`` (``run_all`` passes the
    one it builds, so the production check always has them), else from the generated manifest or
    claim macros in the paper tree; a non-zero or missing count is a finding.
    """
    paper_dir = Path(paper_dir)
    findings: list[Finding] = []
    files = _tex_files(paper_dir)
    sections = [s for p in files for s in split_sections(p, paper_dir)]

    blocks: list[tuple[str, int | None, str]] = [
        (s.path, s.line, block_text(sections, i))
        for i, s in enumerate(sections)
        if _LIMITATIONS.search(s.heading)
    ]
    for path in files:
        if path.stem.casefold() == "limitations" and not any(
            b[0] == _rel(path, paper_dir) for b in blocks
        ):
            text = "\n".join(
                strip_comment(x) for x in path.read_text(encoding="utf-8").splitlines()
            )
            blocks.append((_rel(path, paper_dir), None, text))
    if not blocks:
        findings.append(Finding("structure", "sections", None, "no limitations section"))
    else:
        text = "\n".join(b[2] for b in blocks)
        where_path, where_line = blocks[0][0], blocks[0][1]
        for key in RUN_KEYS:
            macro = macro_name(key)
            if not re.search(re.escape(macro) + r"(?![A-Za-z])", text):
                findings.append(
                    Finding(
                        "structure",
                        where_path,
                        where_line,
                        f"limitations does not state {key} through {macro}",
                    )
                )
        counts = _run_counts(paper_dir, manifest)
        if counts is not None:
            values, source = counts
            for key in RUN_KEYS:
                if values[key] != 0:
                    findings.append(
                        Finding(
                            "structure",
                            source,
                            None,
                            f"{key} is {values[key]}, not zero: the limitations no longer hold",
                        )
                    )
        flat = _plain(text).casefold()
        for alternatives in _OFF_TISSUE:
            if not any(a in flat for a in alternatives):
                findings.append(
                    Finding(
                        "structure",
                        where_path,
                        where_line,
                        f"limitations does not say {alternatives[0]!r} of the regulatory P-gp "
                        "determinations",
                    )
                )

    paragraphs = [
        para
        for section in sections
        for para in re.split(r"\n\s*\n", section.heading + "\n" + section.body)
    ]
    if not any(_is_scope_statement(para) for para in paragraphs):
        findings.append(
            Finding(
                "structure",
                "sections",
                None,
                "no scope statement limiting the claim to the literature, the FDA review "
                "documents and the method, not lung P-gp biology",
            )
        )
    return findings


# --------------------------------------------------------------------------- R9 protected


def _git(repo_root: Path, *args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        ["git", "-C", str(repo_root), *args],
        capture_output=True,
        text=True,
        check=False,
    )


def _is_protected(path: str) -> bool:
    return any(path == p or (p.endswith("/") and path.startswith(p)) for p in PROTECTED_PATHS)


def _relocated(repo_root: Path, base_commit: str) -> tuple[str, ...]:
    """The old and new folders of every ruled relocation this branch makes, exactly as pinned.

    All of it must hold: the base has the pinned tree at the old folder and nothing at the new
    one, HEAD has the pinned tree at the new folder and nothing at the old one, and neither
    folder has an uncommitted or untracked change.
    """

    def tree(commit: str, folder: str) -> str:
        spec = f"{commit}:{folder.rstrip('/')}"
        return _git(repo_root, "rev-parse", "--verify", "--quiet", spec).stdout.strip()

    exempt: list[str] = []
    for new, (old, pinned, _ruling) in RULED_RELOCATIONS.items():
        trees = (
            tree(base_commit, old),
            tree(base_commit, new),
            tree("HEAD", old),
            tree("HEAD", new),
        )
        status = _git(repo_root, "status", "--porcelain", "--untracked-files=all", "--", old, new)
        clean = status.returncode == 0 and not status.stdout.strip()
        if trees == (pinned, "", "", pinned) and clean:
            exempt += [old, new]
    return tuple(exempt)


def check_protected(repo_root: Path, base: str) -> list[Finding]:
    """R9 (U-009): no path in :data:`PROTECTED_PATHS` differs between ``base`` and ``HEAD``.
    An unresolvable ``base`` is a finding, never a pass.

    Compared against the merge base of ``base`` and ``HEAD`` (what the branch changed), and the
    working tree is included, so an uncommitted or untracked change is a finding too.
    """
    repo_root = Path(repo_root)
    resolved = _git(repo_root, "rev-parse", "--verify", "--quiet", f"{base}^{{commit}}")
    if resolved.returncode != 0 or not resolved.stdout.strip():
        return [Finding("protected", base, None, f"base {base!r} does not resolve to a commit")]
    merge_base = _git(repo_root, "merge-base", resolved.stdout.strip(), "HEAD")
    if merge_base.returncode != 0 or not merge_base.stdout.strip():
        return [Finding("protected", base, None, f"base {base!r} shares no history with HEAD")]
    changed: set[str] = set()
    for args in (
        ("diff", "--name-only", "--no-renames", merge_base.stdout.strip()),
        ("ls-files", "--others", "--exclude-standard"),
    ):
        result = _git(repo_root, *args, "--", *PROTECTED_PATHS)
        if result.returncode != 0:
            return [Finding("protected", base, None, f"git {args[0]} failed: {result.stderr}")]
        changed.update(line.strip() for line in result.stdout.splitlines() if line.strip())
    base_commit = merge_base.stdout.strip()
    findings: list[Finding] = []
    relocated = _relocated(repo_root, base_commit)
    for path in sorted(p for p in changed if _is_protected(p)):
        if path.startswith(relocated):
            continue
        ruled = RULED_TRANSITIONS.get(path)
        if ruled is not None:
            before = _git(repo_root, "rev-parse", "--verify", "--quiet", f"{base_commit}:{path}")
            after = _git(repo_root, "hash-object", "--", path)
            if (before.stdout.strip(), after.stdout.strip()) == ruled[:2]:
                continue
        findings.append(Finding("protected", path, None, f"protected path differs from {base}"))
    return findings


# --------------------------------------------------------------------------- generated


def check_generated(paper_dir: Path, project_root: Path) -> list[Finding]:
    """Every generated file on disk equals what ``generate`` would write now (no stale numbers)."""
    from chipsim.paper.generate import render_all

    paper_dir = Path(paper_dir)
    findings: list[Finding] = []
    for rel, content in render_all(project_root).items():
        path = paper_dir / rel
        if not path.is_file():
            findings.append(Finding("generated", rel.as_posix(), None, "generated file missing"))
        elif path.read_text(encoding="utf-8") != content:
            findings.append(
                Finding(
                    "generated",
                    rel.as_posix(),
                    None,
                    "stale: differs from `python -m chipsim.paper generate`",
                )
            )
    return findings


def run_all(paper_dir: Path, repo_root: Path, base: str) -> list[Finding]:
    """Every check above, in order, over one manifest built from ``repo_root``."""
    from chipsim.paper.claims import build_manifest
    from chipsim.paper.ledgers import LEDGER_DIR, load_ledgers

    paper_dir, repo_root = Path(paper_dir), Path(repo_root)
    project_root = repo_root / "projects" / "lung-on-chipsim"
    manifest = build_manifest(project_root)
    findings: list[Finding] = []
    findings += check_generated(paper_dir, project_root)
    findings += check_numbers(paper_dir, manifest)
    findings += check_references(paper_dir, repo_root)
    findings += check_content(paper_dir)
    findings += check_labels(paper_dir, load_ledgers(repo_root / LEDGER_DIR))
    findings += check_structure(paper_dir, manifest)
    findings += check_protected(repo_root, base)
    return findings
