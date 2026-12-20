#!/usr/bin/env python3
"""Build the anonymised supplementary ZIP for a double-blind venue (CONA-206; F42's proposed fix).

    build_supplement.py [--project DIR] [--out build/supplement/supplementary.zip]

The anonymised paper says the code, the run files and the pre-registration are in the anonymised
supplementary material. This script builds that ZIP from the project's files as git's index holds them
(`git ls-files`, `git cat-file`: no `.git` directory, cache, untracked file or unstaged edit goes
in), leaving out the files EXCLUDED names, each with its reason, and adds a README.txt that lists
what is in it and what is left out. In the text files and the file names it replaces what leads to
the named repository, as `\\anonhash` does in the anonymised paper: the repository's commit hashes
(`anoncommit<N>`, the same N for the same commit everywhere), its name (`anonrepo`) and local
home-directory paths (`/anon/`). Members are written in sorted order with a fixed timestamp and
mode, so the same files give the same bytes. It then runs `check.py supplement` on the ZIP: a ZIP that holds the author's
name, e-mail, ORCID, affiliation, GitHub handle, the repository URL, a paper DOI or a `.git`
directory, or is over 100 MB, is deleted and the build fails (exit 1).

This is not an anonymous copy of the repository: nothing is published. The ZIP is a file the
author uploads to the venue with the submission.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import os
import re
import subprocess
import sys
import zipfile
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[2]
TOP = "supplementary"
STAMP = (1980, 1, 1, 0, 0, 0)

# Shipped even though its directory is left out.
KEEP = ("paper/PREREGISTRATION.md",)
# Left out: (path or directory prefix, reason). A prefix ending in "/" is a directory; any other
# entry matches the path itself or any path that starts with it (publish.state matches every
# publish.state*.json).
EXCLUDED: tuple[tuple[str, str], ...] = (
    (
        "CITATION.cff",
        (
            "citation metadata of the named release: the author's name, ORCID, e-mail, "
            "affiliation, the repository URL and the archive DOIs"
        ),
    ),
    (
        "README.md",
        (
            "the named project README: the author's name and the archive DOIs (the ZIP "
            "carries its own README.txt)"
        ),
    ),
    (
        "CHANGELOG.md",
        ("release notes of the named releases: the author, the repository and the archive DOIs"),
    ),
    ("publish.yml", "archive deposit settings of the named release: the author and the repository"),
    ("publish.state", "archive deposit records (publish.state*.json): the paper's DOIs"),
    (
        "paper/",
        (
            "the manuscript sources and the peer-review records: the submission itself is the "
            "anonymised PDF; only paper/PREREGISTRATION.md is shipped"
        ),
    ),
    (
        "docs/",
        (
            "internal design, planning and review notes, not code, run files or the "
            "pre-registration; some name the repository and the archive DOIs"
        ),
    ),
    (
        "scripts/peer_review/",
        ("this submission's own peer-review tooling: it holds the paper's DOIs to check for them"),
    ),
    ("scripts/publish/", "the archive deposit tooling of the named release"),
    (
        "scripts/modal/app_biofm.py",
        (
            "an earlier Modal app no current script imports; it sends the "
            "repository URL as an HTTP referer"
        ),
    ),
    (
        "tests/test_peer_review.py",
        ("tests of the peer-review tooling left out above; they hold the paper's DOIs"),
    ),
    (
        "tests/test_publish_deposit.py",
        ("tests of the deposit tooling left out above; they name the author"),
    ),
    ("tests/fixtures/peer_review/", "fixtures of the peer-review tests left out above"),
    (
        "data/",
        (
            "third-party Perturb-seq data (Adamson et al. 2016), not the author's work; "
            "scripts/fetch_adamson.py downloads it"
        ),
    ),
)


def _reason(path: str) -> str | None:
    if path in KEEP:
        return None
    for prefix, reason in EXCLUDED:
        if path == prefix or path.startswith(prefix):
            return reason
    return None


def select(paths: list[str]) -> tuple[list[str], dict[str, str]]:
    """Split project-relative paths into those shipped (input order) and those left out with
    their reason."""
    kept: list[str] = []
    left: dict[str, str] = {}
    for p in paths:
        r = _reason(p)
        if r is None:
            kept.append(p)
        else:
            left[p] = r
    return kept, left


def licence(project: Path) -> str | None:
    """The licence pyproject.toml declares (`license = "X"` or `license = { text = "X" }`), the
    one the paper names. Read with a pattern: tomllib is not in Python 3.10, which the project
    supports."""
    f = project / "pyproject.toml"
    if not f.is_file():
        return None
    m = re.search(r'^license\s*=\s*(?:\{\s*text\s*=\s*)?"([^"]+)"', f.read_text(), re.MULTILINE)
    return m.group(1).strip() if m and m.group(1).strip() else None


class Scrub:
    """Replaces the repository's identifiers in a text: its commit hashes (full or short, by the
    rule check.commit_tokens uses), its name (in any case, inside identifiers too, so a renamed
    module and its imports stay in step) and home-directory paths."""

    def __init__(self, check, repo_name: str | None, commits: set[str], numbered: dict[str, int]):
        self.check = check
        self.commits = commits
        self.numbered = numbered  # full commit -> N
        self.name_re = re.compile(re.escape(repo_name), re.IGNORECASE) if repo_name else None
        self.path_re = (
            re.compile(
                r"(?:/home|/Users)/[^\s\"'<>]*?/" + re.escape(repo_name) + "/", re.IGNORECASE
            )
            if repo_name
            else None
        )

    def full(self, token: str) -> str:
        return min(c for c in self.commits if c.startswith(token))

    def __call__(self, text: str) -> str:
        for t in sorted(set(self.check.commit_tokens(text, self.commits)), key=len, reverse=True):
            n = self.numbered[self.full(t)]
            text = re.sub(rf"(?<![0-9A-Za-z]){t}(?![0-9A-Za-z])", f"anoncommit{n}", text)
        if self.path_re:
            text = self.path_re.sub("/anon/", text)
        text = self.check.HOME_RE.sub("/home/anon", text)
        if self.name_re:
            text = self.name_re.sub(_same_case, text)
        return text


def _same_case(m: re.Match) -> str:
    w = m.group(0)
    return "anonrepo" if w.islower() else "ANONREPO" if w.isupper() else "AnonRepo"


def _repo_name(project: Path) -> str | None:
    """The repository's name: the last segment of CITATION.cff's repository-code URL."""
    f = project / "CITATION.cff"
    m = (
        re.search(r"^repository-code:\s*\"?([^\"\s]+)", f.read_text(), re.MULTILINE)
        if f.is_file()
        else None
    )
    if not m:
        return None
    seg = [x for x in m.group(1).split("/") if x]
    return seg[-1].removesuffix(".git") if len(seg) >= 4 else None


def _is_text(data: bytes) -> bool:
    if b"\x00" in data:
        return False
    try:
        data.decode("utf-8")
    except UnicodeDecodeError:
        return False
    return True


def _index_files(project: Path) -> dict[str, bytes]:
    """The project's regular files as git's index holds them (path relative to the project)."""
    ls = subprocess.run(
        ["git", "ls-files", "-s", "-z"], cwd=project, capture_output=True, check=True
    ).stdout.decode()
    entries = []
    for rec in ls.split("\0"):
        if not rec:
            continue
        meta, path = rec.split("\t", 1)
        mode, blob, _stage = meta.split()
        if mode in ("100644", "100755"):
            entries.append((path, blob))
    if not entries:
        return {}
    cat = subprocess.run(
        ["git", "cat-file", "--batch"],
        cwd=project,
        input="".join(f"{b}\n" for _, b in entries).encode(),
        capture_output=True,
        check=True,
    ).stdout
    files: dict[str, bytes] = {}
    pos = 0
    for path, blob in entries:
        nl = cat.index(b"\n", pos)
        _sha, kind, size = cat[pos:nl].split()
        assert kind == b"blob", (path, kind)
        start = nl + 1
        files[path] = cat[start : start + int(size)]
        pos = start + int(size) + 1
    return files


def readme(kept: list[str], left: dict[str, str], lic: str | None = None) -> str:
    lines = [
        "Anonymised supplementary material",
        "",
        "The code, the run files and the pre-registration of the submitted paper. Run",
        "`pip install -e .` from this directory (pyproject.toml), then see the scripts under",
        "scripts/; the pre-registration is paper/PREREGISTRATION.md and the run files are under",
        "artifacts/ and configs/runs/.",
        "",
        f"Licence: {lic} (pyproject.toml)." if lic else "Licence: not declared in pyproject.toml.",
        "",
        "For double-blind review, the text files and file names have the identifiers of the",
        "authors' repository replaced: its commit hashes by anoncommit<N> (the same N for the",
        "same commit), its name by anonrepo (in identifiers too, so imports still match), and",
        "local home-directory paths by /anon/.",
        "",
        "Left out, by rule (some tests read files that are left out and do not run from here):",
    ]
    lines += [
        f"- {prefix}: {reason}"
        for prefix, reason in EXCLUDED
        if any(p == prefix or p.startswith(prefix) for p in left)
    ]
    lines += ["", f"{len(kept)} files.", ""]
    return "\n".join(lines)


def _zinfo(name: str) -> zipfile.ZipInfo:
    info = zipfile.ZipInfo(f"{TOP}/{name}", date_time=STAMP)
    info.external_attr = 0o644 << 16
    info.compress_type = zipfile.ZIP_DEFLATED
    return info


def _check_module():
    spec = importlib.util.spec_from_file_location(
        "peer_review_check_for_supplement", PROJECT / "scripts" / "peer_review" / "check.py"
    )
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    try:
        spec.loader.exec_module(mod)
    finally:
        sys.modules.pop(spec.name, None)
    return mod


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--project", type=Path, default=PROJECT)
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args(argv)
    project = args.project.resolve()
    out = (args.out or project / "build" / "supplement" / "supplementary.zip").resolve()

    check = _check_module()
    terms = check.anon_terms(project)
    if "the author's name" not in terms.values():
        print(f"{project / 'CITATION.cff'} names no author; nothing to check against; no ZIP")
        if out.exists():
            out.unlink()
        return 1
    top = subprocess.run(
        ["git", "rev-parse", "--show-toplevel"],
        cwd=project,
        capture_output=True,
        text=True,
        check=False,
    ).stdout.strip()
    commits, why = check.repo_commits(Path(top or project))
    if commits is None:
        print(f"{why}; the commit hashes cannot be replaced; no ZIP")
        if out.exists():
            out.unlink()
        return 1

    files = _index_files(project)
    kept, left = select(sorted(files))
    shipped = {p: files[p] for p in kept}
    seen: set[str] = set()
    for p, data in shipped.items():
        for text in (p, data.decode("utf-8")) if _is_text(data) else (p,):
            for t in check.commit_tokens(text, commits):
                seen.add(min(c for c in commits if c.startswith(t)))
    scrub = Scrub(
        check, _repo_name(project), commits, {c: i for i, c in enumerate(sorted(seen), 1)}
    )
    members = {
        scrub(p): (scrub(d.decode("utf-8")).encode("utf-8") if _is_text(d) else d)
        for p, d in shipped.items()
    }

    out.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(out, "w") as z:
        z.writestr(_zinfo("README.txt"), scrub(readme(kept, left, licence(project))))
        for name in sorted(members):
            z.writestr(_zinfo(name), members[name], compresslevel=9)

    where = os.path.relpath(out)
    errs = check.supplement_violations(out, where, terms, commits)
    print(f"left out ({len(left)} files):")
    for prefix, reason in EXCLUDED:
        n = sum(1 for p in left if p == prefix or p.startswith(prefix))
        if n:
            print(f"  {prefix} ({n} file{'s' if n > 1 else ''}): {reason}")
    if errs:
        out.unlink()
        for e in errs:
            print(e)
        print("the supplementary ZIP is not anonymous; it was deleted")
        return 1
    digest = hashlib.sha256(out.read_bytes()).hexdigest()
    print(f"built {out}: {len(kept)} files, {out.stat().st_size} bytes, sha256 {digest}")
    print("check.py supplement: clean")
    return 0


if __name__ == "__main__":
    sys.exit(main())
