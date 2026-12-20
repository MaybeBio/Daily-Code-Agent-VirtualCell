"""``python -m chipsim.paper {claims,generate,check,deposit-render,deposit-stage}``."""

from __future__ import annotations

import argparse
import subprocess
import sys
from collections.abc import Sequence
from pathlib import Path

#: The module directory (``projects/lung-on-chipsim``).
PROJECT_ROOT = Path(__file__).resolve().parents[2]


def _default_repo_root() -> Path:
    out = subprocess.run(
        ["git", "-C", str(PROJECT_ROOT), "rev-parse", "--show-toplevel"],
        capture_output=True,
        text=True,
        check=False,
    )
    return Path(out.stdout.strip()) if out.returncode == 0 else PROJECT_ROOT.parents[1]


def build_parser() -> argparse.ArgumentParser:
    """The subcommands and their options: ``claims``/``generate``/``check`` (``--paper-dir``,
    ``--repo-root``, ``--base``) and ``deposit-render``/``deposit-stage`` (``--repo-root``)."""
    parser = argparse.ArgumentParser(
        prog="python -m chipsim.paper",
        description="Claims manifest, generated tables and figures, and the paper checks.",
    )
    sub = parser.add_subparsers(dest="command", required=True)
    for name, help_text in (
        ("claims", "derive the claims manifest and write paper/data/claims.json"),
        ("generate", "write the manifest, claim macros, tables and figures"),
        ("check", "run every paper check; exit 1 when any reports a finding"),
    ):
        p = sub.add_parser(name, help=help_text)
        p.add_argument("--paper-dir", type=Path, default=PROJECT_ROOT / "paper")
        p.add_argument("--repo-root", type=Path, default=None)
        if name == "check":
            p.add_argument(
                "--base",
                default="origin/main",
                help="the branch base the protected-files guard compares against",
            )
    render = sub.add_parser(
        "deposit-render", help="write publish.yml (the archive deposit config) from CITATION.cff"
    )
    render.add_argument("--repo-root", type=Path, default=None)
    render.add_argument("--check", action="store_true", help="exit 1 if publish.yml differs")
    stage = sub.add_parser(
        "deposit-stage", help="stage the deposit's files under build/deposit/ from a CI artifact"
    )
    stage.add_argument("--repo-root", type=Path, default=None)
    stage.add_argument(
        "--ci-artifact",
        type=Path,
        required=True,
        help="a downloaded arxiv-package artifact (paper.pdf and the arXiv tarball)",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    """Exit 0 on success, 1 when a check reports findings (each printed), 2 on usage error."""
    try:
        ns = build_parser().parse_args(argv)
    except SystemExit as exc:
        return int(exc.code or 0) if exc.code in (0, None) else 2
    repo_root = (ns.repo_root or _default_repo_root()).resolve()
    project_root = repo_root / "projects" / "lung-on-chipsim"

    if ns.command == "deposit-render":
        from chipsim.paper.deposit import render_publish_yml

        target = project_root / "publish.yml"
        text = render_publish_yml(project_root, repo_root)
        if ns.check:
            same = target.is_file() and target.read_text(encoding="utf-8") == text
            print(
                "publish.yml: up to date" if same else "publish.yml: DRIFTED, rerun deposit-render"
            )
            return 0 if same else 1
        target.write_text(text, encoding="utf-8")
        print(target)
        return 0
    if ns.command == "deposit-stage":
        from chipsim.paper.deposit import STAGE_DIR_REL, stage

        try:
            staged = stage(project_root, repo_root, ns.ci_artifact, repo_root / STAGE_DIR_REL)
        except ValueError as exc:
            print(f"deposit-stage: {exc}", file=sys.stderr)
            return 1
        for path in staged:
            print(path)
        return 0

    paper_dir = ns.paper_dir.resolve()

    if ns.command == "claims":
        from chipsim.paper.claims import build_manifest, write_manifest
        from chipsim.paper.generate import CLAIMS_JSON

        print(write_manifest(build_manifest(project_root), paper_dir / CLAIMS_JSON))
        return 0
    if ns.command == "generate":
        from chipsim.paper.generate import generate

        for path in generate(project_root, paper_dir):
            print(path)
        return 0

    from chipsim.paper.checks import run_all

    findings = run_all(paper_dir, repo_root, ns.base)
    for finding in findings:
        print(finding, file=sys.stderr)
    print(f"{len(findings)} finding(s)" if findings else "paper check: PASS")
    return 1 if findings else 0
