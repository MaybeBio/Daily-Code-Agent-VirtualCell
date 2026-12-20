"""The arXiv bundle preflight (U-008).

The bundle itself is built in CI by the repository's generic pipeline
(``scripts/arxiv_package.py`` + ``.github/workflows/arxiv-package.yml``), which discovers any
``arxiv.toml``. This module checks, without TeX, that the paper directory will yield the metadata
the arXiv form needs: title, abstract, authors and categories.
"""

from __future__ import annotations

import tomllib
from dataclasses import dataclass
from pathlib import Path

import yaml

ARXIV_TOML = "arxiv.toml"


@dataclass(frozen=True)
class BundleMetadata:
    """The paste-ready fields the packaging job emits."""

    title: str
    abstract: str
    authors: tuple[str, ...]
    categories: tuple[str, ...]


def _authors(raw: object) -> tuple[str, ...]:
    if isinstance(raw, str):
        return tuple(a.strip() for a in raw.split(",") if a.strip())
    if not isinstance(raw, list):
        return ()
    out: list[str] = []
    for entry in raw:
        if isinstance(entry, dict):
            name = (
                " ".join(
                    str(entry.get(k) or "").strip() for k in ("given-names", "family-names")
                ).strip()
                or str(entry.get("name") or "").strip()
            )
        else:
            name = str(entry).strip()
        if name:
            out.append(name)
    return tuple(out)


def read_metadata(paper_dir: Path) -> BundleMetadata:
    """Resolve the metadata the way the pipeline does (``arxiv.toml``, then its ``citation_cff``);
    raise ``ValueError`` naming every missing field.

    As in ``scripts/arxiv_package.py``: the CFF supplies title, abstract and authors, and a key
    set in ``arxiv.toml`` overrides it. Categories come from ``[categories]`` only.
    """
    paper_dir = Path(paper_dir)
    toml_path = paper_dir / ARXIV_TOML
    if not toml_path.is_file():
        raise ValueError(f"{toml_path}: missing; the packaging workflow would not find the paper")
    cfg = tomllib.loads(toml_path.read_text(encoding="utf-8"))
    problems: list[str] = []
    if not str(cfg.get("root_tex") or "").strip():
        problems.append("root_tex")
    elif not (paper_dir / str(cfg["root_tex"])).is_file():
        problems.append(f"root_tex ({cfg['root_tex']} does not exist)")

    cff: dict = {}
    cff_rel = cfg.get("citation_cff")
    if cff_rel:
        cff_path = (paper_dir / str(cff_rel)).resolve()
        if not cff_path.is_file():
            problems.append(f"citation_cff ({cff_rel} does not exist)")
        else:
            loaded = yaml.safe_load(cff_path.read_text(encoding="utf-8"))
            cff = loaded if isinstance(loaded, dict) else {}

    title = " ".join(str(cfg.get("title", cff.get("title")) or "").split())
    abstract = " ".join(str(cfg.get("abstract", cff.get("abstract")) or "").split())
    authors = _authors(cfg.get("authors", cff.get("authors")))
    cats = cfg.get("categories") or {}
    primary = str(cats.get("primary") or "").strip() if isinstance(cats, dict) else ""
    cross = cats.get("cross_list", []) if isinstance(cats, dict) else []
    if not isinstance(cross, list):
        problems.append("categories.cross_list (not a list)")
        cross = []

    for name, value in (
        ("title", title),
        ("abstract", abstract),
        ("authors", authors),
        ("categories.primary", primary),
    ):
        if not value:
            problems.append(name)
    if problems:
        raise ValueError(f"{paper_dir}: MISSING field(s): {', '.join(problems)}")
    return BundleMetadata(
        title=title,
        abstract=abstract,
        authors=authors,
        categories=(primary, *(str(c).strip() for c in cross)),
    )
