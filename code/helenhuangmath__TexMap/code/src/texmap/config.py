from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any


@dataclass
class InputConfig:
    counts: Path | None = None   # optional: a serve-only config has a reference and no query
    metadata: Path | None = None
    format: str = "csv"
    gene_column: str | None = None


@dataclass
class ReferenceConfig:
    embedding: Path | None = None
    metadata: Path | None = None
    label_column: str = "cell_type"
    layout: str = "axis_layout"   # "axis_layout" (computed from the Tex axes) or "user_embedding" (e.g. a real UMAP)
    synthetic: bool = False       # True for the generated demo atlas


@dataclass
class AnalysisConfig:
    min_genes: int = 0
    min_cells: int = 0
    normalize_target_sum: float = 10_000.0
    n_hvg: int = 2_000
    n_neighbors: int = 8   # k of the kNN projection onto the reference
    pathway_sets: Path | None = None


@dataclass
class ScATACConfig:
    peaks: Path | None = None
    metadata: Path | None = None
    peak_gene_links: Path | None = None
    format: str = "csv"
    enabled: bool = False


@dataclass
class BulkRNAConfig:
    expression: Path | None = None
    metadata: Path | None = None
    format: str = "csv"
    enabled: bool = False


@dataclass
class OutputConfig:
    directory: Path = Path("outputs/texmap_run")
    project_name: str = "TexMap project"


@dataclass
class TexMapConfig:
    input: InputConfig = field(default_factory=InputConfig)
    reference: ReferenceConfig = field(default_factory=ReferenceConfig)
    analysis: AnalysisConfig = field(default_factory=AnalysisConfig)
    scatac: ScATACConfig = field(default_factory=ScATACConfig)
    bulk_rna: BulkRNAConfig = field(default_factory=BulkRNAConfig)
    output: OutputConfig = field(default_factory=OutputConfig)


def _resolve(base: Path, value: Any) -> Any:
    if value is None or isinstance(value, (int, float, bool)):
        return value
    path = Path(value)
    return path if path.is_absolute() else (base / path).resolve()


def load_config(path: str | Path) -> TexMapConfig:
    """Load a TexMap YAML configuration and resolve relative paths."""
    config_path = Path(path).resolve()
    base = config_path.parent
    with config_path.open("r", encoding="utf-8") as handle:
        raw = _load_yaml(handle.read())

    input_raw = raw.get("input") or {}
    reference_raw = raw.get("reference") or {}
    analysis_raw = raw.get("analysis") or {}
    scatac_raw = raw.get("scatac") or {}
    bulk_rna_raw = raw.get("bulk_rna") or {}
    output_raw = raw.get("output") or {}
    if "counts" not in input_raw and "embedding" not in reference_raw:
        raise ValueError("Config needs input.counts (a query) and/or reference.embedding (an atlas).")
    for unused in ("n_pcs", "random_state"):
        if unused in analysis_raw:
            warnings.warn(f"analysis.{unused} is not used by TexMap and is ignored.", stacklevel=2)

    return TexMapConfig(
        input=InputConfig(
            counts=_resolve(base, input_raw.get("counts")),
            metadata=_resolve(base, input_raw.get("metadata")),
            format=input_raw.get("format", "csv"),
            gene_column=input_raw.get("gene_column"),
        ),
        reference=ReferenceConfig(
            embedding=_resolve(base, reference_raw.get("embedding")),
            metadata=_resolve(base, reference_raw.get("metadata")),
            label_column=reference_raw.get("label_column", "cell_type"),
            layout=str(reference_raw.get("layout", "axis_layout")),
            synthetic=bool(reference_raw.get("synthetic", False)),
        ),
        analysis=AnalysisConfig(
            min_genes=int(analysis_raw.get("min_genes", 0)),
            min_cells=int(analysis_raw.get("min_cells", 0)),
            normalize_target_sum=float(analysis_raw.get("normalize_target_sum", 10_000.0)),
            n_hvg=int(analysis_raw.get("n_hvg", 2_000)),
            n_neighbors=int(analysis_raw.get("n_neighbors", 8)),
            pathway_sets=_resolve(base, analysis_raw.get("pathway_sets")),
        ),
        scatac=ScATACConfig(
            peaks=_resolve(base, scatac_raw.get("peaks")),
            metadata=_resolve(base, scatac_raw.get("metadata")),
            peak_gene_links=_resolve(base, scatac_raw.get("peak_gene_links")),
            format=scatac_raw.get("format", "csv"),
            enabled=bool(scatac_raw.get("enabled", bool(scatac_raw.get("peaks")))),
        ),
        bulk_rna=BulkRNAConfig(
            expression=_resolve(base, bulk_rna_raw.get("expression")),
            metadata=_resolve(base, bulk_rna_raw.get("metadata")),
            format=bulk_rna_raw.get("format", "csv"),
            enabled=bool(bulk_rna_raw.get("enabled", bool(bulk_rna_raw.get("expression")))),
        ),
        output=OutputConfig(
            directory=_resolve(base, output_raw.get("directory", "outputs/texmap_run")),
            project_name=output_raw.get("project_name", "TexMap project"),
        ),
    )


def _load_yaml(text: str) -> dict[str, Any]:
    try:
        import yaml  # type: ignore

        return yaml.safe_load(text) or {}
    except ModuleNotFoundError:
        return _load_simple_yaml(text)


def _load_simple_yaml(text: str) -> dict[str, Any]:
    """Parse the small nested key/value YAML subset used by TexMap examples."""
    root: dict[str, Any] = {}
    stack: list[tuple[int, dict[str, Any]]] = [(-1, root)]
    for raw_line in text.splitlines():
        if not raw_line.strip() or raw_line.lstrip().startswith("#"):
            continue
        indent = len(raw_line) - len(raw_line.lstrip(" "))
        key, _, value = raw_line.strip().partition(":")
        while stack and indent <= stack[-1][0]:
            stack.pop()
        parent = stack[-1][1]
        if _strip_comment(value.strip()) == "":
            child: dict[str, Any] = {}
            parent[key] = child
            stack.append((indent, child))
        else:
            parent[key] = _parse_scalar(value.strip())
    return root


def _strip_comment(value: str) -> str:
    """Drop a trailing ` # comment` that is outside quotes (as YAML does)."""
    quote = None
    for i, ch in enumerate(value):
        if quote:
            if ch == quote:
                quote = None
        elif ch in "'\"":
            quote = ch
        elif ch == "#" and (i == 0 or value[i - 1] in " \t"):
            return value[:i].rstrip()
    return value


def _parse_scalar(value: str) -> Any:
    value = _strip_comment(value).strip().strip("'\"")
    lowered = value.lower()
    if lowered in {"true", "false"}:
        return lowered == "true"
    try:
        return int(value)
    except ValueError:
        pass
    try:
        return float(value)
    except ValueError:
        return value
