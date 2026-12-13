from __future__ import annotations

import math
from pathlib import Path

from texmap.agent import write_agent_outputs, write_interpretation
from texmap.benchmark import score_benchmark
from texmap.config import TexMapConfig
from texmap.figures import write_figures
from texmap.foundation_models import write_foundation_model_manifest
from texmap.io import Matrix, ensure_output_dirs, read_counts, read_metadata, read_table, write_table
from texmap.feature_matrix import export_feature_matrix
from texmap.multimodal import append_multimodal_projections
from texmap.pathways import compute_pathway_scores
from texmap.projection import ReferenceAtlas, load_scaling, project
from texmap.report import write_report
from texmap.scalability import write_scalability_plan
from texmap.tex_axes import axis_names, score_tex_axes


class StageError(RuntimeError):
    """A pipeline stage cannot run; the message says what to do."""


def _query_counts(config: TexMapConfig) -> Matrix:
    """Read the query named in the config, honouring its format and orientation."""
    if config.input.counts is None:
        raise StageError(
            "This config has no query (input.counts), so the batch pipeline has nothing to run on. "
            "Use `texmap serve --config ...` to explore the reference, or add input.counts.")
    return read_counts(config.input.counts, config.input.format, config.input.gene_column)


def _need(path: Path, stage: str) -> Path:
    if not path.exists():
        raise StageError(f"{path.name} is missing from {path.parent}; run `texmap {stage}` first "
                         "(or `texmap run` for the whole pipeline).")
    return path


def _filtered_counts(config: TexMapConfig, paths: dict[str, Path]) -> Matrix:
    counts_path = paths["tables"] / "counts_filtered.csv"
    return _rows_to_matrix(read_table(counts_path)) if counts_path.exists() else _query_counts(config)


def _load_atlas(config: TexMapConfig) -> ReferenceAtlas | None:
    if config.reference.embedding and Path(config.reference.embedding).exists():
        return ReferenceAtlas.from_files(config.reference.embedding, config.reference.metadata,
                                         config.reference.label_column)
    return None


def prepare(config: TexMapConfig) -> Path:
    counts = _query_counts(config)
    paths = ensure_output_dirs(config)
    metadata = read_metadata(config.input.metadata)

    qc_rows = []
    keep_cells: list[str] = []
    for cell, values in counts.items():
        total_counts = sum(values.values())
        n_genes = sum(1 for value in values.values() if value > 0)
        row: dict[str, object] = {"cell": cell, "total_counts": total_counts, "n_genes": n_genes}
        row.update(metadata.get(cell, {}))
        qc_rows.append(row)
        if n_genes >= config.analysis.min_genes:
            keep_cells.append(cell)

    genes = sorted({gene for cell in keep_cells for gene, value in counts[cell].items() if value > 0})
    keep_genes = [
        gene for gene in genes
        if sum(1 for cell in keep_cells if counts[cell].get(gene, 0.0) > 0) >= config.analysis.min_cells
    ]
    count_rows = [
        {"cell": cell, **{gene: counts[cell].get(gene, 0.0) for gene in keep_genes}}
        for cell in keep_cells
    ]

    write_table(paths["tables"] / "counts_filtered.csv", count_rows)
    write_table(paths["tables"] / "cell_qc.csv", qc_rows)
    return paths["tables"] / "counts_filtered.csv"


def analyze(config: TexMapConfig) -> Path:
    paths = ensure_output_dirs(config)
    counts = _filtered_counts(config, paths)

    normalized = _normalize(counts, config.analysis.normalize_target_sum)
    hvg = _top_variable_genes(normalized, config.analysis.n_hvg)
    embedding = _two_axis_embedding(normalized, hvg)

    # Continuous exhaustion coordinates (TexMap core idea): score every cell on the
    # interpretable Tex axes, on the reference scale when the reference provides one.
    scaling = load_scaling(config.reference.embedding) if config.reference.embedding else None
    tex = score_tex_axes(normalized, scaling)
    tex_rows = [
        {"cell": cell, **{a: tex[cell][a] for a in axis_names()}, "tex_state": tex[cell]["tex_state"]}
        for cell in normalized
    ]
    write_table(paths["tables"] / "tex_axes.csv", tex_rows)

    write_table(paths["tables"] / "query_embedding.csv", embedding)
    write_table(paths["tables"] / "normalized_hvg_expression.csv", _matrix_to_rows(normalized, hvg))
    write_table(paths["tables"] / "highly_variable_genes.csv", [{"gene": gene} for gene in hvg], index_name="gene")
    return paths["tables"] / "query_embedding.csv"


def integrate(config: TexMapConfig) -> Path:
    """Place the query on the reference with the same axis-space kNN engine as the server."""
    paths = ensure_output_dirs(config)
    query_rows = read_table(_need(paths["tables"] / "query_embedding.csv", "analyze"))
    atlas = _load_atlas(config)

    reference: list[dict[str, object]] = []
    if atlas is not None and atlas.has_axes:
        reference = [
            {"cell": cell, "UMAP1": atlas.coords[cell][0], "UMAP2": atlas.coords[cell][1], "source": "reference"}
            for cell in atlas.cells
        ]
        result = project(_filtered_counts(config, paths), atlas, None, source="query",
                         k=config.analysis.n_neighbors,
                         target_sum=config.analysis.normalize_target_sum)
        keep = ["cell", "UMAP1", "UMAP2", "source", "predicted_label", "projection_confidence",
                *axis_names(), "tex_state"]
        query = [{key: row[key] for key in keep} for row in result["cells"]]
        (paths["logs"] / "projection_warnings.txt").write_text(
            "\n".join([f"scaling: {result['scaling']}", *result["warnings"]]) + "\n", encoding="utf-8")
    else:
        # No usable reference: keep the query's own two summary coordinates, without labels.
        tex_path = paths["tables"] / "tex_axes.csv"
        tex_by_cell = {row["cell"]: row for row in read_table(tex_path)} if tex_path.exists() else {}
        axis_cols = axis_names() + ["tex_state"]
        query = []
        for row in query_rows:
            tex_row = tex_by_cell.get(row["cell"], {})
            query.append({"cell": row["cell"], "UMAP1": _float(row["PC1"]), "UMAP2": _float(row["PC2"]),
                          "source": "query", **{col: tex_row[col] for col in axis_cols if col in tex_row}})

    combined = reference + query
    combined = append_multimodal_projections(config, paths, combined, atlas)
    write_table(paths["tables"] / "integrated_embedding.csv", combined)
    return paths["tables"] / "integrated_embedding.csv"


def pathways(config: TexMapConfig) -> Path:
    paths = ensure_output_dirs(config)
    # Score on every gene of the normalized matrix (not only the HVGs), as the server does.
    expr = _normalize(_filtered_counts(config, paths), config.analysis.normalize_target_sum)
    scores = compute_pathway_scores(expr, config.analysis.pathway_sets)
    write_table(paths["tables"] / "pathway_scores.csv", _matrix_to_rows(scores, sorted(next(iter(scores.values()), {}).keys())))
    return paths["tables"] / "pathway_scores.csv"


def ai(config: TexMapConfig) -> Path:
    paths = ensure_output_dirs(config)
    _need(paths["tables"] / "integrated_embedding.csv", "integrate")
    _need(paths["tables"] / "pathway_scores.csv", "pathways")
    export_feature_matrix(config, paths)
    write_foundation_model_manifest(config, paths)
    score_benchmark(config, paths)
    write_scalability_plan(config, paths)
    write_agent_outputs(config, paths)
    return write_interpretation(config, paths)


def report(config: TexMapConfig) -> Path:
    paths = ensure_output_dirs(config)
    _need(paths["tables"] / "integrated_embedding.csv", "integrate")
    _need(paths["tables"] / "pathway_scores.csv", "pathways")
    if not (paths["agent"] / "interpretation.json").exists():
        ai(config)
    write_figures(paths, layout=config.reference.layout)
    return write_report(config, paths)


def run(config: TexMapConfig) -> Path:
    prepare(config)
    analyze(config)
    integrate(config)
    pathways(config)
    ai(config)
    return report(config)


def _normalize(counts: Matrix, target_sum: float) -> Matrix:
    normalized: Matrix = {}
    for cell, values in counts.items():
        if any(value < 0 for value in values.values()):
            raise ValueError(
                f"Negative value for cell '{cell}': the input must be non-negative counts "
                "(cells as rows, genes as columns), not scaled data or an embedding.")
        total = sum(values.values()) or 1.0
        normalized[cell] = {gene: math.log1p(value / total * target_sum) for gene, value in values.items()}
    return normalized


def _top_variable_genes(matrix: Matrix, n: int) -> list[str]:
    genes = sorted({gene for values in matrix.values() for gene in values})
    variances = []
    for gene in genes:
        vals = [matrix[cell].get(gene, 0.0) for cell in matrix]
        mean = sum(vals) / len(vals) if vals else 0.0
        var = sum((value - mean) ** 2 for value in vals) / len(vals) if vals else 0.0
        variances.append((var, gene))
    variances.sort(reverse=True)
    return [gene for _, gene in variances[: min(n, len(variances))]]


def _two_axis_embedding(matrix: Matrix, genes: list[str]) -> list[dict[str, object]]:
    """Two summary coordinates of the query alone: mean log-expression over the first and the
    second half of the HVG list. They are NOT principal components (the column names PC1/PC2
    are kept for compatibility) and are not used to place cells on a reference."""
    if not genes:
        return [{"cell": cell, "PC1": 0.0, "PC2": 0.0} for cell in matrix]

    split = max(1, len(genes) // 2)
    first, second = genes[:split], genes[split:] or genes[:split]
    rows = []
    for cell, values in matrix.items():
        pc1 = _mean(values.get(gene, 0.0) for gene in first)
        pc2 = _mean(values.get(gene, 0.0) for gene in second)
        rows.append({"cell": cell, "PC1": pc1, "PC2": pc2})
    return rows


def _rows_to_matrix(rows: list[dict[str, str]]) -> Matrix:
    matrix: Matrix = {}
    for row in rows:
        cell = row.get("cell", "")
        matrix[cell] = {key: _float(value) for key, value in row.items() if key != "cell"}
    return matrix


def _matrix_to_rows(matrix: Matrix, columns: list[str]) -> list[dict[str, object]]:
    return [{"cell": cell, **{column: values.get(column, 0.0) for column in columns}} for cell, values in matrix.items()]


def _mean(values) -> float:
    vals = list(values)
    return sum(vals) / len(vals) if vals else 0.0


def _float(value: object) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return 0.0
