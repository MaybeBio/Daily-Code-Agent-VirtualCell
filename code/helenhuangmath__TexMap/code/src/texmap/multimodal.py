"""scATAC and bulk-RNA projection for the batch pipeline.

Both modalities go through the same engine as single-cell queries
(:func:`texmap.projection.project`): the profile is scored on the Tex axes and placed on the
REFERENCE atlas by kNN in axis space.

* bulk RNA is expression, so it is scored on the reference scale when the reference has one;
* scATAC gene activity is on a different scale from RNA, so those cells are scaled against
  each other (the result says so, and a small ATAC batch gets a warning).
"""
from __future__ import annotations

import json
from pathlib import Path

from texmap.config import TexMapConfig
from texmap.io import Matrix, read_counts, read_metadata, read_table, write_table
from texmap.projection import ReferenceAtlas, project
from texmap.tex_axes import axis_names


def append_multimodal_projections(
    config: TexMapConfig,
    paths: dict[str, Path],
    integrated_rows: list[dict[str, object]],
    atlas: ReferenceAtlas | None = None,
) -> list[dict[str, object]]:
    """Project optional non-scRNA inputs onto the reference map."""
    additions: list[dict[str, object]] = []
    summaries = []
    if config.scatac.enabled and config.scatac.peaks:
        scatac_rows, scatac_summary = project_scatac(config, paths, atlas)
        additions.extend(scatac_rows)
        summaries.append(scatac_summary)
    if config.bulk_rna.enabled and config.bulk_rna.expression:
        bulk_rows, bulk_summary = project_bulk_rna(config, paths, atlas)
        additions.extend(bulk_rows)
        summaries.append(bulk_summary)
    if summaries:
        summary_path = paths["multimodal"] / "projection_summary.json"
        summary_path.write_text(json.dumps({"modalities": summaries}, indent=2) + "\n", encoding="utf-8")
    return integrated_rows + additions


def project_scatac(
    config: TexMapConfig,
    paths: dict[str, Path],
    atlas: ReferenceAtlas | None,
) -> tuple[list[dict[str, object]], dict[str, object]]:
    peaks = read_counts(config.scatac.peaks, config.scatac.format)
    metadata = read_metadata(config.scatac.metadata)
    links = _read_peak_gene_links(config.scatac.peak_gene_links)
    gene_activity = _peak_counts_to_gene_activity(peaks, links)

    qc_rows = []
    for cell, values in peaks.items():
        row: dict[str, object] = {
            "cell": cell,
            "total_fragments": sum(values.values()),
            "n_accessible_peaks": sum(1 for value in values.values() if value > 0),
            "n_gene_activity_features": len(gene_activity.get(cell, {})),
        }
        row.update(metadata.get(cell, {}))
        qc_rows.append(row)

    genes = sorted({gene for values in gene_activity.values() for gene in values})
    write_table(paths["tables"] / "scatac_qc.csv", qc_rows)
    write_table(paths["tables"] / "scatac_gene_activity.csv", _matrix_to_rows(gene_activity, genes))

    projected, info = _project_profiles_to_reference(
        profiles=gene_activity, source="scATAC_query", atlas=atlas, metadata=metadata,
        method="axis_knn_gene_activity", scaling="query", k=config.analysis.n_neighbors,
    )
    write_table(paths["tables"] / "scatac_projection.csv", projected)
    return projected, {
        "modality": "scATAC",
        "input": str(config.scatac.peaks),
        "n_cells": len(peaks),
        "n_gene_activity_features": len(genes),
        "projection_file": "tables/scatac_projection.csv",
        "qc_file": "tables/scatac_qc.csv",
        "method": "Peak counts were collapsed to gene activity with peak_gene_links, scored on the Tex axes "
                  "(scaled within the ATAC cells) and placed on the reference by kNN in axis space.",
        **info,
    }


def project_bulk_rna(
    config: TexMapConfig,
    paths: dict[str, Path],
    atlas: ReferenceAtlas | None,
) -> tuple[list[dict[str, object]], dict[str, object]]:
    expression = read_counts(config.bulk_rna.expression, config.bulk_rna.format)
    metadata = read_metadata(config.bulk_rna.metadata)

    qc_rows = []
    for sample, values in expression.items():
        row: dict[str, object] = {
            "cell": sample,
            "sample": sample,
            "total_expression": sum(values.values()),
            "n_detected_genes": sum(1 for value in values.values() if value > 0),
        }
        row.update(metadata.get(sample, {}))
        qc_rows.append(row)

    genes = sorted({gene for values in expression.values() for gene in values})
    write_table(paths["tables"] / "bulk_rna_qc.csv", qc_rows)

    projected, info = _project_profiles_to_reference(
        profiles=expression, source="bulkRNA_query", atlas=atlas, metadata=metadata,
        method="axis_knn_log_expression", scaling="auto", k=config.analysis.n_neighbors,
    )
    write_table(paths["tables"] / "bulk_rna_projection.csv", projected)
    return projected, {
        "modality": "bulkRNA",
        "input": str(config.bulk_rna.expression),
        "n_samples": len(expression),
        "n_genes": len(genes),
        "projection_file": "tables/bulk_rna_projection.csv",
        "qc_file": "tables/bulk_rna_qc.csv",
        "method": "Bulk profiles were log-normalized, scored on the Tex axes and placed on the reference "
                  "by kNN in axis space.",
        **info,
    }


def _project_profiles_to_reference(
    profiles: Matrix,
    source: str,
    atlas: ReferenceAtlas | None,
    metadata: dict[str, dict[str, str]],
    method: str,
    scaling: str,
    k: int,
) -> tuple[list[dict[str, object]], dict[str, object]]:
    """Run the shared projection engine and shape its rows for the pipeline tables."""
    if atlas is None or not atlas.has_axes or not profiles:
        return [], {"scaling": None, "warnings": ["No reference atlas with Tex axes; nothing was projected."]}
    result = project(profiles, atlas, None, source=source, k=k, scaling=scaling)
    projected = []
    for cell_row in result["cells"]:
        neighbours = cell_row.get("_neighbours") or []
        row: dict[str, object] = {
            "cell": cell_row["cell"],
            "UMAP1": cell_row["UMAP1"],
            "UMAP2": cell_row["UMAP2"],
            "source": source,
            "predicted_label": cell_row["predicted_label"],
            "matched_reference_cell": neighbours[0] if neighbours else "",
            "shared_features": result["n_marker_genes"],
            "projection_confidence": cell_row["projection_confidence"],
            "projection_method": method,
            "tex_state": cell_row["tex_state"],
        }
        row.update({axis: cell_row[axis] for axis in axis_names()})
        row.update({key: value for key, value in metadata.get(str(cell_row["cell"]), {}).items() if key not in row})
        projected.append(row)
    return projected, {"scaling": result["scaling"], "warnings": result["warnings"]}


def _read_peak_gene_links(path: Path | None) -> dict[str, str]:
    if path is None or not Path(path).exists():
        return {}
    rows = read_table(path)
    links = {}
    for row in rows:
        keys = list(row.keys())
        if not keys:
            continue
        peak_key = "peak" if "peak" in row else keys[0]
        gene_key = "gene" if "gene" in row else keys[min(1, len(keys) - 1)]
        peak = row.get(peak_key, "")
        gene = row.get(gene_key, "")
        if peak and gene:
            links[peak] = gene
    return links


def _peak_counts_to_gene_activity(peaks: Matrix, links: dict[str, str]) -> Matrix:
    activity: Matrix = {}
    for cell, values in peaks.items():
        row: dict[str, float] = {}
        for peak, value in values.items():
            gene = links.get(peak, peak)
            row[gene] = row.get(gene, 0.0) + value
        activity[cell] = row
    return activity


def _matrix_to_rows(matrix: Matrix, columns: list[str]) -> list[dict[str, object]]:
    return [{"cell": cell, **{column: values.get(column, 0.0) for column in columns}} for cell, values in matrix.items()]
