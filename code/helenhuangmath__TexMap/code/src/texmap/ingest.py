"""Build a TexMap reference atlas from REAL data.

`texmap build-reference` turns a real expression matrix (CSV, or .h5ad if anndata is
installed) into the files the explorer/pipeline need:

    reference_embedding.csv   (UMAP-like coords + continuous Tex axes)
    reference_markers.csv     (marker-panel expression, for color-by-gene + GRN)
    reference_metadata.csv    (passthrough cell metadata incl. the label column)
    tex_pathways.tsv          (default exhaustion programs)
    config.yaml               (ready to `texmap serve`)

This is how you replace the synthetic demo atlas with a real T-cell exhaustion dataset
(e.g. one found via the Query CELLxGENE panel). For an .h5ad that carries obsm["X_umap"] the
2-D layout is that embedding; otherwise it is the interpretable Terminality × Exhaustion plane
(plus seeded spread), which is an axis layout and not a UMAP. ``reference_scaling.json`` is
written alongside so queries are scored on the reference scale.
"""
from __future__ import annotations

import random
import sys
from pathlib import Path
from typing import Dict, Optional, Tuple

from texmap.io import Matrix, read_counts, read_metadata, write_table
from texmap.projection import normalize, write_scaling
from texmap.tex_axes import axis_names, fit_scaling, marker_expression, marker_panel, score_tex_axes


def _note(message: str) -> None:
    print(f"[texmap build-reference] {message}", file=sys.stderr)


def _load_counts(counts_path: str) -> Tuple[Matrix, Dict[str, Dict[str, str]], Dict[str, tuple]]:
    """Return (counts, metadata found in the file, 2-D embedding found in the file)."""
    p = Path(counts_path)
    if not p.exists():
        raise FileNotFoundError(f"Counts file not found: {p}")
    if p.suffix.lower() == ".h5ad":
        return _load_h5ad(p)
    fmt = "tsv" if p.suffix.lower() in {".tsv", ".txt"} else "csv"
    return read_counts(p, fmt), {}, {}


def _load_h5ad(path: Path) -> Tuple[Matrix, Dict[str, Dict[str, str]], Dict[str, tuple]]:
    try:
        import anndata  # type: ignore
    except ImportError as exc:  # pragma: no cover - optional dependency
        raise SystemExit("Reading .h5ad requires `pip install anndata`. "
                         "Alternatively export your matrix to CSV (cells as rows).") from exc
    adata = anndata.read_h5ad(path)
    if "counts" in adata.layers:
        X = adata.layers["counts"]
        _note("using layers['counts'] as the count matrix")
    else:
        X = adata.X
    genes = [str(g) for g in adata.var_names]
    cells = [str(c) for c in adata.obs_names]
    sparse = hasattr(X, "tocsr")
    if sparse:
        X = X.tocsr()
    matrix: Matrix = {}
    non_integer = False
    for i, cell in enumerate(cells):
        if sparse:  # one row at a time: never densify the whole matrix
            row = X.getrow(i)
            vals = {genes[j]: float(v) for j, v in zip(row.indices, row.data) if v != 0}
        else:
            vals = {genes[j]: float(v) for j, v in enumerate(X[i]) if v != 0}
        if not non_integer and any(v != int(v) for v in list(vals.values())[:200]):
            non_integer = True
        matrix[cell] = vals
    if non_integer:
        _note("WARNING: the matrix holds non-integer values, so it does not look like raw counts. "
              "TexMap normalises and log-transforms its input; supply raw counts "
              "(for example in layers['counts']) for correct scores.")
    metadata = {cell: {str(col): str(adata.obs[col].iloc[i]) for col in adata.obs.columns}
                for i, cell in enumerate(cells)}
    embedding: Dict[str, tuple] = {}
    if "X_umap" in adata.obsm:
        um = adata.obsm["X_umap"]
        embedding = {cell: (float(um[i][0]), float(um[i][1])) for i, cell in enumerate(cells)}
    return matrix, metadata, embedding


def build_reference(counts_path: str, out_dir: Path,
                    metadata_path: Optional[str] = None,
                    label_column: Optional[str] = None,
                    seed: int = 13) -> Path:
    """Build a reference. `label_column=None` means "cell_type if present, else the derived
    tex_state"; a column that is named explicitly must exist or the build stops."""
    out_dir = Path(out_dir)
    rng = random.Random(seed)

    counts, file_metadata, file_embedding = _load_counts(counts_path)
    if not counts:
        raise SystemExit("No cells parsed from the counts matrix.")
    metadata = dict(file_metadata)
    if metadata_path:
        for cell, row in read_metadata(metadata_path).items():   # an explicit file wins over .obs
            metadata[cell] = {**metadata.get(cell, {}), **row}

    available = {col for row in metadata.values() for col in row}
    requested = label_column
    label_column = label_column or "cell_type"
    if label_column not in available:
        if requested:
            raise SystemExit(
                f"Label column '{requested}' was not found in the metadata "
                f"(available: {', '.join(sorted(available)) or 'none'}). "
                "Name an existing column, or omit --label-column to use TexMap's derived tex_state.")
        _note(f"no '{label_column}' column in the metadata; labels are TexMap's derived tex_state")

    normalized = normalize(counts)
    scaling = fit_scaling(normalized)
    axes = score_tex_axes(normalized, scaling)
    layout = "user_embedding" if file_embedding else "axis_layout"
    if file_embedding:
        _note("using obsm['X_umap'] from the .h5ad as the 2-D layout")

    names = axis_names()
    embedding_rows = []
    meta_rows = []
    for cell in normalized:
        a = axes[cell]
        if file_embedding:
            u1, u2 = file_embedding[cell]
        else:
            u1 = 9.0 * a["Terminality"] - 4.5 + rng.uniform(-0.4, 0.4)
            u2 = 6.0 * a["Exhaustion"] - 3.0 + (2.0 * a["Proliferation"]) + rng.uniform(-0.4, 0.4)
        embedding_rows.append({"cell": cell, "UMAP1": round(u1, 4), "UMAP2": round(u2, 4),
                               **{ax: a[ax] for ax in names}})
        meta = dict(metadata.get(cell, {}))
        meta.setdefault(label_column, a["tex_state"])  # derived state where no label exists
        meta.setdefault("tex_state", a["tex_state"])
        meta_rows.append({"cell": cell, **meta})

    out_dir.mkdir(parents=True, exist_ok=True)
    write_table(out_dir / "reference_embedding.csv", embedding_rows)
    write_table(out_dir / "reference_metadata.csv", meta_rows)
    write_scaling(out_dir, scaling)

    panel = marker_panel()
    me = marker_expression(normalized, panel)
    write_table(out_dir / "reference_markers.csv", [{"cell": c, **me[c]} for c in normalized])

    _write_default_pathways(out_dir / "tex_pathways.tsv")
    _write_config(out_dir, label_column, layout)
    return out_dir / "config.yaml"


def _write_default_pathways(path: Path) -> None:
    from texmap.demo import _write_pathways
    _write_pathways(path)


def _write_config(out_dir: Path, label_column: str, layout: str = "axis_layout") -> None:
    # No input.counts: this config is for `texmap serve`. Add a query under `input:` to use
    # the batch pipeline (`texmap run`).
    cfg = f"""# TexMap reference built from real data via `texmap build-reference`.
# To run the batch pipeline, add a query:
#   input:
#     counts: my_query_counts.csv
reference:
  embedding: reference_embedding.csv
  metadata: reference_metadata.csv
  label_column: {label_column}
  layout: {layout}

analysis:
  pathway_sets: tex_pathways.tsv

output:
  directory: ../../outputs/custom_reference
  project_name: TexMap custom reference
"""
    (out_dir / "config.yaml").write_text(cfg, encoding="utf-8")
