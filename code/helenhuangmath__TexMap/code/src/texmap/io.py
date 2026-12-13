from __future__ import annotations

import csv
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from texmap.config import TexMapConfig


Matrix = dict[str, dict[str, float]]
Table = dict[str, dict[str, str]]


def read_counts(path: str | Path, fmt: str = "csv", gene_column: str | None = None) -> Matrix:
    """Read a counts matrix.

    Default layout: cells as rows, genes as columns (first column = cell id). With
    `gene_column` set, the file is genes as rows: that column holds the gene names and every
    other column is one cell.
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Counts file not found: {path}")
    delimiter = "," if fmt == "csv" else "\t"
    if gene_column:
        return _read_counts_genes_as_rows(path, delimiter, gene_column)
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        if not reader.fieldnames:
            return {}
        cell_col = reader.fieldnames[0]
        matrix: Matrix = {}
        for row in reader:
            cell = str(row[cell_col])
            matrix[cell] = {
                gene: _float(row.get(gene, "0"))
                for gene in reader.fieldnames[1:]
            }
    return matrix


def _read_counts_genes_as_rows(path: Path, delimiter: str, gene_column: str) -> Matrix:
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        fields = reader.fieldnames or []
        if gene_column not in fields:
            raise ValueError(f"gene_column '{gene_column}' is not a column of {path.name} "
                             f"(columns start with: {', '.join(fields[:5])}).")
        cells = [f for f in fields if f != gene_column]
        matrix: Matrix = {cell: {} for cell in cells}
        for row in reader:
            gene = str(row[gene_column])
            for cell in cells:
                matrix[cell][gene] = _float(row.get(cell, "0"))
    return matrix


def transpose(matrix: Matrix) -> Matrix:
    """Swap rows and columns (genes-as-rows <-> cells-as-rows)."""
    out: Matrix = {}
    for row_name, values in matrix.items():
        for col_name, value in values.items():
            out.setdefault(col_name, {})[row_name] = value
    return out


def read_metadata(path: str | Path | None) -> Table:
    if path is None:
        return {}
    path = Path(path)
    delimiter = "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        if not reader.fieldnames:
            return {}
        cell_col = reader.fieldnames[0]
        return {str(row[cell_col]): {k: v for k, v in row.items() if k != cell_col} for row in reader}


def ensure_output_dirs(config: "TexMapConfig") -> dict[str, Path]:
    root = Path(config.output.directory)
    paths = {
        "root": root,
        "tables": root / "tables",
        "figures": root / "figures",
        "web": root / "web",
        "logs": root / "logs",
        "agent": root / "agent",
        "feature_matrix": root / "feature_matrix",
        "foundation_models": root / "foundation_models",
        "benchmark": root / "benchmark",
        "scalability": root / "scalability",
        "multimodal": root / "multimodal",
    }
    for path in paths.values():
        path.mkdir(parents=True, exist_ok=True)
    return paths


def write_table(path: str | Path, rows: list[dict[str, object]], index_name: str = "cell") -> None:
    path = Path(path)
    fieldnames: list[str] = [index_name]
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def read_table(path: str | Path) -> list[dict[str, str]]:
    with Path(path).open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def _float(value: str | None) -> float:
    try:
        return float(value or 0)
    except ValueError:
        return 0.0
