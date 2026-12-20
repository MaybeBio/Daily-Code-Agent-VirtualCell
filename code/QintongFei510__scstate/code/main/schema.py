
"""Input validation and cell-type alignment for scState."""

import csv
from pathlib import Path

import numpy as np
import pandas as pd


class InputError(ValueError):
    """Invalid scState input."""


def _read_csv(path):
    path = Path(path)
    if not path.is_file():
        raise InputError(f"File not found: {path}")

    try:
        with path.open(encoding="utf-8-sig", newline="") as file:
            columns = next(csv.reader(file), [])
        if not columns or any(not c.strip() or c != c.strip() for c in columns):
            raise InputError(f"Invalid column names: {path}")
        if len(columns) != len(set(columns)):
            raise InputError(f"Duplicate column names: {path}")

        df = pd.read_csv(path, encoding="utf-8-sig", dtype=str,
                         keep_default_na=False)
    except (OSError, UnicodeError, csv.Error, pd.errors.ParserError,
            pd.errors.EmptyDataError) as exc:
        raise InputError(f"Cannot read CSV: {path}") from exc

    return df


def read_cell_types(path):
    """Read 36 canonical cell-type names in reference order."""
    df = _read_csv(path)
    if list(df.columns) != ["cell_type"]:
        raise InputError("Cell-type file must have one column: cell_type")

    names = df["cell_type"].tolist()
    if (len(names) != 36 or len(set(names)) != 36
            or any(not name.strip() or name != name.strip() for name in names)):
        raise InputError("Exactly 36 unique, non-empty cell-type names are required")
    if set(names) & {"state_id", "query_id"}:
        raise InputError("Cell-type names cannot be state_id or query_id")

    return names


def _validate_fc(df, cell_types):
    missing = [name for name in cell_types if name not in df.columns]
    if missing:
        raise InputError(f"Missing cell-type columns: {missing}")

    values = df.loc[:, cell_types].apply(
        pd.to_numeric, errors="coerce"
    ).to_numpy(dtype=float)

    if not np.isfinite(values).all() or (values <= 0).any():
        raise InputError("FC values must be finite positive numbers")

    return values


def read_reference(path, cell_types):
    """Read 10 metadata columns followed by 36 cell-type FC columns."""
    df = _read_csv(path)
    if df.empty or len(df.columns) != 46:
        raise InputError("Reference must have 10 metadata columns and 36 FC columns")
    if df.columns[0] != "state_id":
        raise InputError("The first reference column must be state_id")

    metadata = df.columns[:10].tolist()
    fc_columns = df.columns[10:].tolist()
    missing = sorted(set(cell_types) - set(fc_columns))
    extra = sorted(set(fc_columns) - set(cell_types))
    if missing or extra:
        raise InputError(f"Cell-type mismatch. Missing: {missing}; Extra: {extra}")

    if df["state_id"].str.strip().eq("").any() or df["state_id"].duplicated().any():
        raise InputError("state_id must be non-empty and unique")

    df[cell_types] = _validate_fc(df, cell_types)
    return df.loc[:, metadata + cell_types].copy()


def read_query(path, cell_types):
    """Read one query and return (query_id, aligned FC vector)."""
    df = _read_csv(path)
    if len(df) != 1 or "query_id" not in df.columns:
        raise InputError("Query requires query_id and exactly one data row")

    extra = sorted(set(df.columns) - set(cell_types) - {"query_id"})
    if extra:
        raise InputError(f"Unexpected query columns: {extra}")

    query_id = df.iloc[0]["query_id"].strip()
    if not query_id:
        raise InputError("query_id cannot be empty")

    fc = _validate_fc(df, cell_types)[0]
    if np.all(fc == fc[0]):
        raise InputError("Spearman correlation is undefined for constant FC values")

    return query_id, fc
