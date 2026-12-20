"""Read one table holding metadata columns and embedding dimensions."""
from importlib.resources import as_file, files

import pandas as pd

from .core import META, BenchError

MAX_CELLS, MAX_DIMS = 100_000, 1024


def read_table(source, compression="infer"):
    """Return (embedding, meta). Every numeric column that is not metadata is a dimension."""
    try:
        df = pd.read_csv(source, compression=compression, nrows=MAX_CELLS + 1)
    except (UnicodeDecodeError, pd.errors.ParserError, pd.errors.EmptyDataError, OSError, EOFError) as e:
        raise BenchError("The file is not a readable CSV or gzipped CSV.") from e
    if len(df) > MAX_CELLS:
        raise BenchError(f"Too many cells; the limit is {MAX_CELLS:,}.")
    missing = [c for c in META if c not in df.columns]
    if missing:
        raise BenchError(f"Missing metadata columns: {', '.join(missing)}")
    dims = df.drop(columns=[*META, "cell_id"], errors="ignore").select_dtypes("number")
    if not 2 <= dims.shape[1] <= MAX_DIMS:
        raise BenchError(f"Expected 2 to {MAX_DIMS} numeric embedding columns, found {dims.shape[1]}.")
    return dims.to_numpy("float32"), df[[c for c in (*META, "cell_id") if c in df.columns]]


def reference_cells() -> pd.DataFrame:
    """The 40,354 reference cells (cell_id, donor, study, label), in the row order an embedding must follow."""
    with as_file(files("bphbench") / "reference" / "cells.csv.gz") as path:
        return pd.read_csv(path)
