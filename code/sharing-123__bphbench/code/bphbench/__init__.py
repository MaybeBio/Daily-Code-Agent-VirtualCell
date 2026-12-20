"""Donor-disjoint evaluation of single-cell representations."""
from .core import BenchError, evaluate
from .io import read_table, reference_cells

__version__ = "0.1.1"
__all__ = ["BenchError", "evaluate", "read_table", "reference_cells", "__version__"]
