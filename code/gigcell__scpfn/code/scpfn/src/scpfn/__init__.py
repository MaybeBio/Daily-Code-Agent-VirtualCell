"""scpfn: CellPFN, a prior-data fitted network for few-shot single-cell inference."""

__version__ = "1.0.0"

from .classifier import CellPFNClassifier, annotate
from .model import CellPFN, load_checkpoint, save_release

__all__ = [
    "CellPFN",
    "CellPFNClassifier",
    "__version__",
    "annotate",
    "load_checkpoint",
    "save_release",
]
