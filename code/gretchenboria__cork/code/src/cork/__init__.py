"""Cork M0b CPU-side spike package for CellGemma replication and provocation phenotyping."""

__version__ = "0.1.0"
PINNED_CELLGEMMA_REPO = "google/cellgemma-e4b"
PINNED_CELLGEMMA_SHA = "6212145e0131d3744171739ea5232afc6aaa7c76"

MANDATORY_DISCLAIMER_BANNER = (
    "RESEARCH USE ONLY — NOT FOR CLINICAL USE: CellGemma and Cork outputs are strictly for "
    "research and study/product design. They must not be used for clinical diagnosis, patient "
    "care, individual risk estimation, or medical decision-making. All biological hypotheses "
    "and candidate interventions require independent validation in a qualified laboratory. "
    f"Attribution: Google DeepMind CellGemma ({PINNED_CELLGEMMA_REPO} @ {PINNED_CELLGEMMA_SHA}, Apache-2.0)."
)
