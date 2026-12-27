"""Map dataset labels and free-text model answers onto shared coarse classes.

The dataset (GSE125449) uses its own label names (CAF, TAM, TEC ...), while the
model answers with Cell Ontology style names ("fibroblast", "Kupffer cell" ...).
Both are mapped to the coarse classes below before scoring.

The keyword rules are a starting point. After a real run, read the
"raw answers per true class" table written by scripts/03_evaluate.py and extend
the rules for answers that land in OTHER by mistake.
"""

from __future__ import annotations

import re

T_NK = "T/NK cell"
B_CELL = "B/plasma cell"
MYELOID = "myeloid cell"
STROMAL = "fibroblast/stromal"
ENDOTHELIAL = "endothelial cell"
EPITHELIAL = "epithelial/malignant"
OTHER = "other"

COARSE_CLASSES = [T_NK, B_CELL, MYELOID, STROMAL, ENDOTHELIAL, EPITHELIAL]

# Labels in the "Type" column of GSE125449. "unclassified" has no ground truth
# and is dropped before scoring. Malignant and HPC-like (hepatic progenitor
# like) cells are both epithelial, and the model was not trained to separate
# them, so they share one class.
GSE125449_TO_COARSE = {
    "T cell": T_NK,
    "B cell": B_CELL,
    "TAM": MYELOID,
    "CAF": STROMAL,
    "TEC": ENDOTHELIAL,
    "Malignant cell": EPITHELIAL,
    "HPC-like": EPITHELIAL,
}

# Datasets labelled by this project (see reference.py) already use the coarse
# class names, so they map to themselves.
TRUTH_TO_COARSE = {**GSE125449_TO_COARSE, **{name: name for name in COARSE_CLASSES}}

# Checked in order; the first match wins.
_RULES: list[tuple[str, str]] = [
    (r"endotheli", ENDOTHELIAL),
    (
        r"dendritic|macrophage|monocyte|kupffer|myeloid|neutrophil|granulocyte|mast cell|"
        r"phagocyte|microglia",
        MYELOID,
    ),
    (r"\bb[ -]cell|plasma cell|plasmablast", B_CELL),
    (r"\bt[ -]cell|natural killer|\bnk\b|lymphocyte|thymocyte|innate lymphoid", T_NK),
    (r"fibroblast|stellate|pericyte|mural cell|smooth muscle|mesenchym|stromal", STROMAL),
    (
        r"hepatocyte|hepatoblast|cholangiocyte|epitheli|malignant|neoplastic|"
        r"cancer|tumou?r|duct|progenitor|"
        # epithelial cell types of other organs; the 2B model gives these to
        # tumour cells (first seen in the 2026-12-21 run)
        r"enterocyte|acinar|tuft cell|enteroendocrine|goblet|basal cell|glandular cell|pneumocyte|"
        r"mucus secreting|transit amplifying",
        EPITHELIAL,
    ),
]


# Answers that name no lineage. The lenient score credits "progenitor cell" as
# epithelial (the dataset has an "HPC-like", hepatic progenitor like, label);
# the strict score does not.
_NO_LINEAGE = r"^(progenitor|stem|precursor) cell$"


def coarse_from_prediction(answer: str, strict: bool = False) -> str:
    text = answer.lower().strip()
    if strict and re.search(_NO_LINEAGE, text):
        return OTHER
    for pattern, label in _RULES:
        if re.search(pattern, text):
            return label
    return OTHER
