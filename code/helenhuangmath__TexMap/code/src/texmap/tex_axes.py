"""Continuous T-cell exhaustion coordinate scoring.

This is TexMap's core idea (see note.txt): instead of forcing every dataset into
discrete cluster labels (Tpex / Tex-int / Tex-term), we place each cell on a small
set of continuous, interpretable biological axes. These axes are computed from
curated marker programs and are deliberately model-agnostic so they can later be
swapped for foundation-model latent dimensions without changing the rest of the
stack.

Axes (each scaled roughly 0..1 across the input):

* Exhaustion      Memory  <->  Exhaustion   (inhibitory receptor / TOX program)
* Stemness        Differentiated <-> Stem/progenitor (TCF7 / SELL / IL7R)
* Terminality     Plastic <-> Terminal     (terminal effector / co-inhibition load)
* Cytotoxicity    Quiescent <-> Cytotoxic  (GZMB / PRF1 / IFNG)
* Proliferation   Resting <-> Proliferative (MKI67 / TOP2A)
* ChromatinFixation Open <-> Locked         (RNA proxy for epigenetic fixation)
"""
from __future__ import annotations

import math
from typing import Dict, List, Optional

from texmap.io import Matrix

# Curated, literature-derived marker programs for CD8 T-cell exhaustion biology.
# `up` genes push the score toward 1, `down` genes push it toward 0.
TEX_AXES: Dict[str, Dict[str, List[str]]] = {
    "Exhaustion": {
        "up": ["PDCD1", "HAVCR2", "LAG3", "TIGIT", "CTLA4", "TOX", "ENTPD1", "CD160", "BATF"],
        "down": ["IL7R", "CCR7", "TCF7", "SELL"],
    },
    "Stemness": {
        "up": ["TCF7", "SELL", "IL7R", "CCR7", "BACH2", "LEF1", "SLAMF6"],
        "down": ["GZMB", "HAVCR2", "ENTPD1", "PRDM1"],
    },
    "Terminality": {
        "up": ["GZMB", "PRF1", "HAVCR2", "ENTPD1", "KLRG1", "CX3CR1", "PRDM1", "TBX21"],
        "down": ["TCF7", "SLAMF6", "IL7R"],
    },
    "Cytotoxicity": {
        "up": ["GZMB", "GZMK", "PRF1", "GNLY", "NKG7", "IFNG", "KLRD1"],
        "down": [],
    },
    "Proliferation": {
        "up": ["MKI67", "TOP2A", "PCNA", "BIRC5", "CDK1", "STMN1"],
        "down": [],
    },
    "ChromatinFixation": {
        # RNA proxy for epigenetic fixation (no ATAC input is used for this axis).
        "up": ["TOX", "NR4A1", "NR4A2", "NR4A3", "EGR2", "IKZF2", "DNMT3A"],
        "down": ["TCF7", "BACH2"],
    },
}

# Discrete state names derived from axis coordinates, for users who still want a label.
def assign_tex_state(axes: Dict[str, float]) -> str:
    exhaustion = axes.get("Exhaustion", 0.0)
    stemness = axes.get("Stemness", 0.0)
    terminality = axes.get("Terminality", 0.0)
    proliferation = axes.get("Proliferation", 0.0)
    if exhaustion < 0.35:
        if stemness > 0.55:
            return "Naive/Memory"
        return "Effector"
    # exhausted compartment
    if stemness > 0.5 and terminality < 0.5:
        return "Tpex (progenitor exhausted)"
    if proliferation > 0.6 and terminality < 0.6:
        return "Tex-proliferating"
    if terminality > 0.6:
        return "Tex-terminal"
    return "Tex-intermediate"


def _resolve(genes: List[str], available_upper: Dict[str, str]) -> List[str]:
    return [available_upper[g.upper()] for g in genes if g.upper() in available_upper]


def _panel_upper() -> List[str]:
    return sorted({g.upper() for axis in TEX_AXES.values() for direction in axis.values() for g in direction})


def _raw_scores(expression: Matrix, gene_stats: Dict[str, List[float]]) -> Dict[str, Dict[str, float]]:
    """Unscaled axis scores: mean z of the `up` genes minus mean z of the `down` genes.

    `gene_stats` maps UPPER-CASE gene -> [mean, sd]. Only genes that are both in `gene_stats`
    and present somewhere in `expression` are used, so an unmeasured gene is left out of the
    mean instead of being read as zero expression.
    """
    available_upper = {g.upper(): g for vals in expression.values() for g in vals}
    usable = {u: available_upper[u] for u in gene_stats if u in available_upper}
    raw: Dict[str, Dict[str, float]] = {cell: {} for cell in expression}
    for axis_name, programs in TEX_AXES.items():
        up = [g.upper() for g in programs["up"] if g.upper() in usable]
        down = [g.upper() for g in programs["down"] if g.upper() in usable]
        for cell, vals in expression.items():
            def z(u: str) -> float:
                mean, sd = gene_stats[u]
                return (vals.get(usable[u], 0.0) - mean) / (sd or 1.0)
            up_score = sum(z(u) for u in up) / len(up) if up else 0.0
            down_score = sum(z(u) for u in down) / len(down) if down else 0.0
            raw[cell][axis_name] = up_score - down_score
    return raw


def fit_scaling(expression: Matrix) -> dict:
    """Learn the scaling of a reference: per-gene mean/sd and per-axis raw min/max.

    Store the result next to the reference (``reference_scaling.json``) and pass it to
    :func:`score_tex_axes` so that a query is scored on the reference scale and a cell's
    coordinates no longer depend on which other cells were uploaded with it.
    """
    cells = list(expression)
    available_upper = {g.upper(): g for vals in expression.values() for g in vals}
    gene_stats: Dict[str, List[float]] = {}
    for upper in _panel_upper():
        gene = available_upper.get(upper)
        if gene is None:
            continue
        vals = [expression[c].get(gene, 0.0) for c in cells]
        mean = sum(vals) / len(vals) if vals else 0.0
        var = sum((v - mean) ** 2 for v in vals) / len(vals) if vals else 0.0
        gene_stats[upper] = [mean, math.sqrt(var) or 1.0]
    raw = _raw_scores(expression, gene_stats)
    axes: Dict[str, List[float]] = {}
    for axis_name in TEX_AXES:
        vals = [raw[c][axis_name] for c in cells]
        axes[axis_name] = [min(vals), max(vals)] if vals else [0.0, 1.0]
    return {"genes": gene_stats, "axes": axes, "n_cells": len(cells)}


def matched_markers(expression: Matrix, scaling: Optional[dict] = None) -> List[str]:
    """Marker-panel genes (upper case) that the matrix actually contains."""
    available = {g.upper() for vals in expression.values() for g in vals}
    panel = set(scaling["genes"]) if scaling else set(_panel_upper())
    return sorted(panel & available)


def score_tex_axes(expression: Matrix, scaling: Optional[dict] = None) -> Dict[str, Dict[str, float]]:
    """Score every cell on the continuous exhaustion axes.

    `expression` is a (log-)normalized cell x gene matrix. Returns cell -> {axis: score} plus
    a derived discrete `tex_state`.

    Without `scaling` the matrix is scaled against itself (z-score per gene, min-max per
    axis), which is right for building a reference. With `scaling` (from :func:`fit_scaling`
    on a reference) the reference's gene means/sds and axis ranges are applied and the result
    is clipped to 0..1, so query scores are on the reference scale.
    """
    if not expression:
        return {}
    clip = scaling is not None
    scaling = scaling or fit_scaling(expression)
    raw = _raw_scores(expression, scaling["genes"])

    scaled: Dict[str, Dict[str, float]] = {cell: {} for cell in expression}
    for axis_name in TEX_AXES:
        lo, hi = scaling["axes"].get(axis_name, [0.0, 1.0])
        span = (hi - lo) or 1.0
        for cell in expression:
            value = (raw[cell][axis_name] - lo) / span
            if clip:
                value = min(1.0, max(0.0, value))
            scaled[cell][axis_name] = round(value, 4)

    for cell in expression:
        scaled[cell]["tex_state"] = assign_tex_state(scaled[cell])
    return scaled


def axis_names() -> List[str]:
    return list(TEX_AXES.keys())


def marker_panel() -> List[str]:
    """Curated CD8-exhaustion marker genes, for cellxgene-style color-by-gene."""
    genes = []
    for axis in TEX_AXES.values():
        for direction in axis.values():
            for g in direction:
                if g not in genes:
                    genes.append(g)
    return sorted(genes)


def marker_expression(normalized: Matrix, genes: List[str]) -> Dict[str, Dict[str, float]]:
    """Extract (rounded) normalized expression for a marker panel, per cell."""
    upper = {g.upper(): g for vals in normalized.values() for g in vals}
    out: Dict[str, Dict[str, float]] = {}
    for cell, vals in normalized.items():
        row = {}
        for g in genes:
            col = upper.get(g.upper())
            row[g] = round(vals.get(col, 0.0), 3) if col else 0.0
        out[cell] = row
    return out
