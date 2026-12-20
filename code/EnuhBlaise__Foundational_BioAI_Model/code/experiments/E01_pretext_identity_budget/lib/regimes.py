"""Data-generating regimes for the sweep (RQ2).

Each regime is a set of overrides to ``src.data.synthetic.SyntheticConfig``.
All other parameters stay at the repo defaults, which are in the ranges
reported for 10x data.  Regimes move ONE axis at a time from ``default``,
except ``ideal``, which combines the two changes the hypothesis says help.

Axes
----
depth variation   library_size_log_sd, batch_library_effect
depth level       library_size_median
identity strength program_strength, program_genes_per_type
batch strength    batch_effect, donor_effect
"""
from __future__ import annotations

BASE = dict(n_cells=3000, n_genes=1000, n_donors=12)

REGIMES = {
    "default":         {},
    "no_depth_var":    {"library_size_log_sd": 0.0, "batch_library_effect": 0.0},
    "high_depth_var":  {"library_size_log_sd": 0.9},
    "shallow":         {"library_size_median": 1500.0},
    "deep":            {"library_size_median": 20000.0},
    "weak_identity":   {"program_strength": 1.2, "program_genes_per_type": 20},
    "strong_identity": {"program_strength": 3.5, "program_genes_per_type": 80},
    "no_batch":        {"batch_effect": 0.0, "donor_effect": 0.0, "batch_library_effect": 0.0},
    "ideal":           {"library_size_log_sd": 0.0, "batch_library_effect": 0.0,
                        "program_strength": 3.5, "program_genes_per_type": 80},
}

#: tokenizer / data-module settings shared by every run in the study
DM_KW = dict(n_hvg=300, n_bins=21, max_genes=256, batch_size=128, mask_ratio=0.15)


def source_cfg(regime: str, seed: int = 0, **extra) -> dict:
    return {"name": "synthetic", **BASE, **REGIMES[regime], "seed": seed, **extra}
