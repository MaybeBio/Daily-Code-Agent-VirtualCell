"""A controlled simulator, not a biological tissue model or the paper's toy data.

Independent negative-binomial counts with spatially contiguous domain labels,
library size variation and multiplicative gene-specific technical effects.
Truth is supplied exclusively to evaluation functions.
"""
from __future__ import annotations
from dataclasses import dataclass, asdict
from pathlib import Path
import json
import numpy as np
from .graph import spatial_edges, boundary_mask


@dataclass(frozen=True)
class SyntheticConfig:
    seed: int = 0
    side: int = 24
    n_slides: int = 3
    n_genes: int = 96
    rare_fraction: float = .05
    batch_strength: float = .6
    dispersion: float = 8.
    cell_spacing: float = 20.
    edge_radius: float = 32.
    marker_effect: float = 1.05
    rare_effect: float = .7


def generate(cfg: SyntheticConfig) -> dict[str, np.ndarray]:
    if not 0 <= cfg.rare_fraction <= .2:
        raise ValueError("rare_fraction must be within [0,.2]")
    if cfg.side < 8 or cfg.n_slides < 2 or cfg.n_genes < 64:
        raise ValueError("need side>=8, n_slides>=2, n_genes>=64")
    # Separate streams keep geography, labels and noise realizations paired
    # between technical-strength settings. No post-hoc seed selection.
    ss = np.random.SeedSequence(cfg.seed).spawn(4)
    geo, biology, tech, count_rng = [np.random.default_rng(x) for x in ss]
    n = cfg.side ** 2
    g = cfg.n_genes
    axis = (np.arange(cfg.side) + .5) / cfg.side
    xx, yy = np.meshgrid(axis, axis)
    unit = np.column_stack([xx.ravel(), yy.ravel()])
    base_log = biology.normal(.0, .3, size=g)
    profiles = np.tile(base_log, (4, 1))
    for k in range(3):
        profiles[k, k*16:(k+1)*16] += cfg.marker_effect
    profiles[3] = profiles[2].copy()
    profiles[3, 48:64] += cfg.rare_effect
    profiles[3, 32:48] -= .25
    all_xy, all_y, all_counts, all_slide = [], [], [], []
    for s in range(cfg.n_slides):
        jitter = geo.uniform(-.12, .12, size=(n, 2)) / cfg.side
        xy = (unit + jitter) * cfg.side * cfg.cell_spacing
        y = np.minimum((unit[:, 0]*3).astype(int), 2)
        if s == cfg.n_slides-1 and cfg.rare_fraction:
            nr = max(1, int(round(cfg.rare_fraction*n)))
            rare_ids = np.argsort(((unit - np.array([.81, .64]))**2).sum(1))[:nr]
            y[rare_ids] = 3
        batch_log = tech.normal(0, 1, size=g) * cfg.batch_strength
        library = biology.lognormal(0, .35, size=n)
        cell_noise = biology.normal(0, .18, size=(n, g))
        mu = np.exp(profiles[y] + cell_noise + batch_log) * library[:, None]
        # Shared uniform random variables preserve paired sampling across effect
        # strength while the inverse NB CDF gives each condition correct marginals.
        from scipy.stats import nbinom
        uniforms = count_rng.uniform(size=(n, g))
        counts = nbinom.ppf(uniforms, cfg.dispersion, cfg.dispersion/(cfg.dispersion+mu)).astype(np.int32)
        all_counts.append(counts)
        all_xy.append(xy)
        all_y.append(y)
        all_slide.append(np.full(n, s))
    counts = np.concatenate(all_counts)
    total = np.maximum(counts.sum(1), 1)
    x = np.log1p(counts / total[:, None] * 1e4).astype(np.float32)
    xy = np.concatenate(all_xy).astype(np.float32)
    y, slide = np.concatenate(all_y), np.concatenate(all_slide)
    edges = spatial_edges(xy, slide, cfg.edge_radius)
    meta = {"config": asdict(cfg), "kind": "independent controlled simulator", "rare_present_slide": cfg.n_slides-1,
            "realized_rare_fraction_present_slide": float(np.mean(y[slide == cfg.n_slides-1] == 3)),
            "truth_usage": "evaluation only", "X": "log1p library-size normalized counts (target=10000)",
            "coordinates": "arbitrary synthetic micron-like units; spacing and radius recorded"}
    return {"X": x, "counts": counts, "xy": xy, "slide": slide.astype(np.int64), "y": y.astype(np.int64),
            "genes": np.array([f"sim_gene_{i:03d}" for i in range(g)]), "edge_index": edges,
            "rare_label": np.array(3), "boundary": boundary_mask(y, edges), "metadata": np.array(json.dumps(meta, ensure_ascii=False))}


def save_dataset(path: str | Path, cfg: SyntheticConfig) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(path, **generate(cfg))
    return path

