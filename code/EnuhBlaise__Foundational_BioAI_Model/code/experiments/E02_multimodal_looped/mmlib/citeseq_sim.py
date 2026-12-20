"""CITE-seq simulator: RNA from the repo simulator + surface-protein (ADT) counts.

The RNA part is ``src.data.synthetic.SyntheticCellSimulator`` unchanged.
This module adds an antibody-derived tag (ADT) matrix for the same cells,
with the statistics that make real CITE-seq protein data different from RNA.
Every value below was calibrated against the real ECCITE-seq PBMC data used
in E02 (Mimitou et al. 2019; CiteFuse example, 500 cells, 49 antibodies);
notebook 00 compares the two side by side.

What is reproduced
------------------
* **Bimodal markers.** A marker protein has a negative population near
  background (a few counts) and a positive population at hundreds of counts
  (real: CD4 median 5, 90th percentile 401).
* **Weak antibodies.** Some antibodies give low counts in every cell (real:
  CD3 median 4, CD45 median 1). They carry little identity signal.
* **Isotype controls.** Antibodies with no target: background only (0-2).
* **Background.** Non-specific binding (per-cell factor shared by all
  antibodies, which isotypes measure) plus ambient antibody, proportional to
  each protein's mean positive level (Mule et al. 2022, dsb).
* **ADT library size.** Log-normal per cell, correlated with RNA depth
  (real: r = 0.42 on log scale), shifted per batch.
* **ADT batch effects.** Per-batch, per-protein multiplicative shifts.
* **Protein-mRNA discordance.** Protein follows the cell's latent programme,
  not its sampled mRNA counts, so a protein can be clearly bimodal while its
  mRNA is detected in a minority of cells (real: CD4 mRNA in 12 % of cells).
* **Overdispersion.** NB counts, dispersion ~0.25 (higher than for RNA at
  equal mean, as observed for ADT).
* **Doublets.** RNA doublets from the base simulator get a second cell's ADT.

Every effect is switchable through ``ADTConfig``.  Ground truth is kept:
``obsm['adt_truth']`` (noise-free log2 protein level, biology only) and
``uns['adt_meta']`` (protein class and linked programme).
"""
from __future__ import annotations

import logging
from dataclasses import asdict, dataclass
from typing import Optional

import numpy as np
import pandas as pd

log = logging.getLogger(__name__)

__all__ = ["ADTConfig", "make_citeseq"]


@dataclass
class ADTConfig:
    n_marker_type: int = 24       # proteins marking one cell type
    n_marker_lineage: int = 12    # proteins marking a lineage (shared by its types)
    n_weak: int = 11              # poor antibodies: low signal everywhere
    n_isotype: int = 2            # isotype controls: no target
    marker_log2_fc: float = 7.5   # positive vs negative population (log2)
    marker_fc_sd: float = 1.0
    lineage_log2_fc: float = 5.0
    weak_log2_fc: float = 1.0
    bio_noise_sd: float = 0.35    # protein-specific cell-to-cell variation
    switch_sharpness: float = 10.0  # sigmoid slope: surface markers are near on/off
    adt_library_median: float = 1500.0
    adt_library_log_sd: float = 0.4
    adt_rna_depth_corr: float = 0.8
    batch_effect: float = 0.25    # sd of per-batch per-protein log shift
    batch_library_effect: float = 0.2
    nonspecific_median: float = 0.3   # background counts per antibody
    nonspecific_log_sd: float = 0.5
    ambient_fraction: float = 0.01
    dispersion: float = 0.25
    seed: int = 1


def _marker_genes(adata, cell_type_col="cell_type"):
    """For each type, the gene whose true level is most type-specific."""
    truth = np.asarray(adata.layers["truth"])
    types = adata.obs[cell_type_col].to_numpy()
    out = {}
    for t in np.unique(types):
        d = truth[types == t].mean(0) - truth[types != t].mean(0)
        out[t] = int(np.argmax(d))
    return out


def add_adt(adata, cfg: Optional[ADTConfig] = None):
    """Add ``obsm['adt']`` (counts), ``uns['adt_names']`` and ground truth."""
    cfg = cfg or ADTConfig()
    rng = np.random.default_rng(cfg.seed)
    obs = adata.obs
    n = adata.n_obs
    types = np.array(sorted(obs["cell_type"].unique()))
    lineages = np.array(sorted(obs["lineage"].unique()))
    t_idx = pd.Index(types).get_indexer(obs["cell_type"])
    l_idx = pd.Index(lineages).get_indexer(obs["lineage"])
    latent = np.asarray(adata.obsm["latent"])                 # n x n_types programme weights
    # lineage activity = sum of weights of the types in that lineage
    type_lineage = pd.Series(obs["lineage"].to_numpy()).groupby(t_idx).first()
    lin_act = np.stack([latent[:, [i for i, t in enumerate(types)
                                   if type_lineage.get(i) == L]].sum(1) for L in lineages], 1)
    # saturating link: a protein is on (~1) or off (~0); the continuous
    # programme weight moves a cell across the switch, it does not scale the
    # positive level exponentially
    sw = lambda a: 1.0 / (1.0 + np.exp(-(a - 0.5) * cfg.switch_sharpness))

    names, cls, link, level = [], [], [], []
    # type markers: cycle through types so every type gets >= 1 marker
    for j in range(cfg.n_marker_type):
        t = j % len(types)
        fc = rng.normal(cfg.marker_log2_fc, cfg.marker_fc_sd)
        names.append(f"PROT_T{t:02d}_{j:02d}"); cls.append("type_marker"); link.append(types[t])
        level.append(fc * sw(latent[:, t]))
    for j in range(cfg.n_marker_lineage):
        L = j % len(lineages)
        fc = rng.normal(cfg.lineage_log2_fc, cfg.marker_fc_sd)
        names.append(f"PROT_L{L}_{j:02d}"); cls.append("lineage_marker"); link.append(lineages[L])
        level.append(fc * sw(lin_act[:, L]))
    for j in range(cfg.n_weak):
        t = rng.integers(len(types))
        names.append(f"PROT_W_{j:02d}"); cls.append("weak"); link.append(types[t])
        level.append(cfg.weak_log2_fc * sw(latent[:, t]))
    for j in range(cfg.n_isotype):
        names.append(f"IgG_ctrl_{j}"); cls.append("isotype"); link.append("none")
        level.append(np.full(n, -np.inf))
    P = len(names)
    level = np.stack(level, 1)                                  # log2 fold over background
    noise = rng.normal(0, cfg.bio_noise_sd, (n, P))
    truth = np.where(np.isfinite(level), level + noise, -np.inf)

    # specific signal in counts, before capture: positive cells reach
    # 2**fc times the background level
    base = cfg.nonspecific_median
    specific = np.where(np.isfinite(truth), base * (np.power(2.0, truth) - 1.0), 0.0)
    specific = np.clip(specific, 0, None)

    # batch effects on protein signal
    batches = obs["batch_id"].astype(str).to_numpy()
    ub = np.unique(batches)
    bshift = {b: rng.normal(0, cfg.batch_effect, P) for b in ub}
    bdepth = {b: rng.normal(0, cfg.batch_library_effect) for b in ub}
    specific *= np.exp(np.stack([bshift[b] for b in batches]))

    # ADT capture factor: log-normal, correlated with RNA depth
    rlib = np.log(obs["observed_library_size"].to_numpy().astype(float) + 1)
    z_r = (rlib - rlib.mean()) / (rlib.std() + 1e-9)
    rho = cfg.adt_rna_depth_corr
    z = rho * z_r + np.sqrt(1 - rho ** 2) * rng.normal(0, 1, n)
    capture = np.exp(cfg.adt_library_log_sd * z + np.array([bdepth[b] for b in batches]))

    # background: per-cell non-specific binding (shared by all antibodies,
    # measured by isotypes) + ambient antibody proportional to mean signal
    nonspec = np.exp(rng.normal(np.log(cfg.nonspecific_median), cfg.nonspecific_log_sd, n))
    ambient = cfg.ambient_fraction * specific.mean(0)
    lam = capture[:, None] * (specific + nonspec[:, None] * (np.array(cls) != "isotype")[None, :] * 1.0
                              + ambient[None, :])
    lam[:, np.array(cls) == "isotype"] = (capture * nonspec * 0.15)[:, None]
    # scale so the median ADT library matches the target
    scale = cfg.adt_library_median / np.median(lam.sum(1))
    lam *= scale
    r = 1.0 / cfg.dispersion
    counts = rng.negative_binomial(r, r / (r + lam)).astype(np.float32)

    # doublets: add a random partner's ADT
    if "is_doublet" in obs:
        d = np.flatnonzero(obs["is_doublet"].to_numpy())
        if d.size:
            counts[d] += counts[rng.choice(n, d.size)]

    adata.obsm["adt"] = counts
    adata.obsm["adt_truth"] = np.where(np.isfinite(truth), truth, -10).astype(np.float32)
    adata.uns["adt_names"] = np.array(names)
    adata.uns["adt_meta"] = pd.DataFrame({"name": names, "class": cls, "link": link}).to_dict("list")
    adata.uns["adt_config"] = asdict(cfg)
    adata.obs["adt_library_size"] = counts.sum(1)
    log.info("ADT: %d proteins, median library %.0f, zero fraction %.2f",
             P, np.median(counts.sum(1)), (counts == 0).mean())
    return adata


def make_citeseq(adt: Optional[ADTConfig] = None, **rna_kwargs):
    """RNA from the repo simulator (``make_synthetic(**rna_kwargs)``) + ADT."""
    from src.data.synthetic import make_synthetic
    adata = make_synthetic(**rna_kwargs)
    return add_adt(adata, adt)
