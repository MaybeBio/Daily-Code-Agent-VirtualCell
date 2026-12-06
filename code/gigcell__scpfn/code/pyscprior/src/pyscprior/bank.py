"""Simulated datasets ("banks"): the counts of one simulator task, 8 donors x 8 cell types x 256 cells x 8192 genes.

A bank is drawn once per dataset and every few-shot task of that dataset is cut from it (pyscprior.tasks). Opt-in
extensions of the ablations: a 24,576-gene tail of realistic low-expression genes (wide banks) and a second block of
many donors in many studies (study-scale banks).
"""
from __future__ import annotations

import copy
import hashlib
import math
from dataclasses import dataclass, field
from typing import Any
from collections.abc import Mapping

import numpy as np

from pyscprior.simulator.schema8 import Schema8Task, coordinate_for_draw

GENES = 8192
CLASSES = 8
DONORS = 8
CELLS = 256
DIAGNOSTIC_ROWS = 32  # rows 0..31 of a donor x type block are held out for the signal check
QC_REDRAWS = 8
STUDY_ROW_OFFSET = 32  # the wide block of a study-scale bank uses rows 32.. of every donor x type block
COMPOSITION_NAMESPACE = 2026110103
MATERIALIZE_CHUNK = 256


def seed_from(*values: int) -> int:
    digest = hashlib.sha256(":".join(str(int(value)) for value in values).encode("ascii")).digest()
    return int.from_bytes(digest[:8], "big") % (2**31 - 1)


def array_sha256(array: np.ndarray) -> str:
    """sha256 over str((shape, dtype.str)) and the raw bytes (the dataset hash of the training logs)."""
    a = np.ascontiguousarray(array)
    h = hashlib.sha256(str((a.shape, a.dtype.str)).encode())
    if a.size:
        h.update(memoryview(a).cast("B"))
    return h.hexdigest()


@dataclass
class Bank:
    counts: np.ndarray  # donor x cell type x cell x gene (uint16 when it fits)
    raw_metadata: np.ndarray  # donor x metadata field (latent values)
    public_metadata: np.ndarray  # donor x metadata field (observed values)
    registry: list  # metadata fields: index, name, type
    lane: str
    availability: np.ndarray | None = None  # donor x type rows available to cell-type queries (composition)
    natural_query_frequency: bool = False
    # study-scale banks: the wide block of many donors in many studies
    wide_counts: np.ndarray | None = None  # wide donor x type x cell x gene
    wide_public_metadata: np.ndarray | None = None
    wide_layout: np.ndarray | None = None  # wide donor x (study, study cohort, donor cohort, simulator donor)
    wide_availability: np.ndarray | None = None
    info: dict = field(default_factory=dict)

    @property
    def sha256(self) -> str:
        """The dataset hash of the training logs: the parent counts (8192 genes) before any extension."""
        return self.info["sha256"]


# ------------------------------------------------------------------------------------------------ simulator task


def simulator_config(prior: Mapping[str, Any], *, root: int, dominant_metadata_index: int,
                     metadata_effect_energy: float, early_prior: bool, donor_cohort: int = 0,
                     study_cohort: int = 0, genes: int = GENES) -> dict:
    """The simulator config of one dataset: the prior plus the dataset's target, seed and cohort keys (``genes``:
    fewer genes for small experiments; banks always simulate 8192)."""
    overrides = {"foundation_target": {"enabled": True, "schema_version": 1, "family": "metadata_binary",
                                       "metadata_index": int(dominant_metadata_index),
                                       "transform": "native_or_rank_binary_v1", "num_classes": 2,
                                       "metadata_effect_energy": float(metadata_effect_energy)},
                 "celltype_hierarchy": {"num_features": int(genes), "base_num_celltypes": CLASSES},
                 "task_distribution": {"num_genes": int(genes), "num_classes": CLASSES}}
    task = overrides["task_distribution"]
    if early_prior and not (dataset_settings(prior) or {}).get("disable_early_prior_override", False):
        # The baseline prior's early datasets: stronger dominant-metadata signal, milder nuisance and noise.
        overrides["foundation_target"].update(selected_target_multiplier=1., other_metadata_multiplier=.25)
        task.update(outer_nuisance={"donor_nuisance_energy": [.005, .06]}, aggregate_meta={"cell_sigma": .25},
                    mean_dependent_dispersion={"phi_scale": .5})
    if donor_cohort:
        task["donor_cohort"] = int(donor_cohort)
    if study_cohort:
        task["study_cohort"] = int(study_cohort)
    config = _merge({k: v for k, v in prior.items() if k not in ("dataset", "wide_genes")}, overrides)
    config["random_seed"] = int(root)
    config["task_distribution"]["root_seed"] = int(root)
    return config


def _merge(base, override):
    """Deep merge of nested dicts (override wins; lists are replaced)."""
    out = copy.deepcopy(dict(base))
    for key, value in override.items():
        out[key] = _merge(out[key], value) if isinstance(value, Mapping) and isinstance(out.get(key), Mapping) \
            else copy.deepcopy(value)
    return out


def dataset_settings(prior: Mapping[str, Any]) -> dict | None:
    """The prior's dataset-level settings (cell QC, composition, natural query frequency), or None."""
    settings = prior.get("dataset")
    return None if settings is None else dict(settings)


def build_task(prior, **kwargs) -> Schema8Task:
    return Schema8Task(simulator_config(prior, **kwargs))


def coordinate(donor: int, celltype: int, row: int):
    return coordinate_for_draw(donor, celltype, celltype * CELLS + row)


def observe(task, coords, qc_min: int | None) -> tuple[np.ndarray, int]:
    """Counts of the given cells; with ``qc_min`` a cell below it is redrawn up to 8 times (technical redraws)."""
    block = np.concatenate([task.observe(coords[i:i + MATERIALIZE_CHUNK])
                            for i in range(0, len(coords), MATERIALIZE_CHUNK)])
    redrawn = 0
    if qc_min is not None:
        for row in np.flatnonzero(block.sum(-1) < qc_min):
            best = block[row].copy()
            for redraw in range(1, QC_REDRAWS + 1):
                candidate = task.observe((coords[row],), redraw)[0]
                if candidate.sum() > best.sum():
                    best = candidate
                if best.sum() >= qc_min:
                    break
            block[row] = best
            redrawn += 1
    return block, redrawn


# ------------------------------------------------------------------------------------------------ the bank


def generate_bank(prior: Mapping[str, Any], spec) -> Bank:
    """The dataset of a task spec (root, dominant metadata field, effect energy, early flag; spec family)."""
    if spec.study_law is not None:
        return _study_scale_bank(prior, spec)
    bank, task = _parent_bank(prior, spec)
    if spec.wide_bank_genes:
        bank.counts, bank.info["tail"] = _widen(prior, task, bank.counts)
    return bank


def _parent_bank(prior, spec) -> tuple[Bank, Schema8Task]:
    settings = dataset_settings(prior)
    task = build_task(prior, root=spec.root, dominant_metadata_index=spec.dominant_metadata_index,
                      metadata_effect_energy=spec.metadata_effect_energy, early_prior=spec.early_prior)
    qc_min = None if settings is None else max(1, int(settings.get("qc_min_counts", 1)))
    counts = np.empty((DONORS, CLASSES, CELLS, GENES), dtype=np.int32)
    redrawn = 0
    for donor in range(DONORS):
        for celltype in range(CLASSES):
            for start in range(0, CELLS, 64):
                coords = tuple(coordinate(donor, celltype, row) for row in range(start, start + 64))
                counts[donor, celltype, start:start + 64], n = observe(task, coords, qc_min)
                redrawn += n
    if np.any(counts < 0) or np.any(counts.sum(-1) == 0):
        raise RuntimeError("Invalid count bank")
    if int(counts.max()) <= np.iinfo(np.uint16).max:
        counts = counts.astype(np.uint16)
    state = task.donors
    bank = Bank(counts=counts, raw_metadata=state.raw_metadata[:DONORS].copy(),
                public_metadata=state.public_metadata[:DONORS].copy(), registry=list(state.registry),
                lane=task.lane, info={"qc_redrawn": redrawn, "sha256": array_sha256(counts)})
    if settings is not None and settings.get("composition") is not None:
        names = [entry["name"] for entry in bank.registry]
        ages = np.asarray(bank.public_metadata[:, names.index("age")], dtype=float)
        bank.availability = donor_availability(spec, settings["composition"], ages)
        bank.natural_query_frequency = bool(settings.get("natural_query_frequency", False))
    return bank, task


def _composition_draws(spec, composition, ages):
    """Donor x type composition: p_donor ~ Dir(alpha_donor * 8 * p_global), optionally shifted with donor age."""
    rng = np.random.default_rng(seed_from(spec.root, spec.dataset_index, 4242))
    alpha_global = float(rng.uniform(*composition["alpha_global"]))
    alpha_donor = float(rng.uniform(*composition["alpha_donor"]))
    p_global = rng.dirichlet(np.full(CLASSES, alpha_global))
    p_global = np.maximum(p_global, 1e-3) / np.maximum(p_global, 1e-3).sum()
    log_p = np.log(np.stack([rng.dirichlet(alpha_donor * CLASSES * p_global) + 1e-6 for _ in range(DONORS)]))
    age = composition.get("age_composition")
    shifted, frac_mean = np.zeros(CLASSES), None
    if age is not None:
        frac = (np.clip(np.asarray(ages, dtype=float), 5., 110.) - 5.) / 105.
        chosen = rng.random(CLASSES) < float(rng.uniform(*age["class_fraction"]))
        shifted = np.where(chosen, rng.uniform(*age["log_effect"], size=CLASSES), 0.)
        frac_mean = float(frac.mean())
        log_p += (frac - frac.mean())[:, None] * shifted[None, :]
    return {"alpha_donor": alpha_donor, "p_global": p_global, "log_p": log_p, "shifted": shifted,
            "frac_mean": frac_mean, "min_rows": int(composition["min_rows"]), "age": age is not None}


def _availability(log_p, rows, min_rows):
    p = np.exp(log_p - log_p.max(1, keepdims=True))
    return np.minimum(np.maximum(int(min_rows), np.floor(rows * p / p.max(1, keepdims=True))).astype(int), int(rows))


def donor_availability(spec, composition, ages) -> np.ndarray:
    """Rows per donor x type available to cell-type queries among the 224 non-diagnostic rows."""
    draws = _composition_draws(spec, composition, ages)
    return _availability(draws["log_p"], CELLS - DIAGNOSTIC_ROWS, draws["min_rows"])


# ------------------------------------------------------------------------------------------------ wide genes


def _tail(prior, task, reference=None):
    from pyscprior.simulator.wide_tail import WideTail, cell_log_libraries
    libraries = None
    if reference is None:
        libraries = {(d, c): cell_log_libraries(task, tuple(coordinate(d, c, row) for row in range(CELLS)))
                     for d in range(DONORS) for c in range(CLASSES)}
    tail = WideTail(task, prior["wide_genes"], core_genes=GENES, bank_donors=range(DONORS), bank_libraries=libraries,
                    reference=reference)
    return tail, libraries


def _widen(prior, task, core):
    """The parent bank plus the tail genes (expression ranks 8,193-32,768) drawn from the task's latent variables."""
    tail, libraries = _tail(prior, task)
    wide = np.empty(core.shape[:-1] + (tail.bank_genes,), dtype=core.dtype)
    wide[..., :GENES] = core
    largest = 0
    for donor in range(DONORS):
        for public in range(CLASSES):
            block = tail.counts(donor, public, libraries[(donor, public)], block_key=(0,))
            largest = max(largest, int(block.max(initial=0)))
            if largest > np.iinfo(wide.dtype).max:
                wide = wide.astype(np.int64 if wide.dtype == np.int32 else np.int32)
            wide[donor, public, :, GENES:] = block
    return wide, tail


# ------------------------------------------------------------------------------------------------ large studies


def _log_uniform_int(rng, low, high):
    return int(round(math.exp(rng.uniform(math.log(float(low)), math.log(float(high))))))


def study_scale_law(task_stream_seed: int, dataset: int) -> tuple:
    """(donors D, studies S, study sizes, wide cells m) of one dataset: D ~ logU[16, 256], S ~ logU[4, 32] (at most
    D // 2), sizes 2 + Multinomial(D - 2S, Dirichlet(4)), m = min(224, 4096 // D)."""
    rng = np.random.default_rng(seed_from(int(task_stream_seed), int(dataset), 20261101))
    donors = _log_uniform_int(rng, 16, 256)
    studies = min(_log_uniform_int(rng, 4, 32), donors // 2)
    sizes = 2 + rng.multinomial(donors - 2 * studies, rng.dirichlet(np.full(studies, 4.0)))
    return donors, studies, tuple(int(v) for v in sizes), min(224, 4096 // donors)


def study_layout(study_sizes) -> np.ndarray:
    """Wide donors in order: (study g, study cohort s, donor cohort c, simulator donor). Study g = 4 s + l holds
    donors l and l + 4 of simulator instances (s, c) for c < ceil(n_g / 2); instance (0, 0) is the parent bank."""
    rows = []
    for study, size in enumerate(int(v) for v in study_sizes):
        cohort, local = divmod(study, 4)
        for position in range(size):
            donor_cohort, half = divmod(position, 2)
            rows.append((study, cohort, donor_cohort, local + 4 * half))
    return np.asarray(rows, dtype=np.int64).reshape(-1, 4)


def _instance_block(prior, spec, study_cohort, donor_cohort, donors, cells, reference=None):
    """Simulator donors ``donors`` of the instance (study cohort, donor cohort) at the bank rows 32.. ."""
    settings = dataset_settings(prior)
    task = build_task(prior, root=spec.root, dominant_metadata_index=spec.dominant_metadata_index,
                      metadata_effect_energy=spec.metadata_effect_energy, early_prior=spec.early_prior,
                      donor_cohort=donor_cohort, study_cohort=study_cohort)
    qc_min = None if settings is None else max(1, int(settings.get("qc_min_counts", 1)))
    donors = [int(d) for d in donors]
    counts = np.empty((len(donors), CLASSES, int(cells), GENES), dtype=np.int32)
    for celltype in range(CLASSES):
        coords = tuple(coordinate(d, celltype, STUDY_ROW_OFFSET + row) for d in donors for row in range(int(cells)))
        block, _ = observe(task, coords, qc_min)
        counts[:, celltype] = block.reshape(len(donors), int(cells), GENES)
    if reference is not None:  # all-ablation banks: the instance's own tail with the deep block's normalisation
        from pyscprior.simulator.wide_tail import cell_log_libraries
        tail, _ = _tail(prior, task, reference=reference)
        out = np.empty((len(donors), CLASSES, int(cells), tail.genes), dtype=np.int64)
        for position, donor in enumerate(donors):
            for public in range(CLASSES):
                coords = tuple(coordinate(donor, public, STUDY_ROW_OFFSET + row) for row in range(int(cells)))
                out[position, public] = tail.counts(donor, public, cell_log_libraries(task, coords),
                                                    block_key=("study_scale", STUDY_ROW_OFFSET))
        counts = np.concatenate([counts, out.astype(np.int32)], axis=-1)
    return counts, task.donors.public_metadata[donors].copy()


def _study_scale_bank(prior, spec) -> Bank:
    """The parent bank (deep block) plus a wide block of D donors in S studies of simulator study/donor cohorts."""
    base, task = _parent_bank(prior, spec)
    reference = None
    if spec.wide_bank_genes:
        base.counts, reference = _widen(prior, task, base.counts)
    donors, studies, sizes, cells = spec.study_law
    layout = study_layout(sizes)
    genes = base.counts.shape[-1]
    wide = np.zeros((len(layout), CLASSES, cells, genes), dtype=np.uint16)
    wide_public = np.empty((len(layout), base.public_metadata.shape[1]), dtype=object)
    for study_cohort, donor_cohort in sorted({(int(s), int(c)) for _, s, c, _ in layout}):
        members = np.flatnonzero((layout[:, 1] == study_cohort) & (layout[:, 2] == donor_cohort))
        local = layout[members, 3]
        if (study_cohort, donor_cohort) == (0, 0):
            block = np.asarray(base.counts[local, :, STUDY_ROW_OFFSET:STUDY_ROW_OFFSET + cells])
            public = base.public_metadata[local]
        else:
            block, public = _instance_block(prior, spec, study_cohort, donor_cohort, local, cells, reference)
        if int(np.max(block)) > np.iinfo(np.uint16).max and wide.dtype == np.uint16:
            wide = wide.astype(np.int32)
        wide[members] = block
        wide_public[members] = public
    base.wide_counts = wide
    base.wide_public_metadata = wide_public
    base.wide_layout = layout
    base.wide_availability = _wide_availability(prior, spec, base, layout, wide_public, cells)
    return base


def _wide_availability(prior, spec, bank, layout, wide_public, cells):
    """Composition rows per wide donor and type: deep donors keep the parent's draws, new donors draw from their own
    namespace with the parent's age shift (centred on the deep donors)."""
    composition = (dataset_settings(prior) or {}).get("composition")
    if composition is None:
        return None
    names = [entry["name"] for entry in bank.registry]
    ages = np.asarray(wide_public[:, names.index("age")], dtype=float)
    deep = (layout[:, 1] == 0) & (layout[:, 2] == 0)
    deep_ages = np.empty(DONORS)
    deep_ages[layout[deep, 3]] = ages[deep]
    parent = _composition_draws(spec, composition, deep_ages)
    rng = np.random.default_rng(seed_from(spec.root, spec.dataset_index, 4242, COMPOSITION_NAMESPACE))
    log_p = np.empty((len(layout), CLASSES))
    for donor in range(len(layout)):
        if deep[donor]:
            log_p[donor] = parent["log_p"][layout[donor, 3]]
            continue
        row = np.log(rng.dirichlet(parent["alpha_donor"] * CLASSES * parent["p_global"]) + 1e-6)
        if parent["age"]:
            row = row + ((np.clip(ages[donor], 5., 110.) - 5.) / 105. - parent["frac_mean"]) * parent["shifted"]
        log_p[donor] = row
    min_rows = max(1, int(round(parent["min_rows"] * int(cells) / (CELLS - STUDY_ROW_OFFSET))))
    return _availability(log_p, int(cells), min_rows)
