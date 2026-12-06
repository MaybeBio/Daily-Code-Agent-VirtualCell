"""Few-shot training tasks cut from simulated datasets (the prior of CellPFN).

The training stream visits datasets in blocks of four: for each block, every dataset is simulated once (a bank,
pyscprior.bank) and its 32 episodes are delivered round robin (task index = 128 * block + 4 * episode + slot).
Every field of a task is a deterministic function of its index (``TaskSchedule.spec``), so a stream can resume at
any task. A task draws its target family (metadata binary / categorical, cell type, donor identity), number of
classes, labelled cells per class (support budget), gene panel and seeds; the dataset fixes the biology (root seed,
dominant metadata field, metadata effect energy, early flag).
"""
from __future__ import annotations

import itertools
import math
import multiprocessing
import os
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, replace
from typing import Any
from collections.abc import Iterator, Mapping

import numpy as np

from pyscprior.bank import CLASSES, DIAGNOSTIC_ROWS, DONORS, GENES, Bank, generate_bank, seed_from, study_scale_law

QUERY_PER_CLASS = 100
EPISODES_PER_DATASET = 32
BLOCK = 4 * EPISODES_PER_DATASET  # tasks of one four-bank block
MAX_ELEMENTS = 12_500_000  # cells x genes of one task (support + query), parent policy
FAMILIES = ("metadata_binary", "metadata_categorical", "cell_type", "donor_identity")
LANES = ("mean_program", "mean_program", "rare_marker_multimodal", "signed_covariance")  # by root % 4
SPEC_FAMILIES = ("parent_policy", "learnable_v1", "wide_genes_v1", "study_scale_v1", "all_ablation_v1")
LEARNABLE_FAMILY_LAW = [0.0, 0.0, 0.75, 0.25]  # learnable_v1: cell type and donor identity only
WIDE_WIDTHS = ((8192, 1.0 / 3.0), (16384, 1.0 / 3.0), (32768, 1.0 / 3.0))
WIDE_MAX_ELEMENTS = 50_000_000
WIDE_NAMESPACE = 20261101
STUDY_EPISODE_NAMESPACE = 2026110102


@dataclass(frozen=True)
class TaskSpec:
    """Everything that decides one task (the logged fields of the training runs)."""
    index: int
    dataset_index: int
    episode_index: int
    root: int
    lane: str
    dominant_metadata_index: int
    early_prior: bool
    metadata_effect_energy: float
    target_family: str
    metadata_index: int  # requested metadata field (-1 for cell type / donor identity)
    target_num_classes: int
    support_budget: int
    target_num_genes: int
    requested_panel_genes: int
    cell_type_index: int
    support_seed: int
    query_seed: int
    class_selection_seed: int
    gene_seed: int
    filter_signal: bool  # early tasks: admit only tasks whose signal a simple classifier detects
    curriculum_dataset_index: int  # dataset index + curriculum offset: drives the curriculum and the age start
    spec_family: str = "parent_policy"
    wide_bank_genes: int = 0  # wide_genes_v1 / all_ablation_v1: the bank holds 32,768 genes
    study_law: tuple | None = None  # study_scale_v1 / all_ablation_v1: (donors, studies, study sizes, cells)


@dataclass
class Task:
    """One few-shot task: support/query counts (cells x genes, float32) and labels (int64)."""
    support_x: np.ndarray
    support_y: np.ndarray
    query_x: np.ndarray
    query_y: np.ndarray
    num_classes: int
    # "count": show the UMI counts; "processed": show the row-wise log1p-CP10K view over the task's genes, which the
    # original trainer computed in float32 as log1p(x * where(d > 0, 10000 / max(d, 1), 0)), d = x.sum(row), for
    # support_x and query_x separately (the arrays here are always raw counts)
    observation_mode: str
    admitted: bool  # False: train with weight 0 (no admissible target, or an undetectable early signal)
    metadata_index: int  # the metadata field actually used (-1 for cell type / donor identity)
    spec: TaskSpec


# ------------------------------------------------------------------------------------------------ schedule


def delivered_width(classes, support, query, requested):
    """The widest panel (2048 / 4096 / 8192 genes, at most ``requested``) whose task of ``classes`` x (support +
    query) cells stays within MAX_ELEMENTS (the original's argument order; the parent policy has query 100)."""
    feasible = [g for g in (2048, 4096, 8192)
                if g <= requested and classes * (support + query) * g <= MAX_ELEMENTS]
    if not feasible:
        raise ValueError("support/query request cannot fit even a 2048-gene panel")
    return max(feasible)


def _pick(table, u):
    cumulative = 0.0
    for value, probability in table:
        cumulative += float(probability)
        if u < cumulative:
            return value
    return table[-1][0]


@dataclass(frozen=True)
class TaskSchedule:
    """The task stream of one training run (``tasks:`` section of a run config).

    seed / root_start: the task-stream seed and the root seed of dataset 0 (root = root_start + dataset);
    age_start_dataset: from this (curriculum) dataset on, metadata targets may be the age field and early tasks end;
    retention: (start, stop) datasets whose early flag is redrawn with probability one half (fixed-half retention of
    the baseline prior's early biology); spec_family / family_window: the declared family of the ablation and
    curriculum runs on the task window [start, stop); everything outside the window is the parent policy.

    Options of the continued-training streams (the defaults keep every other stream bit for bit): curriculum_offset
    is added to the dataset index wherever the curriculum reads it (early flag, family law, age start, panel width,
    signal check; seeds keep the dataset index), e.g. 10,000 for the TabICLv2 run and the Kumo-S arms;
    family_probabilities replaces the curriculum family law in the same draw (four values in FAMILIES order);
    allowed_lanes skips the roots of other lanes (dataset d gets the d-th allowed root)."""
    seed: int = 15113
    root_start: int = 31010000
    age_start_dataset: int = 10000
    retention: tuple | None = None
    spec_family: str = "parent_policy"
    family_window: tuple | None = None
    curriculum_offset: int = 0
    family_probabilities: tuple | None = None
    allowed_lanes: tuple | None = None

    def __post_init__(self):
        """The original code's guards: a declared family covers whole four-bank blocks after the age start."""
        if self.spec_family not in SPEC_FAMILIES:
            raise ValueError(f"unknown spec family {self.spec_family!r}; known: {SPEC_FAMILIES}")
        if self.family_probabilities is not None:
            law = [float(value) for value in self.family_probabilities]
            if len(law) != len(FAMILIES) or min(law) < 0. or abs(sum(law) - 1.) > 1e-12:
                raise ValueError("family_probabilities needs four non-negative values that sum to one")
        if self.allowed_lanes is not None and (not self.allowed_lanes or not set(self.allowed_lanes) <= set(LANES)):
            raise ValueError(f"allowed_lanes must be a non-empty subset of {sorted(set(LANES))}")
        if self.spec_family == "parent_policy":
            return
        if self.curriculum_offset:
            raise ValueError(f"{self.spec_family} is declared only without a curriculum offset")
        if self.family_window is None:
            raise ValueError(f"{self.spec_family} needs a family_window [start, stop)")
        start, stop = self.family_window
        if start % BLOCK or stop % BLOCK or start >= stop:
            raise ValueError("a family window covers whole four-bank blocks (multiples of 128 tasks)")
        if 4 * (start // BLOCK) < self.age_start_dataset:
            raise ValueError(f"{self.spec_family} is declared only from the age start (dataset "
                             f"{self.age_start_dataset}) on")

    @classmethod
    def from_config(cls, tasks: Mapping[str, Any]) -> TaskSchedule:
        retention = tasks.get("early_biology_retention")
        window = tasks.get("family_window")
        law = tasks.get("family_probabilities")
        if isinstance(law, Mapping):  # {family: probability}, as in the stream specifications
            if set(law) != set(FAMILIES):
                raise ValueError(f"family_probabilities needs exactly {FAMILIES}")
            law = [law[family] for family in FAMILIES]
        lanes = tasks.get("allowed_lanes")
        return cls(seed=int(tasks.get("task_stream_seed", 15113)), root_start=int(tasks.get("root_start", 31010000)),
                   age_start_dataset=int(tasks.get("age_start_dataset", 10000)),
                   retention=None if retention is None else (int(retention[0]), int(retention[1])),
                   spec_family=str(tasks.get("spec_family", "parent_policy")),
                   family_window=None if window is None else (int(window[0]), int(window[1])),
                   curriculum_offset=int(tasks.get("curriculum_offset", 0)),
                   family_probabilities=None if law is None else tuple(float(value) for value in law),
                   allowed_lanes=None if lanes is None else tuple(sorted({str(lane) for lane in lanes})))

    def dataset_root(self, dataset: int) -> int:
        """The simulator root seed of a dataset: root_start + dataset, or the dataset-th root of an allowed lane."""
        if self.allowed_lanes is None:
            return self.root_start + int(dataset)
        offsets = [k for k in range(4) if LANES[(self.root_start + k) % 4] in self.allowed_lanes]
        period, position = divmod(int(dataset), len(offsets))
        return self.root_start + 4 * period + offsets[position]

    # -------------------------------------------------------------------- parent policy
    def parent_spec(self, index: int, *, family_law=None) -> TaskSpec:
        """The parent-policy task at a stream position (build_reuse_schedule of the original code)."""
        block, within = divmod(int(index), BLOCK)
        episode, slot = divmod(within, 4)
        dataset = 4 * block + slot
        curriculum = dataset + self.curriculum_offset
        root = self.dataset_root(dataset)
        rng = np.random.default_rng(seed_from(self.seed, dataset, episode, 911))
        biology = np.random.default_rng(seed_from(self.seed, dataset, 177))
        dominant = int(biology.integers(1, 20))
        u_early = float(biology.random())
        energy = float(biology.choice([.04, .08, .12, .20]))
        early = u_early >= min(1., curriculum / 10_000.)
        if self.retention is not None and self.retention[0] <= dataset < self.retention[1]:
            early = u_early >= .5
        progress = float(np.clip((curriculum - 1000) / 9000., 0., 1.))
        if family_law is None:
            family_law = (list(self.family_probabilities) if self.family_probabilities is not None else
                          [1 - .4 * progress, .2 * progress, .15 * progress, .05 * progress])
        family = str(rng.choice(FAMILIES, p=family_law))
        meta = (-1 if not family.startswith("metadata_") else
                dominant if rng.random() < .5 else
                int(rng.integers(0 if curriculum >= self.age_start_dataset else 1, 20)))
        classes = 2 if family == "metadata_binary" else 4 if family == "metadata_categorical" else int(
            rng.choice([2, 4, 6, 8]))
        support = int(rng.choice([1, 10, 100, 2, 4, 8, 16, 32, 64], p=[.25, .25, .25, .04, .04, .04, .04, .045, .045]))
        if curriculum < 1000:
            width = 2048
        else:
            wide = min(1., (curriculum - 1000) / 9000.)
            width = int(rng.choice([2048, 4096, 8192], p=[1 - .7 * wide, .35 * wide, .35 * wide]))
        cell_type_index = int(rng.integers(0, CLASSES))
        filter_draw = rng.random()
        filter_signal = (self.age_start_dataset > 0
                         and bool(filter_draw >= min(1., curriculum / self.age_start_dataset)))
        return TaskSpec(index=int(index), dataset_index=dataset, episode_index=episode, root=root,
                        lane=LANES[root % 4], dominant_metadata_index=dominant, early_prior=bool(early),
                        metadata_effect_energy=energy, target_family=family, metadata_index=meta,
                        target_num_classes=classes, support_budget=support,
                        target_num_genes=delivered_width(classes, support, QUERY_PER_CLASS, width),
                        requested_panel_genes=width,
                        cell_type_index=cell_type_index, support_seed=seed_from(root, dataset, episode, 11),
                        query_seed=seed_from(root, dataset, episode, 12),
                        class_selection_seed=seed_from(root, dataset, episode, 13),
                        gene_seed=seed_from(root, dataset, episode, 14), filter_signal=filter_signal,
                        curriculum_dataset_index=curriculum)

    # -------------------------------------------------------------------- the run's tasks
    def in_window(self, index: int) -> bool:
        return self.family_window is not None and self.family_window[0] <= index < self.family_window[1]

    def spec(self, index: int) -> TaskSpec:
        """The task at stream position ``index``."""
        if not self.in_window(index) or self.spec_family == "parent_policy":
            return self.parent_spec(index)
        family = self.spec_family
        if family == "learnable_v1":
            return replace(self.parent_spec(self._learnable_source(index), family_law=LEARNABLE_FAMILY_LAW),
                           index=int(index), spec_family=family)
        spec = self.parent_spec(index)
        if family in ("wide_genes_v1", "all_ablation_v1"):
            spec = self._widen(spec)
        if family in ("study_scale_v1", "all_ablation_v1"):
            spec = replace(spec, study_law=study_scale_law(self.seed, spec.dataset_index))
        return replace(spec, spec_family=family)

    def bank_spec(self, index: int) -> TaskSpec:
        """The spec whose dataset the task at ``index`` is cut from (episode 0 of its four-bank slot)."""
        return self.spec((index // BLOCK) * BLOCK + index % 4)

    def observation_mode(self, index: int) -> str:
        """count70_processed30_v1: exactly 30% processed per 20 datasets, by stream position."""
        block, within = divmod(int(index), BLOCK)
        episode, slot = divmod(within, 4)
        dataset = 4 * block + slot
        return "processed" if (dataset + seed_from(episode, 718) % 10) % 10 < 3 else "count"

    def _learnable_source(self, index: int) -> int:
        """learnable_v1 skips datasets of the signed-covariance lane: the window's k-th dataset slot holds the k-th
        dataset of lanes 0-2 from the window start (three of every four)."""
        start = self.family_window[0]
        block, within = divmod(index - start, BLOCK)
        episode, slot = divmod(within, 4)
        kept = 4 * block + slot
        dataset = (start // BLOCK) * 4 + 4 * (kept // 3) + kept % 3
        return (dataset // 4) * BLOCK + 4 * episode + dataset % 4

    def _widen(self, spec: TaskSpec) -> TaskSpec:
        """wide_genes_v1: tasks of panel width 8192 draw 8192 / 16384 / 32768 genes (capped at 50M elements)."""
        spec = replace(spec, wide_bank_genes=32768)
        if spec.target_num_genes != GENES:
            return spec
        u = np.random.default_rng(seed_from(self.seed, spec.dataset_index, spec.episode_index, WIDE_NAMESPACE)).random()
        drawn = int(_pick(WIDE_WIDTHS, u))
        rows = spec.target_num_classes * (spec.support_budget + QUERY_PER_CLASS)
        width = max(w for w, _ in WIDE_WIDTHS if w <= drawn and rows * w <= WIDE_MAX_ELEMENTS)
        return replace(spec, target_num_genes=width, requested_panel_genes=drawn)


# ------------------------------------------------------------------------------------------------ episodes


class NoAdmissibleTarget(ValueError):
    pass


def metadata_labels(public, kind, classes):
    """Donor labels of one public metadata field: native binary / categorical codes or a balanced rank split that
    never splits tied values; ValueError when a class would have fewer than two donors."""
    unique, counts = np.unique(public, return_counts=True)
    codes = np.searchsorted(unique, public)
    if kind == "BinaryMetaVariable":
        if classes != 2 or len(unique) != 2 or np.min(counts) < 2:
            raise ValueError("native binary field cannot give both classes two donors")
        return codes.astype(np.int64)
    if kind == "CategoricalMetaVariable":
        if classes == len(unique) and np.min(counts) >= 2:
            return codes.astype(np.int64)
        if classes != 2:
            raise ValueError("native categories cannot provide the requested classes")
        options = []  # whole-category binary partitions, first category in class zero
        for mask in range(1, 2 ** max(0, len(unique) - 1)):
            labels = np.array([0] + [(mask >> bit) & 1 for bit in range(len(unique) - 1)])[codes]
            size = np.bincount(labels, minlength=2)
            if min(size) >= 2:
                options.append((int(np.square(size - 4).sum()), mask, labels))
        if not options:
            raise ValueError("categories cannot form two groups of two donors")
        return min(options, key=lambda x: x[:2])[2]
    if kind not in ("ContinuousMetaVariable", "DiscreteMetaVariable"):
        raise ValueError(f"unknown metadata type {kind}")
    values = np.asarray(public, dtype=float)
    if not np.isfinite(values).all():
        raise ValueError("non-finite public metadata")
    unique, codes, counts = np.unique(values, return_inverse=True, return_counts=True)
    options = []
    for boundaries in itertools.combinations(range(1, len(unique)), classes - 1):
        labels = np.searchsorted(boundaries, np.arange(len(unique)), side="right")[codes]
        size = np.bincount(labels, minlength=classes)
        if min(size) >= 2:
            options.append((float(np.square(size - len(values) / classes).sum()), boundaries, labels))
    if not options:
        raise ValueError("numeric field cannot be binned without splitting ties")
    return min(options, key=lambda x: x[:2])[2]


def _field_candidates(spec, age_start_dataset):
    """The requested metadata field, then the dataset's other fields in a seeded order."""
    fallback = np.random.default_rng(seed_from(spec.root, spec.dataset_index, spec.episode_index, 901)).permutation(
        np.arange(0 if spec.curriculum_dataset_index >= age_start_dataset else 1, 20))
    return list(dict.fromkeys([spec.metadata_index] + list(fallback)))


def resolve_metadata(bank, spec, age_start_dataset=10000):
    """The first metadata field whose labels give every class two donors (NoAdmissibleTarget if none)."""
    for field in _field_candidates(spec, age_start_dataset):
        try:
            labels = metadata_labels(bank.public_metadata[:, int(field)], bank.registry[int(field)]["type"],
                                     spec.target_num_classes)
        except ValueError:
            continue
        return replace(spec, metadata_index=int(field)), labels
    raise NoAdmissibleTarget(spec.index)


def natural_query_counts(available, total, floor=10):
    """Split ``total`` queries over classes in proportion to available cells (floor 10, capped), total preserved."""
    available = np.asarray(available, dtype=np.int64)
    if available.sum() < total or len(available) * floor > total:
        raise ValueError("natural query allocation cannot satisfy the fixed total")
    counts = np.minimum(np.maximum(floor, np.floor(total * available / available.sum())), available).astype(int)
    while counts.sum() != total:
        room = np.flatnonzero(counts < available) if counts.sum() < total else np.flatnonzero(counts > floor)
        step = 1 if counts.sum() < total else -1
        order = room[np.argsort(-available[room])]
        counts[order[0]] += step
    return counts


def episode_indices(bank, spec, labels=None, *, seed_offset=0, support=None, query=None, diagnostic=False):
    """Flat bank rows of support and query cells, their labels and the gene panel of one episode.

    Metadata targets: per class one query donor and the class's other donors as support, one cell type. Cell type:
    two query donors, six support donors, composition-limited rows and natural query frequency. Donor identity:
    disjoint cells of one donor per class. ``diagnostic``: the held-out rows 0..31 (signal check)."""
    b = spec.support_budget if support is None else support
    q = QUERY_PER_CLASS if query is None else query
    rng = np.random.default_rng(seed_from(spec.support_seed, seed_offset))
    qrng = np.random.default_rng(seed_from(spec.query_seed, seed_offset))
    cells, types = bank.counts.shape[2], bank.counts.shape[1]
    k = spec.target_num_classes
    srows, qrows, sy, qy = [], [], [], []
    selected_types = rng.permutation(types)[:k]
    selected_donors = rng.permutation(DONORS)[:k]
    query_donors = set(qrng.permutation(DONORS)[:2].tolist())
    availability = bank.availability if spec.target_family == "cell_type" and not diagnostic else None
    query_counts = None
    if availability is not None and bank.natural_query_frequency and query is None:
        qd_all = sorted(query_donors)
        query_counts = natural_query_counts(
            [int(availability[qd_all, int(selected_types[label])].sum()) for label in range(k)], k * q)
    for label in range(k):
        if labels is not None:
            members = rng.permutation(np.flatnonzero(labels == label))
            sd, qd = members[1:], members[:1]
            ctypes = [spec.cell_type_index]
        elif spec.target_family == "cell_type":
            sd, qd = np.array([d for d in range(DONORS) if d not in query_donors]), np.array(sorted(query_donors))
            ctypes = [int(selected_types[label])]
        else:
            sd = qd = np.array([int(selected_donors[label])])
            ctypes = [spec.cell_type_index]
        row_range = np.arange(min(DIAGNOSTIC_ROWS, cells)) if diagnostic else np.arange(DIAGNOSTIC_ROWS, cells)

        def pool(donors, composition=True):
            if availability is not None and composition:
                return np.concatenate([(int(d) * types + ct) * cells
                                       + np.arange(DIAGNOSTIC_ROWS, DIAGNOSTIC_ROWS + availability[int(d), ct])
                                       for d in donors for ct in ctypes])
            return np.concatenate([(int(d) * types + ct) * cells + row_range for d in donors for ct in ctypes])
        q_label = q if query_counts is None else int(query_counts[label])
        sp, qp = rng.permutation(pool(sd)), qrng.permutation(pool(qd))
        if spec.target_family == "donor_identity":
            qp = qrng.permutation(sp[b:])
        if len(sp) < b or len(qp) < q_label:
            raise ValueError("requested support/query cells exceed the available cells")
        if len(sd) > 1:  # round robin over support donors so no donor dominates the prompt
            by_donor = [sp[sp // (types * cells) == d] for d in sd]
            if availability is None:
                sp = np.stack(by_donor, axis=1).reshape(-1)
            else:
                sp = np.array([x for group in itertools.zip_longest(*by_donor) for x in group if x is not None],
                              dtype=sp.dtype)
        srows.extend(sp[:b])
        qrows.extend(qp[:q_label])
        sy.extend([label] * b)
        qy.extend([label] * q_label)
    srows, qrows = np.asarray(srows), np.asarray(qrows)
    genes = np.random.default_rng(spec.gene_seed).permutation(bank.counts.shape[-1])[:spec.target_num_genes]
    permutation = np.random.default_rng(spec.class_selection_seed).permutation(k)
    return srows, qrows, permutation[np.asarray(sy)], permutation[np.asarray(qy)], genes


def wide_panel(spec, core):
    """Gene columns of a wide task: the parent panel plus seeded tail genes, joined in a seeded order."""
    width = int(spec.target_num_genes)
    core = np.asarray(core)
    if width <= GENES:
        return core
    rng = np.random.default_rng(seed_from(spec.gene_seed, WIDE_NAMESPACE))
    tail = GENES + rng.choice(int(spec.wide_bank_genes) - GENES, size=width - GENES, replace=False)
    panel = np.concatenate([core, tail.astype(core.dtype)])
    return panel[rng.permutation(panel.size)]


class _Core:
    """The parent part (first 8192 genes) of a bank, as episode_indices sees it."""

    def __init__(self, bank):
        self.counts = bank.counts[..., :GENES]
        self.public_metadata, self.registry = bank.public_metadata, bank.registry
        self.availability, self.natural_query_frequency = bank.availability, bank.natural_query_frequency


def sample_task(bank: Bank, spec: TaskSpec, observation_mode: str = "count", *, age_start_dataset=10000,
                query_per_class: int | None = None) -> Task:
    """Cut one task from its dataset's bank.

    ``query_per_class``: None for the parent law (100 query cells per class, split by natural frequency on priors
    with a composition block); a number fixes the query cells per class, as the TabICLv2 run did with 32
    (support budget and panel width come from the spec: pass ``dataclasses.replace(spec, support_budget=...,
    target_num_genes=delivered_width(...))``). A ValueError other than NoAdmissibleTarget means the bank cannot
    hold the requested cells (the TabICLv2 run counted such tasks as invalid)."""
    if spec.study_law is not None and spec.target_family != "donor_identity":
        if query_per_class is not None:
            raise ValueError("study-scale tasks keep the parent query law")
        return _sample_study_scale(bank, spec, observation_mode, age_start_dataset)
    core = _Core(bank)
    admitted, resolved = True, spec
    try:
        labels = None
        if spec.target_family.startswith("metadata_"):
            resolved, labels = resolve_metadata(core, spec, age_start_dataset)
        si, qi, sy, qy, genes = episode_indices(core, resolved, labels, query=query_per_class)
    except NoAdmissibleTarget:
        admitted = False
        si = qi = sy = qy = np.empty(0, dtype=np.int64)
        genes = np.random.default_rng(spec.gene_seed).permutation(GENES)[:spec.target_num_genes]
    if spec.wide_bank_genes:
        genes = wide_panel(spec, genes)
    elif admitted and spec.filter_signal:  # as in the original, a wide task never runs the signal check
        admitted = signal_detectable(core, resolved, labels)
    return _task(bank.counts, si, qi, sy, qy, genes, resolved, observation_mode, admitted)


def _task(counts, si, qi, sy, qy, genes, spec, observation_mode, admitted):
    flat = counts.reshape(-1, counts.shape[-1])
    return Task(support_x=flat[np.ix_(si, genes)].astype(np.float32), support_y=np.asarray(sy, dtype=np.int64),
                query_x=flat[np.ix_(qi, genes)].astype(np.float32), query_y=np.asarray(qy, dtype=np.int64),
                num_classes=int(spec.target_num_classes), observation_mode=observation_mode, admitted=bool(admitted),
                metadata_index=int(spec.metadata_index), spec=spec)


# ------------------------------------------------------------------------------------------------ signal check


def signal_detectable(bank, spec, labels=None) -> bool:
    """Early tasks only: is the target detectable on held-out diagnostic cells (16 + 16 per class) by a simple
    analytic classifier (EB negative binomial or raw + Pearson prototypes), beyond chance + 0.10 and beyond a
    depth/detection-rate shortcut? (Never fitted on real data or on the training queries.)"""
    si, qi, sy, qy, genes = episode_indices(bank, spec, labels, seed_offset=991, support=16, query=16,
                                            diagnostic=True)
    flat = bank.counts.reshape(-1, bank.counts.shape[-1])
    sx, qx = flat[np.ix_(si, genes)].astype(float), flat[np.ix_(qi, genes)].astype(float)
    k = spec.target_num_classes
    ba = max(float(np.mean(scores.argmax(1) == qy)) for scores in _analytic_scores(sx, sy, qx, k))
    features_s = np.column_stack((np.log1p(sx.sum(1)), (sx > 0).mean(1)))
    features_q = np.column_stack((np.log1p(qx.sum(1)), (qx > 0).mean(1)))
    center, scale = features_s.mean(0), np.maximum(features_s.std(0), 1e-8)
    features_s, features_q = (features_s - center) / scale, (features_q - center) / scale
    prototypes = np.stack([features_s[sy == c].mean(0) for c in range(k)])
    nuisance = float(np.mean(((features_q[:, None] - prototypes[None]) ** 2).sum(2).argmin(1) == qy))
    return bool(ba >= 1. / k + .10 and nuisance < ba - .025)


def _unit_rows(values):
    return values / np.maximum(np.linalg.norm(values, axis=1, keepdims=True), 1.0e-12)


def _zscore_rows(values):
    centered = values - values.mean(axis=1, keepdims=True)
    return centered / np.maximum(np.sqrt(np.mean(centered ** 2, axis=1, keepdims=True)), 1.0e-8)


def _analytic_scores(sx, sy, qx, k):
    """Logits of the EB negative-binomial class likelihood and of the raw + Pearson prototype ensemble."""
    # EB-NB: class compositions shrunk towards the global one by 4 median-depth cells; dispersion 0.1.
    class_counts = np.zeros((k, sx.shape[1]))
    for c in range(k):
        class_counts[c] = sx[sy == c].sum(axis=0)
    class_depths = class_counts.sum(axis=1)
    global_counts = class_counts.sum(axis=0)
    global_p = (global_counts + 0.5) / (float(global_counts.sum()) + 0.5 * sx.shape[1])
    tau = 4.0 * max(float(np.median(sx.sum(axis=1))), 1.0)
    p = np.maximum((class_counts + tau * global_p[None, :]) / (class_depths[:, None] + tau), 1.0e-300)
    p /= p.sum(axis=1, keepdims=True)
    log_p, phi = np.log(p), 0.1
    depths = qx.sum(axis=1)
    pieces = []
    for start in range(0, len(qx), 16):
        values = qx[start:start + 16]
        means = depths[start:start + 16, None, None] * p[None, :, :]
        pieces.append(np.sum(values[:, None, :] * log_p[None, :, :]
                             - (values[:, None, :] + 1.0 / phi) * np.log1p(phi * means), axis=2))
    eb = np.concatenate(pieces, axis=0)
    eb -= eb.mean(axis=1, keepdims=True)
    # Raw cosine to log1p-CP10K class prototypes and Pearson-residual class means, each z-scored per query.
    def raw_rows(x):
        return _unit_rows(np.log1p(10_000.0 * (x / np.maximum(x.sum(axis=1, keepdims=True), 1.0))))
    raw_support = raw_rows(sx)
    prototypes = []
    for c in range(k):
        prototype = raw_support[sy == c].mean(axis=0)
        prototypes.append(prototype / max(float(np.linalg.norm(prototype)), 1.0e-12))
    prototypes = np.stack(prototypes)
    probabilities = (sx.sum(axis=0) + 0.5) / (sx.sum() + 0.5 * sx.shape[1])

    def pearson_rows(x):
        expected = x.sum(axis=1, keepdims=True) * probabilities[None, :]
        return _unit_rows((x - expected) / np.sqrt(np.maximum(expected, 1.0e-8)))
    support_rows = pearson_rows(sx)
    center = support_rows.mean(axis=0)
    centered = support_rows - center[None, :]
    scale = max(max(float(np.mean(np.sum(centered ** 2, axis=1))), 1.0e-12), 1.0e-12)
    class_means = np.stack([centered[sy == c].mean(axis=0) for c in range(k)])
    raw = raw_rows(qx) @ prototypes.T
    pearson = (pearson_rows(qx) - center[None, :]) @ class_means.T / scale
    return eb, 0.5 * (_zscore_rows(raw) + _zscore_rows(pearson))


# ------------------------------------------------------------------------------------------------ large studies


def _log_uniform_int(rng, low, high):
    return int(round(math.exp(rng.uniform(math.log(float(low)), math.log(float(high))))))


def _round_robin(groups):
    return np.stack(groups, axis=1).reshape(-1)


def _study_panel(bank, spec):
    if spec.wide_bank_genes:
        core = np.random.default_rng(spec.gene_seed).permutation(GENES)[:min(int(spec.target_num_genes), GENES)]
        return wide_panel(spec, core)
    return np.random.default_rng(spec.gene_seed).permutation(bank.wide_counts.shape[-1])[:spec.target_num_genes]


def _study_cell_type(bank, spec):
    """Cross-study cell typing on the wide block: query studies never hold support donors."""
    layout, availability = bank.wide_layout, bank.wide_availability
    types, cells = bank.wide_counts.shape[1], bank.wide_counts.shape[2]
    k, b, q = int(spec.target_num_classes), int(spec.support_budget), QUERY_PER_CLASS
    selected = np.random.default_rng(seed_from(spec.support_seed, 0)).permutation(types)[:k]
    srng = np.random.default_rng(seed_from(spec.support_seed, STUDY_EPISODE_NAMESPACE))
    qrng = np.random.default_rng(seed_from(spec.query_seed, STUDY_EPISODE_NAMESPACE))
    studies = spec.study_law[1]
    order = qrng.permutation(studies)
    natural = availability is not None and bank.natural_query_frequency
    need = max(1, math.ceil(b / cells))
    count = max(1, int(round(studies / 4)))
    while True:  # query studies: a quarter of them, more while their donors cannot hold the queries
        query_studies = np.sort(order[:count])
        query_donors = np.flatnonzero(np.isin(layout[:, 0], query_studies))
        support_donors = np.flatnonzero(~np.isin(layout[:, 0], query_studies))
        pools = [int(availability[query_donors, int(t)].sum()) if availability is not None
                 else len(query_donors) * cells for t in selected]
        if (sum(pools) >= k * q) if natural else (min(pools) >= q):
            break
        if count + 1 >= studies:
            raise ValueError("query studies cannot hold the episode's queries")
        count += 1
    if len(support_donors) < need:
        raise ValueError("support studies hold fewer donors than the support budget needs")
    donors_per_class = int(np.clip(_log_uniform_int(srng, 1, 32), need, len(support_donors)))
    pool = srng.permutation(support_donors)[:donors_per_class]
    query_counts = natural_query_counts(pools, k * q) if natural else np.full(k, q)
    srows, qrows, sy, qy = [], [], [], []
    for label, celltype in enumerate(int(t) for t in selected):
        ordered = srng.permutation(pool)
        rows = _round_robin([(int(d) * types + celltype) * cells + srng.permutation(cells) for d in ordered])[:b]
        limit = (lambda d: int(availability[int(d), celltype])) if availability is not None else (lambda d: cells)
        qpool = np.concatenate([(int(d) * types + celltype) * cells + np.arange(limit(d)) for d in query_donors])
        qpicked = qrng.permutation(qpool)[:int(query_counts[label])]
        if len(rows) < b or len(qpicked) < int(query_counts[label]):
            raise ValueError("requested support/query cells exceed the available cells")
        srows.extend(rows.tolist())
        qrows.extend(qpicked.tolist())
        sy.extend([label] * b)
        qy.extend([label] * int(query_counts[label]))
    permutation = np.random.default_rng(spec.class_selection_seed).permutation(k)
    return (np.asarray(srows, dtype=np.int64), np.asarray(qrows, dtype=np.int64), permutation[np.asarray(sy)],
            permutation[np.asarray(qy)], _study_panel(bank, spec))


def many_donor_labels(public, kind, classes, need):
    """Labels of all wide donors for one metadata field; ValueError if a class has fewer than ``need`` donors.
    Numeric fields: balanced rank split, each cut at the unique-value boundary nearest its quantile."""
    unique, counts = np.unique(public, return_counts=True)
    codes = np.searchsorted(unique, public)
    donors = len(public)
    if kind == "BinaryMetaVariable":
        if classes != 2 or len(unique) != 2 or np.min(counts) < need:
            raise ValueError("native binary field cannot give every class the needed donors")
        return codes.astype(np.int64)
    if kind == "CategoricalMetaVariable":
        if classes == len(unique) and np.min(counts) >= need:
            return codes.astype(np.int64)
        if classes != 2:
            raise ValueError("native categories cannot provide the requested classes")
        options = []
        for mask in range(1, 2 ** max(0, len(unique) - 1)):
            labels = np.array([0] + [(mask >> bit) & 1 for bit in range(len(unique) - 1)])[codes]
            size = np.bincount(labels, minlength=2)
            if min(size) >= need:
                options.append((float(np.square(size - donors / 2).sum()), mask, labels))
        if not options:
            raise ValueError("categories cannot form two groups with the needed donors")
        return min(options, key=lambda option: option[:2])[2].astype(np.int64)
    if kind not in ("ContinuousMetaVariable", "DiscreteMetaVariable"):
        raise ValueError(f"unknown metadata type {kind}")
    values = np.asarray(public, dtype=float)
    if not np.isfinite(values).all():
        raise ValueError("non-finite public metadata")
    unique, codes, counts = np.unique(values, return_inverse=True, return_counts=True)
    cumulative = np.cumsum(counts)[:-1]
    if len(cumulative) < classes - 1:
        raise ValueError("too few distinct values for the requested classes")
    boundaries = [int(np.argmin(np.abs(cumulative - cut * donors / classes))) + 1 for cut in range(1, classes)]
    if any(b <= a for a, b in zip(boundaries, boundaries[1:])):
        raise ValueError("ties prevent a balanced rank split")
    labels = np.searchsorted(np.asarray(boundaries), np.arange(len(unique)), side="right")[codes]
    if np.min(np.bincount(labels, minlength=classes)) < need:
        raise ValueError("a rank class has fewer than the needed donors")
    return labels.astype(np.int64)


def _study_metadata(bank, spec, age_start_dataset):
    """Many-donor metadata episode on the wide block: per class d support and q query donors, donor disjoint."""
    cells = bank.wide_counts.shape[2]
    types = bank.wide_counts.shape[1]
    k, b, q = int(spec.target_num_classes), int(spec.support_budget), QUERY_PER_CLASS
    need_support, need_query = max(1, math.ceil(b / cells)), max(1, math.ceil(q / cells))
    for field in (f for f in _field_candidates(spec, age_start_dataset) if f < len(bank.registry)):
        try:
            labels = many_donor_labels(bank.wide_public_metadata[:, field], bank.registry[field]["type"], k,
                                       need_support + need_query)
        except ValueError:
            continue
        spec = replace(spec, metadata_index=int(field))
        break
    else:
        raise NoAdmissibleTarget(spec.index)
    srng = np.random.default_rng(seed_from(spec.support_seed, STUDY_EPISODE_NAMESPACE))
    qrng = np.random.default_rng(seed_from(spec.query_seed, STUDY_EPISODE_NAMESPACE))
    smallest = int(np.bincount(labels, minlength=k).min())
    query_donors = min(int(np.clip(math.ceil(q / cells), 4, 16)), smallest - need_support)
    if query_donors < need_query:
        raise ValueError("metadata class has fewer donors than the support and query donors need")
    support_donors = int(np.clip(_log_uniform_int(srng, 1, 64), need_support, smallest - query_donors))
    celltype = int(spec.cell_type_index)
    srows, qrows, sy, qy = [], [], [], []
    for label in range(k):
        members = srng.permutation(np.flatnonzero(labels == label))
        rows = _round_robin([(int(d) * types + celltype) * cells + srng.permutation(cells)
                             for d in members[:support_donors]])[:b]
        qpicked = _round_robin([(int(d) * types + celltype) * cells + qrng.permutation(cells)
                                for d in members[support_donors:support_donors + query_donors]])[:q]
        if len(rows) < b or len(qpicked) < q:
            raise ValueError("requested support/query cells exceed the available cells")
        srows.extend(rows.tolist())
        qrows.extend(qpicked.tolist())
        sy.extend([label] * b)
        qy.extend([label] * q)
    permutation = np.random.default_rng(spec.class_selection_seed).permutation(k)
    return spec, (np.asarray(srows, dtype=np.int64), np.asarray(qrows, dtype=np.int64), permutation[np.asarray(sy)],
                  permutation[np.asarray(qy)], _study_panel(bank, spec))


def _sample_study_scale(bank, spec, observation_mode, age_start_dataset):
    """Large-study tasks: cross-study cell typing and many-donor metadata on the wide block."""
    try:
        if spec.target_family == "cell_type":
            rows = _study_cell_type(bank, spec)
        else:
            spec, rows = _study_metadata(bank, spec, age_start_dataset)
        admitted = True
    except NoAdmissibleTarget:
        empty = np.empty(0, dtype=np.int64)
        rows, admitted = (empty, empty, empty, empty, _study_panel(bank, spec)), False
    return _task(bank.wide_counts, *rows, spec, observation_mode, admitted)


# ------------------------------------------------------------------------------------------------ the stream


_WORKER_PRIORS: dict = {}
_SINGLE_THREAD = {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}


def _worker_init(priors):
    _WORKER_PRIORS.clear()
    _WORKER_PRIORS.update(priors)


def _worker_bank(prior_key, spec):
    return generate_bank(_WORKER_PRIORS[prior_key], spec)


class TaskStream:
    """Tasks [start, stop) of a run in training order. Datasets are simulated four at a time (one per stream slot)
    in ``workers`` spawned processes, ``prefetch`` datasets ahead; a stream can start at any task index.

    ``priors``: either one prior (dict) or a list of (first task index, prior) pairs (a run whose prior changes
    within its window, e.g. the baseline-to-cellular fork)."""

    def __init__(self, schedule: TaskSchedule, priors, *, start: int, stop: int, workers: int = 4,
                 prefetch: int = 8):
        self.schedule = schedule
        self.priors = [(0, priors)] if isinstance(priors, Mapping) else sorted(priors, key=lambda item: item[0])
        self.start, self.stop = int(start), int(stop)
        self.workers, self.prefetch = int(workers), int(prefetch)

    def _prior_key(self, index):
        return max(i for i, (first, _) in enumerate(self.priors) if first <= index)

    def __iter__(self) -> Iterator[Task]:
        saved = {key: os.environ.get(key) for key in _SINGLE_THREAD}
        os.environ.update(_SINGLE_THREAD)  # spawned simulator workers run single-threaded, as in training
        try:
            yield from self._iterate()
        finally:
            for key, value in saved.items():
                if value is None:
                    os.environ.pop(key, None)
                else:
                    os.environ[key] = value

    def _iterate(self) -> Iterator[Task]:
        context = multiprocessing.get_context("spawn")
        priors = {i: prior for i, (_, prior) in enumerate(self.priors)}
        with ProcessPoolExecutor(self.workers, mp_context=context, initializer=_worker_init,
                                 initargs=(priors,)) as executor:
            first_block, last_block = self.start // BLOCK, (self.stop - 1) // BLOCK
            positions = [block * 4 + slot for block in range(first_block, last_block + 1) for slot in range(4)]
            pending, cursor = {}, 0

            def submit():
                nonlocal cursor
                while cursor < len(positions) and len(pending) < max(4, self.prefetch):
                    position = positions[cursor]
                    bank_index = (position // 4) * BLOCK + position % 4
                    pending[position] = executor.submit(_worker_bank, self._prior_key(bank_index),
                                                        self.schedule.bank_spec(bank_index))
                    cursor += 1
            for block in range(first_block, last_block + 1):
                submit()
                banks = [pending.pop(block * 4 + slot).result() for slot in range(4)]
                submit()
                for index in range(max(self.start, block * BLOCK), min(self.stop, (block + 1) * BLOCK)):
                    yield sample_task(banks[index % 4], self.schedule.spec(index),
                                      self.schedule.observation_mode(index),
                                      age_start_dataset=self.schedule.age_start_dataset)
                del banks
