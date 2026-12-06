"""Clean biology of the mean-program and rare-marker lanes (the schema-5 child task of a dataset).

A gene baseline, sparse signed gene programs and, per class, a log-shift that is a combination of programs (from a
class hierarchy, with sparse markers, optionally bounded and admitted so no class template is dominated by one gene).
Cells add small program, group and donor shifts. The schema-8 task (pyscprior.simulator.schema8) owns everything
else: nuisance, libraries, dispersion, technical effects and the count draw.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from pyscprior.simulator._seeds import keyed_rng

SCHEMA = 5
BASELINE_SHARE_BOUND_ORDER = 4.0  # smooth minimum (v^-n + t^-n)^(-1/n) of the baseline share bound


def _rng(root_seed, namespace, *keys):
    return keyed_rng(SCHEMA, root_seed, namespace, *keys)


class ClassMeanAdmissionError(RuntimeError):
    """Every admission attempt left a class-mean template dominated by one gene."""


@dataclass(frozen=True)
class ChildCoordinate:
    """A cell of the child task: its stochastic key holds no row id and no label."""
    split: str
    public_label: int  # the private class label
    state: int
    donor_id: int
    j: int
    replicate_id: int

    def key(self):
        return (str(self.split), int(self.state), int(self.donor_id), int(self.donor_id) % 4, int(self.j),
                int(self.replicate_id))


def draw_lognormal_baseline(rng, num_genes, law, additive_floor):
    """Heavy-tailed gene baseline: a lognormal body (median 1) with a Splat-style outlier head."""
    log_values = rng.normal(0.0, float(law["log_sigma"]), size=num_genes)
    outliers = rng.random(num_genes) < float(law["outlier_probability"])
    log_values[outliers] = rng.normal(float(law["outlier_log_location"]), float(law["outlier_log_scale"]),
                                      size=int(np.sum(outliers)))
    values = np.exp(log_values - np.max(log_values))
    values /= np.mean(values, dtype=np.float64)
    values += additive_floor
    values /= np.sum(values, dtype=np.float64)
    return values


def hierarchical_class_coefficients(rng, num_classes, num_programs, levels, level_sd_ratio):
    """Class program coefficients from a full a-ary tree of depth ``levels`` pruned to the classes: a leaf sums
    independent increments of its ancestors (SD level_sd_ratio^(level - 1)), so siblings share their parent."""
    branching = max(2, math.ceil(num_classes ** (1.0 / levels)))
    while branching ** levels < num_classes:
        branching += 1
    leaves = np.sort(rng.choice(branching ** levels, size=num_classes, replace=False))
    coefficients = np.zeros((num_classes, num_programs), dtype=np.float64)
    for level in range(1, levels + 1):
        increments = rng.normal(0.0, level_sd_ratio ** (level - 1), size=(branching ** level, num_programs))
        coefficients += increments[leaves // branching ** (levels - level)]
    return coefficients


def bound_baseline_share(values, max_share):
    """Smooth ceiling on the largest gene share of the baseline: each share v becomes (v^-4 + t^-4)^(-1/4),
    renormalised, with t found by bisection so that the largest share is at most ``max_share``."""
    original = np.array(values, dtype=np.float64, copy=True)
    share = float(max_share)
    array = original / np.sum(original, dtype=np.float64)
    if float(np.max(array)) <= share:
        return original
    log_values = np.log(array)
    order = BASELINE_SHARE_BOUND_ORDER

    def bounded(log_ceiling):
        log_bounded = log_values - np.logaddexp(0.0, order * (log_values - log_ceiling)) / order
        result = np.exp(log_bounded - np.max(log_bounded))
        return result / np.sum(result, dtype=np.float64)
    target = share * (1.0 - 1.0e-12)
    low = float(np.min(log_values)) - 20.0
    high = float(np.max(log_values)) + 20.0
    for _ in range(200):
        middle = 0.5 * (low + high)
        if middle in (low, high):
            break
        if float(np.max(bounded(middle))) <= target:
            low = middle
        else:
            high = middle
    return bounded(low)


def bound_gene_weights(baseline, power):
    values = np.power(np.asarray(baseline, dtype=np.float64), float(power))
    return values / float(np.sum(values, dtype=np.float64))


def saturate_log_shifts(values, max_log):
    """Smooth per-gene saturation L * tanh(s / L)."""
    array = np.asarray(values, dtype=np.float64)
    if max_log is None:
        return np.array(array, dtype=np.float64, copy=True)
    return float(max_log) * np.tanh(array / float(max_log))


def class_template_top_shares(baseline, shifts):
    """Largest single-gene share of each class template baseline * exp(shift)."""
    log_values = np.log(np.asarray(baseline, dtype=np.float64))[None, :] + np.asarray(shifts, dtype=np.float64)
    log_values = log_values - np.max(log_values, axis=1, keepdims=True)
    profiles = np.exp(log_values)
    profiles /= np.sum(profiles, axis=1, keepdims=True, dtype=np.float64)
    return np.max(profiles, axis=1)


def metric_mean_energy(rows, weights):
    values = np.asarray(rows, dtype=np.float64)
    metric = np.asarray(weights, dtype=np.float64)
    centered = values - np.sum(values * metric[None, :], axis=1, dtype=np.float64)[:, None]
    return float(np.mean(np.sum(centered * centered * metric[None, :], axis=1, dtype=np.float64)))


def _normalize_rows_in_metric(rows, weights, target):
    """One scale for all rows so their mean energy in metric w is ``target``."""
    values = np.asarray(rows, dtype=np.float64)
    metric = np.asarray(weights, dtype=np.float64)
    centered = values - np.sum(values * metric[None, :], axis=1, dtype=np.float64)[:, None]
    energy = float(np.mean(np.sum(centered * centered * metric[None, :], axis=1, dtype=np.float64)))
    return centered * math.sqrt(float(target) / energy)


def _weighted_center(rows, baseline):
    values = np.asarray(rows, dtype=np.float64)
    return values - (values @ np.asarray(baseline, dtype=np.float64))[:, None]


def _project(coefficients, program_matrix):
    return np.einsum("nk,kg->ng", np.asarray(coefficients, dtype=np.float64),
                     np.asarray(program_matrix, dtype=np.float64), optimize=False)


def _weighted_mean_energy(rows, baseline):
    values = np.asarray(rows, dtype=np.float64)
    return float(np.mean(np.sum(values * values * baseline[None, :], axis=1, dtype=np.float64), dtype=np.float64))


def _normalize_rows_to_energy(rows, baseline, target):
    """One scale for all rows so their mean baseline-weighted energy is ``target``."""
    centered = _weighted_center(rows, baseline)
    return centered * math.sqrt(float(target) / _weighted_mean_energy(centered, baseline))


def _add_markers(dense, markers, genes):
    shifts = np.array(dense, dtype=np.float64, copy=True)
    if markers is None:
        return shifts
    for label, label_genes in enumerate(genes):
        shifts[label, label_genes] += markers[label, label_genes]
    return shifts


class MeanProgramBiology:
    """The child task (schema 5, ``anonymous_random_mean_program_v1``) of the mean and rare lanes."""

    def __init__(self, *, root_seed, num_genes, num_classes, num_programs, minimum_program_genes,
                 program_mask_fraction, program_loading_min, program_loading_max, baseline_gamma_shape,
                 baseline_additive_floor, class_signal_energy, baseline_law=None, class_hierarchy=None,
                 class_shift_bound=None, class_admission=None, baseline_share_bound=None):
        self.root_seed = int(root_seed)
        self.num_genes, self.num_classes, self.num_programs = int(num_genes), int(num_classes), int(num_programs)
        self.minimum_program_genes = int(minimum_program_genes)
        self.program_mask_fraction = float(program_mask_fraction)
        self.program_loading_min, self.program_loading_max = float(program_loading_min), float(program_loading_max)
        self.baseline_gamma_shape = float(baseline_gamma_shape)
        self.baseline_additive_floor = float(baseline_additive_floor)
        self.class_signal_energy = float(class_signal_energy)
        self._baseline_law = baseline_law
        self._class_hierarchy = class_hierarchy
        self._class_shift_bound = class_shift_bound
        self._class_admission = class_admission
        self._baseline_share_bound = baseline_share_bound
        self.class_dense_log_shifts = None
        self.class_marker_log_shifts = None
        self.class_shift_weights = None
        self.class_shift_metric_energy = None
        self.baseline = self._build_baseline()
        self.program_matrix = self._build_programs()
        self.centered_program_matrix = _weighted_center(self.program_matrix, self.baseline)
        self.class_log_shifts = self._build_class_shifts()
        # Cell-state, study, batch and donor terms of the child carry a fixed tiny energy (1e-12): the schema-8 task
        # owns the real nuisance, but these terms are part of the clean profile.
        trace = float(np.sum(self.centered_program_matrix * self.centered_program_matrix * self.baseline[None, :],
                             dtype=np.float64))
        self.cell_state_scale = math.sqrt(1.0e-12 / trace)
        self.study_log_shifts = self._build_group_shifts(8, "study_nuisance", 1.0e-12)
        self.batch_log_shifts = self._build_group_shifts(8, "batch_nuisance", 1.0e-12)
        self.donor_log_shifts = self._build_group_shifts(16, "donor_nuisance", 1.0e-12)

    def _build_baseline(self):
        if self._baseline_law is not None:
            values = draw_lognormal_baseline(_rng(self.root_seed, "baseline_law"), self.num_genes,
                                             self._baseline_law, self.baseline_additive_floor)
        else:
            values = np.asarray(_rng(self.root_seed, "baseline").gamma(
                shape=self.baseline_gamma_shape, scale=1.0, size=self.num_genes), dtype=np.float64)
            values += self.baseline_additive_floor
            values /= np.sum(values, dtype=np.float64)
        if self._baseline_share_bound is not None:
            values = bound_baseline_share(values, self._baseline_share_bound["max_share"])
        return values

    def _build_programs(self):
        mask_size = min(self.num_genes, max(self.minimum_program_genes,
                                            int(math.floor(self.program_mask_fraction * self.num_genes + 0.5))))
        matrix = np.zeros((self.num_programs, self.num_genes), dtype=np.float64)
        for program in range(self.num_programs):
            mask = np.sort(_rng(self.root_seed, "program_mask", program).choice(
                self.num_genes, size=mask_size, replace=False)).astype(np.int64)
            signs = _rng(self.root_seed, "program_sign", program).choice(np.asarray([-1.0, 1.0]), size=mask_size,
                                                                          replace=True)
            if np.all(signs == signs[0]):
                signs[0] = -signs[0]
            magnitudes = np.exp(_rng(self.root_seed, "program_loading", program).uniform(
                math.log(self.program_loading_min), math.log(self.program_loading_max), size=mask_size))
            matrix[program, mask] = signs * magnitudes
        return matrix

    def _draw_class_coefficients(self, attempt):
        suffix = () if attempt == 0 else ("class_admission_attempt", attempt)
        if self._class_hierarchy is not None:
            coefficients = hierarchical_class_coefficients(
                _rng(self.root_seed, "class_hierarchy", *suffix), self.num_classes, self.num_programs,
                self._class_hierarchy["levels"], self._class_hierarchy["level_sd_ratio"])
        else:
            coefficients = _rng(self.root_seed, "class_coefficients", *suffix).normal(
                0.0, 1.0, size=(self.num_classes, self.num_programs))
        coefficients -= np.mean(coefficients, axis=0, keepdims=True)
        return coefficients

    def _draw_class_markers(self, attempt):
        """Sparse finest-level markers: a few genes strongly up in one class."""
        if self._class_hierarchy is None or "marker_fraction" not in self._class_hierarchy:
            return None, None
        suffix = () if attempt == 0 else ("class_admission_attempt", attempt)
        rng = _rng(self.root_seed, "class_markers", *suffix)
        count = max(1, int(round(self._class_hierarchy["marker_fraction"] * self.num_genes)))
        effect = self._class_hierarchy["marker_log_effect"]
        markers = np.zeros((self.num_classes, self.num_genes), dtype=np.float64)
        drawn = []
        for label in range(self.num_classes):
            genes = rng.choice(self.num_genes, size=count, replace=False)
            markers[label, genes] = effect * rng.uniform(0.5, 1.5, size=count)
            drawn.append(genes)
        return markers, tuple(drawn)

    def _build_class_shifts(self):
        if self._class_shift_bound is not None or self._class_admission is not None:
            return self._build_bounded_class_shifts()
        coefficients = self._draw_class_coefficients(0)
        shifts = _normalize_rows_to_energy(_project(coefficients, self.centered_program_matrix), self.baseline,
                                           self.class_signal_energy)
        markers, genes = self._draw_class_markers(0)
        if markers is not None:
            self.class_dense_log_shifts = shifts
            self.class_marker_log_shifts = markers
            shifts = _add_markers(shifts, markers, genes)
        return shifts

    def _build_bounded_class_shifts(self):
        """Class shifts normalised in the metric w ~ baseline^p, saturated (L tanh(s/L)) after the markers, and
        redrawn from derived namespaces while a class template's top gene share exceeds the admission threshold."""
        bound = self._class_shift_bound or {"weight_power": 1.0, "max_log": None}
        power = float(bound["weight_power"])
        max_log = bound["max_log"]
        weights = np.asarray(self.baseline, dtype=np.float64) if power == 1.0 else bound_gene_weights(self.baseline,
                                                                                                   power)
        admission = self._class_admission
        attempts = 1 if admission is None else int(admission["max_attempts"])
        for attempt in range(attempts):
            coefficients = self._draw_class_coefficients(attempt)
            raw = _project(coefficients, self.centered_program_matrix)
            if power == 1.0:
                dense = _normalize_rows_to_energy(raw, self.baseline, self.class_signal_energy)
            else:
                dense = _normalize_rows_in_metric(raw, weights, self.class_signal_energy)
            markers, genes = self._draw_class_markers(attempt)
            shifts = saturate_log_shifts(_add_markers(dense, markers, genes), max_log)
            if admission is None or float(np.max(class_template_top_shares(self.baseline, shifts))) <= \
                    admission["max_top_share"]:
                break
        else:
            raise ClassMeanAdmissionError(f"class-mean admission failed for child root {self.root_seed}")
        self.class_dense_log_shifts = dense
        self.class_marker_log_shifts = markers
        self.class_shift_weights = weights
        self.class_shift_metric_energy = metric_mean_energy(shifts, weights)
        return shifts

    def _build_group_shifts(self, count, namespace, target_energy):
        coefficients = _rng(self.root_seed, namespace, "coefficients").normal(0.0, 1.0,
                                                                              size=(count, self.num_programs))
        coefficients -= np.mean(coefficients, axis=0, keepdims=True)
        return _normalize_rows_to_energy(_project(coefficients, self.centered_program_matrix), self.baseline,
                                         target_energy)

    @property
    def class_presaturation_log_shifts(self):
        """Class shifts before the saturation (dense + markers)."""
        if self.class_dense_log_shifts is None:
            return np.array(self.class_log_shifts, dtype=np.float64, copy=True)
        markers = self.class_marker_log_shifts
        return _add_markers(self.class_dense_log_shifts, markers,
                            None if markers is None else tuple(np.flatnonzero(row) for row in markers))

    @property
    def realized_class_signal_energy(self):
        return _weighted_mean_energy(self.class_log_shifts, self.baseline)

    def clean_profiles(self, coordinates):
        """Clean profiles (cells x genes, unit sum) of child coordinates."""
        coefficients = np.vstack([_rng(self.root_seed, "cell_state", *c.key()).normal(0.0, 1.0,
                                                                                      size=self.num_programs)
                                  for c in coordinates]).astype(np.float64, copy=False)
        shifts = _project(coefficients, self.centered_program_matrix) * self.cell_state_scale
        groups = np.asarray([(0 if c.split == "support" else 4) + int(c.donor_id) % 4 for c in coordinates],
                            dtype=np.int64)
        donors = np.asarray([c.donor_id for c in coordinates], dtype=np.int64)
        shifts += self.study_log_shifts[groups]
        shifts += self.batch_log_shifts[groups]
        shifts += self.donor_log_shifts[donors]
        shifts += self.class_log_shifts[np.asarray([c.public_label for c in coordinates], dtype=np.int64)]
        log_values = np.log(self.baseline)[None, :] + shifts
        log_values -= np.max(log_values, axis=1, keepdims=True)
        profiles = np.exp(log_values)
        profiles /= np.sum(profiles, axis=1, keepdims=True, dtype=np.float64)
        return profiles
