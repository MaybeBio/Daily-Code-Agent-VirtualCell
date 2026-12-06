"""One simulated dataset: the anonymous mixed-program task (schema 8, ``anonymous_mixed_program_v1``).

The root seed fixes everything: its lane (root % 4: mean program, mean program, rare markers, signed covariance),
the clean biology of 8 classes (``MeanProgramBiology`` of the child task, or signed-covariance programs), 16 donors
in 4 studies (``DonorMetadata``: metadata, metadata effects, aging clock) and the nuisance, library, dispersion and
technical effects. A cell is a coordinate (donor, class, draw index); its counts are

    profile  = softmax(log biology + cell state + study/batch/donor shifts + metadata/aging + class x domain + ...)
    lambda   = profile x library (study, batch, donor, cell) x Gamma(shape, 1/shape)
    lambda   -> doublets -> ambient RNA -> 5' bias, FFPE decay, gene scales, jitter -> dropout -> panel mask
    counts   = Poisson(lambda), with the study's absent genes set to zero,

every term from a generator keyed by (root, namespace, cell key), so a cell's counts never depend on the call.
Units: study = batch = donor % 4, plate = donor.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from pyscprior.simulator._seeds import child_seed as _child_seed, keyed_rng
from pyscprior.simulator.child import ChildCoordinate, MeanProgramBiology, bound_baseline_share, \
    class_template_top_shares, draw_lognormal_baseline, saturate_log_shifts
from pyscprior.simulator.donors import DonorMetadata, TargetSpec

SCHEMA = 8
TASK_NAME = "anonymous_mixed_program_v1"
LANE_SCHEDULE = ("mean_program", "mean_program", "rare_marker_multimodal", "signed_covariance")
NUM_STUDIES = 4
DONOR_COHORT_KEY = "donor_cohort"
STUDY_COHORT_KEY = "study_cohort"
_CELL_STATE_USAGE = (0.1, 0.7)
_CELL_STATE_DONORS = 16
_HIDDEN_SUBTYPE_MAX_ENERGY = 2.0
# Technical stack (legacy study, batch and plate effect stacks): scope and parameter supports of each effect.
TECHNICAL_STACK_EFFECTS = ("doublets", "five_prime_bias", "ffpe_decay", "gene_scale_batch", "gene_scale_plate",
                           "expression_jitter", "logistic_dropout", "panel_mask")
TECHNICAL_STACK_SCOPES = {"doublets": "plate", "five_prime_bias": "study", "ffpe_decay": "study",
                          "gene_scale_batch": "batch", "gene_scale_plate": "plate", "expression_jitter": "batch",
                          "logistic_dropout": "batch", "panel_mask": "study"}
TECHNICAL_STACK_UNIT_COUNTS = {"study": 4, "batch": 4, "plate": 16}
TECHNICAL_STACK_UNIT_NAMESPACES = {"study": "technical_stack_study", "batch": "technical_stack_batch",
                                   "plate": "technical_stack_plate"}
_TECHNICAL_STACK_PARAMETERS = {  # (effect, parameter) -> support; doublets.weight is drawn per doublet
    "doublets": {"rate": (0.0, 0.5), "weight": (0.0, 1.0)}, "five_prime_bias": {"alpha": (-3.0, 3.0)},
    "ffpe_decay": {"lambda_per_kb": (0.0, 10.0)}, "gene_scale_batch": {"sigma": (0.0, 3.0)},
    "gene_scale_plate": {"sigma": (0.0, 3.0)}, "expression_jitter": {"sigma": (0.0, 3.0)},
    "logistic_dropout": {"a": (-20.0, 50.0), "b": (0.0, 20.0)}, "panel_mask": {"fraction_genes": (0.01, 1.0)}}
TECHNICAL_STACK_FFPE_MAX_ATTEMPTS = 64
TECHNICAL_STACK_DROPOUT_EPS = 1.0e-8
TECHNICAL_STACK_PARTNER_DRAW_OFFSET = 900_000_000  # a doublet partner is a fresh virtual cell of its donor
TECHNICAL_STACK_PARTNER_DRAWS = 100_000_000


def _rng(root_seed, namespace, *keys):
    return keyed_rng(SCHEMA, root_seed, namespace, *keys)


def child_seed(root_seed, namespace, *keys):
    return _child_seed(SCHEMA, root_seed, namespace, *keys)


def _pair(values):
    return float(values[0]), float(values[1])


def _draw_uniform(root_seed, namespace, bounds):
    low, high = bounds
    return low if high == low else float(_rng(root_seed, "lane_hyperparameters", namespace).uniform(low, high))


def _draw_log_uniform(root_seed, namespace, bounds):
    low, high = bounds
    if high == low:
        return low
    return float(math.exp(_rng(root_seed, "lane_hyperparameters", namespace).uniform(math.log(low), math.log(high))))


def _weighted_center(rows, weights):
    values = np.asarray(rows, dtype=np.float64)
    means = np.sum(values * np.asarray(weights, dtype=np.float64)[None, :], axis=1, dtype=np.float64)
    return values - means[:, None]


def _normalize_rows_to_energy(rows, baseline, target):
    """Each row centred and scaled to baseline-weighted energy ``target``."""
    centered = _weighted_center(rows, baseline)
    energies = np.sum(centered * centered * np.asarray(baseline, dtype=np.float64)[None, :], axis=1,
                      dtype=np.float64)
    return centered * np.sqrt(float(target) / energies)[:, None]


def _saturated_centring_shift(totals, weights, center, max_log):
    """Per-gene c with sum_k w_k L tanh((t_k - c)/L) = L tanh(x/L), by bisection."""
    totals = np.asarray(totals, dtype=np.float64)
    weights = np.asarray(weights, dtype=np.float64)
    center = np.asarray(center, dtype=np.float64)
    scale = float(max_log)
    target = np.tanh(center / scale)
    low = np.min(totals, axis=0) - center
    high = np.max(totals, axis=0) - center
    for _ in range(80):
        middle = 0.5 * (low + high)
        above = weights @ np.tanh((totals - middle[None, :]) / scale) > target
        low = np.where(above, middle, low)
        high = np.where(above, high, middle)
    return 0.5 * (low + high)


def _softmax_rows(log_values):
    log_values = log_values - np.max(log_values, axis=1, keepdims=True)
    profiles = np.exp(log_values)
    profiles /= np.sum(profiles, axis=1, keepdims=True, dtype=np.float64)
    return profiles


def _reprofile(profile, shift):
    """One row: log profile plus ``shift``, renormalised."""
    log_values = np.log(np.maximum(profile, 1.0e-300)) + shift
    log_values -= float(np.max(log_values))
    out = np.exp(log_values)
    return out / np.sum(out, dtype=np.float64)


# ------------------------------------------------------------------------------------------------ coordinates


@dataclass(frozen=True)
class Coordinate:
    """A cell: its donor, public class and draw; its stochastic key holds no label."""
    split: str
    public_label: int
    row_id: int
    state: int
    donor_id: int
    j: int
    replicate_id: int

    @property
    def study_id(self):
        return int(self.donor_id) % 4

    batch_id = study_id

    def stochastic_key(self):
        return (self.split, int(self.row_id), int(self.state), int(self.donor_id), int(self.donor_id) % 4,
                int(self.j), int(self.replicate_id))


def coordinate_for_draw(donor_index, public_label, draw_index):
    """Draw ``draw_index`` of donor ``donor_index`` in class ``public_label`` (row id = donor * 1e9 + draw)."""
    donor, draw = int(donor_index), int(draw_index)
    return Coordinate(split="support" if donor < 8 else "query", public_label=int(public_label),
                      row_id=donor * 1_000_000_000 + draw, state=(draw % 15) // 5, donor_id=donor, j=draw % 5,
                      replicate_id=draw // 15)


# ------------------------------------------------------------------------------------------------ opt-in blocks


def draw_study_gene_absence(root_seed, num_genes, study_probability, fraction, study_keys=()):
    """Whole-study gene absence: each study is active with ``study_probability`` and then misses
    round(f * genes) genes, f ~ U[fraction] (always drawn)."""
    low, high = float(fraction[0]), float(fraction[1])
    measured = np.ones((NUM_STUDIES, int(num_genes)), dtype=bool)
    active_studies, drawn_fractions = [], []
    for study in range(NUM_STUDIES):
        active = bool(_rng(root_seed, "study_gene_absence", "active", study, *study_keys).random()
                      < float(study_probability))
        drawn = float(_rng(root_seed, "study_gene_absence", "fraction", study, *study_keys).uniform(low, high))
        count = int(round(drawn * int(num_genes))) if active else 0
        absent = np.sort(_rng(root_seed, "study_gene_absence", "genes", study, *study_keys).choice(
            int(num_genes), size=count, replace=False))
        measured[study, absent] = False
        active_studies.append(active)
        drawn_fractions.append(drawn)
    return measured, active_studies, drawn_fractions


def draw_study_detection(root_seed, logit_a, logit_b, study_keys=()):
    """Per-study detection curves (logit_a, logit_b), each uniform on its range."""
    return np.asarray([[float(_rng(root_seed, "study_detection", "logit_a", study, *study_keys).uniform(
        float(logit_a[0]), float(logit_a[1]))),
        float(_rng(root_seed, "study_detection", "logit_b", study, *study_keys).uniform(
            float(logit_b[0]), float(logit_b[1])))] for study in range(NUM_STUDIES)], dtype=np.float64)


def draw_ambient_rna_batch_means(root_seed, batch_mean, high_probability, high_cap):
    """Per batch a log-uniform mean contamination, doubled (capped) with probability ``high_probability``."""
    low, high = float(batch_mean[0]), float(batch_mean[1])
    means = []
    for batch in range(4):
        value = low if high == low else float(math.exp(_rng(root_seed, "ambient_rna_batch", "batch_mean", batch)
                                                       .uniform(math.log(low), math.log(high))))
        flag = bool(_rng(root_seed, "ambient_rna_batch", "high", batch).random() < float(high_probability))
        means.append(min(2.0 * value, float(high_cap)) if flag else value)
    return np.asarray(means, dtype=np.float64)


def draw_ambient_rna_fraction(root_seed, key, redraw, batch_mean, concentration):
    """A cell's ambient fraction alpha ~ Beta(kappa * mean, kappa * (1 - mean))."""
    mean, kappa = float(batch_mean), float(concentration)
    return float(_rng(root_seed, "ambient_rna_cell", *key, int(redraw)).beta(kappa * mean, kappa * (1.0 - mean)))


def apply_ambient_rna(expected, fraction, profile):
    """lambda' = (1 - alpha) lambda + alpha L p, L = sum lambda: the soup keeps the cell's library."""
    values = np.asarray(expected, dtype=np.float64)
    alpha = float(fraction)
    library = float(np.sum(values, dtype=np.float64))
    return (1.0 - alpha) * values + (alpha * library) * np.asarray(profile, dtype=np.float64)


def draw_technical_stack_value(rng, law, support):
    """One draw of a parameter law (uniform, log_uniform, normal, lognormal, beta), clipped into ``support``."""
    kind = law["distribution"]
    if kind == "uniform":
        low, high = float(law["range"][0]), float(law["range"][1])
        value = low if high == low else float(rng.uniform(low, high))
    elif kind == "log_uniform":
        low, high = float(law["range"][0]), float(law["range"][1])
        value = low if high == low else float(math.exp(rng.uniform(math.log(low), math.log(high))))
    elif kind == "normal":
        mu, sigma = float(law["mu"]), float(law["sigma"])
        value = mu if sigma == 0.0 else float(rng.normal(mu, sigma))
    elif kind == "lognormal":
        mu, sigma = float(law["mu"]), float(law["sigma"])
        value = math.exp(mu) if sigma == 0.0 else float(rng.lognormal(mu, sigma))
    elif kind == "beta":
        value = float(rng.beta(float(law["alpha"]), float(law["beta"])))
    else:
        raise ValueError(f"unknown technical-stack distribution {kind!r}")
    return float(min(max(value, float(support[0])), float(support[1])))


def ffpe_decay_factor(gene_lengths, lambda_per_kb):
    """exp(-lambda / 1000 * L): degradation removes molecules from long transcripts."""
    return np.exp(-(float(lambda_per_kb) / 1000.0) * np.asarray(gene_lengths, dtype=np.float64))


def draw_technical_stack_unit(root_seed, effect, unit, block, gene_lengths):
    """Realised parameters of one effect at one unit: active with ``probability``; FFPE redraws lambda until the
    gene-mean decay factor reaches ``min_mean_factor``."""
    namespace = TECHNICAL_STACK_UNIT_NAMESPACES[TECHNICAL_STACK_SCOPES[effect]]
    index = int(unit)
    if not block["enabled"] or not (_rng(root_seed, namespace, effect, "active", index).random()
                                    < float(block["probability"])):
        return {"active": False}
    result = {"active": True}
    for name, support in _TECHNICAL_STACK_PARAMETERS[effect].items():
        if (effect, name) == ("doublets", "weight") or effect == "ffpe_decay":
            continue
        result[name] = draw_technical_stack_value(_rng(root_seed, namespace, effect, name, index), block[name],
                                                  support)
    if effect == "ffpe_decay":
        floor = float(block["min_mean_factor"])
        for attempt in range(TECHNICAL_STACK_FFPE_MAX_ATTEMPTS):
            value = draw_technical_stack_value(_rng(root_seed, namespace, effect, "lambda_per_kb", index, attempt),
                                               block["lambda_per_kb"], (0.0, 10.0))
            if float(np.mean(ffpe_decay_factor(gene_lengths, value), dtype=np.float64)) >= floor:
                break
        else:
            raise ValueError(f"FFPE decay drew no admissible lambda (root {root_seed}, study {index})")
        result["lambda_per_kb"] = value
    return result


def apply_library_preserving_factor(expected, factor):
    """lambda x factor, rescaled to the cell's expected library (a factor of 1 returns lambda bitwise)."""
    values = np.asarray(expected, dtype=np.float64)
    scaled = values * np.asarray(factor, dtype=np.float64)
    before = float(np.sum(values, dtype=np.float64))
    after = float(np.sum(scaled, dtype=np.float64))
    if not math.isfinite(after) or after <= 0.0:
        return scaled
    return scaled * (before / after)


def draw_technical_stack_doublet(root_seed, coordinate, redraw, rate, weight_law, num_classes):
    """With probability ``rate`` the droplet holds a second, virtual cell of the same batch: a class uniform on the
    task's classes, a donor uniform on the cell's split donors of its study, a fresh draw index; weight ~ law."""
    rng = _rng(root_seed, "technical_stack_doublet", *coordinate.stochastic_key(), int(redraw))
    if not rng.random() < float(rate):
        return None
    partner_label = int(rng.integers(int(num_classes)))
    partner_donor = (0 if coordinate.split == "support" else 8) + int(coordinate.study_id) + 4 * int(rng.integers(2))
    draw = TECHNICAL_STACK_PARTNER_DRAW_OFFSET + int(rng.integers(TECHNICAL_STACK_PARTNER_DRAWS))
    weight = draw_technical_stack_value(rng, weight_law, (0.0, 1.0))
    return {"partner": Coordinate(split=coordinate.split, public_label=partner_label,
                                  row_id=partner_donor * 1_000_000_000 + draw, state=(draw % 15) // 5,
                                  donor_id=partner_donor, j=draw % 5, replicate_id=draw // 15),
            "weight": weight}


# ------------------------------------------------------------------------------------------------ the task


class Schema8Task:
    """One simulated dataset (see the module docstring); ``observe(coordinates)`` gives its counts."""

    def __init__(self, config):
        task = config["task_distribution"]
        self.root_seed = int(task["root_seed"])
        self.permutation_seed = int(task["permutation_seed"])
        self.num_genes = int(task["num_genes"])
        self.num_classes = int(task["num_classes"])
        self.lane = LANE_SCHEDULE[self.root_seed % 4]  # family P_mixed_anonymous, view support
        self.baseline_gamma_shape = float(task["baseline_gamma_shape"])
        self.baseline_additive_floor = float(task["baseline_additive_floor"])
        self.aggregate_meta = {name: float(value) for name, value in task["aggregate_meta"].items()}
        self.dispersion_meta = {name: float(value) for name, value in task["dispersion_meta"].items()}
        mean_cfg, rare_cfg = task["mean_program"], task["rare_marker_multimodal"]
        cov_cfg, nuisance = task["signed_covariance"], task["outer_nuisance"]
        self.rare_minimum_marker_genes = int(rare_cfg["minimum_marker_genes"])
        self.donor_cohort = int(task.get("donor_cohort", 0))
        self.study_cohort = int(task.get("study_cohort", 0))
        # Study-level draws take _study_keys; donor- and cell-level draws take _cohort_keys (donor cohort key, then
        # study cohort key, each only when non-zero), so instance (0, 0) mixes no key anywhere.
        self._study_keys = () if self.study_cohort == 0 else (STUDY_COHORT_KEY, self.study_cohort)
        self._cohort_keys = (() if self.donor_cohort == 0 else (DONOR_COHORT_KEY, self.donor_cohort)) \
            + self._study_keys
        cell_state_cfg = task.get("cell_state_structure")
        self.cell_state_energy_metric = "uniform_gene_weights"
        self.cell_state_max_log = None
        if cell_state_cfg is not None:
            self.cell_state_energy_metric = str(cell_state_cfg.get("energy_metric", "uniform_gene_weights"))
            if "max_log" in cell_state_cfg:
                self.cell_state_max_log = float(cell_state_cfg["max_log"])
        self.cell_noise_zero_mean = bool((task.get("cell_noise_aging") or {}).get("zero_mean", False))
        library_cfg = task.get("donor_library")
        self.donor_library_min_log = None
        if library_cfg is not None and "min_library" in library_cfg:
            self.donor_library_min_log = math.log(float(library_cfg["min_library"]))
        self.class_shift_bound = None
        if "class_shift_bound" in task:
            bound = task["class_shift_bound"]
            self.class_shift_bound = {"weight_power": float(bound.get("weight_power", 1.0)),
                                      "max_log": None if bound.get("max_log") is None else float(bound["max_log"])}
        self.class_mean_admission = None
        if "class_mean_admission" in task:
            admission = task["class_mean_admission"]
            self.class_mean_admission = {"max_top_share": float(admission.get("max_top_share", 0.35)),
                                         "max_attempts": int(admission.get("max_attempts", 16))}
        self.baseline_share_bound = None
        if "baseline_share_bound" in task:
            self.baseline_share_bound = {"max_share": float(task["baseline_share_bound"]["max_share"])}
        dropout = task.get("observation_dropout")
        self.dropout_scope = None if dropout is None or not dropout["enabled"] else str(dropout.get("scope",
                                                                                                    "dataset"))
        absence = task.get("study_gene_absence")
        self.study_gene_absence = absence if absence is not None and absence["enabled"] else None
        ambient = task.get("ambient_rna")
        self.ambient_rna_config = ambient if ambient is not None and ambient["enabled"] else None
        stack = task.get("technical_stack")
        self.technical_stack_config = stack if stack is not None and any(
            stack[effect]["enabled"] for effect in TECHNICAL_STACK_EFFECTS) else None

        self._drawn = self._draw_hyperparameters(task, mean_cfg, rare_cfg, cov_cfg, nuisance, dropout)
        self.baseline_law = None
        if "baseline_law" in task:
            self.baseline_law = {key: _draw_uniform(self.root_seed, f"baseline_law.{key}", _pair(bounds))
                                 for key, bounds in task["baseline_law"].items()}
        self.cell_state = None
        if cell_state_cfg is not None:
            self.cell_state = {key: _draw_uniform(self.root_seed, f"cell_state_structure.{key}", _pair(bounds))
                               for key, bounds in cell_state_cfg.items()
                               if key not in {"num_programs", "active_probability", "energy_metric", "max_log"}}
            low, high = cell_state_cfg["num_programs"]
            self.cell_state["num_programs"] = int(_rng(self.root_seed, "lane_hyperparameters",
                                                       "cell_state_structure.num_programs").integers(low, high + 1))
            self.cell_state_active_probability = _pair(cell_state_cfg["active_probability"])
        self.donor_library = None
        if library_cfg is not None:
            self.donor_library = {key: _draw_uniform(self.root_seed, f"donor_library.{key}", _pair(bounds))
                                  for key, bounds in library_cfg.items() if key != "min_library"}
        self.class_hierarchy = None
        if "class_hierarchy" in task:
            hierarchy = task["class_hierarchy"]
            low, high = hierarchy["levels"]
            self.class_hierarchy = {
                "levels": int(_rng(self.root_seed, "lane_hyperparameters", "class_hierarchy.levels").integers(
                    low, high + 1)),
                "level_sd_ratio": _draw_uniform(self.root_seed, "class_hierarchy.level_sd_ratio",
                                                _pair(hierarchy["level_sd_ratio"])),
                **{key: _draw_uniform(self.root_seed, f"class_hierarchy.{key}", _pair(hierarchy[key]))
                   for key in ("marker_fraction", "marker_log_effect") if key in hierarchy}}
        self._child_root = child_seed(self.root_seed, "lane_task_root", self.lane)
        self._child_task = self._build_child_task()
        self.class_presaturation_log_shifts = None
        if self._child_task is not None and self.class_shift_bound is not None \
                and self.class_shift_bound["max_log"] is not None:
            self.class_presaturation_log_shifts = self._child_task.class_presaturation_log_shifts
        if self._child_task is None:
            self.baseline = self._build_covariance_baseline()
            self.covariance_program_matrix = self._build_covariance_programs()
        else:
            self.baseline = np.asarray(self._child_task.baseline, dtype=np.float64)
            self.covariance_program_matrix = np.zeros((0, self.num_genes), dtype=np.float64)
        target = config["foundation_target"]
        self.donors = DonorMetadata(config, root_seed=self.root_seed, baseline=self.baseline,
                                    spec=TargetSpec(int(target["metadata_index"]),
                                                    float(target["metadata_effect_energy"]),
                                                    float(target.get("selected_target_multiplier", 1.0)),
                                                    float(target.get("other_metadata_multiplier", 1.0))),
                                    cohort_keys=self._cohort_keys)
        self._build_age_structure(task)
        self._build_hidden_subtypes(task)
        self.public_to_private_labels = _rng(self.root_seed, "public_label_bijection").permutation(self.num_classes)
        self.gene_permutation = _rng(self.root_seed, "gene_permutation", self.permutation_seed).permutation(
            self.num_genes)
        self.study_log_shifts = self._build_group_shifts(4, "study_nuisance", self._drawn["study_nuisance_energy"],
                                                         self._study_keys)
        self.batch_log_shifts = self._build_group_shifts(4, "batch_nuisance", self._drawn["batch_nuisance_energy"],
                                                         self._study_keys)
        self.donor_log_shifts = self._build_group_shifts(16, "donor_nuisance", self._drawn["donor_nuisance_energy"],
                                                         self._cohort_keys)
        self.class_domain_active = bool(self._drawn.get("class_domain_interaction_active", False))
        if self.class_domain_active:
            self.class_study_log_shifts = self._build_class_domain_shifts(
                4, "class_study_interaction", float(self._drawn["class_study_interaction_energy"]), self._study_keys)
            self.class_donor_log_shifts = self._build_class_domain_shifts(
                16, "class_donor_interaction", float(self._drawn["class_donor_interaction_energy"]),
                self._cohort_keys)
        self.trajectory_active = bool(self._drawn.get("trajectory_active", False))
        if self.trajectory_active:
            self.trajectory_log_directions = self._build_trajectory_directions(float(self._drawn["trajectory_energy"]))
        self.study_log_libraries = np.asarray(
            [_rng(self.root_seed, "study_log_library", index, *self._study_keys).normal(
                0.0, self.aggregate_meta["study_sigma"]) for index in range(4)], dtype=np.float64)
        self.batch_log_libraries = np.asarray(
            [_rng(self.root_seed, "batch_log_library", index, *self._study_keys).normal(
                0.0, self.aggregate_meta["batch_sigma"]) for index in range(4)], dtype=np.float64)
        self.donor_log_libraries = None
        if self.donor_library is not None:  # study -> batch -> donor -> cell library hierarchy
            self.study_log_libraries = self.study_log_libraries * self.donor_library["study_sigma_multiplier"]
            self.batch_log_libraries = self.batch_log_libraries * self.donor_library["batch_sigma_multiplier"]
            self.donor_log_libraries = np.asarray(
                [_rng(self.root_seed, "donor_log_library", donor, *self._cohort_keys).normal(
                    0.0, self.donor_library["donor_sigma"]) for donor in range(16)], dtype=np.float64)
        self._build_dispersion(task)
        self.cell_state_programs = None
        self.cell_state_gene_offsets = None
        self.cell_state_donor_activity = None
        if self.cell_state is not None:
            self.cell_state_programs, self.cell_state_activity, self.cell_state_quality = \
                self._build_cell_state_programs()
            if "cell_state_donor_usage" in task:
                self._build_cell_state_donor_usage(task["cell_state_donor_usage"])
        self.rare_marker_masks = self._build_rare_marker_masks()
        self._build_study_observation_blocks(dropout)
        self._build_ambient_rna_block()
        self._build_technical_stack()

    # -------------------------------------------------------------------- hyperparameters
    def _draw_hyperparameters(self, task, mean_cfg, rare_cfg, cov_cfg, nuisance, dropout):
        root = self.root_seed
        drawn = {"cell_state_energy": _draw_log_uniform(root, f"{self.lane}.cell_state_energy",
                                                        _pair(nuisance["cell_state_energy"][self.lane]))}
        for name in ("study_nuisance_energy", "batch_nuisance_energy", "donor_nuisance_energy"):
            drawn[name] = _draw_log_uniform(root, name, _pair(nuisance[name]))
        meta = self.dispersion_meta
        drawn["dispersion_shape_geometric_mean"] = _draw_log_uniform(root, "dispersion_shape_geometric_mean", (
            meta["gamma_shape_geometric_mean_min"], meta["gamma_shape_geometric_mean_max"]))
        drawn["dispersion_shape_log_sd"] = _draw_log_uniform(root, "dispersion_shape_log_sd", (
            meta["gamma_shape_log_sd_min"], meta["gamma_shape_log_sd_max"]))
        domain = task.get("class_domain_interaction")
        if domain is not None:
            active = bool(_rng(root, "class_domain_interaction_enabled").random() < float(
                domain["enabled_probability"]))
            drawn["class_domain_interaction_active"] = active
            if active:
                drawn["class_study_interaction_energy"] = _draw_log_uniform(root, "class_study_interaction_energy",
                                                                            _pair(domain["study_energy"]))
                drawn["class_donor_interaction_energy"] = _draw_log_uniform(root, "class_donor_interaction_energy",
                                                                            _pair(domain["donor_energy"]))
        if self.dropout_scope == "dataset":
            drawn["observation_dropout_active"] = True
            drawn["observation_dropout_logit_a"] = _draw_uniform(root, "observation_dropout_logit_a",
                                                                 _pair(dropout["logit_a"]))
            drawn["observation_dropout_logit_b"] = _draw_uniform(root, "observation_dropout_logit_b",
                                                                 _pair(dropout["logit_b"]))
        trajectory = task.get("trajectory")
        if trajectory is not None:
            active = bool(_rng(root, "trajectory_enabled").random() < float(trajectory["enabled_probability"]))
            drawn["trajectory_active"] = active
            if active:
                drawn["trajectory_energy"] = _draw_log_uniform(root, "trajectory_energy", _pair(trajectory["energy"]))
                drawn["trajectory_position_jitter_sigma"] = _draw_uniform(
                    root, "trajectory_position_jitter_sigma", _pair(trajectory["position_jitter_sigma"]))
        if self.lane == "mean_program":
            drawn.update(num_programs=int(mean_cfg["num_programs"]),
                         program_mask_fraction=_draw_uniform(root, "mean.program_mask_fraction",
                                                             _pair(mean_cfg["program_mask_fraction"])),
                         program_loading=_pair(mean_cfg["program_loading"]),
                         class_signal_energy=_draw_log_uniform(root, "mean.class_signal_energy",
                                                               _pair(mean_cfg["class_signal_energy"])),
                         minimum_program_genes=int(mean_cfg["minimum_program_genes"]))
        elif self.lane == "rare_marker_multimodal":
            drawn.update(num_programs=int(rare_cfg["num_programs"]),
                         program_mask_fraction=_draw_uniform(root, "rare.program_mask_fraction",
                                                             _pair(rare_cfg["program_mask_fraction"])),
                         program_loading=_pair(rare_cfg["program_loading"]),
                         class_signal_energy=_draw_log_uniform(root, "rare.stable_class_signal_energy",
                                                               _pair(rare_cfg["stable_class_signal_energy"])),
                         marker_fraction=_draw_uniform(root, "rare.marker_fraction",
                                                       _pair(rare_cfg["marker_fraction"])),
                         activation_probability=_draw_uniform(root, "rare.activation_probability",
                                                              _pair(rare_cfg["activation_probability"])),
                         marker_log_effect=_draw_log_uniform(root, "rare.marker_log_effect",
                                                             _pair(rare_cfg["marker_log_effect"])),
                         continuous_log_amplitude_sigma=_draw_log_uniform(
                             root, "rare.continuous_log_amplitude_sigma",
                             _pair(rare_cfg["continuous_log_amplitude_sigma"])),
                         minimum_program_genes=int(rare_cfg["minimum_program_genes"]))
        else:
            fraction = _draw_uniform(root, "covariance.program_gene_fraction", _pair(cov_cfg["program_gene_fraction"]))
            program_genes = min(max(2, int(math.floor(fraction * self.num_genes + 0.5))), self.num_genes // 6)
            drawn.update(program_genes=program_genes, program_loading=_pair(cov_cfg["program_loading"]),
                         class_signal_energy=_draw_log_uniform(root, "covariance.class_signal_energy",
                                                               _pair(cov_cfg["class_signal_energy"])),
                         correlation_rho=_draw_uniform(root, "covariance.correlation_rho",
                                                       _pair(cov_cfg["correlation_rho"])))
        return drawn

    def _build_child_task(self):
        if self.lane not in {"mean_program", "rare_marker_multimodal"}:
            return None
        drawn = self._drawn
        return MeanProgramBiology(
            root_seed=self._child_root, num_genes=self.num_genes, num_classes=self.num_classes,
            num_programs=drawn["num_programs"], minimum_program_genes=drawn["minimum_program_genes"],
            program_mask_fraction=drawn["program_mask_fraction"], program_loading_min=drawn["program_loading"][0],
            program_loading_max=drawn["program_loading"][1], baseline_gamma_shape=self.baseline_gamma_shape,
            baseline_additive_floor=self.baseline_additive_floor, class_signal_energy=drawn["class_signal_energy"],
            baseline_law=self.baseline_law, class_hierarchy=self.class_hierarchy,
            class_shift_bound=self.class_shift_bound, class_admission=self.class_mean_admission,
            baseline_share_bound=self.baseline_share_bound)

    # -------------------------------------------------------------------- signed-covariance lane
    def _build_covariance_baseline(self):
        if self.baseline_law is not None:
            values = draw_lognormal_baseline(_rng(self.root_seed, "lane_task_root", self.lane, "baseline_law"),
                                             self.num_genes, self.baseline_law, self.baseline_additive_floor)
        else:
            values = np.asarray(_rng(self.root_seed, "lane_task_root", self.lane, "baseline").gamma(
                shape=self.baseline_gamma_shape, scale=1.0, size=self.num_genes), dtype=np.float64)
            values += self.baseline_additive_floor
            values /= np.sum(values, dtype=np.float64)
        if self.baseline_share_bound is not None:
            values = bound_baseline_share(values, self.baseline_share_bound["max_share"])
        return values

    def _build_covariance_programs(self):
        """Six signed programs of disjoint gene blocks, each centred and scaled to energy E/6 (first proposal whose
        energies are exact and whose loadings stay below one)."""
        program_genes = int(self._drawn["program_genes"])
        target = float(self._drawn["class_signal_energy"]) / 6
        loading_min, loading_max = self._drawn["program_loading"]
        prefix = ("lane_task_root", self.lane, "covariance_program_attempt")
        for attempt in range(64):
            order = _rng(self.root_seed, *prefix, attempt, "gene_order").permutation(self.num_genes)
            blocks = order[: 6 * program_genes].reshape(6, program_genes)
            matrix = np.zeros((6, self.num_genes), dtype=np.float64)
            valid = True
            for program in range(6):
                indices = np.sort(blocks[program]).astype(np.int64, copy=False)
                signs = _rng(self.root_seed, *prefix, attempt, "signs", program).choice(
                    np.asarray([-1.0, 1.0]), size=program_genes)
                loadings = np.exp(_rng(self.root_seed, *prefix, attempt, "loadings", program).uniform(
                    math.log(loading_min), math.log(loading_max), size=program_genes))
                raw = np.asarray(signs * loadings, dtype=np.float64)
                weights = self.baseline[indices]
                raw -= np.dot(raw, weights) / np.sum(weights, dtype=np.float64)
                energy = float(np.sum(raw * raw * weights, dtype=np.float64))
                if not math.isfinite(energy) or energy <= 0.0:
                    valid = False
                    break
                matrix[program, indices] = raw * math.sqrt(target / energy)
            if not valid:
                continue
            realized = np.sum(matrix * matrix * self.baseline[None, :], axis=1, dtype=np.float64)
            if not np.allclose(realized, target, rtol=1.0e-12, atol=1.0e-15):
                continue
            if float(np.max(np.abs(matrix), initial=0.0)) >= 1.0 - 1.0e-12:
                continue
            return matrix
        raise RuntimeError("signed covariance lane exhausted 64 program proposals")

    def _covariance_latent_rows(self, coordinates):
        """z = (u_1, c_1 u_1 e_1, ..., u_3, c_3 u_3 e_3): random signs u, a 3-bit class code c and agreement
        e = +1 with probability (1 + rho) / 2, so classes differ only in the signed covariance of program pairs."""
        codebook = np.asarray([[1.0 if ((label >> bit) & 1) == 0 else -1.0 for bit in range(3)]
                               for label in range(8)], dtype=np.float64)
        rho = float(self._drawn["correlation_rho"])
        rows = []
        for coordinate in coordinates:
            key = self._stochastic_key(coordinate)
            u = _rng(self.root_seed, "lane_task_root", self.lane, "latent_u", *key).choice(np.asarray([-1.0, 1.0]),
                                                                                           size=3)
            uniforms = _rng(self.root_seed, "lane_task_root", self.lane, "latent_e_uniform", *key).random(3)
            e = np.where(uniforms < (1.0 + rho) / 2.0, 1.0, -1.0)
            z = np.empty(6, dtype=np.float64)
            z[0::2] = u
            z[1::2] = codebook[int(self.public_to_private_labels[int(coordinate.public_label)])] * u * e
            rows.append(z)
        return np.vstack(rows)

    # -------------------------------------------------------------------- biology structure
    def _build_hidden_subtypes(self, task):
        """Unlabelled subpopulations: a class splits with some probability into S subtypes with Dirichlet
        proportions; subtype offsets live in the child's program space at energy_ratio x the class energy."""
        self.hidden_subtype_log_shifts = None
        cfg = task.get("hidden_subtypes")
        if cfg is None or self._child_task is None:
            return
        self.hidden_subtype_centering = cfg.get("centering")
        params = {key: _draw_uniform(self.root_seed, f"hidden_subtypes.{key}", _pair(cfg[key]))
                  for key in ("probability", "energy_ratio")}
        low, high = cfg["count"]
        count = int(_rng(self.root_seed, "lane_hyperparameters", "hidden_subtypes.count").integers(low, high + 1))
        split, proportions, shifts = self._draw_hidden_subtype_offsets(_rng(self.root_seed, "hidden_subtypes"),
                                                                       count, params)
        cumulative = np.cumsum(np.where(split[:, None], proportions, 0.0), axis=1)
        cumulative[~split, -1] = 1.0
        cumulative[:, -1] = 1.0
        self.hidden_subtype_log_shifts = shifts
        self.hidden_subtype_cumulative = cumulative

    def _draw_hidden_subtype_offsets(self, rng, count, params):
        """Split, proportions and per-subtype log offsets. With the class-shift bound the offsets use the class
        metric and are composed with the class shift inside the saturation (Dirichlet-weighted centring in the
        saturated space); with class-mean admission each split class's offsets are attenuated by the largest
        factor in [0, 1] (bisection) that keeps every subtype template admissible."""
        child = self._child_task
        split = rng.random(self.num_classes) < params["probability"]
        coefficients = rng.normal(0.0, 1.0, size=(self.num_classes, count, child.num_programs))
        coefficients -= np.mean(coefficients, axis=1, keepdims=True)
        proportions = rng.dirichlet(np.full(count, 2.0), size=self.num_classes)
        shifts = np.zeros((self.num_classes, count, self.num_genes), dtype=np.float64)
        bound = self.class_shift_bound
        if bound is None:
            weights, class_energy = self.baseline, float(child.realized_class_signal_energy)
        else:
            weights, class_energy = child.class_shift_weights, float(child.class_shift_metric_energy)
        target = min(params["energy_ratio"] * class_energy, _HIDDEN_SUBTYPE_MAX_ENERGY)
        labels = np.flatnonzero(split)
        for label in labels:
            raw = coefficients[label] @ child.centered_program_matrix
            if target > 0.0 and np.any(raw):
                shifts[label] = _normalize_rows_to_energy(raw, weights, target)
        if self.hidden_subtype_centering == "dirichlet_weighted":
            for label in labels:
                shifts[label] -= proportions[label] @ shifts[label]
        if bound is None and self.class_mean_admission is None:
            return split, proportions, shifts
        class_shifts = np.asarray(child.class_log_shifts, dtype=np.float64)
        max_log = None if bound is None else bound["max_log"]
        raw_offsets = shifts
        saturated_centring = max_log is not None and self.hidden_subtype_centering == "dirichlet_weighted"

        def compose(label, scale):
            if max_log is None:
                return scale * raw_offsets[label]
            presaturation = self.class_presaturation_log_shifts[label]
            totals = presaturation[None, :] + scale * raw_offsets[label]
            if saturated_centring:
                totals = totals - _saturated_centring_shift(totals, proportions[label], presaturation,
                                                            max_log)[None, :]
            return saturate_log_shifts(totals, max_log) - class_shifts[label][None, :]

        def top_share(label, offsets):
            return float(np.max(class_template_top_shares(self.baseline, class_shifts[label][None, :] + offsets)))
        shifts = np.zeros_like(raw_offsets)
        admission = self.class_mean_admission
        for label in labels:
            offsets = compose(label, 1.0)
            if admission is not None and top_share(label, offsets) > admission["max_top_share"]:
                low, high = 0.0, 1.0
                for _ in range(40):
                    middle = 0.5 * (low + high)
                    if top_share(label, compose(label, middle)) <= admission["max_top_share"]:
                        low = middle
                    else:
                        high = middle
                offsets = compose(label, low)
            shifts[label] = offsets
        return split, proportions, shifts

    def _hidden_subtype_shifts(self, coordinates):
        if self.hidden_subtype_log_shifts is None:
            return None
        rows = []
        for coordinate in coordinates:
            private = int(self.public_to_private_labels[int(coordinate.public_label)])
            draw = _rng(self.root_seed, "hidden_subtype", *self._stochastic_key(coordinate)).random()
            subtype = int(np.searchsorted(self.hidden_subtype_cumulative[private], draw, side="right"))
            rows.append(self.hidden_subtype_log_shifts[private, min(subtype, self.hidden_subtype_log_shifts.shape[1]
                                                                    - 1)])
        return np.vstack(rows)

    def _build_age_structure(self, task):
        """cell_noise_aging: age scales within-donor cell variability of a gene set, up or down, in susceptible
        classes; directional_aging: a small age-proportional log-mean shift. Both need the aging clock."""
        self.cell_noise_direction = None
        self.directional_aging_log_shifts = None
        self.donor_age_fraction = None
        noise_cfg, directional_cfg = task.get("cell_noise_aging"), task.get("directional_aging")
        if noise_cfg is None and directional_cfg is None:
            return
        donors = self.donors
        if donors.aging_clock is None:
            return
        steps = np.asarray([prepared.steps for prepared in donors.aging_states], dtype=np.float64)
        self.donor_age_fraction = steps / max(1, int(donors.aging_clock.max_steps))
        if noise_cfg is not None:
            params = {key: _draw_uniform(self.root_seed, f"cell_noise_aging.{key}", _pair(noise_cfg[key]))
                      for key in ("gene_fraction", "increase_fraction", "susceptible_class_fraction")}
            rng = _rng(self.root_seed, "cell_noise_aging")
            genes = rng.random(self.num_genes) < params["gene_fraction"]
            up = rng.random(self.num_genes) < params["increase_fraction"]
            susceptible = rng.random(self.num_classes) < params["susceptible_class_fraction"]
            beta = rng.uniform(*_pair(noise_cfg["beta"]), size=self.num_classes)
            self.cell_noise_direction = np.where(genes, np.where(up, 1.0, -1.0), 0.0)
            self.cell_noise_beta = np.where(susceptible, beta, 0.0)
        if directional_cfg is not None:
            params = {key: _draw_uniform(self.root_seed, f"directional_aging.{key}", _pair(directional_cfg[key]))
                      for key in ("gene_fraction", "negative_fraction", "energy")}
            rng = _rng(self.root_seed, "directional_aging")
            genes = rng.random(self.num_genes) < params["gene_fraction"]
            sign = np.where(rng.random(self.num_genes) < params["negative_fraction"], -1.0, 1.0)
            direction = genes * sign * rng.lognormal(0.0, 0.5, size=self.num_genes)
            direction -= float(np.sum(direction * self.baseline, dtype=np.float64))
            energy = float(np.sum(direction * direction * self.baseline, dtype=np.float64))
            if energy > 0.0 and params["energy"] > 0.0:
                direction *= math.sqrt(params["energy"] / energy)
            else:
                direction[:] = 0.0
            centred = self.donor_age_fraction - self._reference_age_fraction_mean(self.donor_age_fraction)
            self.directional_aging_log_shifts = np.outer(centred, direction)

    def _reference_age_fraction_mean(self, fraction):
        """Centre of the donor age fraction: own donors (cohort 0) or cohort 0's donors (cohort instances)."""
        reference = self.donors.reference_age_steps
        if (self.donor_cohort == 0 and self.study_cohort == 0) or reference is None:
            return float(np.mean(fraction))
        steps = np.asarray(reference, dtype=np.float64)
        return float(np.mean(steps / max(1, int(self.donors.aging_clock.max_steps))))

    def _cell_noise_multipliers(self, coordinates):
        if self.cell_noise_direction is None:
            return None
        private = np.asarray([self.public_to_private_labels[int(c.public_label)] for c in coordinates],
                             dtype=np.int64)
        ages = self.donor_age_fraction[np.asarray([int(c.donor_id) for c in coordinates], dtype=np.int64)]
        return np.maximum(0.3, 1.0 + (self.cell_noise_beta[private] * ages)[:, None]
                          * self.cell_noise_direction[None, :])

    def _class_templates(self):
        """Noise-free class-mean templates (private order), averaged over hidden subtypes."""
        if self._child_task is None:
            return None
        shifts = np.asarray(self._child_task.class_log_shifts, dtype=np.float64)

        def softmax(log_values):
            log_values = log_values - np.max(log_values, axis=-1, keepdims=True)
            values = np.exp(log_values)
            return values / np.sum(values, axis=-1, keepdims=True, dtype=np.float64)
        log_baseline = np.log(self.baseline)
        if self.hidden_subtype_log_shifts is None:
            return softmax(log_baseline[None, :] + shifts)
        cumulative = np.asarray(self.hidden_subtype_cumulative, dtype=np.float64)
        proportions = np.diff(np.concatenate([np.zeros((cumulative.shape[0], 1)), cumulative], axis=1), axis=1)
        per_subtype = softmax(log_baseline[None, None, :] + shifts[:, None, :]
                              + np.asarray(self.hidden_subtype_log_shifts, dtype=np.float64))
        return np.einsum("ks,ksg->kg", proportions, per_subtype)

    def _build_dispersion(self, task):
        """Gamma shapes of the cell-level dispersion: lognormal around a drawn geometric mean or, with
        mean_dependent_dispersion, phi = phi_floor + phi_scale * mean^-power at the baseline or class template."""
        dispersion_sd = self._drawn["dispersion_shape_log_sd"]
        clip = (self.dispersion_meta["gamma_shape_clip_min"], self.dispersion_meta["gamma_shape_clip_max"])
        self.dispersion_shapes = np.clip(_rng(self.root_seed, "dispersion_gene_shape").lognormal(
            mean=math.log(self._drawn["dispersion_shape_geometric_mean"]), sigma=dispersion_sd, size=self.num_genes),
            *clip)
        self.class_dispersion_shapes = None
        if "mean_dependent_dispersion" not in task:
            return
        trend = {key: float(value) for key, value in task["mean_dependent_dispersion"].items()
                 if key in ("phi_scale", "power", "phi_floor", "mean_floor")}
        if "phi_scale_range" in task["mean_dependent_dispersion"]:
            trend["phi_scale"] = _draw_log_uniform(self.root_seed, "mean_dependent_dispersion.phi_scale",
                                                   _pair(task["mean_dependent_dispersion"]["phi_scale_range"]))
        nominal = math.exp(self.aggregate_meta["global_log_mu"] + 0.5 * self.aggregate_meta["cell_sigma"] ** 2)
        phi = trend["phi_floor"] + trend["phi_scale"] * np.maximum(self.baseline * nominal,
                                                                   trend["mean_floor"]) ** (-trend["power"])
        jitter = _rng(self.root_seed, "dispersion_gene_shape").lognormal(mean=0.0, sigma=dispersion_sd,
                                                                         size=self.num_genes)
        self.dispersion_shapes = np.clip(jitter / phi, *clip)
        if task["mean_dependent_dispersion"].get("reference", "baseline") != "baseline":
            templates = self._class_templates()
            if templates is not None:
                phi = trend["phi_floor"] + trend["phi_scale"] * np.maximum(templates * nominal,
                                                                           trend["mean_floor"]) ** (-trend["power"])
                self.class_dispersion_shapes = np.clip(np.asarray(jitter, dtype=np.float64)[None, :] / phi, *clip)

    def _cell_state_weights(self):
        if self.cell_state_energy_metric == "baseline_weights":
            return np.asarray(self.baseline, dtype=np.float64)
        return np.full(self.num_genes, 1.0 / self.num_genes, dtype=np.float64)

    def _build_cell_state_programs(self):
        """cNMF-like within-type state programs (shared by all classes or private to one, each active in a share
        of cells) plus one dense cell-quality axis."""
        rng = _rng(self.root_seed, "cell_state_programs")
        count = int(self.cell_state["num_programs"])
        gene_probability = None
        if "abundance_power" in self.cell_state:
            weights = np.power(self.baseline, float(self.cell_state["abundance_power"]))
            gene_probability = weights / np.sum(weights, dtype=np.float64)
        programs = np.zeros((count, self.num_genes), dtype=np.float64)
        for index in range(count):
            size = int(np.clip(round(self.cell_state["program_genes"] * math.exp(rng.normal(0.0, 0.7))), 2,
                               self.num_genes // 4))
            genes = (rng.choice(self.num_genes, size=size, replace=False) if gene_probability is None
                     else rng.choice(self.num_genes, size=size, replace=False, p=gene_probability))
            programs[index, genes] = rng.lognormal(0.0, 0.5, size=size)
        shared = rng.random(count) < self.cell_state["shared_fraction"]
        owners = rng.integers(0, self.num_classes, size=count)
        if self.lane == "signed_covariance":
            shared = np.ones(count, dtype=bool)  # class-private programs would leak class-mean shifts there
        low, high = self.cell_state_active_probability
        probability = rng.uniform(low, high, size=count)
        activity = np.where(shared[None, :] | (owners[None, :] == np.arange(self.num_classes)[:, None]),
                            probability[None, :], 0.0)
        quality = rng.normal(0.0, 1.0, size=self.num_genes)
        self._fit_cell_state_scale(programs, activity, quality)
        return programs, activity, quality

    def _fit_cell_state_scale(self, programs, activity, quality):
        """The state's scale from a fixed reference panel (256 cells per class, own namespace), so it never
        depends on the call; optionally per-gene mean compensation offsets from a second pass."""
        reference = 256
        rng = _rng(self.root_seed, "cell_state_reference")
        count = programs.shape[0]
        uniform = self._cell_state_weights()
        total = 0.0
        for label in range(self.num_classes):
            active = rng.random((reference, count)) < activity[label][None, :]
            usage = rng.uniform(*_CELL_STATE_USAGE, size=(reference, count))
            q = rng.normal(0.0, 1.0, size=(reference, 1))
            both = _weighted_center((active * usage) @ programs, uniform) + _weighted_center(
                self.cell_state["quality_weight"] * q * quality[None, :], uniform)
            total += float(np.mean(np.sum(both * both * uniform[None, :], axis=1)))
        total /= self.num_classes
        self.cell_state_scale = (math.sqrt(float(self._drawn["cell_state_energy"]) / total)
                                 if math.isfinite(total) and total > 0.0 else 0.0)
        if "mean_compensation" not in self.cell_state:
            return
        rng = _rng(self.root_seed, "cell_state_reference")
        amplitude = math.sqrt(float(self.cell_state["structured_fraction"])) * self.cell_state_scale
        log_sum = np.full(self.num_genes, -np.inf, dtype=np.float64)
        for label in range(self.num_classes):
            active = rng.random((reference, count)) < activity[label][None, :]
            usage = rng.uniform(*_CELL_STATE_USAGE, size=(reference, count))
            q = rng.normal(0.0, 1.0, size=(reference, 1))
            x = amplitude * (_weighted_center((active * usage) @ programs, uniform) + _weighted_center(
                self.cell_state["quality_weight"] * q * quality[None, :], uniform))
            peak = np.max(x, axis=0)
            log_sum = np.logaddexp(log_sum, peak + np.log(np.sum(np.exp(x - peak[None, :]), axis=0)))
        self.cell_state_gene_offsets = float(self.cell_state["mean_compensation"]) * (
            log_sum - math.log(reference * self.num_classes))

    def _build_cell_state_donor_usage(self, cfg):
        """Donor-varying usage of the state programs: one logit shift per donor and program (optionally an age
        slope per program)."""
        params = {key: _draw_uniform(self.root_seed, f"cell_state_donor_usage.{key}", _pair(bounds))
                  for key, bounds in cfg.items()}
        count = self.cell_state_programs.shape[0]
        shifts = np.empty((_CELL_STATE_DONORS, count), dtype=np.float64)
        for donor in range(_CELL_STATE_DONORS):
            for program in range(count):
                shifts[donor, program] = params["logit_sd"] * _rng(
                    self.root_seed, "cell_state_donor_usage", donor, program, *self._cohort_keys).normal(0.0, 1.0)
        if "age_logit_sd" in params and self.donors.aging_clock is not None:
            steps = np.asarray([prepared.steps for prepared in self.donors.aging_states],
                               dtype=np.float64)[:_CELL_STATE_DONORS]
            age = steps / max(1, int(self.donors.aging_clock.max_steps))
            age = age - self._reference_age_fraction_mean(age)
            slopes = np.asarray([_rng(self.root_seed, "cell_state_donor_usage_age", program).normal(
                0.0, params["age_logit_sd"]) for program in range(count)], dtype=np.float64)
            shifts[: age.size] += np.outer(age, slopes)
        base = np.asarray(self.cell_state_activity, dtype=np.float64)
        live = base > 0.0
        logit = np.log(np.where(live, base, 0.5)) - np.log1p(-np.where(live, base, 0.5))
        self.cell_state_donor_activity = np.where(live[None, :, :], 1.0 / (
            1.0 + np.exp(-(logit[None, :, :] + shifts[:, None, :]))), 0.0)

    def _row_activity(self, coordinate):
        private = int(self.public_to_private_labels[int(coordinate.public_label)])
        if self.cell_state_donor_activity is None:
            return self.cell_state_activity[private]
        return self.cell_state_donor_activity[int(coordinate.donor_id) % _CELL_STATE_DONORS, private]

    def _structured_cell_shifts(self, coordinates, white):
        fraction = float(self.cell_state["structured_fraction"])
        if fraction <= 0.0:
            return white
        rows = []
        for coordinate in coordinates:
            rng = _rng(self.root_seed, "cell_state_structure", *self._stochastic_key(coordinate))
            active = rng.random(self.cell_state_programs.shape[0]) < self._row_activity(coordinate)
            usage = rng.uniform(*_CELL_STATE_USAGE, size=self.cell_state_programs.shape[0])
            quality = rng.normal(0.0, 1.0)
            rows.append((active * usage) @ self.cell_state_programs
                        + self.cell_state["quality_weight"] * quality * self.cell_state_quality)
        structured = _weighted_center(np.vstack(rows), self._cell_state_weights()) * self.cell_state_scale
        shifts = math.sqrt(1.0 - fraction) * white + math.sqrt(fraction) * structured
        if self.cell_state_gene_offsets is not None:
            shifts = shifts - self.cell_state_gene_offsets[None, :]
        return shifts

    def _expected_cell_shifts(self, coordinates):
        """Exact expectation of each row's cell-state shift (activity probability x mean usage)."""
        expected = np.zeros((len(coordinates), self.num_genes), dtype=np.float64)
        if self.cell_state_programs is None:
            return expected
        fraction = float(self.cell_state["structured_fraction"])
        if fraction <= 0.0:
            return expected
        mean_usage = 0.5 * (_CELL_STATE_USAGE[0] + _CELL_STATE_USAGE[1])
        rows = [(self._row_activity(coordinate) * mean_usage) @ self.cell_state_programs for coordinate in coordinates]
        expected = math.sqrt(fraction) * (_weighted_center(np.vstack(rows), self._cell_state_weights())
                                          * self.cell_state_scale)
        if self.cell_state_gene_offsets is not None:
            expected = expected - self.cell_state_gene_offsets[None, :]
        return expected

    def _build_group_shifts(self, count, namespace, target_energy, keys=()):
        raw = _rng(self.root_seed, namespace, *keys).normal(0.0, 1.0, size=(count, self.num_genes))
        return _normalize_rows_to_energy(raw, self.baseline, target_energy)

    def _build_class_domain_shifts(self, count, namespace, target_energy, keys=()):
        """Class x study (or donor) interactions: doubly centred, baseline-centred, scaled to ``target_energy``."""
        raw = _rng(self.root_seed, namespace, *keys).normal(0.0, 1.0, size=(self.num_classes, count, self.num_genes))
        interaction = (raw - np.mean(raw, axis=0, keepdims=True, dtype=np.float64)
                       - np.mean(raw, axis=1, keepdims=True, dtype=np.float64)
                       + np.mean(raw, axis=(0, 1), keepdims=True, dtype=np.float64))
        interaction = _weighted_center(interaction.reshape(self.num_classes * count, self.num_genes),
                                       self.baseline).reshape(self.num_classes, count, self.num_genes)
        realized = float(np.mean(np.sum(interaction * interaction * self.baseline[None, None, :], axis=2,
                                        dtype=np.float64), dtype=np.float64))
        interaction *= math.sqrt(float(target_energy) / realized)
        return interaction

    def _build_trajectory_directions(self, target_energy):
        basis = np.asarray(self._child_task.centered_program_matrix if self._child_task is not None
                           else self.covariance_program_matrix, dtype=np.float64)
        coefficients = _rng(self.root_seed, "trajectory_program_coefficients").normal(
            0.0, 1.0, size=(self.num_classes, basis.shape[0]))
        coefficients -= np.mean(coefficients, axis=0, keepdims=True, dtype=np.float64)
        directions = _weighted_center(np.einsum("ck,kg->cg", coefficients, basis, optimize=False), self.baseline)
        realized = float(np.mean(np.sum(directions * directions * self.baseline[None, :], axis=1, dtype=np.float64),
                                 dtype=np.float64))
        directions *= math.sqrt(float(target_energy) / realized)
        return directions

    def _build_rare_marker_masks(self):
        if self.lane != "rare_marker_multimodal":
            return ()
        count = min(max(self.rare_minimum_marker_genes,
                        int(math.floor(float(self._drawn["marker_fraction"]) * self.num_genes + 0.5))), self.num_genes)
        return tuple(np.sort(_rng(self.root_seed, "lane_task_root", self.lane, "rare_marker_mask", label).choice(
            self.num_genes, size=count, replace=False)) for label in range(self.num_classes))

    @staticmethod
    def _group_index(coordinate):
        return coordinate.study_id

    def _stochastic_key(self, coordinate):
        """The coordinate's key plus the cohort keys (none in instance (0, 0))."""
        return coordinate.stochastic_key() + self._cohort_keys

    # -------------------------------------------------------------------- technical blocks
    def _build_study_observation_blocks(self, dropout):
        """Whole-study gene absence and per-study detection curves (study = donor % 4)."""
        self.study_measured_mask = None
        self.study_detection_logits = None
        if self.study_gene_absence is not None:
            self.study_measured_mask, active, fractions = draw_study_gene_absence(
                self.root_seed, self.num_genes, float(self.study_gene_absence["study_probability"]),
                _pair(self.study_gene_absence["fraction"]), study_keys=self._study_keys)
            self._drawn["study_gene_absence_active"] = active
            self._drawn["study_gene_absence_fraction_drawn"] = fractions
        if self.dropout_scope == "study":
            self.study_detection_logits = draw_study_detection(self.root_seed, _pair(dropout["logit_a"]),
                                                               _pair(dropout["logit_b"]), study_keys=self._study_keys)
            self._drawn["observation_dropout_active"] = True

    def _build_ambient_rna_block(self):
        """Soup profile (mean class template, or the baseline without class templates) and batch means."""
        self.ambient_rna_profile = None
        if self.ambient_rna_config is None:
            return
        templates = self._class_templates()
        profile = (np.mean(np.asarray(templates, dtype=np.float64), axis=0, dtype=np.float64)
                   if templates is not None else np.asarray(self.baseline, dtype=np.float64).copy())
        config = self.ambient_rna_config
        self.ambient_rna_profile = profile / float(np.sum(profile, dtype=np.float64))
        self.ambient_rna_batch_means = draw_ambient_rna_batch_means(
            self.root_seed, _pair(config["batch_mean"]), float(config["high_probability"]), float(config["high_cap"]))

    def _build_technical_stack(self):
        """Gene lengths and the realised units of every effect: 5' factor, FFPE factor and panel mask per study;
        gene-scale vectors per batch and plate (a plate vector above max_cv becomes ones)."""
        self.technical_stack_units = None
        config = self.technical_stack_config
        if config is None:
            return
        genes = self.num_genes
        lengths_cfg = config["gene_lengths"]
        lengths = np.rint(np.maximum(_rng(self.root_seed, "technical_stack_gene_length").lognormal(
            mean=float(lengths_cfg["log_mu"]), sigma=float(lengths_cfg["log_sigma"]), size=genes),
            float(lengths_cfg["min_length"]))).astype(np.int64)
        units = {effect: [draw_technical_stack_unit(self.root_seed, effect, unit, config[effect], lengths)
                          for unit in range(TECHNICAL_STACK_UNIT_COUNTS[TECHNICAL_STACK_SCOPES[effect]])]
                 for effect in TECHNICAL_STACK_EFFECTS}
        self.technical_stack_five_prime_factors = np.ones((4, genes), dtype=np.float64)
        self.technical_stack_ffpe_factors = np.ones((4, genes), dtype=np.float64)
        self.technical_stack_panel_masks = np.ones((4, genes), dtype=bool)
        self.technical_stack_gene_scale_batch = np.ones((4, genes), dtype=np.float64)
        self.technical_stack_gene_scale_plate = np.ones((16, genes), dtype=np.float64)
        for study in range(4):
            if units["five_prime_bias"][study]["active"]:  # (L / 1 kb)^alpha, gene mean 1
                scale = np.power(np.asarray(lengths, dtype=np.float64) / 1000.0,
                                 float(units["five_prime_bias"][study]["alpha"]))
                self.technical_stack_five_prime_factors[study] = scale / float(np.mean(scale, dtype=np.float64))
            if units["ffpe_decay"][study]["active"]:
                self.technical_stack_ffpe_factors[study] = ffpe_decay_factor(
                    lengths, units["ffpe_decay"][study]["lambda_per_kb"])
            if units["panel_mask"][study]["active"]:  # int(fraction x G) measured genes
                keep = max(1, int(float(units["panel_mask"][study]["fraction_genes"]) * genes))
                order = _rng(self.root_seed, "technical_stack_study", "panel_mask", "genes", study).permutation(genes)
                self.technical_stack_panel_masks[study] = False
                self.technical_stack_panel_masks[study, order[:keep]] = True
        for batch in range(4):
            if units["gene_scale_batch"][batch]["active"]:
                self.technical_stack_gene_scale_batch[batch] = self._gene_scale(
                    "gene_scale_batch", batch, units["gene_scale_batch"][batch]["sigma"])
        max_cv = float(config["gene_scale_plate"]["max_cv"])
        for plate in range(16):
            if units["gene_scale_plate"][plate]["active"]:
                vector = self._gene_scale("gene_scale_plate", plate, units["gene_scale_plate"][plate]["sigma"])
                cv = float(np.std(vector, ddof=1, dtype=np.float64) / np.mean(vector, dtype=np.float64))
                if not cv > max_cv:
                    self.technical_stack_gene_scale_plate[plate] = vector
        self.technical_stack_units = units

    def _gene_scale(self, effect, unit, sigma):
        """LogNormal(0, sigma) per gene, gene mean 1 (sigma = 0: ones without a draw)."""
        if float(sigma) == 0.0:
            return np.ones(self.num_genes, dtype=np.float64)
        namespace = TECHNICAL_STACK_UNIT_NAMESPACES[TECHNICAL_STACK_SCOPES[effect]]
        raw = _rng(self.root_seed, namespace, effect, "vector", int(unit)).lognormal(0.0, float(sigma),
                                                                                     size=self.num_genes)
        return raw / float(np.mean(raw, dtype=np.float64))

    # -------------------------------------------------------------------- clean profiles
    def _lane_biology(self, coordinates):
        if self.lane in {"mean_program", "rare_marker_multimodal"}:
            children = tuple(ChildCoordinate(split=c.split,
                                             public_label=int(self.public_to_private_labels[int(c.public_label)]),
                                             state=int(c.state), donor_id=int(c.donor_id), j=int(c.j),
                                             replicate_id=int(c.replicate_id)) for c in coordinates)
            profiles = np.asarray(self._child_task.clean_profiles(children), dtype=np.float64).copy()
            if self.lane == "rare_marker_multimodal":
                for row, coordinate in enumerate(coordinates):
                    self._rare_marker(profiles, row, coordinate)
        else:
            latent = self._covariance_latent_rows(coordinates)
            profiles = self.baseline[None, :] * (1.0 + np.einsum("rk,kg->rg", latent, self.covariance_program_matrix,
                                                                 optimize=False))
            profiles /= np.sum(profiles, axis=1, keepdims=True, dtype=np.float64)
        if self.trajectory_active:
            self._apply_trajectory(profiles, coordinates)
        return profiles

    def _rare_marker(self, profiles, row, coordinate):
        """Rare lane: with the activation probability a cell switches on its class's marker genes."""
        key = self._stochastic_key(coordinate)
        prefix = ("lane_task_root", self.lane)
        active = bool(_rng(self.root_seed, *prefix, "rare_activation", *key).random()
                      < float(self._drawn["activation_probability"]))
        amplitude = float(math.exp(_rng(self.root_seed, *prefix, "rare_amplitude", *key).normal(
            0.0, float(self._drawn["continuous_log_amplitude_sigma"]))))
        if not active:
            return
        private = int(self.public_to_private_labels[int(coordinate.public_label)])
        mask = self.rare_marker_masks[private]
        log_values = np.log(np.maximum(profiles[row], 1.0e-300))
        marker_shift = float(self._drawn["marker_log_effect"]) * amplitude
        if self.class_presaturation_log_shifts is None:
            log_values[mask] += marker_shift
        else:  # the marker composes with the class shift inside the saturation
            composed = saturate_log_shifts(self.class_presaturation_log_shifts[private][mask] + marker_shift,
                                           self.class_shift_bound["max_log"])
            log_values[mask] += composed - self._child_task.class_log_shifts[private][mask]
        log_values -= float(np.max(log_values))
        profiles[row] = np.exp(log_values)
        profiles[row] /= np.sum(profiles[row], dtype=np.float64)

    def _apply_trajectory(self, profiles, coordinates):
        """A class-specific direction scaled by the cell's position (state, j) plus jitter."""
        jitter_sigma = float(self._drawn["trajectory_position_jitter_sigma"])
        for row, coordinate in enumerate(coordinates):
            base = (float(int(coordinate.state) * 5 + int(coordinate.j)) - 7.0) / 7.0 + 1.0 / 16.0
            seed = child_seed(self.root_seed, "trajectory_position_jitter", *self._stochastic_key(coordinate))
            jitter = float(np.random.Generator(np.random.PCG64(seed)).normal(0.0, jitter_sigma))
            position = float(np.clip(base + jitter, -1.25, 1.25))
            private = int(self.public_to_private_labels[int(coordinate.public_label)])
            profiles[row] = _reprofile(profiles[row], position * self.trajectory_log_directions[private])

    def profiles(self, coordinates):
        """Clean expression profiles (cells x canonical genes, unit sum)."""
        biology = self._lane_biology(coordinates)
        raw_cell = np.vstack([_rng(self.root_seed, "cell_nuisance", *self._stochastic_key(c)).normal(
            0.0, 1.0, size=self.num_genes) for c in coordinates])
        cell_shifts = _normalize_rows_to_energy(raw_cell, self.baseline, float(self._drawn["cell_state_energy"]))
        if self.cell_state_programs is not None:
            cell_shifts = self._structured_cell_shifts(coordinates, cell_shifts)
        noise = self._cell_noise_multipliers(coordinates)
        if noise is not None:
            if self.cell_noise_zero_mean:
                expected = self._expected_cell_shifts(coordinates)
                cell_shifts = expected + (cell_shifts - expected) * noise
            else:
                cell_shifts = cell_shifts * noise
        if self.cell_state_max_log is not None:
            cell_shifts = saturate_log_shifts(cell_shifts, self.cell_state_max_log)
        subtype_shifts = self._hidden_subtype_shifts(coordinates)
        if subtype_shifts is not None:
            cell_shifts = cell_shifts + subtype_shifts
        groups = np.asarray([self._group_index(c) for c in coordinates], dtype=np.int64)
        donor_ids = np.asarray([c.donor_id for c in coordinates], dtype=np.int64)
        shifts = (cell_shifts + self.study_log_shifts[groups] + self.batch_log_shifts[groups]
                  + self.donor_log_shifts[donor_ids])
        if self.directional_aging_log_shifts is not None:
            shifts = shifts + self.directional_aging_log_shifts[donor_ids]
        metadata_shifts = self.donors.metadata_log_shifts[donor_ids]
        shifts = shifts + metadata_shifts
        if self.donors.aging_clock is not None:
            # Metadata acts on the clean biology before the donor's aging map; substitute the aged log ratio.
            log_values = np.log(np.maximum(biology, 1.0e-300)) + metadata_shifts
            log_values -= np.max(log_values, axis=1, keepdims=True)
            aged = np.exp(log_values)
            aged /= np.sum(aged, axis=1, keepdims=True, dtype=np.float64)
            aged = self.donors.apply_donor_aging(aged, donor_ids)
            shifts = shifts - metadata_shifts + (np.log(aged) - np.log(np.maximum(biology, 1.0e-300)))
        if self.class_domain_active:
            private = np.asarray([self.public_to_private_labels[int(c.public_label)] for c in coordinates],
                                 dtype=np.int64)
            shifts = (shifts + self.class_study_log_shifts[private, groups]
                      + self.class_donor_log_shifts[private, donor_ids])
        return _softmax_rows(np.log(np.maximum(biology, 1.0e-300)) + shifts)

    # -------------------------------------------------------------------- counts
    def _cell_intensity(self, coordinate, key, profile, noise_multiplier, redraw):
        """lambda = profile x library (study, batch, donor, cell) x Gamma(shape, 1/shape)."""
        group = self._group_index(coordinate)
        cell_log_library = _rng(self.root_seed, "cell_log_library", *key, redraw).normal(
            0.0, self.aggregate_meta["cell_sigma"])
        if self.donor_log_libraries is not None:
            cell_log_library = cell_log_library * self.donor_library["cell_sigma_multiplier"]
        log_library = (self.aggregate_meta["global_log_mu"] + self.study_log_libraries[group]
                       + self.batch_log_libraries[group] + float(cell_log_library))
        if self.donor_log_libraries is not None:
            log_library += self.donor_log_libraries[int(coordinate.donor_id)] \
                + self.donor_library["global_log_mu_offset"]
            if self.donor_library_min_log is not None:
                log_library = max(log_library, self.donor_library_min_log)
        clean = profile * math.exp(log_library)
        shapes = self.dispersion_shapes
        if self.class_dispersion_shapes is not None:
            shapes = self.class_dispersion_shapes[int(self.public_to_private_labels[int(coordinate.public_label)])]
        if noise_multiplier is not None:  # age-scaled overdispersion: phi grows with m^2
            shapes = np.clip(shapes / noise_multiplier ** 2, self.dispersion_meta["gamma_shape_clip_min"],
                             self.dispersion_meta["gamma_shape_clip_max"])
        return clean * _rng(self.root_seed, "dispersion_gamma", *key, redraw).gamma(shape=shapes, scale=1.0 / shapes)

    def _doublet_plans(self, coordinates, redraw):
        """Per row None or the doublet draw with the partner's intensity (same profile path as every row)."""
        weight_law = self.technical_stack_config["doublets"].get("weight")  # read only on an active plate
        units = self.technical_stack_units["doublets"]
        plans = [draw_technical_stack_doublet(self.root_seed, c, redraw, units[int(c.donor_id)]["rate"], weight_law,
                                              self.num_classes) if units[int(c.donor_id)]["active"] else None
                 for c in coordinates]
        partners = tuple(plan["partner"] for plan in plans if plan is not None)
        if partners:
            partner_profiles = self.profiles(partners)
            partner_noise = self._cell_noise_multipliers(partners)
            index = 0
            for plan in plans:
                if plan is None:
                    continue
                partner = plan["partner"]
                plan["partner_expected"] = self._cell_intensity(
                    partner, partner.stochastic_key(), partner_profiles[index],
                    None if partner_noise is None else partner_noise[index], redraw)
                index += 1
        return plans

    def _technical_factors(self, values, coordinate, key, redraw):
        """5' bias and FFPE decay (study), gene scales (batch, plate) and jitter (batch), each but FFPE keeping the
        cell's library; then logistic dropout (batch) and the panel mask (study)."""
        units = self.technical_stack_units
        study, batch, plate = int(coordinate.study_id), int(coordinate.batch_id), int(coordinate.donor_id)
        values = np.asarray(values, dtype=np.float64)
        if units["five_prime_bias"][study]["active"]:
            values = apply_library_preserving_factor(values, self.technical_stack_five_prime_factors[study])
        if units["ffpe_decay"][study]["active"]:
            values = values * self.technical_stack_ffpe_factors[study]
        if units["gene_scale_batch"][batch]["active"]:
            values = apply_library_preserving_factor(values, self.technical_stack_gene_scale_batch[batch])
        if units["gene_scale_plate"][plate]["active"]:
            values = apply_library_preserving_factor(values, self.technical_stack_gene_scale_plate[plate])
        jitter = units["expression_jitter"][batch]
        if jitter["active"] and float(jitter["sigma"]) > 0.0:  # exp(sigma eps - sigma^2 / 2)
            sigma = float(jitter["sigma"])
            eps = _rng(self.root_seed, "technical_stack_jitter", *key, int(redraw)).standard_normal(self.num_genes)
            values = apply_library_preserving_factor(values, np.exp(sigma * eps - 0.5 * sigma * sigma))
        dropout = units["logistic_dropout"][batch]
        if dropout["active"]:  # keep = sigmoid(a + b log1p(lambda + 1e-8))
            keep = 1.0 / (1.0 + np.exp(-(float(dropout["a"]) + float(dropout["b"]) * np.log1p(
                np.maximum(values, 0.0) + TECHNICAL_STACK_DROPOUT_EPS))))
            detected = _rng(self.root_seed, "technical_stack_dropout", *key, int(redraw)).random(size=keep.shape) < keep
            values = np.where(detected, values, 0.0)
        if units["panel_mask"][study]["active"]:
            values = np.where(self.technical_stack_panel_masks[study], values, 0.0)
        return values

    def observe(self, coordinates, redraw=0):
        """Counts (cells x public genes, int32) of the coordinates at technical redraw ``redraw``."""
        coordinates = tuple(coordinates)
        profiles = self.profiles(coordinates)
        noise = self._cell_noise_multipliers(coordinates)
        plans = None if self.technical_stack_config is None else self._doublet_plans(coordinates, redraw)
        out = np.empty((len(coordinates), self.num_genes), dtype=np.int32)
        for row, coordinate in enumerate(coordinates):
            key = self._stochastic_key(coordinate)
            group = self._group_index(coordinate)
            expected = self._cell_intensity(coordinate, key, profiles[row], None if noise is None else noise[row],
                                            redraw)
            if plans is not None and plans[row] is not None:
                plan = plans[row]
                if self.technical_stack_config["doublets"].get("combine", "weighted_mean") == "sum":
                    expected = np.asarray(expected, dtype=np.float64) + np.asarray(plan["partner_expected"],
                                                                                   dtype=np.float64)
                else:
                    w = float(plan["weight"])
                    expected = w * np.asarray(expected, dtype=np.float64) + (1.0 - w) * np.asarray(
                        plan["partner_expected"], dtype=np.float64)
            if self.ambient_rna_profile is not None:
                fraction = draw_ambient_rna_fraction(self.root_seed, key, redraw,
                                                     float(self.ambient_rna_batch_means[group]),
                                                     float(self.ambient_rna_config["concentration"]))
                expected = apply_ambient_rna(expected, fraction, self.ambient_rna_profile)
            if plans is not None:
                expected = self._technical_factors(expected, coordinate, key, redraw)
            if self._drawn.get("observation_dropout_active", False):
                if self.study_detection_logits is not None:
                    logit_a, logit_b = (float(v) for v in self.study_detection_logits[group])
                else:
                    logit_a = float(self._drawn["observation_dropout_logit_a"])
                    logit_b = float(self._drawn["observation_dropout_logit_b"])
                keep = 1.0 / (1.0 + np.exp(-(logit_a + logit_b * np.log1p(expected))))
                detected = _rng(self.root_seed, "observation_dropout", *key, redraw).random(size=expected.shape) < keep
                expected = expected * detected
            counts = np.random.Generator(np.random.PCG64(child_seed(self.root_seed, "terminal_poisson", *key,
                                                                    redraw))).poisson(expected)
            counts = counts.astype(np.int32, copy=False)
            if self.study_measured_mask is not None:  # absent genes are stored zeros (after the draw)
                counts = np.where(self.study_measured_mask[group], counts, 0).astype(np.int32, copy=False)
            out[row] = counts[self.gene_permutation]
        return out

