"""Donors of a dataset: metadata from a vine copula, metadata effects on genes and a stochastic aging clock.

Twenty donor variables (age, sex and random continuous, discrete, binary or categorical covariates) are drawn from a
Gaussian D-vine; each variable shifts a sparse gene direction (linear, plus non-linear kernels on co-regulated gene
chunks). Age drives the transcriptomic aging clock of Meyer & Schumacher (2024): a bounded random walk on
log1p(expected counts) / row maximum, prepared once per donor.
"""
from __future__ import annotations

import math
import threading
from dataclasses import dataclass

import numpy as np
import pyvinecopulib as pvc

from pyscprior.simulator._seeds import keyed_rng

SCHEMA = 1
_LEGACY_NUMPY_LOCK = threading.RLock()


def _rng(root_seed, namespace, *keys):
    return keyed_rng(SCHEMA, root_seed, namespace, *keys)


# ------------------------------------------------------------------------------------------------ kernels


class Kernel:
    """Non-linear metadata -> gene kernels; ``draw`` samples a kernel's parameters from ``rng``."""
    registry = {}

    def __init_subclass__(cls, *, name, **kwargs):
        super().__init_subclass__(**kwargs)
        Kernel.registry[name] = cls

    @staticmethod
    def draw(kind, rng):
        cls = Kernel.registry[kind]
        return cls(**cls.sample_params(rng))


@dataclass
class ReLU(Kernel, name="relu"):
    beta: float
    theta: float

    @staticmethod
    def sample_params(r):
        return {"beta": abs(r.normal(1, 0.2)), "theta": r.uniform(0, 1)}

    def __call__(self, x):
        return self.beta * np.maximum(0, x - self.theta)


@dataclass
class Hill(Kernel, name="hill"):
    a: float
    k: float
    n: float

    @staticmethod
    def sample_params(r):
        return {"a": r.gamma(2, 1), "k": np.exp(r.normal(0, 0.5)), "n": r.uniform(1, 4)}

    def __call__(self, x):
        return self.a / (1 + (self.k / np.maximum(x, 1e-12)) ** self.n)


@dataclass
class MichaelisMenten(Kernel, name="mm"):
    v_max: float
    k_m: float

    @staticmethod
    def sample_params(r):
        return {"v_max": r.gamma(2, 1), "k_m": np.exp(r.normal(0, 0.5))}

    def __call__(self, x):
        return self.v_max * x / (self.k_m + np.maximum(x, 1e-12))


@dataclass
class Gaussian(Kernel, name="gaussian"):
    amplitude: float
    mu: float
    sigma: float

    @staticmethod
    def sample_params(r):
        return {"amplitude": r.gamma(2, 1), "mu": r.uniform(0, 1), "sigma": r.uniform(0.1, 0.5)}

    def __call__(self, x):
        return self.amplitude * np.exp(-((x - self.mu) ** 2) / (2 * self.sigma ** 2))


@dataclass
class Quadratic(Kernel, name="quadratic"):
    alpha: float
    beta: float

    @staticmethod
    def sample_params(r):
        return {"alpha": r.normal(0, 0.2), "beta": r.normal(0, 0.05)}

    def __call__(self, x):
        return self.alpha * x + self.beta * x ** 2


@dataclass
class Sinusoid(Kernel, name="sinusoid"):
    amplitude: float
    phi: float
    offset: float

    @staticmethod
    def sample_params(r):
        return {"amplitude": r.gamma(2, 1), "phi": r.uniform(0, 24), "offset": r.normal(0, 0.2)}

    def __call__(self, t):
        return self.amplitude * math.cos(2 * math.pi * (t - self.phi) / 24) + self.offset


# ------------------------------------------------------------------------------------------------ variables
# The legacy variables draw their default ranges and category counts from NumPy's module RNG; the caller seeds it
# from the root (namespace "vine_legacy_numpy") and restores it afterwards.

_ALLOWED_KERNELS = {"continuous": {"relu", "hill", "mm", "gaussian", "quadratic", "sinusoid"},
                    "discrete": {"relu", "hill", "gaussian", "quadratic"}, "binary": {"relu"}, "categorical": set()}


def random_continuous_range():
    """A plausible numeric interval: widths over ~4 orders of magnitude (tiny / medium / huge mixture)."""
    w_cum = np.cumsum(tuple(np.random.dirichlet([3, 2, 1])))
    u = np.random.random()
    if u < w_cum[0]:
        width = 10 ** np.random.normal(np.log10(4), 0.40)
    elif u < w_cum[1]:
        width = 10 ** np.random.normal(np.log10(40), 0.50)
    else:
        width = 10 ** np.random.uniform(np.log10(300), np.log10(4000))
    centre = np.clip(np.random.normal(0, 0.30 * width), -0.45 * width, 0.45 * width)
    r_min = centre - width / 2
    return float(r_min), float(r_min + width)


def random_discrete_range():
    """An integer span with a geometric width and a random sign pattern."""
    width_geom_p = np.random.uniform(0.03, 0.12)
    clip_high = np.random.choice([np.random.randint(15, 81), np.random.randint(80, 201)], p=[0.8, 0.2])
    centre_sigma_ratio = np.random.uniform(0.3, 0.9)
    width = int(np.clip(np.random.geometric(width_geom_p) + 1, 3, int(clip_high)))
    pattern = np.random.randint(0, 3)  # 0 positive / 1 negative / 2 signed
    if pattern == 0:
        d_min = np.random.randint(0, 6)
    elif pattern == 1:
        d_min = -np.random.randint(3, 8) - width + 1
    else:
        d_min = int(np.random.normal(0, centre_sigma_ratio * width)) - width // 2
    return int(d_min), int(d_min + width)


class MetaVariable:
    type_name = None

    def __init__(self, name, config):
        self.name, self.config = name, config

    def allowed_kernels(self):
        explicit = set(self.config.get("non_linear", []))
        default = _ALLOWED_KERNELS[self.config["type"]]
        return explicit & default if explicit else default


class ContinuousMetaVariable(MetaVariable):
    type_name = "continuous"

    def __init__(self, name, config):
        super().__init__(name, config)
        self.r_min, self.r_max = config["range"] if "range" in config else random_continuous_range()

    def process(self, raw):
        return self.r_min + (raw - raw.min()) / (raw.max() - raw.min()) * (self.r_max - self.r_min)


class DiscreteMetaVariable(MetaVariable):
    type_name = "discrete"

    def __init__(self, name, config):
        super().__init__(name, config)
        self.r_min, self.r_max = config["range"] if "range" in config else random_discrete_range()

    def process(self, raw):
        dmin, dmax = self.r_min, self.r_max
        if raw.max() - raw.min() > 0:
            scaled = dmin + (raw - raw.min()) / (raw.max() - raw.min()) * (dmax - dmin)
        else:
            scaled = np.full_like(raw, (dmin + dmax) / 2)
        return np.round(scaled) if self.config.get("round", True) else scaled


class BinaryMetaVariable(MetaVariable):
    type_name = "binary"

    def process(self, raw):
        threshold = self.config.get("threshold", np.median(raw))
        steepness = self.config.get("logistic_steepness", 10)
        return (1.0 / (1.0 + np.exp(-steepness * (raw - threshold))) > 0.5).astype(int)


class CategoricalMetaVariable(MetaVariable):
    type_name = "categorical"

    def __init__(self, name, config):
        super().__init__(name, config)
        cats = config.get("categories")
        if cats is None:
            self.n_cat = int(np.random.randint(3, 9))
            self.labels = [f"cat{j + 1}" for j in range(self.n_cat)]
        elif isinstance(cats, int):
            self.n_cat, self.labels = cats, [f"cat{j + 1}" for j in range(cats)]
        else:
            self.labels = list(cats)
            self.n_cat = len(self.labels)

    def process(self, raw):
        if "quantiles" in self.config:
            cuts = np.quantile(raw, np.asarray(self.config["quantiles"], dtype=float))
        else:
            cuts = np.quantile(raw, np.linspace(0, 1, self.n_cat + 1)[1:-1])
        idx = np.digitize(raw, cuts)
        return np.array([self.labels[i] for i in idx] if self.labels else idx, dtype=object)


_VARIABLES = {"continuous": ContinuousMetaVariable, "discrete": DiscreteMetaVariable,
              "binary": BinaryMetaVariable, "categorical": CategoricalMetaVariable}


class VineSimulator:
    """Donor metadata from a Gaussian D-vine over ``n_meta`` variables (the configured ones, padded by random
    types). The non-linear edge draws are made only for their RNG consumption (the metadata kernels of the task
    draw their own); ``num_features`` sets their size."""

    def __init__(self, copula, num_features, rng):
        self.rng = rng
        d = int(copula["vine"]["n_meta"])
        low, high = copula["vine"]["pair_copula"]["param_range"]
        order = self.rng.permutation(np.arange(1, d + 1))
        structure = pvc.RVineStructure.from_order(order)
        vine_order = structure.order
        meta_defs = list(copula.get("meta_variables", []))
        meta_corr = copula.get("meta_correlation")
        meta_corr = None if meta_corr is None else np.asarray(meta_corr, dtype=float)
        pair_copulas = []
        for level in range(1, d):
            level_list = []
            for col in range(d - level):
                value = self.rng.uniform(low, high)
                i, j = int(vine_order[col]) - 1, int(vine_order[col + level]) - 1
                if meta_corr is not None and i < len(meta_defs) and j < len(meta_defs):
                    rho = meta_corr[i, j]
                    value = np.sin((np.pi / 2) * ((2 / np.pi) * np.arcsin(rho)))
                    if abs(rho) < 1e-6:
                        level_list.append(pvc.Bicop.from_family(pvc.BicopFamily.indep, rotation=0,
                                                                parameters=np.empty((0, 0)), var_types=["c", "c"]))
                        continue
                level_list.append(pvc.Bicop.from_family(pvc.BicopFamily.gaussian, rotation=0,
                                                        parameters=np.array([[value]]), var_types=["c", "c"]))
            pair_copulas.append(level_list)
        self.vine_model = pvc.Vinecop.from_structure(structure, pair_copulas=pair_copulas, var_types=["c"] * d)
        self.meta_variables = []
        for meta_def in meta_defs:
            kind = meta_def.get("type", "continuous").lower()
            self.meta_variables.append(_VARIABLES.get(kind, ContinuousMetaVariable)(meta_def.get("name", "meta"),
                                                                                    meta_def))
        while len(self.meta_variables) < d:
            kind = self.rng.choice(["continuous", "discrete", "binary", "categorical"], p=[0.45, 0.25, 0.20, 0.10])
            name = f"meta{len(self.meta_variables) + 1}"
            self.meta_variables.append(_VARIABLES[str(kind)](name, {"name": name, "type": kind}))
        nl_density = copula["dependency"]["nl_density"]
        reuse_size = copula["dependency"]["reuse_size"]
        for variable in self.meta_variables:  # legacy non-linear edges: RNG consumption only
            allowed = sorted(variable.allowed_kernels())
            if not allowed:
                continue
            genes = self.rng.choice(num_features, size=int(num_features * nl_density), replace=False)
            for _ in np.array_split(genes, max(1, len(genes) // reuse_size)):
                Kernel.draw(self.rng.choice(allowed), self.rng)

    def simulate(self, num_donors):
        """(raw values float64, public values object) of ``num_donors`` donors, in variable order."""
        seeds = self.rng.integers(1, np.iinfo(np.int32).max, size=4, dtype=np.int64).tolist()
        raw = self.vine_model.simulate(num_donors, seeds=seeds)
        if np.isnan(raw).any():
            raw = np.where(np.isnan(raw), self.rng.uniform(0, 1, raw.shape), raw)
        raw = np.ascontiguousarray(raw, dtype=np.float64)
        columns = [np.asarray(variable.process(raw[:, i].copy())) for i, variable in enumerate(self.meta_variables)]
        if any(column.dtype == object for column in columns):  # as a mixed-dtype pandas frame's to_numpy()
            public = np.empty(raw.shape, dtype=object)
            for i, column in enumerate(columns):
                public[:, i] = column.astype(object)
        else:
            public = np.column_stack(columns).astype(np.result_type(*columns))
        return raw, public


# ------------------------------------------------------------------------------------------------ aging clock

MEYER_MODE = "meyer_transcriptomic_additive_clipped"


@dataclass(frozen=True)
class PreparedAging:
    offset: np.ndarray
    lower: np.ndarray
    upper: np.ndarray
    steps: int


class AgingClock:
    """Meyer-mode transcriptomic aging clock: per donor a clipped random walk of ``steps`` = age mapped onto
    [0, max_steps], composed once (offset and clipping bounds) and applied to any cells of that donor."""

    def __init__(self, config, rng=None):
        if config.get("mode") != MEYER_MODE:
            raise ValueError(f"only aging_clock.mode {MEYER_MODE} is supported")
        self.age_min = float(config.get("age_min", 5.0))
        self.age_max = float(config.get("age_max", 110.0))
        self.max_steps = int(config.get("max_steps", 24))
        self.sigma_init = float(config.get("sigma_init", 0.05))
        self.sigma_step = float(config.get("sigma_step", 0.005))
        self.rate_sigma = float(config.get("rate_sigma", 0.35))
        self.reference_depth = float(config.get("reference_depth", 8054.0))
        self.max_log_down = None if config.get("max_log_down") is None else float(config["max_log_down"])
        self.max_log_up = None if config.get("max_log_up") is None else float(config["max_log_up"])
        self.gene_rates = config.get("gene_rates")
        self.rng = rng

    def map_age_to_steps(self, age):
        clipped = float(np.clip(float(age), self.age_min, self.age_max))
        return int(np.rint((clipped - self.age_min) / (self.age_max - self.age_min) * self.max_steps))

    def prepare(self, n_genes, age, gene_scale=None):
        if gene_scale is not None:
            gene_scale = np.asarray(gene_scale, dtype=np.float64).reshape(1, -1)
        steps = self.map_age_to_steps(age)
        rate = 1.0 if self.rate_sigma <= 0 else float(
            np.exp(self.rng.normal(-0.5 * self.rate_sigma ** 2, self.rate_sigma)))
        lower = np.full((1, n_genes), 0.0, dtype=np.float64)
        upper = np.full((1, n_genes), 1.0, dtype=np.float64)
        offset = np.zeros((1, n_genes), dtype=np.float64)
        for index in range(steps + 1):
            sigma = self.sigma_init if index == 0 else math.sqrt(rate) * self.sigma_step
            delta = self.rng.normal(0.0, sigma, size=(1, n_genes))
            if gene_scale is not None:
                delta = delta * gene_scale
            offset += delta
            np.clip(lower + delta, 0.0, 1.0, out=lower)
            np.clip(upper + delta, 0.0, 1.0, out=upper)
        return PreparedAging(offset, lower, upper, steps)

    @staticmethod
    def apply_prepared(expression, state):
        expression = np.asarray(expression)
        logged = np.log1p(expression.astype(np.float64, copy=False))
        scale = np.max(logged, axis=1, keepdims=True)
        aged = np.clip(logged / scale + state.offset, state.lower, state.upper)
        return np.expm1(aged * scale).astype(expression.dtype, copy=False)


# ------------------------------------------------------------------------------------------------ donor metadata


@dataclass(frozen=True)
class TargetSpec:
    """The dataset's dominant metadata field (its effect is 3x and scaled by selected_target_multiplier)."""
    metadata_index: int
    metadata_effect_energy: float
    selected_target_multiplier: float = 1.0
    other_metadata_multiplier: float = 1.0


class DonorMetadata:
    """The 16 donors of a task: metadata, its log-shifts on genes, the aging clock and its prepared donor maps.

    A donor cohort / study cohort > 0 (``cohort_keys``) draws new donors on the same biology; every normalisation
    statistic then comes from cohort 0's donors of the same root."""

    num_donors = 16

    def __init__(self, config, *, root_seed, baseline, spec, cohort_keys=()):
        self.spec = spec
        self.root_seed = int(root_seed)
        self._cohort_keys = tuple(cohort_keys)
        self.reference_raw_metadata = self.reference_public_metadata = self.reference_age_steps = None
        self._general_scale = None
        baseline = np.asarray(baseline, dtype=np.float64)
        num_features = int(config.get("celltype_hierarchy", {}).get("num_features", 20))
        with _LEGACY_NUMPY_LOCK:
            legacy_state = np.random.get_state()
            np.random.seed(int(_rng(self.root_seed, "vine_legacy_numpy").integers(
                0, np.iinfo(np.uint32).max, dtype=np.uint32)))
            try:
                vine = VineSimulator(config["copula"], num_features, _rng(self.root_seed, "vine_metadata"))
                reference = None
                if self._cohort_keys:  # cohort 0's donors first: the normalisation reference
                    reference = vine.simulate(self.num_donors)
                    vine.rng = _rng(self.root_seed, "vine_metadata", *self._cohort_keys)
                raw, public = vine.simulate(self.num_donors)
            finally:
                np.random.set_state(legacy_state)
        self.registry = tuple({"index": index, "name": variable.name, "type": variable.__class__.__name__}
                              for index, variable in enumerate(vine.meta_variables))
        self.raw_metadata, self.public_metadata = raw, public
        if reference is not None:
            self.reference_raw_metadata, self.reference_public_metadata = reference
        names = [entry["name"] for entry in self.registry]
        self.aging_clock = None
        self.aging_states = ()
        self._disabled_age_index = None
        aging = config.get("aging_clock")
        if aging is not None and aging.get("enable", False):
            clock = AgingClock(aging)
            self._disabled_age_index = names.index("age")  # the clock replaces the linear age direction
            ages = public[:, names.index("age")]
            gene_scale = jitter = None
            if clock.gene_rates is not None:
                gene_scale, jitter = self._draw_aging_gene_rates(int(baseline.size), clock.gene_rates)
            states = []
            for donor in range(self.num_donors):
                donor_clock = AgingClock(aging, rng=_rng(self.root_seed, "donor_aging_clock", donor,
                                                         *self._cohort_keys))
                donor_scale = gene_scale
                if gene_scale is not None and jitter > 0.0:
                    donor_scale = gene_scale * np.exp(_rng(self.root_seed, "aging_gene_rates_donor", donor,
                                                           *self._cohort_keys).normal(0.0, jitter,
                                                                                      size=gene_scale.size))
                states.append(donor_clock.prepare(int(baseline.size), float(ages[donor]), gene_scale=donor_scale))
            if reference is not None:
                self.reference_age_steps = tuple(clock.map_age_to_steps(float(age))
                                                 for age in reference[1][:, names.index("age")])
            self.aging_clock = clock
            self.aging_states = tuple(states)
        if self._cohort_keys:
            self.metadata_log_shifts = self._cohort_metadata_log_shifts(baseline)
        else:
            self.metadata_log_shifts = self._metadata_log_shifts(baseline)
        nonlinear = config["task_distribution"].get("metadata_nonlinear")
        if nonlinear is not None:
            builder = self._cohort_nonlinear_shifts if self._cohort_keys else self._nonlinear_shifts
            self.metadata_log_shifts = np.ascontiguousarray(
                self.metadata_log_shifts + builder(baseline, vine.meta_variables, nonlinear), dtype=np.float64)

    def _draw_aging_gene_rates(self, gene_count, cfg):
        """Gene-specific clock step scales: a fraction of age-noisy genes at LogNormal(0, tau), quiet genes at
        U(0, quiet_max), normalised to E[s^2] = 1."""
        rng = _rng(self.root_seed, "aging_gene_rates")
        params = {key: float(rng.uniform(*[float(v) for v in cfg[key]]))
                  for key in sorted(("noisy_fraction", "noisy_log_sd", "quiet_scale_max", "donor_jitter_sd"))}
        noisy = rng.random(gene_count) < params["noisy_fraction"]
        loud = rng.lognormal(0.0, params["noisy_log_sd"], size=gene_count)
        quiet = rng.uniform(0.0, params["quiet_scale_max"], size=gene_count)
        scale = np.where(noisy, loud, quiet)
        return scale / math.sqrt(float(np.mean(scale * scale))), params["donor_jitter_sd"]

    def _metadata_directions(self, baseline, count):
        """One sparse, baseline-centred unit direction per variable (5% of genes); 3x for the target field."""
        directions = np.empty((count, baseline.size), dtype=np.float64)
        gene_count = baseline.size
        active_genes = min(gene_count, max(8, int(round(0.05 * gene_count))))
        for index in range(count):
            rng = _rng(self.root_seed, "metadata_direction", index)
            direction = np.zeros(gene_count, dtype=np.float64)
            selected = rng.choice(gene_count, size=active_genes, replace=False)
            direction[selected] = rng.normal(0.0, 1.0, size=active_genes)
            direction -= float(np.sum(direction * baseline, dtype=np.float64))
            direction /= math.sqrt(float(np.sum(direction * direction * baseline, dtype=np.float64)))
            if index == self.spec.metadata_index:
                direction *= 3.0
            directions[index] = direction
        return directions

    def _apply_multipliers(self, shifts, target):
        other = shifts - target
        if self.spec.selected_target_multiplier != 1.0:
            shifts += (self.spec.selected_target_multiplier - 1.0) * target
        if self.spec.other_metadata_multiplier != 1.0:
            shifts += (self.spec.other_metadata_multiplier - 1.0) * other
        return np.ascontiguousarray(shifts, dtype=np.float64)

    def _metadata_log_shifts(self, baseline):
        """Linear metadata effects: standardised values times directions, scaled to the dataset's energy."""
        values = self.raw_metadata.copy()
        values -= np.mean(values, axis=0, keepdims=True, dtype=np.float64)
        scales = np.std(values, axis=0, keepdims=True, dtype=np.float64)
        scales[~np.isfinite(scales) | (scales < 1.0e-12)] = 1.0
        values /= scales
        directions = self._metadata_directions(baseline, values.shape[1])
        shifts = values @ directions
        shifts -= np.mean(shifts, axis=0, keepdims=True, dtype=np.float64)
        realized = float(np.mean(np.sum(shifts * shifts * baseline[None, :], axis=1, dtype=np.float64),
                                 dtype=np.float64))
        scale = math.sqrt(self.spec.metadata_effect_energy / realized)
        shifts *= scale
        index = self.spec.metadata_index
        target = values[:, index, None] * directions[index][None, :]
        target -= np.mean(target, axis=0, keepdims=True, dtype=np.float64)
        target *= scale
        if self._disabled_age_index is not None:
            age = self._disabled_age_index
            shifts -= (values[:, age, None] * directions[age][None, :]) * math.sqrt(
                self.spec.metadata_effect_energy / realized)
            if age == index:
                target.fill(0.0)
        return self._apply_multipliers(shifts, target)

    def _cohort_metadata_log_shifts(self, baseline):
        """As ``_metadata_log_shifts`` with every statistic from the reference (cohort 0) donors."""
        reference = self.reference_raw_metadata
        center = np.mean(reference, axis=0, keepdims=True, dtype=np.float64)
        scales = np.std(reference - center, axis=0, keepdims=True, dtype=np.float64)
        scales[~np.isfinite(scales) | (scales < 1.0e-12)] = 1.0
        reference_values = (reference - center) / scales
        values = (self.raw_metadata - center) / scales
        directions = self._metadata_directions(baseline, values.shape[1])
        reference_shifts = reference_values @ directions
        shift_center = np.mean(reference_shifts, axis=0, keepdims=True, dtype=np.float64)
        reference_shifts = reference_shifts - shift_center
        realized = float(np.mean(np.sum(reference_shifts * reference_shifts * baseline[None, :], axis=1,
                                        dtype=np.float64), dtype=np.float64))
        scale = math.sqrt(self.spec.metadata_effect_energy / realized)
        shifts = (values @ directions - shift_center) * scale
        index = self.spec.metadata_index
        reference_target = reference_values[:, index, None] * directions[index][None, :]
        target = (values[:, index, None] * directions[index][None, :]
                  - np.mean(reference_target, axis=0, keepdims=True, dtype=np.float64)) * scale
        if self._disabled_age_index is not None:
            age = self._disabled_age_index
            reference_age = reference_values[:, age, None] * directions[age][None, :]
            shifts = shifts - (values[:, age, None] * directions[age][None, :]
                               - np.mean(reference_age, axis=0, keepdims=True, dtype=np.float64)) * scale
            if age == index:
                target.fill(0.0)
        self._general_scale = scale
        return self._apply_multipliers(shifts, target)

    def _nonlinear_draws(self, cfg):
        density, energy = (float(_rng(self.root_seed, "metadata_nonlinear_hyper", key).uniform(
            *[float(v) for v in cfg[key]])) for key in ("density", "energy"))
        sizes = cfg["reuse_size"]
        reuse = int(_rng(self.root_seed, "metadata_nonlinear_hyper", "reuse_size").integers(sizes[0], sizes[1] + 1))
        return density, energy, reuse

    def _nonlinear_shifts(self, baseline, meta_variables, cfg):
        """Non-linear kernels of each variable (except age) on co-regulated gene chunks, baseline-centred and
        scaled to a drawn energy."""
        density, energy, reuse = self._nonlinear_draws(cfg)
        rng = _rng(self.root_seed, "metadata_nonlinear_kernel")
        gene_count = baseline.size
        shifts = np.zeros((self.num_donors, gene_count), dtype=np.float64)
        for index, variable in enumerate(meta_variables):
            allowed = sorted(variable.allowed_kernels())
            if not allowed or index == self._disabled_age_index:
                continue
            genes = rng.choice(gene_count, size=max(1, int(gene_count * density)), replace=False)
            for chunk in np.array_split(genes, max(1, len(genes) // reuse)):
                kernel = Kernel.draw(str(rng.choice(allowed)), rng)
                values = np.asarray([float(kernel(float(x))) for x in self.raw_metadata[:, index]], dtype=np.float64)
                shifts[:, chunk] += values[:, None]
        shifts = shifts - np.mean(shifts, axis=0, keepdims=True, dtype=np.float64)
        shifts = shifts - np.sum(shifts * baseline[None, :], axis=1, keepdims=True, dtype=np.float64)
        realized = float(np.mean(np.sum(shifts * shifts * baseline[None, :], axis=1)))
        if math.isfinite(realized) and realized > 0.0:
            shifts *= math.sqrt(energy / realized)
        else:
            shifts.fill(0.0)
        return shifts

    def _cohort_nonlinear_shifts(self, baseline, meta_variables, cfg):
        """As ``_nonlinear_shifts``, centred and scaled on the reference (cohort 0) donors."""
        density, energy, reuse = self._nonlinear_draws(cfg)
        rng = _rng(self.root_seed, "metadata_nonlinear_kernel")
        reference = self.reference_raw_metadata
        gene_count = baseline.size
        shape = (self.num_donors, gene_count)
        shifts, reference_shifts = np.zeros(shape), np.zeros(shape)
        for index, variable in enumerate(meta_variables):
            allowed = sorted(variable.allowed_kernels())
            if not allowed or index == self._disabled_age_index:
                continue
            genes = rng.choice(gene_count, size=max(1, int(gene_count * density)), replace=False)
            own_part, reference_part = np.zeros(shape), np.zeros(shape)
            for chunk in np.array_split(genes, max(1, len(genes) // reuse)):
                kernel = Kernel.draw(str(rng.choice(allowed)), rng)
                own_part[:, chunk] += np.asarray([float(kernel(float(x))) for x in self.raw_metadata[:, index]],
                                                 dtype=np.float64)[:, None]
                reference_part[:, chunk] += np.asarray([float(kernel(float(x))) for x in reference[:, index]],
                                                       dtype=np.float64)[:, None]
            shifts += own_part
            reference_shifts += reference_part

        def centre(values, reference_values):
            values = values - np.mean(reference_values, axis=0, keepdims=True, dtype=np.float64)
            return values - np.sum(values * baseline[None, :], axis=1, keepdims=True, dtype=np.float64)
        reference_centred = centre(reference_shifts, reference_shifts)
        shifts = centre(shifts, reference_shifts)
        realized = float(np.mean(np.sum(reference_centred * reference_centred * baseline[None, :], axis=1)))
        if math.isfinite(realized) and realized > 0.0:
            shifts *= math.sqrt(energy / realized)
        else:
            shifts.fill(0.0)
        return shifts

    def apply_donor_aging(self, profiles, donors):
        """Each donor's prepared aging map on unit-sum profiles (at a fixed reference depth), with the floor
        e^-max_log_down and ceiling e^max_log_up relative to the pre-aging profile, renormalised."""
        clock = self.aging_clock
        result = np.empty_like(profiles, dtype=np.float64)
        for donor in np.unique(donors):
            rows = np.flatnonzero(donors == donor)
            result[rows] = clock.apply_prepared(np.asarray(profiles[rows], dtype=np.float64) * clock.reference_depth,
                                                self.aging_states[int(donor)])
        if clock.max_log_down is not None:
            floor = np.asarray(profiles, dtype=np.float64) * math.exp(-clock.max_log_down)
            result = np.maximum(result, floor * clock.reference_depth)
        if clock.max_log_up is not None:
            ceiling = np.asarray(profiles, dtype=np.float64) * math.exp(clock.max_log_up)
            result = np.minimum(result, ceiling * clock.reference_depth)
        np.maximum(result, 1.0e-300, out=result)
        result /= np.sum(result, axis=1, keepdims=True, dtype=np.float64)
        return result
