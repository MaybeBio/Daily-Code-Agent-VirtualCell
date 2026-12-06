"""Realistic wide-gene tail: genes of expression ranks 8,193-32,768 appended to a dataset's 8,192 core genes.

Every tail gene has a nominal rank whose UMI share follows the frozen real rank law (simulator/rank_law.json); per
variable (cell type, donor, study, sex on autosomes and on X/Y, age, disease-like covariates) a tail gene responds
with the law's rate relative to the core's own rate, with |log2 FC| from the law's quantiles and the tail's effect
energy matched to the law's share beyond rank 8,192. Counts are negative binomial with the law's within-type
dispersion (net of the donor-level spread), plus the dataset's study gene absence and detection curves. Everything
is a function of latent variables the task already holds (class, donor, study, donor metadata, cell library), drawn
in its own ``wide_tail`` namespaces: the core counts are never touched.
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.special import ndtr

from pyscprior.simulator.schema8 import _rng

VARIABLE_TYPES = ("cell_type", "donor", "study", "sex_autosomal", "sex_xy", "age", "disease")
LN2 = math.log(2.0)
CONTRAST_SD = 2.0 * math.sqrt(2.0 / math.pi)  # E[z | z > 0] - E[z | z < 0]: a covariate read as a binary contrast
XY_GENE_SHARE = 0.03
PHI_FLOOR = 1.0e-3
NB_CDF_STEPS = 256
KAPPA_BOUNDS = (0.125, 8.0)
TESTABLE_MIN = 0.1
CORE_BINS_EDGE = 8192
DATA = Path(__file__).resolve().parent  # rank_law.json lives next to this module


def _floats(values):
    return np.asarray([np.nan if v is None else v for v in values], dtype=np.float64)


def _fill_rows(rows):
    """Bins without a value take the nearest earlier bin's row, then the nearest later one's."""
    out = rows.copy()
    for i in range(1, len(out)):
        if not np.all(np.isfinite(out[i])) and np.all(np.isfinite(out[i - 1])):
            out[i] = out[i - 1]
    for i in range(len(out) - 2, -1, -1):
        if not np.all(np.isfinite(out[i])) and np.all(np.isfinite(out[i + 1])):
            out[i] = out[i + 1]
    return out


@dataclass(frozen=True)
class VariableLaw:
    responsive_fraction: np.ndarray  # per bin
    responsive_of_tested: np.ndarray
    tested_fraction: np.ndarray
    relative: np.ndarray  # per bin, relative to the rate over ranks 1..8,192
    quantiles: np.ndarray  # bins x 3: |log2 FC| q10, q50, q90 of responsive genes
    positive_share: np.ndarray
    energy_share_beyond: float  # effect energy beyond rank 8,192
    core_q10: float  # responder threshold of the core's own rate

    def draw_magnitudes(self, bins, u):
        """|log2 FC| log-linear through (0.1, q10), (0.5, q50), (0.9, q90), u clipped to [.01, .99]."""
        u = np.clip(u, 0.01, 0.99)
        q = np.log(np.maximum(self.quantiles[bins], 1.0e-6))
        low = q[:, 0] + (u - 0.1) * (q[:, 1] - q[:, 0]) / 0.4
        high = q[:, 1] + (u - 0.5) * (q[:, 2] - q[:, 1]) / 0.4
        return np.exp(np.where(u < 0.5, low, high))


@dataclass(frozen=True)
class RankLaw:
    bins: np.ndarray  # n_bins x 2, inclusive rank ranges
    umi_share: np.ndarray
    nb_phi: np.ndarray
    rank_curve: dict  # rank -> median log10 CP10k
    variables: dict

    def bin_of_rank(self, ranks):
        out = np.full(np.asarray(ranks).shape, -1, dtype=np.int64)
        for index, (low, high) in enumerate(self.bins):
            out[(ranks >= low) & (ranks <= high)] = index
        return out


def _variable_law(block, bins):
    fraction = np.nan_to_num(_floats(block["responsive_fraction"]), nan=0.0)
    n_bins = bins.shape[0]
    of_tested = _floats(block.get("responsive_fraction_of_tested", [None] * n_bins))
    tested = np.nan_to_num(_floats(block.get("tested_fraction", [None] * n_bins)), nan=0.0)
    relative = np.nan_to_num(_floats(block["relative_responsive_fraction"]), nan=0.0)
    quantiles = np.sort(_fill_rows(np.asarray([[np.nan if v is None else v for v in row]
                                               for row in block["abs_log2fc_q10_q50_q90"]], dtype=np.float64)), axis=1)
    positive = _floats(block["positive_share"])
    core = bins[:, 1] <= CORE_BINS_EDGE
    weight = fraction[core] * (bins[core, 1] - bins[core, 0] + 1)
    weight = weight / weight.sum() if weight.sum() > 0 else np.full(core.sum(), 1.0 / core.sum())
    share = (block.get("share_energy_beyond_8192") or {}).get("median")
    return VariableLaw(fraction, np.where(np.isfinite(of_tested), of_tested, fraction), tested, relative, quantiles,
                       np.where(np.isfinite(positive), positive, 0.5), float(share) if share is not None else math.nan,
                       float(weight @ quantiles[core, 0]))


_LAWS = {}


def load_rank_law(name="rank_law.json"):
    if name not in _LAWS:
        raw = json.loads((DATA / name).read_text())
        bins = np.asarray(raw["rank_bins"], dtype=np.int64)
        curve = {int(rank): float(point["median"]) for rank, point in
                 raw["abundance"]["rank_curve"]["log10_cp10k"].items()
                 if point.get("median") is not None and math.isfinite(float(point["median"]))}
        _LAWS[name] = RankLaw(bins, _floats(raw["abundance"]["umi_share"]), _floats(raw["abundance"]["nb_phi"]),
                              curve, {v: _variable_law(raw["variables"][v], bins) for v in VARIABLE_TYPES})
    return _LAWS[name]


def tail_abundance(law, core_genes, bank_genes):
    """Rank, bin, whole-transcriptome UMI share and NB phi of every tail gene, and the core bins' UMI share: the
    law's median log10 CP10k rank curve (linear in log2 rank, extrapolated), each bin rescaled to the law's share."""
    ranks = np.arange(core_genes + 1, bank_genes + 1, dtype=np.int64)
    bins = law.bin_of_rank(ranks)
    share_law = np.nan_to_num(law.umi_share, nan=0.0)
    core_share = float(share_law[law.bins[:, 1] <= core_genes].sum())
    lx = np.log2(ranks.astype(np.float64))
    points = sorted(law.rank_curve.items())
    x = np.log2([float(rank) for rank, _ in points])
    y = np.asarray([value for _, value in points], dtype=np.float64)
    slope = (y[-1] - y[-2]) / (x[-1] - x[-2])
    curve = np.where(lx > x[-1], y[-1] + slope * (lx - x[-1]), np.interp(lx, x, y))
    weight = np.power(10.0, curve)
    share = np.zeros_like(weight)
    for b in np.unique(bins):
        mask = bins == b
        if share_law[b] > 0.0 and weight[mask].sum() > 0.0:
            share[mask] = weight[mask] * share_law[b] / weight[mask].sum()
    phi = law.nb_phi.copy()
    for b in range(phi.size):
        if not np.isfinite(phi[b]):
            phi[b] = phi[b - 1] if b > 0 else 0.3
    return ranks, bins, share, phi[bins], core_share


def cell_log_libraries(task, coordinates, redraw=0):
    """The log library of each coordinate, exactly as the task's count path computes it."""
    agg = task.aggregate_meta
    out = np.empty(len(coordinates), dtype=np.float64)
    for row, coordinate in enumerate(coordinates):
        key = task._stochastic_key(coordinate)
        group = task._group_index(coordinate)
        cell = _rng(task.root_seed, "cell_log_library", *key, int(redraw)).normal(0.0, agg["cell_sigma"])
        if task.donor_log_libraries is not None:
            cell = cell * task.donor_library["cell_sigma_multiplier"]
        value = agg["global_log_mu"] + task.study_log_libraries[group] + task.batch_log_libraries[group] + float(cell)
        if task.donor_log_libraries is not None:
            value += task.donor_log_libraries[int(coordinate.donor_id)] + task.donor_library["global_log_mu_offset"]
            if task.donor_library_min_log is not None:
                value = max(value, task.donor_library_min_log)
        out[row] = value
    return out


def _one_vs_rest(profile):
    k = profile.shape[0]
    return profile - (profile.sum(axis=0, keepdims=True) - profile) / (k - 1)


def _standardise(z, axis=0):
    z = z - z.mean(axis=axis, keepdims=True)
    sd = z.std(axis=axis, ddof=1, keepdims=True)
    return z / np.where(sd > 0, sd, 1.0)


class WideTail:
    """Tail-gene design of one task (abundance, effects, dispersion) and its count draw.

    ``bank_libraries``: log libraries of every (donor, type) block of the bank, for the per-gene normalisation.
    ``reference``: the tail of the same root's instance (study cohort 0, donor cohort 0); a cohort instance keeps
    its normalisation and dispersion (its own donor- and study-level effects)."""

    def __init__(self, task, settings, *, core_genes, bank_donors, bank_libraries=None, reference=None):
        self.task = task
        self.law = load_rank_law(settings.get("rank_law", "rank_law.json"))
        self.settings = settings
        self.core_genes = int(core_genes)
        self.bank_genes = int(settings.get("bank_genes", 32768))
        self.root = int(task.root_seed)
        self.cohort_keys = tuple(task._cohort_keys)
        self.study_keys = tuple(task._study_keys)
        self.bank_donors = [int(d) for d in bank_donors]
        self.rank, self.bin, self.share, self.phi_law, self.core_share = tail_abundance(
            self.law, self.core_genes, self.bank_genes)
        self.genes = self.rank.size
        self.classes = int(task.num_classes)
        self.core_weight = np.asarray(task.baseline, dtype=np.float64) * self.core_share
        self._cell_type_effects(task)
        self._study_effects(task)
        self._metadata_effects(task.donors)
        self._donor_effects(task.donors)
        if reference is None:
            self._normalise(bank_libraries)
        else:
            self.norm, self.phi = reference.norm.copy(), reference.phi.copy()
        self._study_blocks()

    def _responsive(self, name, keys, rate, mask=None, absolute=False, testable=False):
        """Responsive tail genes of a variable (P = rate x relative[bin], the law's absolute fraction, or its fraction
        among testable genes), magnitudes (|log2 FC| at scale 1) and signs."""
        law = self.law.variables[name]
        rng = _rng(self.root, "wide_tail", "effects", name, *keys)
        if testable:
            p = np.where(law.tested_fraction >= TESTABLE_MIN, law.responsive_of_tested,
                         law.responsive_fraction)[self.bin]
        else:
            p = law.responsive_fraction[self.bin] if absolute else rate * law.relative[self.bin]
        p = np.clip(p, 0.0, 1.0)
        if mask is not None:
            p = np.where(mask, p, 0.0)
        responsive = rng.random(self.genes) < p
        magnitude = law.draw_magnitudes(self.bin, rng.random(self.genes))
        sign = np.where(rng.random(self.genes) < law.positive_share[self.bin], 1.0, -1.0)
        return responsive, magnitude, sign

    def _kappa(self, name, core_energy, tail_energy_unit):
        """Scale of a variable's tail magnitudes so its energy share beyond the core is the law's (bounded)."""
        target = self.law.variables[name].energy_share_beyond
        if (not self.settings.get("energy_matching", True) or not math.isfinite(target) or not 0.0 < target < 1.0
                or core_energy <= 0.0 or tail_energy_unit <= 0.0):
            return 1.0
        kappa = math.sqrt(target / (1.0 - target) * core_energy / tail_energy_unit)
        return float(min(max(kappa, KAPPA_BOUNDS[0]), KAPPA_BOUNDS[1]))

    def _cell_type_effects(self, task):
        """Responsive (type, gene) pairs drawn through a Gaussian copula with the core's class correlation."""
        self.class_effects = np.zeros((self.classes, self.genes))
        child = task._child_task
        if child is None:  # the signed-covariance lane has no class-mean shifts
            return
        law = self.law.variables["cell_type"]
        core = _one_vs_rest(np.asarray(child.class_log_shifts, dtype=np.float64) / LN2)
        core_rate = float(np.mean(np.abs(core) > law.core_q10))
        centred = core - core.mean(axis=0, keepdims=True)
        weights = np.power(np.asarray(task.baseline, dtype=np.float64), 0.5)
        if self.settings.get("class_geometry", "core_class_shifts") == "independent":
            corr = np.eye(self.classes)
        else:
            gram = (centred * weights[None, :]) @ centred.T / float(weights.sum())
            norms = np.sqrt(np.maximum(np.diag(gram), 1.0e-300))
            corr = gram / np.outer(norms, norms)
        values, vectors = np.linalg.eigh(corr)
        factor = vectors * np.sqrt(np.maximum(values, 0.0))[None, :]
        factor /= np.sqrt(np.maximum((factor ** 2).sum(axis=1, keepdims=True), 1.0e-300))
        rng = _rng(self.root, "wide_tail", "effects", "cell_type")
        u, v, w = (ndtr(factor @ rng.standard_normal((self.classes, self.genes))) for _ in range(3))
        responsive = u < np.clip(core_rate * law.relative[self.bin], 0.0, 1.0)[None, :]
        magnitude = law.draw_magnitudes(np.broadcast_to(self.bin, u.shape).ravel(), v.ravel()).reshape(u.shape)
        sign = np.where(w < law.positive_share[self.bin][None, :], 1.0, -1.0)
        unit = np.where(responsive, sign * magnitude, 0.0)
        core_energy = float((core ** 2 * self.core_weight[None, :]).sum())
        tail_energy = float((_one_vs_rest(unit) ** 2 * self.share[None, :]).sum())
        self.class_effects = unit * self._kappa("cell_type", core_energy, tail_energy) * LN2

    def _study_effects(self, task):
        """SD of the four study means at the core's rate of study-responsive genes."""
        law = self.law.variables["study"]
        core_sd = ((np.asarray(task.study_log_shifts) + np.asarray(task.batch_log_shifts)) / LN2).std(axis=0, ddof=1)
        responsive, magnitude, _ = self._responsive("study", self.study_keys, float(np.mean(core_sd > law.core_q10)))
        z = _standardise(_rng(self.root, "wide_tail", "effects", "study", "levels", *self.study_keys).standard_normal(
            (4, self.genes)))
        unit_sd = np.where(responsive, magnitude, 0.0)
        kappa = self._kappa("study", float((core_sd ** 2 * self.core_weight).sum()),
                            float((unit_sd ** 2 * self.share).sum()))
        self.study_effects = z * (unit_sd * kappa * LN2)[None, :]

    def _core_metadata(self, donors):
        """Per variable: the core's per-gene shift per unit of standardised value, and the standardisation."""
        baseline = np.asarray(self.task.baseline, dtype=np.float64)
        count = len(donors.registry)
        directions = donors._metadata_directions(baseline, count)
        reference = np.asarray(donors.raw_metadata if donors.reference_raw_metadata is None
                               else donors.reference_raw_metadata, dtype=np.float64)
        centre = reference.mean(axis=0)
        sd = (reference - centre).std(axis=0)
        sd[~np.isfinite(sd) | (sd < 1.0e-12)] = 1.0
        scale = donors._general_scale
        if scale is None:
            shifts = ((reference - centre) / sd) @ directions
            shifts -= shifts.mean(axis=0, keepdims=True)
            scale = math.sqrt(donors.spec.metadata_effect_energy
                              / float(np.mean(np.sum(shifts * shifts * baseline[None, :], axis=1))))
        multiplier = np.full(count, float(donors.spec.other_metadata_multiplier))
        multiplier[donors.spec.metadata_index] = float(donors.spec.selected_target_multiplier)
        return directions * (scale * multiplier)[:, None], centre, sd

    def _metadata_effects(self, donors):
        """One per-gene coefficient vector per donor variable (binary: public 0/1 value; others: standardised raw
        value); sex splits into autosomal genes (anchored on the core) and designated X/Y genes (absolute law)."""
        core, centre, sd = self._core_metadata(donors)
        public, own = donors.public_metadata, np.asarray(donors.raw_metadata, dtype=np.float64)
        genes = int(self.task.num_genes)
        core_rate = min(genes, max(8, int(round(0.05 * genes)))) / genes
        anonymous = self.settings.get("anonymous_metadata_law", "disease")
        self.xy_genes = _rng(self.root, "wide_tail", "xy_genes").random(self.genes) < XY_GENE_SHARE
        effects, values = [], []
        for index, entry in enumerate(donors.registry):
            name, binary = entry["name"], entry["type"] == "BinaryMetaVariable"
            x_binary = (np.asarray(public[:, index], dtype=np.float64) >= 0.5).astype(np.float64) if binary else None
            if name == "sex" and binary:
                plans = [("sex_autosomal", ~self.xy_genes, False, core[index] / sd[index] / LN2),
                         ("sex_xy", self.xy_genes, True, None)]
                for law_name, mask, absolute, anchor in plans:
                    responsive, magnitude, sign = self._responsive(law_name, (index,), core_rate, mask, absolute)
                    unit = np.where(responsive, sign * magnitude, 0.0)
                    core_energy = 0.0 if anchor is None else float((anchor ** 2 * self.core_weight).sum())
                    kappa = 1.0 if absolute else self._kappa(law_name, core_energy,
                                                             float((unit ** 2 * self.share).sum()))
                    effects.append(unit * kappa * LN2)
                    values.append(x_binary)
                continue
            if name == "age":  # the clock replaces the core's linear age direction: the law's per-decade effects
                law_name, x, anchor = "age", (own[:, index] - centre[index]) / 10.0, None
            elif binary:
                law_name, x, anchor = anonymous, x_binary, core[index] / sd[index] / LN2
            else:
                law_name, anchor = anonymous, core[index] * CONTRAST_SD / LN2
                x = (own[:, index] - centre[index]) / sd[index] / CONTRAST_SD
            responsive, magnitude, sign = self._responsive(law_name, (index,), core_rate)
            unit = np.where(responsive, sign * magnitude, 0.0)
            core_energy = 0.0 if anchor is None else float((anchor ** 2 * self.core_weight).sum())
            kappa = 1.0 if anchor is None else self._kappa(law_name, core_energy, float((unit ** 2 * self.share).sum()))
            effects.append(unit * kappa * LN2)
            values.append(x)
        self.metadata_effects = np.stack(effects)  # variables x genes
        self.metadata_values = np.stack(values, axis=1)  # donors x variables

    def _donor_effects(self, donors):
        """Donor-private variation at the law's donor rate among testable genes."""
        rng = _rng(self.root, "wide_tail", "effects", "donor", *self.cohort_keys)
        responsive, magnitude, _ = self._responsive("donor", self.cohort_keys, 0.0, testable=True)
        z = rng.standard_normal((16, self.genes))
        z[self.bank_donors] = _standardise(z[self.bank_donors])
        self.donor_effects = z * (np.where(responsive, magnitude, 0.0) * LN2)[None, :]

    def log_effects(self, donor, private_label):
        return (self.class_effects[int(private_label)] + self.donor_effects[int(donor)]
                + self.study_effects[int(donor) % 4] + self.metadata_values[int(donor)] @ self.metadata_effects)

    def _normalise(self, bank_libraries):
        """Per gene the library-weighted mean multiplier over the bank's blocks is 1; per (type, gene) the law's NB
        phi net of the donor-level dispersion inside a type."""
        mapping = np.asarray(self.task.public_to_private_labels, dtype=np.int64)
        weighted, total, per_type = np.zeros(self.genes), 0.0, {}
        for public in range(self.classes):
            rows, weights = [], []
            for donor in self.bank_donors:
                multiplier = np.exp(self.log_effects(donor, mapping[public]))
                library = float(np.sum(np.exp(bank_libraries[(donor, public)])))
                rows.append(multiplier)
                weights.append(library)
                weighted += library * multiplier
                total += library
            per_type[public] = (np.stack(rows), np.asarray(weights))
        self.norm = weighted / total
        self.phi = np.empty((self.classes, self.genes))
        for public, (rows, weights) in per_type.items():
            rel = rows / self.norm[None, :]
            w = weights / weights.sum()
            mean = w @ rel
            cv2 = (w @ (rel - mean[None, :]) ** 2) / np.maximum(mean, 1.0e-300) ** 2
            self.phi[public] = (np.maximum((self.phi_law - cv2) / (1.0 + cv2), PHI_FLOOR)
                                if self.settings.get("phi_compensation", True) else self.phi_law)

    def _study_blocks(self):
        """The task's study gene absence (same activity and fraction, own tail gene draw) and detection curves."""
        task, drawn = self.task, self.task._drawn
        self.measured = None
        if task.study_measured_mask is not None:
            self.measured = np.ones((4, self.genes), dtype=bool)
            for study in range(4):
                count = (int(round(drawn["study_gene_absence_fraction_drawn"][study] * self.genes))
                         if drawn["study_gene_absence_active"][study] else 0)
                absent = _rng(self.root, "wide_tail", "study_gene_absence", study, *self.study_keys).choice(
                    self.genes, size=count, replace=False)
                self.measured[study, absent] = False
        self.detection = None
        if drawn.get("observation_dropout_active", False):
            self.detection = (np.asarray(task.study_detection_logits, dtype=np.float64)
                              if task.study_detection_logits is not None else
                              np.tile([float(drawn["observation_dropout_logit_a"]),
                                       float(drawn["observation_dropout_logit_b"])], (4, 1)))

    def counts(self, donor, public_label, log_libraries, block_key):
        """Tail counts (cells x tail genes, int64) of one donor x type block."""
        private = int(self.task.public_to_private_labels[int(public_label)])
        base = self.share / self.core_share * np.exp(self.log_effects(donor, private)) / self.norm
        mu = np.exp(np.asarray(log_libraries, dtype=np.float64) + 0.0)[:, None] * base[None, :]
        phi = np.broadcast_to(self.phi[int(public_label)][None, :], mu.shape)
        rng = _rng(self.root, "wide_tail", "counts", int(donor), int(public_label), *block_key, *self.cohort_keys)
        if self.detection is None:
            out = _nb_inverse_cdf(mu, phi, rng)
        else:
            shape = 1.0 / phi
            lam = mu * rng.gamma(shape, 1.0 / shape)
            a, b = self.detection[int(donor) % 4]
            keep = rng.random(mu.shape) < 1.0 / (1.0 + np.exp(-(a + b * np.log1p(lam))))
            out = rng.poisson(lam * keep)
        if self.measured is not None:
            out[:, ~self.measured[int(donor) % 4]] = 0
        return out


def _nb_inverse_cdf(mu, phi, rng):
    """Exact NB(mean mu, dispersion phi) draws by inversion of one uniform per entry (zero vs non-zero against P(0),
    then a CDF walk of the non-zero entries)."""
    u = rng.random(mu.shape)
    r = 1.0 / phi
    p0 = np.exp(-r * np.log1p(phi * mu))
    out = np.zeros(mu.shape, dtype=np.int64)
    active = np.flatnonzero((u > p0).ravel())
    if active.size == 0:
        return out
    uu, rr, mm, pp = u.ravel()[active], r.ravel()[active], mu.ravel()[active], phi.ravel()[active]
    q = pp * mm / (1.0 + pp * mm)
    pk = p0.ravel()[active].copy()
    cdf = pk.copy()
    k = np.zeros(active.size, dtype=np.int64)
    pending = np.ones(active.size, dtype=bool)
    for step in range(1, NB_CDF_STEPS + 1):
        idx = np.flatnonzero(pending)
        if idx.size == 0:
            break
        pk[idx] = pk[idx] * (step - 1 + rr[idx]) * q[idx] / step
        cdf[idx] += pk[idx]
        done = idx[uu[idx] <= cdf[idx]]
        k[done] = step
        pending[done] = False
    for i in np.flatnonzero(pending):
        step, p_step, c_step = NB_CDF_STEPS, pk[i], cdf[i]
        while uu[i] > c_step and p_step > 0.0:
            step += 1
            p_step = p_step * (step - 1 + rr[i]) * q[i] / step
            c_step += p_step
        k[i] = step
    out.ravel()[active] = k
    return out
