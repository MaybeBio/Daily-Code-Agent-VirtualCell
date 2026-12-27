"""Population geometry: is a generated cloud of points the same shape as the real one?

Where the rest of this package grades a prediction, this module describes a *population*. Its unit is a
cloud: an array of ``(n, d)`` points, one row per sample, in whatever space the caller chose. Nothing here
knows about genes, so the same functions describe a perturbed population of cells in a latent space, a set
of generated digits in an oracle's feature space, or simulated glucose days in a world model's state space.

Three questions are answered here, and they are deliberately kept apart because models fail them separately.

**How far apart are two clouds?** :func:`energy_u` is the energy distance between two samples, computed as a
U-statistic so that it is unbiased: its expectation is zero when both samples come from the same
distribution, at any sample size. That matters more than it sounds. The V-statistic form, which averages
``cdist(x, x)`` over all ``n**2`` pairs including the ``n`` zero self-pairs, underestimates a cloud's own
spread, and the underestimate grows as the cloud shrinks. A floor computed on half-size clouds then comes
out *larger* than the quantity it is supposed to bound, and ratios against it explode. Use the V-statistic
as a training loss if you like, where only the gradient matters; score with this one.

**How close can any model get?** :func:`energy_floor` answers that by splitting one real cloud in half and
measuring the energy distance of the cloud to itself. Two halves of the same population differ only by the
luck of the draw, so this is the score a perfect model would still earn from finite samples. Every distance
in this module is worth reading against it.

**Is the real change an affine one?** :func:`bures_affine` fits the affine map that optimally aligns the
means and covariances of two clouds, the Monge map between the Gaussians that match them. It is the
strongest linear arm available, so it cannot be accused of underfitting, and whatever it leaves behind is
genuinely non-affine structure. Fitting any map from a few hundred points overfits, though, so
:func:`affine_residual` subtracts a calibration: the same procedure run on a synthetic cloud that *is* an
exact affine image of the source (:func:`affine_null`). What remains is structure the data have and an
affine map cannot reach.

**Did the population split into groups?** An affine map moves every point of a cloud together. It cannot
turn one group into two. :func:`bic_gain` asks how much better two Gaussian components describe a cloud
than one does, by the gain in the Bayesian information criterion, and
:func:`population_breakdown` reports that gain for the changed cloud minus the same gain for an unchanged
cloud of matched size. A positive value means the intervention created structure, such as a responding and
a non-responding subpopulation, that no deterministic map of the original cloud could produce.

Those two measures together say something a single distance cannot. A population can be an affine image of
its source *on average* and still have split in two, and in Perturb-seq data it usually has, because not
every cell that receives a guide responds to it. A model whose transition sends each starting point to one
fixed outcome cannot reproduce that, however flexible the map. These are the endpoints on which a
stochastic transition is worth testing.

Provenance: the affine machinery was written for the Koopman linearity probe of
``examples/perturbation_response/co-adaptation/01_koopman_linearity_probe.py`` and the breakdown for
``examples/perturbation_response/action-operator/07_affine_breakdown.py``. Both now import it from here,
and the tests pin this module's output to theirs so published numbers do not move.
"""
from __future__ import annotations

import numpy as np
import torch
from sklearn.mixture import GaussianMixture

__all__ = [
    "energy_u",
    "energy_floor",
    "bures_affine",
    "affine_null",
    "affine_energy",
    "bic_gain",
    "population_breakdown",
]


# --------------------------------------------------------------------------- #
# Distance between two clouds
# --------------------------------------------------------------------------- #
def energy_u(x: torch.Tensor, y: torch.Tensor) -> torch.Tensor:
    """Unbiased (U-statistic) energy distance between two clouds, as a 0-dim tensor.

    ``2 * mean|x - y| - mean|x - x'| - mean|y - y'|``, with the within-cloud terms excluding the zero
    self-pairs, so the estimator is unbiased for the population energy distance: its expectation is zero
    for two samples of one distribution at any size. That is what makes clouds of different sizes, and a
    floor computed on half-size clouds, comparable with each other.

    Args:
        x: ``(n, d)`` points.
        y: ``(m, d)`` points, same width.

    Returns:
        A 0-dim tensor. Zero in expectation when both samples share a distribution, positive otherwise;
        a single estimate can come out slightly negative, which is noise around zero, not an error.
    """
    n, m = x.shape[0], y.shape[0]
    d_xy = torch.cdist(x, y).mean()
    d_xx = torch.cdist(x, x).sum() / (n * (n - 1)) if n > 1 else x.new_tensor(0.0)
    d_yy = torch.cdist(y, y).sum() / (m * (m - 1)) if m > 1 else y.new_tensor(0.0)
    return 2.0 * d_xy - d_xx - d_yy


@torch.no_grad()
def _energy(x: torch.Tensor, y: torch.Tensor) -> float:
    return float(energy_u(x, y))


def energy_floor(cloud: torch.Tensor, gen: torch.Generator, reps: int = 6) -> float:
    """The energy distance a perfect model would still earn from finite samples.

    Splits ``cloud`` into two halves at random and measures the energy distance between them, averaged over
    ``reps`` splits. The halves are drawn from one population, so whatever distance they show is the luck
    of the draw and nothing else. Read every other distance against this number: a model that scores near
    the floor has matched the population as closely as this many points can show.

    Args:
        cloud: ``(n, d)`` real points.
        gen: a seeded ``torch.Generator``, so a run can be repeated.
        reps: how many random splits to average.
    """
    n = len(cloud)
    vals = []
    for _ in range(reps):
        perm = torch.randperm(n, generator=gen)
        h = n // 2
        vals.append(_energy(cloud[perm[:h]], cloud[perm[h:2 * h]]))
    return float(np.mean(vals))


def _sample(cloud: torch.Tensor, n: int, gen: torch.Generator) -> torch.Tensor:
    """``n`` points drawn from ``cloud`` with replacement."""
    idx = torch.randint(len(cloud), (n,), generator=gen)
    return cloud[idx]


# --------------------------------------------------------------------------- #
# The best affine map between two clouds
# --------------------------------------------------------------------------- #
def _sym_sqrt(mat: torch.Tensor, inverse: bool, eps: float) -> torch.Tensor:
    """Symmetric (inverse) square root of a symmetric positive semi-definite matrix, by eigendecomposition."""
    mat = 0.5 * (mat + mat.transpose(-1, -2))
    evals, evecs = torch.linalg.eigh(mat)
    evals = evals.clamp(min=eps)
    scaled = evals.rsqrt() if inverse else evals.sqrt()
    return (evecs * scaled) @ evecs.transpose(-1, -2)


def _shrink_cov(Z: torch.Tensor, gamma: float, eps: float) -> torch.Tensor:
    """Covariance with Ledoit-Wolf-style shrinkage toward a scaled identity, so it is well-posed in small samples."""
    d = Z.shape[1]
    S = torch.cov(Z.T)
    target = (torch.diagonal(S).mean()) * torch.eye(d, dtype=S.dtype)
    return (1 - gamma) * S + gamma * target + eps * torch.eye(d, dtype=S.dtype)


def bures_affine(Zc: torch.Tensor, Zp: torch.Tensor, gamma: float = 0.1,
                 eps: float = 1e-4) -> tuple[torch.Tensor, torch.Tensor]:
    r"""The affine map from one cloud to another that optimally aligns their means and covariances.

    This is the Monge map between the two Gaussians that match the clouds' first two moments:

    .. math::
        A = \Sigma_c^{-1/2} (\Sigma_c^{1/2} \Sigma_p \Sigma_c^{1/2})^{1/2} \Sigma_c^{-1/2},
        \quad b = \mu_p - A \mu_c,

    where $\mu_c$ and $\Sigma_c$ are the mean and covariance of the source cloud and $\mu_p$, $\Sigma_p$
    those of the target. The covariances are shrunk toward a scaled identity so the square roots stay
    well-conditioned when only a few dozen points are available.

    Use it as the linear arm in any comparison that asks whether a change is affine. It is the best affine
    map there is on the first two moments, so a residual left after it is real structure rather than a
    weak baseline failing.

    Args:
        Zc: ``(n, d)`` source cloud.
        Zp: ``(m, d)`` target cloud.
        gamma: shrinkage weight toward the scaled identity.
        eps: ridge added to each covariance, and the floor on eigenvalues.

    Returns:
        ``(A, b)`` as float tensors, so that ``Zc @ A.T + b`` lands on the target cloud.
    """
    Zc, Zp = Zc.double(), Zp.double()
    mu_c, mu_p = Zc.mean(0), Zp.mean(0)
    Sc = _shrink_cov(Zc, gamma, eps)
    Sp = _shrink_cov(Zp, gamma, eps)
    Sc_half = _sym_sqrt(Sc, inverse=False, eps=eps)
    Sc_inv_half = _sym_sqrt(Sc, inverse=True, eps=eps)
    mid = _sym_sqrt(Sc_half @ Sp @ Sc_half, inverse=False, eps=eps)
    A = Sc_inv_half @ mid @ Sc_inv_half
    b = mu_p - A @ mu_c
    return A.float(), b.float()


def affine_null(ctrl: torch.Tensor, pert: torch.Tensor, gen: torch.Generator) -> torch.Tensor:
    """A synthetic target cloud that is a *known* affine image of the source, for calibration.

    Fitting a map from a few hundred points overfits, so a residual measured on real data is partly that
    artifact and partly real structure. This function supplies the artifact on its own. It fits the affine
    map to the real pair, then applies it to a fresh, independent sample of the source cloud. The result
    satisfies ``z = A z_ctrl + b`` exactly, so its true non-affine structure is zero by construction, while
    its mean and covariance still match the real target so the comparison is at the same scale. Whatever a
    procedure reports on this cloud is what it would report on nothing at all.

    Args:
        ctrl: ``(n, d)`` source cloud.
        pert: ``(m, d)`` real target cloud, used for its size and its moments.
        gen: a seeded ``torch.Generator``.

    Returns:
        ``(m, d)`` synthetic points.
    """
    n = len(pert)
    ref = _sample(ctrl, min(len(ctrl), 4 * n), gen)          # points used to estimate A and b
    A, b = bures_affine(ref, pert)
    src = _sample(ctrl, n, gen)                              # independent source points
    return src @ A.transpose(-1, -2) + b


@torch.no_grad()
def affine_energy(ctrl: torch.Tensor, pert: torch.Tensor, fit_frac: float = 0.4,
                  n_eval: int = 512, gen: torch.Generator | None = None) -> dict:
    """Fit the best affine map on part of each cloud, then score it on the part held back.

    Holding data back matters here. A map fitted and scored on the same points flatters itself, and the
    whole question is how much of the change an affine map really explains.

    Args:
        ctrl: ``(n, d)`` source cloud.
        pert: ``(m, d)`` target cloud.
        fit_frac: the share of each cloud used to fit the map; the rest is used for scoring.
        n_eval: cap on how many held-out source points are carried through the map, for speed.
        gen: a seeded ``torch.Generator``.

    Returns:
        A dict with ``E_affine`` (energy distance after the map), ``E_id`` (the distance with no map at
        all, which is the size of the change) and ``E_floor`` (what two halves of the target cloud score
        against each other).
    """
    if gen is None:
        gen = torch.Generator().manual_seed(0)
    pc, pp = torch.randperm(len(ctrl), generator=gen), torch.randperm(len(pert), generator=gen)
    nc, npf = max(2, int(fit_frac * len(ctrl))), max(2, int(fit_frac * len(pert)))
    ctrl_fit, ctrl_ev = ctrl[pc[:nc]], ctrl[pc[nc:]]
    pert_fit, pert_ev = pert[pp[:npf]], pert[pp[npf:]]
    if len(ctrl_ev) > n_eval:
        ctrl_ev = ctrl_ev[torch.randperm(len(ctrl_ev), generator=gen)[:n_eval]]
    A, b = bures_affine(ctrl_fit, pert_fit)
    return {"E_affine": float(energy_u(ctrl_ev @ A.T + b, pert_ev)),
            "E_id": float(energy_u(ctrl_ev, pert_ev)),
            "E_floor": energy_floor(pert_ev, gen)}


# --------------------------------------------------------------------------- #
# Did the cloud split into groups?
# --------------------------------------------------------------------------- #
def bic_gain(X: np.ndarray, n_init: int = 3, seed: int = 0) -> float:
    """How much better two Gaussian components describe a cloud than one does.

    Fits a one-component and a two-component Gaussian mixture and returns ``BIC(one) - BIC(two)``. The
    Bayesian information criterion already charges the second component for its extra parameters, so a
    positive value means the data pay for the split and the cloud really does have two groups in it.

    Args:
        X: ``(n, d)`` points, usually the leading few components of a cloud, since mixtures in high
            dimensions need far more points than a single perturbation provides.
        n_init: restarts of the mixture fit, which is not convex.
        seed: passed to the mixture, so a run can be repeated.
    """
    bic = [GaussianMixture(c, covariance_type="full", n_init=n_init, random_state=seed, reg_covar=1e-6).fit(X).bic(X)
           for c in (1, 2)]
    return float(bic[0] - bic[1])


def population_breakdown(ctrl: torch.Tensor, pert: torch.Tensor, gen: torch.Generator, seed: int = 0,
                         fit_frac: float = 0.4, n_eval: int = 512, gmm_dims: int = 5,
                         gmm_n_init: int = 3) -> dict:
    """Describe how a changed population differs from its source, without training any model.

    Two measures, both calibrated against a control that has the property in question by construction, so
    that neither can be inflated by the overfitting that comes with small clouds.

    ``affine_residual`` is how far the real target cloud sits from the best affine image of the source,
    minus the same quantity measured on a synthetic cloud that *is* an exact affine image. Positive means
    the change is not affine.

    ``added_multimodality`` is how much better two Gaussian components describe the target cloud than one
    does, minus the same gain on an unchanged cloud of matched size. Positive means the change created
    groups, such as responders and non-responders, that a single shifted and stretched cloud cannot hold.

    The two can disagree, and when they do it is informative. A population whose affine residual is near
    zero and whose added multimodality is large has moved as a whole in the way an affine map would predict
    *and* split into parts. No map that sends each starting point to one fixed outcome can produce that, so
    a transition with randomness in it is the candidate worth testing.

    Args:
        ctrl: ``(n, d)`` source cloud, for instance control cells in a latent space.
        pert: ``(m, d)`` changed cloud, for instance cells under one perturbation.
        gen: a seeded ``torch.Generator``.
        seed: passed to the Gaussian mixtures.
        fit_frac: the share of each cloud used to fit the affine map.
        n_eval: cap on the held-out source points carried through the map.
        gmm_dims: how many leading dimensions the mixtures are fitted on.
        gmm_n_init: restarts of each mixture fit.

    Returns:
        A dict holding ``affine_residual``, ``added_multimodality`` and
        ``added_multimodality_per_cell``, the size of the change as ``effect_size``,
        ``affine_residual_frac`` (the residual as a share of the change, or ``None`` when the change is too
        small for that ratio to mean anything) and the raw terms each was built from.
    """
    real = affine_energy(ctrl, pert, fit_frac, n_eval, gen)
    synthetic = affine_null(ctrl, pert, gen)                 # an exact affine image of the source cloud
    null = affine_energy(ctrl, synthetic, fit_frac, n_eval, gen)
    d = gmm_dims
    ctrl_matched = ctrl[torch.randint(len(ctrl), (len(pert),), generator=gen)]
    g_pert = bic_gain(pert[:, :d].double().numpy(), gmm_n_init, seed)
    g_ctrl = bic_gain(ctrl_matched[:, :d].double().numpy(), gmm_n_init, seed)
    effect = real["E_id"] - real["E_floor"]
    residual = real["E_affine"] - null["E_affine"]
    return {"affine_residual": residual, "effect_size": effect,
            "affine_residual_frac": residual / effect if effect > 0.05 * max(abs(real["E_id"]), 1e-8) else None,
            "added_multimodality": g_pert - g_ctrl, "added_multimodality_per_cell": (g_pert - g_ctrl) / len(pert),
            "E_affine_real": real["E_affine"], "E_affine_null": null["E_affine"], "E_id": real["E_id"],
            "E_floor": real["E_floor"], "bic_gain_pert": g_pert, "bic_gain_ctrl": g_ctrl}
