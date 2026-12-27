"""Transitions that send a cell to a distribution of outcomes rather than to one point.

Every transition in :mod:`ssllab.generative.transition` is a map. Given a control cell's latent $z$ and a
perturbation $p$, it returns one vector. Train it however you like and a cloud of control cells comes out as
a deformed copy of itself: moved, stretched, sheared, bent, but still one cloud with one piece for each
piece it started with. A continuous map cannot tear a connected cloud into two.

Real perturbed populations do come apart. Measured without any model, on 212 perturbations of the Norman
data, most of them show a population that two Gaussian components describe better than one does, while the
population's overall move stays affine (`ssllab.eval.population.population_breakdown`, and round 16 of the
perturbation ledger). The biology is familiar: CRISPRa penetrance is incomplete, so a guide reaches a cell
and the cell does not always respond. The population that results has responders in one place and
non-responders where they started.

This module adds the three ways a transition can let the outcome vary beyond what the starting cell and the
perturbation determine. They are not interchangeable, and the difference is the point.

**Additive noise cannot split a cloud.** :class:`BlurTransition` adds a draw from a Gaussian after the map.
The generated population is then the mapped cloud convolved with that Gaussian, and convolution with a
Gaussian smooths a distribution rather than adding structure to it: it can never turn one mode into two.
This arm can fix a cloud that came out too narrow, or too narrow in some directions, and that is all it can
do. It is therefore the control that says whether a benefit came from spreading or from splitting.

Its covariance is low-rank plus diagonal, $L_p L_p^{\\top} + \\mathrm{diag}(\\sigma_p^2)$, rather than
diagonal alone. A diagonal covariance can only stretch the cloud along the latent space's own coordinate
axes, and nothing says a real population's extra spread lies along those axes, so a diagonal version of this
arm could fail for a reason that has nothing to do with the question being asked. The cost is that this arm
carries more parameters than the others, which any comparison using it should state.

**Random coefficients give a continuum of response strengths.** Drawing the operator's coefficients per cell
gives each cell its own matrix, so the population becomes a continuous mixture of affine images of the
control cloud. That can be bimodal, but only if the coefficients are spread far enough for the images to
pull apart. This form already exists as ``stochastic=True`` in
:class:`~ssllab.generative.operator_perturb.PerturbationOperator`; :func:`build_stochastic_transition`
selects it so that all four arms are built the same way.

**A mixture puts the split in by construction.** :class:`MixtureTransition` lets each cell respond with a
learned probability $\\pi_p$ and otherwise leave it where it is, which is the responder and non-responder
model written down directly. Its generated population is a two-component mixture of the control cloud and
its affine image, and $\\pi_p$ is a number a reader can interpret: the share of cells this perturbation
moves.

Two properties hold for all three, because a comparison between them is worthless without both.

*They start deterministic.* At initialization every learned scale is small enough, and the mixture's
probability close enough to one, that each arm agrees with the plain affine map to within floating-point
noise. Randomness has to be learned from the data rather than assumed by the design.

*The randomness can be switched off.* :meth:`BlurTransition.deterministic` and its counterparts return the
arm to its underlying map, which is what lets a test confirm that adding a random draw did not disturb the
rest of the model, and lets a trained arm be inspected without sampling.
"""
from __future__ import annotations

import math

import torch
from torch import Tensor, nn

from ssllab.generative.operator_perturb import PerturbationOperator
from ssllab.generative.transition import build_transition

__all__ = [
    "STOCHASTIC_ARMS",
    "BlurTransition",
    "MixtureTransition",
    "build_stochastic_transition",
    "set_sampling",
    "learned_randomness",
]

#: The round-18 arms. ``det`` is the deterministic control, round 16's ``aff``.
STOCHASTIC_ARMS = ("det", "blur", "coef", "mix")

_LOG_SCALE_INIT = -3.0      # exp(-3) is about 0.05, and the gate below requires the start to be smaller
_LOGIT_PI_INIT = 6.0        # sigmoid(6) is about 0.9975, so nearly every cell responds at the start


class _ConditionedWrapper(nn.Module):
    """Shared plumbing: a transition plus one head reading the same condition embedding it uses.

    The wrapper delegates everything structural to ``base``, so the matrix, the bias, the penalty and the
    condition are exactly those of the deterministic arm, and the only difference between an arm and its
    control is the draw this class adds.
    """

    def __init__(self, base: PerturbationOperator, out_dim: int, hidden: int = 256) -> None:
        super().__init__()
        self.base = base
        self.head = nn.Sequential(
            nn.Linear(base.cond.out_dim, hidden),
            nn.SiLU(),
            nn.Linear(hidden, out_dim),
        )
        self._sampling = True

    def condition(self, pert_id: Tensor) -> Tensor:
        """The perturbation's condition vector, ``(1, cond_dim)``, from the base model's own embedding."""
        return self.base.cond(pert_id.view(1))

    def deterministic(self, on: bool = True) -> "_ConditionedWrapper":
        """Turn sampling off (``on=True``) or back on, in place, and return self.

        With sampling off the arm is its own control, which is how a test shows that the extra randomness
        left the rest of the model alone.
        """
        self._sampling = not on
        return self

    def action_energy(self, pert_id: Tensor) -> Tensor:
        """The base transition's penalty, unchanged: the randomness is not priced by it."""
        return self.base.action_energy(pert_id)


class BlurTransition(_ConditionedWrapper):
    """The affine map, then a draw from a Gaussian whose covariance depends on the perturbation only.

    ``z -> A_p z + b_p + eps``, with ``eps`` drawn from a normal distribution of mean zero and covariance
    ``L_p L_p^T + diag(sigma_p^2)``, where ``L_p`` is a ``(dim, rank)`` factor and ``sigma_p`` a
    per-dimension scale, both read from the perturbation's condition vector.

    The added spread is the same for every cell, since it depends on the perturbation and not on ``z``. So
    this arm can widen a population and cannot split one: its output is a convolution of the mapped cloud
    with a fixed Gaussian, and that operation never adds a mode.

    Args:
        base: the deterministic transition to wrap, normally the ``aff`` operator.
        dim: the latent width.
        rank: columns of ``L_p``. Eight was chosen as enough to carry correlated spread in a 256-dimensional
            space without approaching a full covariance's parameter count.
        hidden: width of the head reading the condition.
    """

    def __init__(self, base: PerturbationOperator, dim: int, rank: int = 8, hidden: int = 256) -> None:
        super().__init__(base, out_dim=dim * (rank + 1), hidden=hidden)
        self.dim, self.rank = dim, rank
        nn.init.zeros_(self.head[-1].weight)
        bias = torch.empty(dim * (rank + 1))
        bias[: dim * rank] = 0.0                                  # L_p starts at zero: no correlated spread
        bias[dim * rank:] = _LOG_SCALE_INIT                       # and the diagonal starts small
        with torch.no_grad():
            self.head[-1].bias.copy_(bias)

    def noise_params(self, pert_id: Tensor) -> tuple[Tensor, Tensor]:
        """``(L_p, sigma_p)`` for one perturbation, shapes ``(dim, rank)`` and ``(dim,)``."""
        out = self.head(self.condition(pert_id)).squeeze(0)
        factor, log_sigma = out[: self.dim * self.rank], out[self.dim * self.rank:]
        return factor.view(self.dim, self.rank), log_sigma.exp()

    def pushforward(self, z_ctrl: Tensor, pert_id: Tensor) -> Tensor:
        z_next = self.base.pushforward(z_ctrl, pert_id)
        if not self._sampling:
            return z_next
        factor, sigma = self.noise_params(pert_id)
        n = z_ctrl.shape[0]
        u = torch.randn(n, self.rank, device=z_ctrl.device, dtype=z_ctrl.dtype)
        v = torch.randn(n, self.dim, device=z_ctrl.device, dtype=z_ctrl.dtype)
        return z_next + u @ factor.T + v * sigma

    @torch.no_grad()
    def spread(self, pert_id: Tensor) -> float:
        """Total standard deviation the arm adds, as the square root of the covariance's trace.

        One number per perturbation, for reporting what the arm actually learned to do.
        """
        factor, sigma = self.noise_params(pert_id)
        return float(((factor ** 2).sum() + (sigma ** 2).sum()).sqrt())


class MixtureTransition(_ConditionedWrapper):
    """Each cell responds with a learned probability, or stays where it is.

    ``z -> A_p z + b_p`` with probability ``pi_p``, and ``z -> z`` otherwise, where ``pi_p`` is read from the
    perturbation's condition vector. The generated population is a two-component mixture of the control
    cloud and its affine image, which is what a population with responders and non-responders looks like.

    This is the only arm here that can split a population, and ``pi_p`` is directly interpretable as the
    share of cells the perturbation moves.

    The draw is per cell and independent, so a cloud of ``n`` cells has about ``pi_p * n`` responders. At the
    start ``pi_p`` is close to one, so the arm begins as the deterministic map and has to learn that some
    cells do not respond.

    One consequence of starting at the identity is worth knowing before reading a training curve. The
    gradient reaching ``pi_p`` is proportional to how far the map moves a cell, so while the map is still
    the identity there is nothing for ``pi_p`` to grade and it does not move. The share of responders
    becomes learnable only once the map has something to split, which is why this arm's probability stays
    at its starting value through the first part of training rather than because it has decided anything.
    """

    def __init__(self, base: PerturbationOperator, hidden: int = 256) -> None:
        super().__init__(base, out_dim=1, hidden=hidden)
        nn.init.zeros_(self.head[-1].weight)
        nn.init.constant_(self.head[-1].bias, _LOGIT_PI_INIT)

    def responder_prob(self, pert_id: Tensor) -> Tensor:
        """``pi_p``, a 0-dim tensor in ``(0, 1)``: the share of cells this perturbation moves."""
        return torch.sigmoid(self.head(self.condition(pert_id)).reshape(()))

    def pushforward(self, z_ctrl: Tensor, pert_id: Tensor) -> Tensor:
        z_next = self.base.pushforward(z_ctrl, pert_id)
        if not self._sampling:
            return z_next
        pi = self.responder_prob(pert_id)
        # A straight-through relaxation is not needed: the gradient reaches pi through the soft weight
        # below, while the hard draw decides which cells actually move, so the sampled cloud really is a
        # two-component mixture rather than an interpolation between the two.
        u = torch.rand(z_ctrl.shape[0], 1, device=z_ctrl.device, dtype=z_ctrl.dtype)
        responds = (u < pi).to(z_ctrl.dtype)
        hard = z_ctrl + responds * (z_next - z_ctrl)
        soft = z_ctrl + pi * (z_next - z_ctrl)
        return soft + (hard - soft).detach()


def set_sampling(model: nn.Module, on: bool) -> nn.Module:
    """Turn an arm's random draw on or off, whichever of the three forms it uses, and return it.

    The three arms carry their randomness in different places, so there is no single attribute to set: the
    wrappers hold a flag, while ``coef`` keeps its per-cell draw inside the operator. This function hides
    that difference, which matters for two things that every comparison needs. An identity-start check has
    to ask whether the *map* is the identity, not whether a random draw happened to be zero. And a test that
    the extra randomness left the rest of the model alone has to be able to switch it off and see the
    deterministic arm return exactly.

    A deterministic arm is returned unchanged, so this is safe to call on every arm in a loop.
    """
    if isinstance(model, _ConditionedWrapper):
        model.deterministic(not on)
    elif isinstance(model, PerturbationOperator) and model.log_sigma is not None:
        # ``log_sigma`` is the permanent marker that this operator was built able to draw, and
        # ``stochastic`` is the switch. Testing the switch here instead would make the function one-way:
        # once it had been turned off, the guard would see a deterministic operator and refuse to turn it
        # back on, so an arm checked before training would train as its own control.
        model.stochastic = on
    return model


@torch.no_grad()
def learned_randomness(model: nn.Module, pert_id: Tensor) -> dict:
    """What an arm has actually learned to vary, for one perturbation, or ``{}`` for a deterministic arm.

    Reports ``spread`` for ``blur`` (the total standard deviation it adds), ``responder_prob`` for ``mix``
    (the share of cells it moves) and ``coef_spread`` for ``coef`` (the standard deviation of its
    coefficients). A round that finds no benefit needs these numbers to tell "the model chose not to use the
    freedom" apart from "the freedom did not help".
    """
    if isinstance(model, BlurTransition):
        return {"spread": model.spread(pert_id)}
    if isinstance(model, MixtureTransition):
        return {"responder_prob": float(model.responder_prob(pert_id))}
    if isinstance(model, PerturbationOperator) and model.log_sigma is not None:
        sigma = model.log_sigma(model.cond(pert_id.view(1))).squeeze(0).exp()
        return {"coef_spread": float(sigma.norm())}
    return {}


def build_stochastic_transition(arm: str, pert_gene: Tensor, dim: int, *, num_generators: int = 16,
                                gene_dim: int = 64, cond_dim: int = 128, compose: str = "additive",
                                hidden: int = 256, rank: int = 8) -> nn.Module:
    """Build one round-18 arm, untrained, at its deterministic start.

    All four share the affine map ``z -> (I + M_p) z + b_p`` of round 16's ``aff``, the same gene-set
    condition and the same penalty, so a contrast between two arms prices the one thing that differs: what
    kind of randomness, if any, the outcome carries.

    Args:
        arm: one of :data:`STOCHASTIC_ARMS`.
        pert_gene: the perturbation-by-gene indicator matrix the condition is built from.
        dim: the latent width.
        num_generators: size of the learned matrix basis.
        gene_dim, cond_dim, compose: the gene-set embedding's settings, identical across arms.
        hidden: width of the policy network and of each arm's extra head.
        rank: columns of ``blur``'s low-rank factor; ignored by the other arms.

    Returns:
        A module with ``pushforward(z_ctrl, pert_id)`` and ``action_energy(pert_id)``, like every
        transition in this package.
    """
    if arm not in STOCHASTIC_ARMS:
        raise ValueError(f"unknown arm {arm!r}; expected one of {STOCHASTIC_ARMS}")
    if arm == "coef":
        # The per-cell draw lives inside the operator, so this arm is the base model with it switched on.
        model = PerturbationOperator(pert_gene=pert_gene, dim=dim, num_generators=num_generators,
                                     gene_dim=gene_dim, cond_dim=cond_dim, compose=compose,
                                     stochastic=True, residual_scale=1.0, matrix_form="direct", hidden=hidden)
        # The operator's own default starts the coefficients' scale at exp(-3), which is the right size for
        # a coefficient and the wrong size for an outcome. A cell's displacement is the sum of
        # ``num_generators`` basis matrices weighted by its own coefficients, and the basis is scaled by
        # 1/sqrt(dim), so the draw arrives at the latent amplified by about sqrt(num_generators): at the
        # default this arm starts about four times noisier than ``blur`` does. Comparing arms that begin
        # with different amounts of randomness would price the starting points rather than the forms, so
        # the scale is divided by sqrt(num_generators) here, which equalizes the added standard deviation
        # at initialization. This changes nothing for any other user of the class.
        with torch.no_grad():
            model.log_sigma[-1].bias.fill_(_LOG_SCALE_INIT - 0.5 * math.log(num_generators))
        return model
    base = build_transition("aff", pert_gene, dim, num_generators=num_generators, gene_dim=gene_dim,
                            cond_dim=cond_dim, compose=compose)
    if arm == "det":
        return base
    if arm == "blur":
        return BlurTransition(base, dim=dim, rank=rank, hidden=hidden)
    return MixtureTransition(base, hidden=hidden)
