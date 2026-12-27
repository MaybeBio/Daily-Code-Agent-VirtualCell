#!/usr/bin/env python3
"""Round 18 Stage B: train one of four transitions, three of which send a cell to a distribution.

Every transition trained in this project so far has been a map. Given a control cell's latent and a
perturbation it returns one vector, so a cloud of control cells comes out as a deformed copy of itself:
moved, stretched, sheared, bent, but still one cloud. Round 16 compared four such maps and found no
measurable difference between them, and a follow-up showed that each one reduces to its mean shift on the
mean effect. A richer deterministic map is not where the remaining gap sits.

A training-free breakdown of the same data said where it might sit instead. In every encoder's latent
space most perturbations produce a population that two groups describe better than one, while the
population's overall move stays affine. Cells receive a guide and some of them do not respond. No map can
produce that split, because a continuous map cannot tear a connected cloud in two.

So this round gives the transition somewhere else to put the variation, and compares the three ways of
doing it, which differ in what they are able to express
(:mod:`ssllab.generative.stochastic_transition`):

    det    z -> A_p z + b_p                     the affine map, round 16's ``aff``, the control
    blur   z -> A_p z + b_p + eps               a draw added after the map; a convolution, so it can
                                                widen a population and can never split one
    coef   each cell gets its own A_p           coefficients drawn per cell; a continuum of response
                                                strengths, which can separate if it spreads far enough
    mix    responds with probability pi_p       the responder and non-responder split, written down

All four share the same affine map, the same gene-set condition and the same penalty, so a contrast
between two of them prices the one thing that differs. All four train the same way, on the energy distance
between the carried control cloud and the perturbation's real cells. That objective already grades a whole
cloud rather than its average, which is why no change to it is needed: a deterministic arm can only offer
the loss an affine image of the control cloud, while a stochastic arm can offer any distribution it can
express. An arm that does not help is an arm whose extra freedom the data did not pay for.

The protocol that fixes every setting here, and the rule for reading the result, is the docstring of
``10_score_round18.py``. It was committed before any arm was trained.

Two details worth knowing before reading a training log.

The clouds of each step are drawn from a generator that no model touches, while an arm's own randomness
comes from the global generator, so turning randomness on does not change which cells an arm sees. All
four arms of a seed are trained on the identical sequence of clouds.

``mix``'s responder probability cannot move while the map is still the identity, because the gradient
reaching it is proportional to how far the map moves a cell. Its probability therefore sits at its
starting value through the early epochs, and that is the design rather than a decision the model has made.

Usage
-----
    # one arm on the frozen JEPA encoder
    python examples/perturbation_response/action-operator/09_train_stochastic.py --arm mix \\
        --experiment norman_r18_mix_jepa_s0 --encoder output/norman_stage_a/checkpoints/encoder.pt --seed 0

    # one arm on a precomputed store (Geneformer V2, projected to 256)
    python examples/perturbation_response/action-operator/09_train_stochastic.py --arm blur \\
        --experiment norman_r18_blur_v2p_s0 --latents output/geneformer_full/stores_p256/V2-104M_cell --seed 0

    # smoke
    python examples/perturbation_response/action-operator/09_train_stochastic.py --arm coef \\
        --experiment smoke_r18 --encoder output/norman_stage_a/checkpoints/encoder.pt \\
        --limit 3000 --epochs 2 --steps-per-epoch 5

Output
------
    output/<experiment>/checkpoints/transition.pt        the trained arm, its recipe and latent stats
    output/<experiment>/reports/stage_b_transition.json  recipe, per-epoch history, the two start gates,
                                                         the geometry of the learned motions, what
                                                         randomness the arm learned, and the held-out
                                                         latent energy distance
"""

from __future__ import annotations

import argparse
import logging
import sys
import time
from pathlib import Path

import numpy as np
import torch

_SRC = Path(__file__).resolve().parents[3] / "src"
if str(_SRC) not in sys.path:
    sys.path.insert(0, str(_SRC))

from ssllab.checkpoint import load_jepa
from ssllab.data.perturbseq import get_perturbseq_dataloaders
from ssllab.embeddings import PrecomputedSource, file_md5, jepa_space_key
from ssllab.experiment import experiment
from ssllab.generative.condition import build_pert_gene_matrix
from ssllab.generative.operator_perturb import energy_distance
from ssllab.generative.stochastic_transition import (
    STOCHASTIC_ARMS,
    build_stochastic_transition,
    learned_randomness,
    set_sampling,
)
from ssllab.generative.transition import identity_start_deviation
from ssllab.utils import get_device, set_seed

logging.basicConfig(level=logging.INFO, format="%(asctime)s  %(levelname)-7s  %(message)s", datefmt="%H:%M:%S")
logger = logging.getLogger(__name__)

IDENTITY_TOL = 1e-6      # gate (a): with the draw switched off, an untrained arm must be the identity
START_SPREAD_TOL = 0.15  # gate (a): and the randomness it starts with must be small


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Train one round-18 transition arm on cell latents.")
    p.add_argument("--arm", type=str, required=True, choices=list(STOCHASTIC_ARMS))
    p.add_argument("--experiment", type=str, required=True)
    p.add_argument("--output-root", type=str, default="output")
    p.add_argument("--encoder", type=str, default=None, help="a frozen encoder checkpoint (encoder.pt)")
    p.add_argument("--latents", type=str, default=None,
                   help="read cell vectors from this embedding store instead of running an encoder")
    p.add_argument("--data-dir", type=str, default="data")
    p.add_argument("--artifact", type=str, default="norman2019")
    p.add_argument("--split", type=str, default="combo", choices=["combo", "cells"])
    p.add_argument("--epochs", type=int, default=60)
    p.add_argument("--steps-per-epoch", type=int, default=100)
    p.add_argument("--perts-per-step", type=int, default=8)
    p.add_argument("--cloud-size", type=int, default=128, help="cells per cloud, control and real")
    p.add_argument("--min-cells", type=int, default=20, help="skip perturbations with fewer training cells")
    p.add_argument("--lr", type=float, default=1e-3)
    p.add_argument("--grad-clip", type=float, default=1.0)
    p.add_argument("--penalty-weight", type=float, default=1e-4, help="weight of ||M_p||_F^2")
    p.add_argument("--num-generators", type=int, default=16, help="size of the learned matrix basis")
    p.add_argument("--cond-dim", type=int, default=128)
    p.add_argument("--gene-dim", type=int, default=64)
    p.add_argument("--compose", type=str, default="additive", choices=["additive", "deepsets"])
    p.add_argument("--hidden", type=int, default=256)
    p.add_argument("--rank", type=int, default=8, help="blur: columns of the low-rank covariance factor")
    p.add_argument("--limit", type=int, default=None, help="cap the number of cells (smoke only)")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--device", type=str, default="auto")
    args = p.parse_args()
    if (args.encoder is None) == (args.latents is None):
        p.error("give exactly one of --encoder or --latents")
    return args


@torch.no_grad()
def precompute_latents(jepa, loader, device, source=None):
    """Every training cell once, frozen encoder or store lookup, as aligned (Z, pert_id, is_control)."""
    Z, P, C = [], [], []
    for b in loader:
        Z.append(source.encode(b["row"]) if source is not None else jepa.embed(b["tokens"].to(device)).cpu())
        P.append(b["pert_id"])
        C.append(b["is_control"])
    return torch.cat(Z), torch.cat(P), torch.cat(C)


def step_loss(model, perts, by_pert, ctrl_pool, cloud_size: int, weight: float, device,
              gen: torch.Generator):
    """Mean over the drawn perturbations of (energy distance + weight * penalty), and its two parts.

    The clouds come from ``gen``, which no model touches, so every arm trained with the same seed sees the
    identical sequence of perturbations and cells whether or not it draws any randomness of its own.
    """
    energy = torch.zeros((), device=device)
    penalty = torch.zeros((), device=device)
    for p in perts:
        real_all = by_pert[int(p)]
        m = min(cloud_size, len(real_all))
        real = real_all[torch.randint(len(real_all), (m,), device=device, generator=gen)]
        ctrl = ctrl_pool[torch.randint(len(ctrl_pool), (m,), device=device, generator=gen)]
        pid = torch.tensor([int(p)], device=device)
        energy = energy + energy_distance(model.pushforward(ctrl, pid), real)
        penalty = penalty + model.action_energy(pid)
    n = len(perts)
    return (energy + weight * penalty) / n, energy.item() / n, penalty.item() / n


@torch.no_grad()
def start_gates(model, arm: str, probe: torch.Tensor, perts: list[int]) -> dict:
    """The two conditions an arm must meet before training, so that randomness is learned and not assumed.

    The map must be the identity with the draw switched off, and the draw it starts with must be small
    against a standardized latent's unit scale. Checking the map with the draw still on would measure the
    draw rather than the map, which is the reason these are two numbers and not one.
    """
    set_sampling(model, False)
    deviation = identity_start_deviation(model, probe, perts)
    set_sampling(model, True)
    pid = torch.tensor([int(perts[0])], device=probe.device)
    torch.manual_seed(10_001)
    a = model.pushforward(probe, pid)
    torch.manual_seed(10_002)
    b = model.pushforward(probe, pid)
    return {"identity_start_max_change": float(deviation),
            "start_added_spread": float((a - b).std()) if arm != "det" else 0.0}


@torch.no_grad()
def geometry(model, trainable, ctrl_pool, dim: int, device, cloud: int = 256, seed: int = 0) -> dict:
    """How large the learned motions are, and what randomness each arm learned, per perturbation.

    Summarized by the median over perturbations. The randomness columns are what tell a null result apart
    from a model that chose not to use the freedom it was given: a responder probability that stayed at one
    everywhere is a different finding from a split that did not help.
    """
    g = torch.Generator().manual_seed(seed)
    z = ctrl_pool[torch.randint(len(ctrl_pool), (min(cloud, len(ctrl_pool)),), generator=g).to(device)]
    base = model.base if hasattr(model, "base") else model
    rows = []
    for p in trainable:
        pid = torch.tensor([int(p)], device=device)
        M = base.generator(base.coefficients(pid))
        A = base.matrix(M)
        set_sampling(model, False)
        displacement = float((model.pushforward(z, pid) - z).norm(dim=-1).mean())
        set_sampling(model, True)
        rows.append({"M_fro": float(M.norm()),
                     "A_minus_I_fro": float((A - torch.eye(dim, device=device)).norm()),
                     "displacement": displacement,
                     **learned_randomness(model, pid)})
    return {f"median_{k}": float(np.median([r[k] for r in rows])) for k in rows[0]}


@torch.no_grad()
def per_pert_randomness(model, trainable, pert_names, device) -> dict:
    """Each perturbation's learned randomness by name, for secondary 5 of the protocol.

    Reported per perturbation rather than only as a median, because the protocol asks whether the model
    found the extra variation where the data actually have it, which is a correlation over perturbations.
    """
    out = {}
    for p in trainable:
        report = learned_randomness(model, torch.tensor([int(p)], device=device))
        if report:
            out[str(pert_names[p])] = report
    return out


@torch.no_grad()
def heldout_latent_energy(model, test_loader, jepa, source, mean, std, ctrl_pool, pert_names, device,
                          n_ctrl: int = 200, max_real: int = 500, min_cells: int = 20, seed: int = 0) -> dict:
    """Energy distance in latent space between each held-out perturbation's carried cloud and its real cells.

    Descriptive only, as in round 16: a better latent fit has failed to predict a better decoded score
    three times in this project, so it is recorded and not relied on.
    """
    Z, P, C = precompute_latents(jepa, test_loader, device, source)
    Zn = ((Z - mean) / std).to(device)
    pid_np, ctrl_np = P.numpy(), C.numpy().astype(bool)
    g = torch.Generator().manual_seed(seed)
    z0 = ctrl_pool[torch.randint(len(ctrl_pool), (n_ctrl,), generator=g).to(device)]
    out = {}
    for p in np.unique(pid_np[~ctrl_np]):
        idx = np.where((pid_np == p) & ~ctrl_np)[0]
        if len(idx) < min_cells:
            continue
        pred = model.pushforward(z0, torch.tensor([int(p)], device=device))
        out[str(pert_names[p])] = float(energy_distance(pred, Zn[idx[:max_real]]))
    return {"per_pert": out, "mean": float(np.mean(list(out.values()))) if out else float("nan"),
            "n_perts": len(out), "n_ctrl": n_ctrl, "max_real": max_real}


def main() -> None:
    args = parse_args()
    set_seed(args.seed)
    device = get_device(args.device)
    exp = experiment(args.experiment, args.output_root).ensure()
    t0 = time.time()

    jepa, source = None, None
    if args.encoder:
        jepa = load_jepa(args.encoder, device)
    train_loader, _, test_loader = get_perturbseq_dataloaders(
        batch_size=256, data_dir=args.data_dir, artifact=args.artifact,
        split=args.split, limit=args.limit, seed=0,
    )
    if args.latents:
        source = PrecomputedSource.open(args.latents, train_loader.meta["fingerprint"])
        identity = source.identity()
        dim = source.dim
        logger.info("latents from store %s (%s, width %d)", args.latents, identity.get("source"), dim)
    else:
        identity = {"kind": "jepa", "encoder": str(args.encoder), "encoder_md5": file_md5(args.encoder),
                    "width": jepa.cfg.embed_dim, "space_key": jepa_space_key(jepa)}
        dim = jepa.cfg.embed_dim
    pert_names = train_loader.meta["pert_names"]
    n_perts = len(pert_names)

    # 1. Latents, standardized with the training cells' statistics, as every Stage B.
    Z, pert_id, is_control = precompute_latents(jepa, train_loader, device, source)
    mean, std = Z.mean(0), Z.std(0) + 1e-6
    Zn = (Z - mean) / std
    ctrl_pool = Zn[is_control.bool()].to(device)
    if len(ctrl_pool) == 0:
        raise RuntimeError("no control cells in the training set; increase --limit")

    # 2. The training unit is a perturbation with enough cells to estimate its cloud.
    by_pert: dict[int, torch.Tensor] = {}
    pid_np, ctrl_np = pert_id.numpy(), is_control.numpy().astype(bool)
    for p in np.unique(pid_np):
        if pert_names[p] == "control":
            continue
        idx = np.where((pid_np == p) & ~ctrl_np)[0]
        if len(idx) >= args.min_cells:
            by_pert[int(p)] = Zn[idx].to(device)
    trainable = sorted(by_pert)
    if not trainable:
        raise RuntimeError("no perturbation has enough training cells to form a cloud")
    logger.info("arm %s: %d training latents (width %d), %d controls, %d trainable perturbations",
                args.arm, len(Zn), dim, len(ctrl_pool), len(trainable))

    # 3. The arm, at its deterministic start (gate a).
    pert_gene, gene_vocab = build_pert_gene_matrix(pert_names)
    model = build_stochastic_transition(args.arm, pert_gene, dim, num_generators=args.num_generators,
                                        gene_dim=args.gene_dim, cond_dim=args.cond_dim,
                                        compose=args.compose, hidden=args.hidden, rank=args.rank).to(device)
    n_params = sum(p.numel() for p in model.parameters())
    probe = ctrl_pool[: min(256, len(ctrl_pool))]
    gates = start_gates(model, args.arm, probe, trainable[:8])
    if gates["identity_start_max_change"] > IDENTITY_TOL:
        raise SystemExit(f"identity start violated: with its draw off, an untrained {args.arm} moves a "
                         f"latent by {gates['identity_start_max_change']:.3g}")
    if gates["start_added_spread"] > START_SPREAD_TOL:
        raise SystemExit(f"{args.arm} starts too random: two draws differ by {gates['start_added_spread']:.3g}, "
                         f"above {START_SPREAD_TOL}; the randomness must be learned, not assumed")
    logger.info("%s: %d parameters, %d target genes; identity start %.1e, start spread %.3f",
                args.arm, n_params, len(gene_vocab), gates["identity_start_max_change"],
                gates["start_added_spread"])

    # 4. Train: energy distance between the carried control cloud and the real cloud, plus the penalty.
    opt = torch.optim.AdamW(model.parameters(), lr=args.lr)
    rng = np.random.default_rng(args.seed)                             # which perturbations each step
    cloud_gen = torch.Generator(device=device).manual_seed(args.seed)   # which cells in each cloud
    history = {"loss": [], "energy": [], "penalty": [], "grad_norm_median": [], "grad_norm_max": []}
    for epoch in range(args.epochs):
        model.train()
        tot, en, pen, norms = [], [], [], []
        for _ in range(args.steps_per_epoch):
            perts = rng.choice(trainable, size=min(args.perts_per_step, len(trainable)), replace=False)
            loss, e, q = step_loss(model, perts, by_pert, ctrl_pool, args.cloud_size,
                                   args.penalty_weight, device, cloud_gen)
            opt.zero_grad()
            loss.backward()
            norms.append(float(torch.nn.utils.clip_grad_norm_(model.parameters(), args.grad_clip)))
            opt.step()
            tot.append(loss.item()); en.append(e); pen.append(q)
        history["loss"].append(float(np.mean(tot)))
        history["energy"].append(float(np.mean(en)))
        history["penalty"].append(float(np.mean(pen)))
        history["grad_norm_median"].append(float(np.median(norms)))
        history["grad_norm_max"].append(float(np.max(norms)))
        logger.info("epoch %d/%d  loss %.4f  energy %.4f  penalty %.3f  grad norm median %.3g",
                    epoch + 1, args.epochs, history["loss"][-1], history["energy"][-1],
                    history["penalty"][-1], history["grad_norm_median"][-1])

    model.eval()
    geo = geometry(model, trainable, ctrl_pool, dim, device)
    randomness = per_pert_randomness(model, trainable, pert_names, device)
    heldout = heldout_latent_energy(model, test_loader, jepa, source, mean, std, ctrl_pool, pert_names, device)
    loss = np.array(history["loss"])
    diverged = bool(len(loss) and np.max(loss) > 2.0 * loss[0])
    recipe = {"arm": args.arm, "split": args.split, "epochs": args.epochs,
              "steps_per_epoch": args.steps_per_epoch, "perts_per_step": args.perts_per_step,
              "cloud_size": args.cloud_size, "min_cells": args.min_cells, "lr": args.lr,
              "grad_clip": args.grad_clip, "penalty_weight": args.penalty_weight,
              "num_generators": args.num_generators, "cond_dim": args.cond_dim, "gene_dim": args.gene_dim,
              "compose": args.compose, "hidden": args.hidden, "rank": args.rank,
              "limit": args.limit, "seed": args.seed}

    out = exp.checkpoints / "transition.pt"
    torch.save({
        "model": model.state_dict(), "arm": args.arm, "recipe": recipe,
        "dim": dim, "n_perts": n_perts, "pert_gene": pert_gene,
        "mean": mean, "std": std, "ctrl_pool": ctrl_pool.cpu(),
        "latent_source": identity,     # the latent space; a decoder paired with this arm must share it
    }, out)
    exp.write_report("stage_b_transition", {
        "arm": args.arm, "recipe": recipe, "n_parameters": n_params, "latent_source": identity,
        **gates, "train_cells": len(Zn), "n_controls": int(is_control.sum()),
        "n_trainable_perts": len(trainable), "history": history, "final_loss": history["loss"][-1],
        "max_loss_over_first": float(np.max(loss) / loss[0]), "diverged": diverged,
        "geometry": geo, "learned_randomness": randomness,
        "heldout_latent_energy": heldout, "seconds": time.time() - t0,
    })
    logger.info("geometry: %s", ", ".join(f"{k} {v:.3f}" for k, v in geo.items()))
    logger.info("held-out latent energy distance: mean %.4f over %d perturbations",
                heldout["mean"], heldout["n_perts"])
    logger.info("saved %s -> %s (%.0f s)%s", args.arm, out, time.time() - t0,
                "  DIVERGED" if diverged else "")


if __name__ == "__main__":
    main()
