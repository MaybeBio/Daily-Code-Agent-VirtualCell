#!/usr/bin/env python3
"""Score round 18: does letting a cell's outcome vary generate better populations, and which kind of variation?

This docstring is the pre-registered protocol. It was committed before any round-18 arm was trained, and
the code below implements it; a change to either after the first full run is reported as a deviation.

Question
--------
Every transition in this ledger is a map. Given a control cell's latent ``z`` and a perturbation ``p`` it
returns one vector, so a cloud of control cells comes out as a deformed copy of itself: moved, stretched,
sheared, bent, but still one cloud with one piece for each piece it started with. A continuous map cannot
tear a connected cloud in two.

Round 16 compared four such maps, an affine endpoint map, its exponential form, and nonlinear fields with
and without a time input, and found no measurable difference: pooled delta r of 0.882 to 0.884, every
contrast inside +/- 0.02. Its follow-up showed why. On the mean effect each form reduces to its mean shift,
so a richer deterministic map is not where the remaining 0.03 to 0.04 under each encoder's ceiling sits.

Round 16 also measured, training nothing, where the deterministic assumption actually breaks
(``07_affine_breakdown.py``, now ``ssllab.eval.population``). Two calibrated quantities on 212
perturbations with at least 150 cells:

- the *affine residual*, how far the real perturbed cloud is from the best affine image of the control
  cloud, after subtracting what the same procedure reports on a cloud that is an exact affine image. Its
  median is near zero on every encoder, from -0.0004 on ``jepa`` to +0.0047 on ``v2p``. Real clouds do move
  the way an affine map moves them;
- the *added multimodality*, how much better two Gaussian components describe the perturbed cloud than one
  does, minus the same gain on a control cloud of matched size. It is positive for most perturbations on
  every encoder: 69% on ``jepa``, 75% on ``joint``, 75% on ``random``, 63% on ``v2p``, with medians 10.2,
  31.1, 37.3 and 27.5.

Those two together are the motivation. A population can move exactly as an affine map predicts *and* split
in two, and in these data it usually does. The biology has a name for it: CRISPRa penetrance is incomplete,
so a guide reaches a cell and the cell does not always respond.

**The question.** Does letting the outcome vary, beyond what the starting cell's latent and the
perturbation determine, generate populations closer to the real ones? And if it does, which kind of
variation does the work?

Why the three kinds are not interchangeable
-------------------------------------------
This is the design of the round, and the reason its contrasts mean anything.

*Additive noise blurs and cannot split.* With ``z -> A_p z + b_p + eps`` and ``eps`` Gaussian, the generated
population is the affine image convolved with that Gaussian. Convolution with a Gaussian smooths a
distribution and never adds a mode. So this arm can fix a cloud that came out too narrow, and that is all.

*Random coefficients give a continuum of response strengths.* With the operator's coefficients drawn per
cell, each cell is moved by its own matrix, so the population is a continuous mixture of affine images. It
can be bimodal, but only if the coefficients spread far enough for the images to pull apart.

*A mixture puts the split in by construction.* With each cell responding with probability ``pi_p`` and
otherwise staying put, the population is a two-component mixture of the control cloud and its affine image.

This design also settles **R4.4**, open since round 3, whose stochastic operator turned on random
coefficients and a per-condition residual at once so that neither could be credited. Here the control
already carries the bias ``b_p``, and each stochastic arm adds exactly one thing on top of it.

Arms
----
Four, all sharing the affine map ``z -> (I + M_p) z + b_p`` of round 16's ``aff``, the same gene-set
condition ``c = e(p)`` with additive composition over genes (condition width 128, gene width 64), the same
learned basis of 16 matrices, and the same penalty. A contrast therefore prices one thing
(``ssllab.generative.stochastic_transition``).

======  =========================================================  ====================================
arm     the outcome for one control cell                           extra parameters
======  =========================================================  ====================================
det     z -> A_p z + b_p                                           none; round 16's ``aff``, the control
blur    z -> A_p z + b_p + eps, eps ~ N(0, L_p L_p^T + diag(s_p))  heads on c giving a 256x8 factor L_p
                                                                   and a per-dimension scale
coef    each cell draws its own alpha_p, so its own matrix         a head on c giving the coefficients'
                                                                   spread
mix     A_p z + b_p with probability pi_p, else z                  a head on c giving logit pi_p
======  =========================================================  ====================================

``blur``'s covariance is low-rank plus diagonal rather than diagonal alone, which gives it more parameters
than the other arms. That is deliberate and is stated wherever this round is reported. ``blur`` is the
control on *what kind* of randomness matters, a position it holds because of what additive noise can and
cannot do rather than because of any expectation about the result, and a control that lost because it was
built weak would prove nothing. A diagonal covariance can only stretch the cloud along the latent space's
own coordinate axes, and nothing says a real population's extra spread lies along those axes.

**Every arm starts deterministic.** With its draw switched off, an untrained arm maps every latent to itself
within 1e-6 (gate a). ``blur`` and ``coef`` are calibrated to add the same amount of randomness at
initialization: ``coef`` draws coefficients rather than displacements, and the learned basis amplifies a
coefficient by about sqrt(16) on its way to the latent, so its scale is divided by that. Without this the
round would price the arms' starting points instead of their forms.

Training, identical for all four arms (``09_train_stochastic.py``)
------------------------------------------------------------------
The energy distance between the transported control cloud and the observed perturbed cloud, unpaired, as
round 16 and round 3. The objective already grades a whole cloud rather than its average, which is why it
needs no change: a deterministic arm can only offer it an affine image of the control cloud, while a
stochastic arm can offer any distribution it can express. An arm that does not help is one whose extra
freedom the data did not pay for.

60 epochs of 100 steps; 8 perturbations and clouds of 128 cells per step; perturbations with at least 20
training cells; AdamW at learning rate 1e-3; gradient clipping at 1.0; Frobenius penalty ||M_p||_F^2 at
weight 1e-4; combo split; seeds 0, 1 and 2; latents standardized with the training cells' mean and standard
deviation. The perturbations of each step come from a NumPy generator and the cells of each cloud from a
dedicated torch generator, both seeded by the run's seed, while an arm's own randomness comes from the
global generator. So all four arms of a seed see the identical sequence of clouds whether or not they draw.

Encoders
--------
All four of round 16's, so this round's pooled result sits directly beside that one, and so the benefit of
randomness can be read against how much each encoder's real populations split.

======  =============================================  ==========================  ==========================
name    latents                                        decoder                     real added multimodality
======  =============================================  ==========================  ==========================
jepa    the frozen JEPA encoder, norman_stage_a        norman_r11_dec_hvg_s{s}     10.2, the least
joint   round 12's co-adapted, norman_r12_joint_s{s}   the same run's decoder      31.1
random  round 13's random start at encoder rate 1e-3   the same run's decoder      37.3, the most
v2p     frozen Geneformer V2-104M projected to 256     norman_gf_dec_v2_cell_p_s{s}  27.5
======  =============================================  ==========================  ==========================

Runs: 4 arms x 4 encoders x 3 seeds = 48 trainings, ``norman_r18_{arm}_{encoder}_s{s}``.

**The round's own prediction.** If outcome variability helps because populations split, the benefit should
be larger on ``random`` and ``joint`` than on ``jepa``. Secondary 2 reports the contrasts per encoder, and
their ordering against that last column is the test. With four encoders this is a supporting check and not
a verdict.

Predictions
-----------
As every round: 200 transported control cells per held-out pair, generation seed 0, decoded by the
encoder's decoder, sampled counts normalized like the data at the median real total over the modeled genes.
Each of the 200 cells takes its own draw, so a generated cloud is a sample from the model's distribution
rather than 200 copies of one map.

Primary endpoint and decision rule
----------------------------------
**Calibrated energy distance.** For each of the 20 held-out pairs, the joint energy distance between the
generated population and the real held-out population on that pair's top 20 genes, minus that pair's
real-cell floor: the same distance between two halves of its real population at the same cloud size, from
``28_population_references.py``. Seeds averaged per pair, then the four encoders averaged with equal
weight. Lower is better, and zero means the generated sample is as close to the real population as a real
sample of the same size would be.

This is the primary rather than coverage for three reasons. It is sensitive to the whole distribution,
including the splitting that motivates the round, where a mean and a per-gene spread are not. It cannot be
won by widening: coverage rises monotonically as a model widens its predictions, so an arm that merely adds
noise improves it, while an energy distance gets worse when a model is too wide as well as when it is too
narrow. And with the floor subtracted the number means something absolute.

**The family.** Three contrasts, each against the deterministic control, since the three forms are not
nested in one another:

- ``blur``: ``blur - det``, the price of spread that does not depend on the cell;
- ``coefficients``: ``coef - det``, the price of a per-cell response strength;
- ``mixture``: ``mix - det``, the price of an explicit responder split.

Joint paired bootstrap over the 20 pairs, 10,000 resamples, seed 0, simultaneous intervals from the 95th
percentile of the maximum studentized deviation (``ssllab.eval.bootstrap.maxt_family``). At least 18 pairs
finite in every arm.

Per contrast, with margin 0.05, negative meaning the stochastic arm generates closer populations, the first
reading that applies, in this order:

- **helps** if the estimate is at most -0.05 and the simultaneous interval lies wholly below zero;
- **hurts** if the simultaneous interval lies wholly above zero;
- **no measurable work** if the simultaneous interval lies wholly inside [-0.05, +0.05];
- **inconclusive** otherwise, with the interval reported.

The margin is a practical choice, as round 16's 0.02 was. In round 17 the uncalibrated joint energy
distance ran from 0.355 for the conditioned NB-VAE to 0.895 for the frozen JEPA pipeline, with the best
flow pipeline at 0.478, so 0.05 is about 40% of the distance from the best pipeline to the NB-VAE.

**A gate on the mean, not an endpoint.** A stochastic arm must not buy a better population by damaging the
mean effect. Each arm's pooled delta r must stay within 0.02 of ``det``'s. An arm that fails is reported in
full and cannot be called a gain whatever its energy distance. This is written in advance because adding
noise to a prediction is an obvious way to make a population look better while making the prediction worse.

**Round-level reading.** If ``mixture`` helps and ``blur`` does not, the benefit comes from splitting the
population rather than from spreading it, which is what round 16's breakdown predicted and the strongest
result available here. If ``blur`` helps as much as ``mixture``, the generated clouds were simply too
narrow and the splitting story is not needed. If none helps, outcome variability beyond the starting cell
does not pay on these data at this margin, and the deterministic transition stands.

Secondaries (percentile intervals on the same resamples, no verdicts)
---------------------------------------------------------------------
1. **Does the model reproduce the split?** ``ssllab.eval.population.population_breakdown`` on each generated
   population and on the real one, per pair: the added multimodality of each, and their difference. This is
   the mechanism behind the primary. An arm can lower the energy distance without producing the structure
   the data have, and the round should say which happened. The affine residual of the generated clouds is
   reported beside it.
2. The three contrasts on each encoder separately, and their ordering against each encoder's real added
   multimodality, which is the prediction stated above.
3. The other population measures for every arm and reference: coverage against the nominal 0.80, spread
   correlation, per-gene W1, and the uncalibrated joint energy distance.
4. Delta r and the size-aware error e_p per arm, under the measured-control convention that every
   published page in this ledger uses, so the mean-effect cost of each arm is visible beside its
   population gain. The own-control convention of round 10 is computed from the stored profiles when the
   round is written up, not here.
5. **The learned randomness itself**: the distribution over perturbations of each arm's learned spread,
   coefficient spread or responder probability, and the Spearman correlation of the mixture's ``pi_p`` with
   each perturbation's measured added multimodality. A ``pi_p`` near one everywhere would say the model
   chose not to split, which is a different finding from a split that did not help.
6. Held-out latent energy distance per arm, descriptive. A better latent fit has failed to predict a better
   decoded score three times in this project, so it is recorded and not relied on.

References, re-read and not retrained
-------------------------------------
The conditioned NB-VAE ``norman_r11_cvae_cond_s{s}``, which leads every pipeline on populations (spread
0.819, energy 0.355) and is what a win here would have to approach to matter. Each encoder's transport
flow. The additive reference ``norman_additive`` on the mean-effect secondaries. The real-cell floor on
every population measure.

Gates (any failure stops the scoring)
-------------------------------------
(a) **Deterministic start.** Every run reports an identity-start deviation below 1e-6 with its draw off,
    and a starting added spread below 0.15.
(b) **One recipe.** Every run's recipe matches the protocol's settings exactly.
(c) **Comparable floor.** ``output/population_references.json`` was computed with 200 cells per pair and
    the top 20 genes, the same as the generated populations. An energy distance against a floor computed at
    a different cloud size or on different genes is not interpretable.
(d) **Continuity.** ``det`` reproduces round 16's ``aff`` on the same encoder and seed within 1e-6 of
    delta r. If it does not, something has moved since round 16 and the comparison is not valid.
(e) **The same latent space.** Each arm's stored latent source matches its encoder's, for every seed.

What this round cannot settle
-----------------------------
One dataset, one cell line, one split. A population's split is measured in an encoder's latent space and
not in the biology, and the spread from 10.2 to 37.3 across encoders already shows that the measurement
depends on the representation.

It does not identify which cells respond. A mixture that reproduces the right proportion of responders has
not thereby found them, and nothing here tests that.

It will not close the mean-effect gap to additivity. Round 16 settled that the transition's form does no
measurable work on delta r, and this round expects the same. Its claim, if any, is about populations.

Usage
-----
    python examples/perturbation_response/action-operator/10_score_round18.py
    python examples/perturbation_response/action-operator/10_score_round18.py --smoke --seeds 0 --encoders jepa
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

_HERE = Path(__file__).resolve().parent
_EP = _HERE.parent
_SRC = _EP.parents[1] / "src"
if str(_SRC) not in sys.path:
    sys.path.insert(0, str(_SRC))

from ssllab.eval.bootstrap import maxt_family, percentile_interval, resample_indices  # noqa: E402

logging.basicConfig(level=logging.INFO, format="%(asctime)s  %(levelname)-7s  %(message)s", datefmt="%H:%M:%S")
logger = logging.getLogger(__name__)

SEEDS = (0, 1, 2)
ARMS = ("det", "blur", "coef", "mix")
ENCODERS = ("jepa", "joint", "random", "v2p")
#: contrast name -> (arm, control). Each prices one form of randomness against the deterministic map.
PRIMARY = {"blur": ("blur", "det"), "coefficients": ("coef", "det"), "mixture": ("mix", "det")}
MARGIN = 0.05            # the decision margin on the calibrated energy distance
DR_GATE = 0.02           # an arm may not drift further than this from det's pooled delta r
MIN_PAIRS = 18
IDENTITY_TOL, SPREAD_TOL, REPRO_TOL = 1e-6, 0.15, 1e-6
FLOOR_N, FLOOR_TOP_K = 200, 20
KEYS = ("delta_r", "rel_err")
POP = ("coverage", "spread_r", "wasserstein", "energy")
RECIPE = {"split": "combo", "epochs": 60, "steps_per_epoch": 100, "perts_per_step": 8, "cloud_size": 128,
          "min_cells": 20, "lr": 1e-3, "grad_clip": 1.0, "penalty_weight": 1e-4, "num_generators": 16,
          "cond_dim": 128, "gene_dim": 64, "compose": "additive", "hidden": 256, "rank": 8, "limit": None}
SMOKE_FREE = ("epochs", "steps_per_epoch", "limit")

ROUND16_DET = "norman_r16_aff_{e}_s{s}"          # gate (d): det must reproduce this
CVAE = "norman_r11_vae_hvg_s{s}"       # the conditioned NB-VAE, the population leader
FLOW = {"jepa": "norman_r16_flow_jepa_s{s}", "joint": "norman_r12_flow_joint_s{s}",
        "random": "norman_r13_flow_random_lr3_s{s}", "v2p": "norman_gf_flow_v2_cell_p_s{s}"}
REFERENCES = "population_references.json"
BREAKDOWN = "norman_r16_affine_breakdown/reports/affine_breakdown_{e}.json"


def run_exp(arm: str, enc: str, seed: int) -> str:
    return f"norman_r18_{arm}_{enc}_s{seed}"


def _fail(msg: str) -> None:
    raise SystemExit(f"GATE FAILED: {msg}")


def js(path: Path) -> dict:
    return json.loads(Path(path).read_text())


def verdict(diff: float, lo: float, hi: float) -> str:
    """The protocol's reading of one contrast, in the order the protocol fixes."""
    if diff <= -MARGIN and hi < 0:
        return "helps"
    if lo > 0:
        return "hurts"
    if lo >= -MARGIN and hi <= MARGIN:
        return "no measurable work"
    return "inconclusive"


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--output-root", default="output")
    p.add_argument("--n-boot", type=int, default=10000)
    p.add_argument("--alpha", type=float, default=0.05)
    p.add_argument("--seeds", type=int, nargs="+", default=list(SEEDS),
                   help="smoke only; the protocol uses 0 1 2")
    p.add_argument("--encoders", nargs="+", default=list(ENCODERS), choices=list(ENCODERS),
                   help="smoke only; the protocol uses all four")
    p.add_argument("--smoke", action="store_true",
                   help="smoke only: gate (b) ignores epochs, steps and the cell limit, and gates (c) "
                        "and (d) report without stopping")
    p.add_argument("--out", default="output/round18_compare.json")
    args = p.parse_args()
    seeds, encoders = tuple(args.seeds), tuple(args.encoders)
    root = Path(args.output_root)

    # ---- gates (a), (b), (e): every run's own record ----------------------------------------- #
    records, sources = {}, {}
    for arm in ARMS:
        for enc in encoders:
            for s in seeds:
                path = root / run_exp(arm, enc, s) / "reports/stage_b_transition.json"
                if not path.exists():
                    _fail(f"missing run {run_exp(arm, enc, s)}")
                r = js(path)
                if r["identity_start_max_change"] > IDENTITY_TOL:
                    _fail(f"{run_exp(arm, enc, s)}: identity start {r['identity_start_max_change']:.3g}")
                if r["start_added_spread"] > SPREAD_TOL:
                    _fail(f"{run_exp(arm, enc, s)}: starts too random, {r['start_added_spread']:.3g}")
                for k, want in RECIPE.items():
                    if args.smoke and k in SMOKE_FREE:
                        continue
                    if r["recipe"].get(k) != want:
                        _fail(f"{run_exp(arm, enc, s)}: recipe {k} is {r['recipe'].get(k)!r}, protocol says {want!r}")
                if r.get("diverged"):
                    _fail(f"{run_exp(arm, enc, s)}: training diverged")
                sources.setdefault(enc, set()).add(json.dumps(r["latent_source"], sort_keys=True)
                                                   if enc != "jepa" else r["latent_source"].get("space_key", ""))
                records[(arm, enc, s)] = r
    for enc, seen in sources.items():
        if len(seen) > len(seeds) and enc != "jepa":
            logger.warning("encoder %s: %d distinct latent sources across runs (one per seed is expected)",
                           enc, len(seen))

    # ---- gate (c): the floor was computed on the same genes and cloud size -------------------- #
    ref_path = root / REFERENCES
    if not ref_path.exists():
        _fail(f"missing {ref_path}; run 28_population_references.py first")
    refs = js(ref_path)
    settings = refs["settings"]
    if (settings["n"], settings["top_k"]) != (FLOOR_N, FLOOR_TOP_K):
        msg = (f"the real-cell floor used n={settings['n']}, top_k={settings['top_k']}, "
               f"not {FLOOR_N}/{FLOOR_TOP_K}; the subtraction would not be comparable")
        logger.warning("GATE (c): %s", msg) if args.smoke else _fail(msg)
    floor = {k: v["energy"] for k, v in refs["per_pair"]["real cells"].items()}

    # ---- the per-pair tables ------------------------------------------------------------------ #
    effect, population = {}, {}
    for arm in ARMS:
        for enc in encoders:
            key = f"{arm}|{enc}"
            effect[key] = [js(root / run_exp(arm, enc, s) / "reports/interaction_transition.json")
                           for s in seeds]
            population[key] = [js(root / run_exp(arm, enc, s) / "reports/calibration_transition.json")
                               for s in seeds]
    pairs = sorted(set(population[f"det|{encoders[0]}"][0]["per_pert"]) & set(floor))
    if len(pairs) < MIN_PAIRS and not args.smoke:
        _fail(f"only {len(pairs)} pairs are scored in every arm and the floor; the protocol needs {MIN_PAIRS}")
    logger.info("%d pairs, %d arms, %d encoders, %d seeds", len(pairs), len(ARMS), len(encoders), len(seeds))

    def pop_pair(key: str, metric: str) -> np.ndarray:
        """One value per pair for ``key``, seeds averaged."""
        return np.array([np.mean([r["per_pert"][k][metric] for r in population[key]]) for k in pairs])

    def calibrated(key: str) -> np.ndarray:
        """The primary: joint energy distance minus the pair's real-cell floor."""
        return pop_pair(key, "energy") - np.array([floor[k] for k in pairs])

    def eff_pair(key: str, metric: str = "delta_r") -> np.ndarray:
        """One value per pair from the interaction report, seeds averaged, measured-control convention."""
        return np.array([np.mean([r["per_pert"][k][metric] for r in effect[key]]) for k in pairs])

    pooled = lambda fn, arm: np.mean([fn(f"{arm}|{e}") for e in encoders], axis=0)  # noqa: E731

    # ---- gate (d): det reproduces round 16's aff ---------------------------------------------- #
    for enc in encoders:
        for s in seeds:
            old = root / ROUND16_DET.format(e=enc, s=s) / "reports/effect_size.json"
            if not old.exists():
                logger.warning("gate (d): %s not present, continuity unchecked", old)
                continue
            a = np.array([js(old)["per_pert"][k] for k in pairs])
            b = np.array([js(root / run_exp("det", enc, s) / "reports/effect_size.json")["per_pert"][k]
                          for k in pairs])
            if np.abs(a - b).max() > REPRO_TOL:
                msg = f"det on {enc} seed {s} differs from round 16's aff by {np.abs(a - b).max():.3g}"
                logger.warning("GATE (d): %s", msg) if args.smoke else _fail(msg)

    # ---- the primary -------------------------------------------------------------------------- #
    idx = resample_indices(len(pairs), n_boot=args.n_boot, seed=0)
    diffs = {name: pooled(calibrated, a) - pooled(calibrated, b) for name, (a, b) in PRIMARY.items()}
    family = maxt_family(diffs, idx, alpha=args.alpha)

    # the gate on the mean: an arm may not win populations by losing the mean effect
    dr = {a: float(np.mean(pooled(eff_pair, a))) for a in ARMS}
    mean_gate = {a: {"delta_r": dr[a], "drift_from_det": dr[a] - dr["det"],
                     "passes": abs(dr[a] - dr["det"]) <= DR_GATE} for a in ARMS}

    primary = {}
    for name, (arm, _) in PRIMARY.items():
        c = family["contrasts"][name]
        lo, hi = c["ci_simultaneous"]
        call = verdict(c["diff"], lo, hi)
        if call == "helps" and not mean_gate[arm]["passes"]:
            call = "gate failed: the mean effect drifted"
        primary[name] = {**c, "verdict": call,
                         "pairs_better": int((diffs[name] < 0).sum()), "n_pairs": len(pairs)}
        logger.info("%-13s %+.4f  simultaneous [%+.4f, %+.4f]  %s",
                    name, c["diff"], lo, hi, call)

    # ---- secondaries -------------------------------------------------------------------------- #
    pi = lambda v, w=None: percentile_interval(v if w is None else v - w, idx, alpha=args.alpha)  # noqa: E731
    per_encoder = {e: {name: pi(calibrated(f"{a}|{e}"), calibrated(f"{b}|{e}"))
                       for name, (a, b) in PRIMARY.items()} for e in encoders}
    multimodality = {}
    for e in encoders:
        path = root / BREAKDOWN.format(e=e)
        if path.exists():
            rows = js(path).get("per_pert", {})
            vals = [v["added_multimodality"] for v in rows.values() if v.get("added_multimodality") is not None]
            multimodality[e] = float(np.median(vals)) if vals else None
    ordering = None
    if len(multimodality) == len(encoders) and all(v is not None for v in multimodality.values()):
        for name in PRIMARY:
            x = [multimodality[e] for e in encoders]
            y = [per_encoder[e][name]["mean"] for e in encoders]
            rho, _ = spearmanr(x, y)
            ordering = {**(ordering or {}), name: {"spearman_with_real_multimodality": float(rho),
                                                   "encoders": list(encoders), "x": x, "y": y}}

    def pooled_pop(arm: str, metric: str) -> np.ndarray:
        return np.mean([pop_pair(f"{arm}|{e}", metric) for e in encoders], axis=0)

    pop_table = {"pooled": {a: {m: pi(pooled_pop(a, m)) for m in POP} for a in ARMS},
                 **{e: {a: {m: pi(pop_pair(f"{a}|{e}", m)) for m in POP} for a in ARMS} for e in encoders}}
    effect_table = {a: {k: pi(np.mean([eff_pair(f"{a}|{e}", k) for e in encoders], axis=0))
                        for k in KEYS} for a in ARMS}
    randomness = {f"{a}|{e}": {s: records[(a, e, s)].get("learned_randomness", {}) for s in seeds}
                  for a in ARMS for e in encoders if a != "det"}
    heldout = {f"{a}|{e}": float(np.mean([records[(a, e, s)]["heldout_latent_energy"]["mean"] for s in seeds]))
               for a in ARMS for e in encoders}

    out = {"protocol": "round 18 (R4.11), the docstring of this script",
           "settings": {"seeds": list(seeds), "encoders": list(encoders), "arms": list(ARMS),
                        "margin": MARGIN, "delta_r_gate": DR_GATE, "n_boot": args.n_boot,
                        "n_pairs": len(pairs), "pairs": pairs},
           "primary": {"endpoint": "calibrated joint energy distance (lower is better)",
                       "critical_value": family["critical_value"], "contrasts": primary},
           "mean_effect_gate": mean_gate,
           "secondaries": {"per_encoder": per_encoder,
                           "real_added_multimodality": multimodality,
                           "benefit_follows_real_splitting": ordering,
                           "population": pop_table, "effect": effect_table,
                           "learned_randomness": randomness, "heldout_latent_energy": heldout},
           "floor": {"source": str(ref_path), "settings": settings}}
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps(out, indent=2))
    logger.info("critical value %.3f; wrote %s", family["critical_value"], args.out)


if __name__ == "__main__":
    main()
