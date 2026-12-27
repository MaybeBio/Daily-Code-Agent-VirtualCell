"""Evaluation: how to find out whether a model is any good, and avoid fooling yourself.

This package is the measurement half of the lab. It was built round by round while testing generative
models of single-cell perturbation response, and most of it kept working unchanged when the same questions
came up for heart recordings and for a world model of a person's day, because the questions are not really
about cells. They are about predictions, changes, populations and verdicts.

Five questions, and a module for each.

**Did the model get the change right?** :mod:`ssllab.eval.effect_size` scores the *change* an intervention
causes rather than the state it leaves behind. For a perturbation that change is
``Delta = mean(treated) - mean(control)``, and the model is graded on how well its predicted change
correlates with the measured one on the features the intervention actually moved. Scoring the state instead
of the change is the most common way to report a good number for a model that has learned nothing: most of
any cell's expression is the same whatever you do to it.

**Did it get the size right, or only the shape?** :mod:`ssllab.eval.interaction` exists because a
correlation is blind to scale. A prediction that points in exactly the right direction and is half as long
scores perfectly on correlation. For combinations of interventions this hides the very thing a model of
interactions should get right, so these metrics score the size of the predicted change against the measured
one.

**Did it get the population right, not just the average?** :mod:`ssllab.eval.calibration` asks whether the
spread of the generated population matches the real one, and whether the stated intervals contain the right
share of real points. Two models with the same mean can disagree completely about how much the population
varies and which features vary. :mod:`ssllab.eval.population` goes further and describes the shape of a
cloud: how far two populations are apart, how close any model could possibly get given finite samples,
whether the change between them is affine, and whether the population split into groups.
:mod:`ssllab.eval.generative` holds the sample-quality metrics that came from image work, such as FID, KID,
precision and recall, which apply to any feature vectors.

**Is it better than doing nothing?** :mod:`ssllab.eval.baselines` holds training-free reference predictors.
This package treats them as first-class, because the hardest lesson of the perturbation rounds was that a
learned model's score means little until it is set beside the obvious answer somebody would write down
without any model at all. On two-gene combinations that answer, the sum of the two single effects, beat
every learned model tested. :mod:`ssllab.eval.probe` and :mod:`ssllab.eval.collapse` supply the matching
floors for representations: what a linear readout can get from an encoder, and whether the encoder's
vectors have collapsed into a few directions.

**Is the difference real?** :mod:`ssllab.eval.bootstrap` turns a set of differences into a verdict. The
unit of analysis is the thing being generalized over, usually a held-out perturbation or a held-out person;
each arm gives one number per unit, and each contrast is a paired difference over the same units. When
several contrasts are judged together, ``maxt_family`` gives intervals that hold for all of them at once,
so that testing eighteen things does not quietly turn into eighteen chances to find one.

A note on one name. :func:`ssllab.eval.calibration.energy_distance` is the V-statistic form, which is a
good training loss. :func:`ssllab.eval.population.energy_u` is the unbiased U-statistic form, which is what
to score with, because only it is comparable across clouds of different sizes.
"""

from ssllab.eval.baselines import additive_predictor
from ssllab.eval.bootstrap import (
    contrast_stats,
    maxt_family,
    percentile_interval,
    resample_indices,
)
from ssllab.eval.calibration import (
    energy_distance,
    interval_coverage,
    mean_wasserstein,
    run_calibration_eval,
    spread_correlation,
)
from ssllab.eval.collapse import collapse_report, effective_rank, feature_std
from ssllab.eval.effect_size import (
    delta_correlation,
    pearson,
    run_effect_size_eval,
    summarize,
)
from ssllab.eval.generative import (
    classifier_metrics,
    density_coverage,
    fid,
    kid,
    nn_distance_stats,
    precision_recall,
)
from ssllab.eval.interaction import measured_single_deltas, pair_metrics, split_half_floor
from ssllab.eval.population import (
    affine_energy,
    affine_null,
    bic_gain,
    bures_affine,
    energy_floor,
    energy_u,
    population_breakdown,
)
from ssllab.eval.probe import linear_probe
from ssllab.eval.viz import save_image_grid

__all__ = [
    # the change an intervention causes
    "delta_correlation",
    "pearson",
    "run_effect_size_eval",
    "summarize",
    # the size of that change, and interactions between interventions
    "measured_single_deltas",
    "pair_metrics",
    "split_half_floor",
    # the generated population: spread, intervals, distance
    "spread_correlation",
    "interval_coverage",
    "mean_wasserstein",
    "energy_distance",
    "run_calibration_eval",
    # the shape of a population, and whether it split
    "energy_u",
    "energy_floor",
    "bures_affine",
    "affine_null",
    "affine_energy",
    "bic_gain",
    "population_breakdown",
    # sample quality, from feature vectors
    "fid",
    "kid",
    "precision_recall",
    "density_coverage",
    "nn_distance_stats",
    "classifier_metrics",
    # training-free references and representation floors
    "additive_predictor",
    "linear_probe",
    "feature_std",
    "effective_rank",
    "collapse_report",
    # from a difference to a verdict
    "resample_indices",
    "contrast_stats",
    "maxt_family",
    "percentile_interval",
    # plotting
    "save_image_grid",
]
