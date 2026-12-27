"""Tests for ssllab.eval.population.

Two kinds. The property tests check that each measure says what its docstring claims on data built to have
or lack the thing being measured. The equality test pins this module's output to the script implementations
it was extracted from, so that round 16's published affine-residual and added-multimodality numbers cannot
move without a test failing.
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pytest
import torch

from ssllab.eval.population import (
    affine_energy,
    affine_null,
    bic_gain,
    bures_affine,
    energy_floor,
    energy_u,
    population_breakdown,
)

ROOT = Path(__file__).resolve().parents[1]


def _two_clouds(n=400, d=6, shift=0.0, seed=0):
    g = torch.Generator().manual_seed(seed)
    ctrl = torch.randn(n, d, generator=g)
    pert = torch.randn(n, d, generator=g) + shift
    return ctrl, pert


# --------------------------------------------------------------------------- #
# energy_u: unbiased, so ~0 for two samples of one distribution
# --------------------------------------------------------------------------- #
def test_energy_u_is_near_zero_for_one_distribution():
    """Two samples of the same distribution should score about zero, which is what 'unbiased' buys."""
    vals = [float(energy_u(*_two_clouds(n=300, seed=s))) for s in range(8)]
    assert abs(np.mean(vals)) < 0.02, vals


def test_energy_u_grows_with_separation():
    """A real difference between the clouds has to show up as a larger distance."""
    near = float(energy_u(*_two_clouds(shift=0.3)))
    far = float(energy_u(*_two_clouds(shift=1.5)))
    assert 0 < near < far


def test_energy_u_is_comparable_across_cloud_sizes():
    """The point of the U-statistic: halving the sample must not change the expected score."""
    big = np.mean([float(energy_u(*_two_clouds(n=600, shift=0.5, seed=s))) for s in range(6)])
    small = np.mean([float(energy_u(*_two_clouds(n=150, shift=0.5, seed=s))) for s in range(6)])
    assert abs(big - small) < 0.15 * big


def test_energy_floor_is_small_and_positive_ish():
    """Two halves of one cloud differ only by the luck of the draw, so the floor sits near zero."""
    g = torch.Generator().manual_seed(1)
    cloud = torch.randn(400, 6, generator=g)
    assert abs(energy_floor(cloud, g)) < 0.05


# --------------------------------------------------------------------------- #
# bures_affine: recovers a known affine map
# --------------------------------------------------------------------------- #
def test_bures_affine_recovers_a_known_map():
    """Build a cloud by a known affine map, then check the fit lands the source on the target."""
    g = torch.Generator().manual_seed(2)
    ctrl = torch.randn(2000, 4, generator=g)
    A_true = torch.tensor([[1.5, 0.2, 0.0, 0.0], [0.0, 0.8, 0.0, 0.0],
                           [0.0, 0.0, 1.0, 0.3], [0.0, 0.0, 0.0, 1.2]])
    b_true = torch.tensor([1.0, -0.5, 0.0, 2.0])
    pert = ctrl @ A_true.T + b_true
    A, b = bures_affine(ctrl, pert)
    moved = ctrl @ A.T + b
    assert torch.allclose(moved.mean(0), pert.mean(0), atol=0.05)
    assert float(energy_u(moved, pert)) < 0.05


def test_affine_null_is_an_affine_image_of_the_source():
    """The calibration cloud must really be affine, or it cannot calibrate anything."""
    g = torch.Generator().manual_seed(3)
    ctrl, pert = _two_clouds(n=600, shift=1.0, seed=3)
    synthetic = affine_null(ctrl, pert, g)
    assert synthetic.shape == pert.shape
    out = affine_energy(ctrl, synthetic, gen=torch.Generator().manual_seed(4))
    assert out["E_affine"] < 0.3 * out["E_id"]


# --------------------------------------------------------------------------- #
# bic_gain: finds two groups when there are two
# --------------------------------------------------------------------------- #
def test_bic_gain_is_positive_for_two_groups_and_not_for_one():
    """A genuine split should pay for its second component; a single blob should not."""
    rng = np.random.default_rng(0)
    one = rng.normal(size=(600, 3))
    two = np.vstack([rng.normal(size=(300, 3)), rng.normal(size=(300, 3)) + 6.0])
    assert bic_gain(two) > 100
    assert bic_gain(one) < bic_gain(two)


# --------------------------------------------------------------------------- #
# population_breakdown: the two measures separate affine change from splitting
# --------------------------------------------------------------------------- #
def test_breakdown_reports_no_residual_for_an_affine_change():
    """A cloud that is an affine image of its source has nothing non-affine for the residual to find."""
    g = torch.Generator().manual_seed(5)
    ctrl = torch.randn(800, 6, generator=g)
    pert = ctrl[torch.randperm(800, generator=g)] * 1.4 + 2.0
    out = population_breakdown(ctrl, pert, torch.Generator().manual_seed(6))
    assert abs(out["affine_residual"]) < 0.1 * out["E_id"]


def test_breakdown_finds_a_split_that_the_residual_misses():
    """The case the stochastic transition is for: the cloud moved affinely on average and split in two."""
    g = torch.Generator().manual_seed(7)
    ctrl = torch.randn(800, 6, generator=g)
    responders = ctrl[:400] + 4.0                       # half the cells respond
    non_responders = ctrl[400:]                         # half do not
    pert = torch.cat([responders, non_responders])
    out = population_breakdown(ctrl, pert, torch.Generator().manual_seed(8))
    assert out["added_multimodality"] > 50, out["added_multimodality"]


def test_breakdown_returns_every_documented_key():
    ctrl, pert = _two_clouds(n=300, shift=1.0, seed=9)
    out = population_breakdown(ctrl, pert, torch.Generator().manual_seed(10))
    for key in ("affine_residual", "effect_size", "affine_residual_frac", "added_multimodality",
                "added_multimodality_per_cell", "E_affine_real", "E_affine_null", "E_id", "E_floor",
                "bic_gain_pert", "bic_gain_ctrl"):
        assert key in out


# --------------------------------------------------------------------------- #
# The published numbers must not move
# --------------------------------------------------------------------------- #
# Captured from the scripts as they stood at commit 6610bab, before the maths moved into the library, on
# the fixed clouds built below. Round 16's published affine-residual and added-multimodality figures came
# from that code, so any change to these values is a change to a published result.
GOLDEN = {
    "E_affine_null": 0.0191957950592041,
    "E_affine_real": 0.0315852165222168,
    "E_floor": -0.006678581237792969,
    "E_id": 1.832298755645752,
    "added_multimodality": -74.14707718418504,
    "added_multimodality_per_cell": -0.1853676929604626,
    "affine_residual": 0.012389421463012695,
    "affine_residual_frac": 0.00673712569183079,
    "bic_gain_ctrl": -29.797838898347436,
    "bic_gain_pert": -103.94491608253247,
    "effect_size": 1.838977336883545,
}


def test_breakdown_reproduces_the_published_implementation():
    """A regression guard on the numbers themselves, so it survives either script being rewritten."""
    g = torch.Generator().manual_seed(14)
    ctrl, pert = torch.randn(400, 8, generator=g), torch.randn(400, 8, generator=g) + 1.0
    out = population_breakdown(ctrl, pert, torch.Generator().manual_seed(15), seed=3)
    assert out.keys() == GOLDEN.keys()
    for key, want in GOLDEN.items():
        assert out[key] == pytest.approx(want, rel=1e-9, abs=1e-12), key


def _load_script(relative: str, name: str):
    path = ROOT / relative
    if not path.exists():                                        # pragma: no cover
        pytest.skip(f"{relative} not present")
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_the_breakdown_script_still_calls_the_library():
    """The script is a thin wrapper now; if it grows its own copy of the maths again, this fails."""
    script = _load_script("examples/perturbation_response/action-operator/07_affine_breakdown.py",
                          "affine_breakdown_under_test")
    assert not hasattr(script, "affine_energy"), "the script has its own affine_energy again"
    assert not hasattr(script, "bic_gain"), "the script has its own bic_gain again"

    class _Args:
        fit_frac, n_eval, gmm_dims, gmm_n_init = 0.4, 512, 5, 3

    g = torch.Generator().manual_seed(14)
    ctrl, pert = torch.randn(400, 8, generator=g), torch.randn(400, 8, generator=g) + 1.0
    out = script.breakdown(ctrl, pert, _Args(), torch.Generator().manual_seed(15), seed=3)
    assert out["affine_residual"] == pytest.approx(GOLDEN["affine_residual"], rel=1e-9, abs=1e-12)


def test_the_probe_script_still_calls_the_library():
    """Round 5's probe shares this maths now; if it grows its own copy again, the two can drift apart."""
    probe = _load_script("examples/perturbation_response/co-adaptation/01_koopman_linearity_probe.py",
                         "koopman_probe_under_test")
    assert probe.bures_affine is bures_affine
    assert probe.energy_u is energy_u
    assert probe._floor is energy_floor
    assert probe.make_affine_null is affine_null
