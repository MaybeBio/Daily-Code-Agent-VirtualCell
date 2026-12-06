"""The simulator against counts of the original research code, and its determinism (reduced to 512 genes)."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

from pyscprior import load_prior
from pyscprior.bank import coordinate, simulator_config
from pyscprior.simulator.schema8 import Schema8Task

ROOT = Path(__file__).resolve().parents[2]
CASES = json.loads((Path(__file__).parent / "fixtures" / "tiny_banks.json").read_text())


def sha(array):
    a = np.ascontiguousarray(array)
    h = hashlib.sha256(str((a.shape, a.dtype.str)).encode())
    h.update(memoryview(a).cast("B"))
    return h.hexdigest()


def tiny_task(case):
    prior = load_prior(ROOT / "configs" / "prior" / f"{case['prior']}.yaml")
    return Schema8Task(simulator_config(prior, root=case["root"],
                                        dominant_metadata_index=case["dominant_metadata_index"],
                                        metadata_effect_energy=case["metadata_effect_energy"],
                                        early_prior=case["early_prior"], genes=case["genes"]))


def cells():
    return tuple(coordinate(d, c, row) for d in range(8) for c in range(8) for row in (0, 37))


@pytest.mark.parametrize("case", CASES, ids=[c["prior"] for c in CASES])
def test_counts_equal_original_code(case):
    task = tiny_task(case)
    assert task.lane == case["lane"]
    counts = task.observe(cells())
    assert sha(counts) == case["counts_sha256"]
    assert sha(task.observe(cells()[:4], redraw=3)) == case["redraw3_first4_sha256"]


def test_counts_do_not_depend_on_the_call():
    case = CASES[1]
    coordinates = cells()
    first = tiny_task(case).observe(coordinates)
    task = tiny_task(case)
    chunked = np.concatenate([task.observe(coordinates[i:i + 7]) for i in range(0, len(coordinates), 7)])
    reversed_order = task.observe(coordinates[::-1])[::-1]
    assert np.array_equal(first, chunked) and np.array_equal(first, reversed_order)
    assert first.dtype == np.int32 and first.shape == (128, case["genes"])


@pytest.mark.parametrize("path", sorted((ROOT / "configs" / "prior").glob("*.yaml")), ids=lambda p: p.stem)
def test_every_prior_simulates(path):
    """Every shipped prior builds a task on each lane and gives non-negative counts (512 genes, a few cells)."""
    prior = load_prior(path)
    for root in (31022000, 31022002, 31022003):
        task = Schema8Task(simulator_config(prior, root=root, dominant_metadata_index=3, metadata_effect_energy=0.08,
                                            early_prior=False, genes=512))
        counts = task.observe([coordinate(d, c, 5) for d in (0, 5) for c in (1, 6)])
        assert counts.shape == (4, 512) and counts.min() >= 0 and counts.sum() > 0
