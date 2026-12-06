"""The task schedule against tasks logged by the training runs, the observation-mode quota and task sampling."""
import json
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from pyscprior import delivered_width, load_run
from pyscprior.bank import Bank
from pyscprior.tasks import BLOCK, TaskSchedule, natural_query_counts, sample_task

ROOT = Path(__file__).resolve().parents[2]
ROWS = json.loads((Path(__file__).parent / "fixtures" / "logged_tasks.json").read_text())["rows"]
SPEC_FIELDS = ("dataset_index", "episode_index", "root", "lane", "early_prior", "dominant_metadata_index",
               "metadata_effect_energy", "target_family", "target_num_classes", "support_budget", "target_num_genes",
               "requested_panel_genes", "support_seed", "query_seed", "class_selection_seed", "cell_type_index")


STREAM_ROWS = json.loads((Path(__file__).parent / "fixtures" / "stream_specs.json").read_text())["rows"]


@pytest.mark.parametrize("row", STREAM_ROWS, ids=[f"{r['stream']}:{r['index']}" for r in STREAM_ROWS])
def test_continued_training_stream_equals_original(row):
    """Curriculum offset, fixed family law and allowed lanes (TabICLv2 C2b, Kumo-S S43 / S44 / L / D streams)."""
    spec = TaskSchedule.from_config(row["tasks"]).spec(row["index"])
    for field, value in row.items():
        if field not in ("stream", "tasks"):
            assert getattr(spec, field) == value, field


def test_allowed_lanes_skip_roots_and_widths_take_the_query():
    schedule = TaskSchedule(root_start=62400000, allowed_lanes=("mean_program", "rare_marker_multimodal"))
    assert [schedule.dataset_root(d) for d in range(5)] == [62400000, 62400001, 62400002, 62400004, 62400005]
    assert delivered_width(8, 100, 100, 8192) == 4096 and delivered_width(8, 100, 32, 8192) == 8192
    with pytest.raises(ValueError):
        TaskSchedule(family_probabilities=(0.5, 0.5, 0.5, 0.0))


@pytest.mark.parametrize("row", ROWS, ids=[f"{r['run']}:{r['task_index']}" for r in ROWS])
def test_schedule_equals_logged_task(row):
    schedule = TaskSchedule.from_config(row["tasks_config"])
    spec = schedule.spec(row["task_index"])
    assert {f: getattr(spec, f) for f in SPEC_FIELDS} == {f: row[f] for f in SPEC_FIELDS}
    assert spec.metadata_index == row["requested_metadata_index"]
    assert schedule.observation_mode(row["task_index"]) == row["observation_mode"]


def test_run_configs_load():
    for path in sorted((ROOT / "configs" / "train" / "cellpfn").glob("*.yaml")):
        run = load_run(path)
        assert run.start < run.stop and "task_distribution" in run.prior


def test_observation_mode_quota():
    """count70_processed30_v1: exactly 30% processed in every 20 datasets (all their 640 episodes)."""
    schedule = TaskSchedule()
    for first_block in (0, 2500, 3000):
        modes = [schedule.observation_mode(i) for i in range(first_block * BLOCK, (first_block + 5) * BLOCK)]
        assert len(modes) == 640 and modes.count("processed") == 192


def test_learnable_window_skips_signed_lane():
    schedule = TaskSchedule(spec_family="learnable_v1", family_window=(384000, 400000))
    specs = [schedule.spec(i) for i in range(384000, 384000 + 2 * BLOCK)]
    assert all(s.lane != "signed_covariance" and s.target_family in ("cell_type", "donor_identity") for s in specs)
    assert sorted({s.dataset_index for s in specs}) == [12000, 12001, 12002, 12004, 12005, 12006, 12008, 12009]


def test_natural_query_counts_keep_the_total():
    counts = natural_query_counts([400, 30, 900, 64], 400)
    assert counts.sum() == 400 and counts.min() >= 10 and all(counts <= [400, 30, 900, 64])


def test_sample_task_on_a_synthetic_bank():
    """Shapes, label coverage and dtypes of tasks cut from a small hand-made bank (20 numeric donor fields; 64 genes,
    the scheduled panels capped to match)."""
    rng = np.random.default_rng(0)
    counts = np.empty((8, 8, 256, 64), dtype=np.uint16)
    counts[:] = np.arange(64, dtype=np.uint16).reshape(8, 8, 1, 1)  # value = 8 * donor + cell type
    public = rng.permutation(np.tile(np.arange(8.0), (20, 1)).T)
    bank = Bank(counts=counts, raw_metadata=public.astype(float), public_metadata=public.astype(object),
                registry=[{"index": i, "name": f"meta{i}", "type": "ContinuousMetaVariable"} for i in range(20)],
                lane="mean_program")
    schedule = TaskSchedule()
    for index in range(384000, 384000 + 64, 4):
        spec = schedule.spec(index)
        spec = replace(spec, target_num_genes=min(spec.target_num_genes, 64))
        task = sample_task(bank, spec, schedule.observation_mode(index))
        k = spec.target_num_classes
        assert task.admitted and task.num_classes == k
        assert task.support_x.shape == (k * spec.support_budget, spec.target_num_genes)
        assert task.query_x.shape == (k * 100, spec.target_num_genes) and task.query_x.dtype == np.float32
        assert set(np.unique(task.query_y)) == set(range(k)) and task.support_y.dtype == np.int64
        if spec.target_family != "donor_identity":  # support and query donors never overlap
            assert not set(task.support_x[:, 0] // 8) & set(task.query_x[:, 0] // 8)
