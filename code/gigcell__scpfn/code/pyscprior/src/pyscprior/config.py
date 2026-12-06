"""Prior and run configurations (flat YAML)."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import yaml

from pyscprior.tasks import BLOCK, TaskSchedule


def load_prior(path) -> dict:
    """A prior configuration (configs/prior/*.yaml) as a plain dict."""
    return yaml.safe_load(Path(path).read_text())


@dataclass
class Run:
    """The ``prior:`` and ``tasks:`` sections of a training-run config (configs/train/cellpfn/*.yaml)."""
    prior: dict
    schedule: TaskSchedule
    start: int
    stop: int
    observation_mode_policy: str

    def stream(self, start=None, stop=None, **kwargs):
        """The run's tasks in training order; ``start`` resumes at any task index (workers, prefetch: TaskStream)."""
        from pyscprior.tasks import TaskStream
        return TaskStream(self.schedule, self.prior, start=self.start if start is None else int(start),
                          stop=self.stop if stop is None else int(stop), **kwargs)


def load_run(path) -> Run:
    path = Path(path)
    config = yaml.safe_load(path.read_text())
    prior_path = Path(config["prior"]["config"])
    if not prior_path.is_absolute():
        prior_path = path.parent / prior_path
    tasks = config["tasks"]
    if int(tasks.get("episodes_per_dataset", 32)) != 32 or tasks.get("observation_mode_policy",
                                                                       "count70_processed30_v1") != \
            "count70_processed30_v1":
        raise ValueError("pyscprior implements 32 episodes per dataset and the count70_processed30_v1 policy")
    start, stop = int(tasks["start_task"]), int(tasks["stop_task"])
    if start % BLOCK or stop % BLOCK:
        raise ValueError("a run covers whole four-dataset blocks (multiples of 128 tasks)")
    return Run(prior=load_prior(prior_path), schedule=TaskSchedule.from_config(tasks), start=start, stop=stop,
               observation_mode_policy=str(tasks.get("observation_mode_policy", "count70_processed30_v1")))
