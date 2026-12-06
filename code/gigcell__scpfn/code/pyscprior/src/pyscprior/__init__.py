"""PyScPrior: the CellPrior simulator of single-cell experiments and the few-shot task prior of CellPFN.

    import pyscprior
    prior = pyscprior.load_prior("configs/prior/cellular.yaml")
    schedule = pyscprior.TaskSchedule()                      # the training stream's task law
    bank = pyscprior.generate_bank(prior, schedule.bank_spec(384000))   # one simulated dataset
    task = pyscprior.sample_task(bank, schedule.spec(384000), schedule.observation_mode(384000))

    run = pyscprior.load_run("configs/train/cellpfn/04_G1v2p.yaml")
    for task in run.stream(workers=4):                       # tasks in training order (resumable: start=...)
        ...

    # continued-training streams: curriculum offset, fixed family law, allowed lanes (e.g. Kumo-S arm L / D)
    arm_l = pyscprior.TaskSchedule(seed=62301, root_start=62300000, curriculum_offset=10000,
                                   family_probabilities=(0.0, 0.0, 0.75, 0.25),
                                   allowed_lanes=("mean_program", "rare_marker_multimodal"))
"""
from pyscprior.bank import Bank, generate_bank, seed_from
from pyscprior.config import Run, load_prior, load_run
from pyscprior.tasks import (NoAdmissibleTarget, Task, TaskSchedule, TaskSpec, TaskStream, delivered_width,
                             episode_indices, resolve_metadata, sample_task)

__all__ = ["Bank", "NoAdmissibleTarget", "Run", "Task", "TaskSchedule", "TaskSpec", "TaskStream", "delivered_width",
           "episode_indices", "generate_bank", "load_prior", "load_run", "resolve_metadata", "sample_task",
           "seed_from"]
__version__ = "1.0.0"
