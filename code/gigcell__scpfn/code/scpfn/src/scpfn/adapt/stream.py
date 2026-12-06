"""Task stream of the continued training: the stream of the paper's TabICLv2 run (c2b40k) and its Kumo-S variants.

Cellular tasks come from the CellPrior task law (``pyscprior.TaskSchedule``), cut as in the paper's TabICLv2 run:
support budgets 1/10/100 in exact thirds of every consecutive triple of tasks,
32 query cells per class, the widest gene panel (2,048 / 4,096 / 8,192 genes, at most the requested width) with
classes x (support + query) x genes <= 12.5M, and per task a view (HVG-2000 or PCA <= 100 of log1p-CP10k, fitted on
the support cells only), a normalisation (none / power), 1 or 2 ensemble members and an ensemble seed, each a hash of
the task index. Replay tables, and the generic tables of the Kumo-S arm G, come from TabICL's own prior
(``tabicl.prior.PriorDataset``, mix_scm) in chunks of 16 seeded with ``seed_from(seed, 7717, chunk)``.

Every update takes 16 stream tasks (task indices 16 (u - 1) ... 16 u - 1) and then 4 replay tasks. Producers run in
spawned processes; numpy's BLAS threads are set before they start (8 in the paper; the PCA view depends on them).
"""
from __future__ import annotations

import os
import random
from collections import OrderedDict
from collections.abc import Iterator
from dataclasses import dataclass, replace

import numpy as np

SUPPORT_BUDGETS = (1, 10, 100)
QUERY_PER_CLASS = 32
VIEWS, NORMS, MEMBERS = ("hvg", "pca"), ("none", "power"), (1, 2)
AGE_START_DATASET = 10_000
CHUNK = 16
TASKS_PER_UPDATE, REPLAY_PER_UPDATE = 16, 4
REPLAY_PRIOR = {"prior_type": "mix_scm", "min_features": 5, "max_features": 100, "max_classes": 10,
                "max_seq_len": 1024, "min_train_size": 0.1, "max_train_size": 0.9, "batch_size_per_gp": 4}


def seed_from(*values: int) -> int:
    from pyscprior import seed_from as _seed_from

    return _seed_from(*values)


@dataclass(frozen=True)
class Plan:
    """One cellular task: its pyscprior spec (the run's support budget and gene width) and its table law."""
    spec: object
    view: str
    norm: str
    members: int
    ensemble_seed: int


@dataclass
class Table:
    """One task as the trainers see it: support / query values and labels; an invalid task is skipped."""
    kind: str  # "cellular" | "generic" | "replay"
    index: int
    valid: bool
    reason: str | None = None
    xs: np.ndarray | None = None  # [S, H] float32
    ys: np.ndarray | None = None  # [S] int64 (cellular: local labels 0..K-1, sorted by class)
    xq: np.ndarray | None = None  # [Q, H] float32
    yq: np.ndarray | None = None  # [Q] int64
    members: int = 1
    seed: int = 0  # ensemble seed
    tabicl: tuple | None = None  # TabICL tables (x [E, S+Q, H'], y_support [E, S], y_query [E, Q]) when requested


# ------------------------------------------------------------------------------------------------ cellular tasks


class CellStream:
    """The plans of a cellular stream (``stream:`` section of a tabular run config, pyscprior's schedule keys)."""

    def __init__(self, stream: dict):
        from pyscprior import TaskSchedule, load_prior

        self.seed = int(stream["task_stream_seed"])
        self.schedule = TaskSchedule.from_config(stream)
        self.prior = load_prior(stream["prior"])

    def plan(self, index: int) -> Plan:
        from pyscprior import delivered_width

        spec = self.schedule.spec(index)
        order = np.random.default_rng(seed_from(self.seed, 3301, index // 3)).permutation(len(SUPPORT_BUDGETS))
        support = SUPPORT_BUDGETS[int(order[index % 3])]
        genes = delivered_width(spec.target_num_classes, support, QUERY_PER_CLASS, spec.requested_panel_genes)
        return Plan(replace(spec, support_budget=support, target_num_genes=genes),
                    VIEWS[seed_from(self.seed, 3302, index) % 2], NORMS[seed_from(self.seed, 3303, index) % 2],
                    MEMBERS[seed_from(self.seed, 3304, index) % 2], seed_from(self.seed, 3305, index))

    def jobs(self, start: int, stop: int) -> list[list[Plan]]:
        """The plans of [start, stop) grouped by dataset, in the order of each dataset's first task."""
        groups: OrderedDict = OrderedDict()
        for index in range(start, stop):
            plan = self.plan(index)
            groups.setdefault(plan.spec.dataset_index, []).append(plan)
        return list(groups.values())


def support_views(support_counts: np.ndarray, query_counts: np.ndarray, view: str) -> tuple[np.ndarray, np.ndarray]:
    """log1p-CP10k, then HVG-2000 or PCA <= 100 fitted on the support rows only (float32)."""
    from scpfn.evaluate import dense_columns, log1p_cp10k, select_hvg

    support, query = log1p_cp10k(support_counts), log1p_cp10k(query_counts)
    genes = select_hvg(support)
    xs, xq = dense_columns(support, genes), dense_columns(query, genes)
    if view == "hvg":
        return xs, xq
    s64, q64 = xs.astype(np.float64), xq.astype(np.float64)
    mean, scale = s64.mean(axis=0, dtype=np.float64), s64.std(axis=0, dtype=np.float64)
    scale = np.where(scale > 1e-12, scale, 1.0)
    s_std, q_std = np.clip((s64 - mean) / scale, -10.0, 10.0), np.clip((q64 - mean) / scale, -10.0, 10.0)
    components = int(min(100, xs.shape[0] - 1, genes.size))
    centre = s_std.mean(axis=0)
    basis = np.linalg.svd(s_std - centre, full_matrices=False)[2][:components]
    signs = np.sign(basis[np.arange(components), np.abs(basis).argmax(axis=1)])
    basis = basis * np.where(signs == 0, 1.0, signs)[:, None]
    return ((s_std - centre) @ basis.T).astype(np.float32), ((q_std - centre) @ basis.T).astype(np.float32)


def tabicl_tables(xs, ys, xq, yq, norm: str, members: int, seed: int) -> tuple:
    """TabICL's support-fitted ensemble (EnsembleGenerator, latin feature / shifted class shuffles, outlier 4)."""
    from tabicl._sklearn.preprocessing import EnsembleGenerator

    generator = EnsembleGenerator(classification=True, n_estimators=int(members), norm_methods=[norm],
                                  feat_shuffle_method="latin", class_shuffle_method="shift", outlier_threshold=4.0,
                                  random_state=int(seed))
    generator.fit(xs, ys)
    x, y_support, y_query = [], [], []
    for method, (x_variant, y_variant) in generator.transform(xq, mode="both").items():
        for offset, pattern in enumerate(generator.class_shuffles_[method]):
            x.append(x_variant[offset])
            y_support.append(y_variant[offset])
            y_query.append(np.asarray(pattern, dtype=np.int64)[yq])
    return (np.ascontiguousarray(np.stack(x), dtype=np.float32), np.ascontiguousarray(np.stack(y_support), np.int64),
            np.ascontiguousarray(np.stack(y_query), dtype=np.int64))


def cell_table(bank, plan: Plan, age_start: int = AGE_START_DATASET, tabicl: bool = False) -> Table:
    """One cellular task cut from its dataset's bank (an episode the bank cannot serve is an invalid task)."""
    from pyscprior import sample_task

    table = Table("cellular", int(plan.spec.index), False, members=plan.members, seed=plan.ensemble_seed)
    try:
        task = sample_task(bank, plan.spec, age_start_dataset=age_start, query_per_class=QUERY_PER_CLASS)
    except ValueError as error:
        return replace(table, reason=f"episode_contract: {error}")
    if not task.admitted:
        return replace(table, reason="metadata_target_contract_unsatisfied")
    classes = np.unique(task.support_y)
    ys, yq = (np.searchsorted(classes, y).astype(np.int64) for y in (task.support_y, task.query_y))
    try:
        xs, xq = support_views(task.support_x, task.query_x, plan.view)
    except ValueError as error:  # the declared degenerate support: no gene is variable among the support cells
        if "no variable genes" not in str(error):
            raise
        return replace(table, reason="degenerate_support:no_eligible_support_hvg_genes")
    table = replace(table, valid=True, xs=xs, ys=ys, xq=xq, yq=yq)
    if tabicl:
        table.tabicl = tabicl_tables(xs, ys, xq, yq, plan.norm, plan.members, plan.ensemble_seed)
    return table


def dataset_tables(prior: dict, plans: list[Plan], age_start: int, tabicl: bool) -> list[Table]:
    """Producer job: simulate one dataset (bank) and cut all its scheduled tasks."""
    from pyscprior import generate_bank

    bank = generate_bank(prior, plans[0].spec)
    return [cell_table(bank, plan, age_start, tabicl) for plan in plans]


# ------------------------------------------------------------------------------------------------ prior tables


def prior_chunk(chunk: int, seed: int, generic: bool = False) -> list[Table]:
    """Chunk ``chunk`` (tasks 16 chunk ... 16 chunk + 15) of TabICL-prior tables, support = the first train_size rows.

    ``generic`` (stream tasks of arm G): members and ensemble seed by the TabICLv2 run's plan law with this seed."""
    import torch
    from tabicl.prior import PriorDataset

    chunk_seed = seed_from(int(seed), 7717, int(chunk))
    random.seed(chunk_seed)
    np.random.seed(chunk_seed)
    torch.manual_seed(chunk_seed)
    x_all, y_all, d_all, seq_lens, train_sizes = PriorDataset(batch_size=CHUNK, n_jobs=1, device="cpu",
                                                              **REPLAY_PRIOR).get_batch()
    tables = []
    for offset in range(CHUNK):
        index, length, train = chunk * CHUNK + offset, int(seq_lens[offset]), int(train_sizes[offset])
        x = x_all[offset][:length, :int(d_all[offset])].float().numpy()
        y = y_all[offset][:length].long().numpy()
        members, task_seed = (MEMBERS[seed_from(seed, 3304, index) % 2], seed_from(seed, 3305, index)) if generic \
            else (1, 0)
        valid = 2 <= int(y.max()) + 1 <= 10 and 0 < train < length and bool(np.isfinite(x).all())
        tables.append(Table("generic" if generic else "replay", index, valid, None if valid else "invalid_prior_task",
                            *((np.ascontiguousarray(x[:train]), np.ascontiguousarray(y[:train]),
                               np.ascontiguousarray(x[train:]), np.ascontiguousarray(y[train:])) if valid
                              else (None,) * 4), members=members, seed=task_seed))
    return tables


# ------------------------------------------------------------------------------------------------ producers


def _cell_worker():
    import torch

    torch.set_num_threads(1)


def _replay_worker():
    import torch

    torch.set_num_threads(1)


class Producer:
    """Ordered streams of stream and replay tables, produced ``ahead`` jobs in advance (``workers`` 0: in process).

    ``stream``: the run config's ``stream:`` section (``kind: cellular`` or ``kind: generic`` with a ``seed``);
    ``replay_seed``: TabICL-prior replay tables; ``tabicl``: also build TabICL's ensemble tables of cellular tasks.
    """

    def __init__(self, stream: dict, replay_seed: int, *, tabicl: bool, num_tasks: int, workers: int = 8,
                 replay_workers: int = 2, ahead: int = 8, blas_threads: int = 8):
        self.kind = stream.get("kind", "cellular")
        self.cells = CellStream(stream) if self.kind == "cellular" else None
        self.generic_seed = int(stream.get("seed", 0))
        self.replay_seed, self.tabicl, self.num_tasks = int(replay_seed), bool(tabicl), int(num_tasks)
        self.workers, self.replay_workers, self.ahead = int(workers), int(replay_workers), max(1, int(ahead))
        self.blas_threads = int(blas_threads)
        self.pools: list = []

    def __enter__(self):
        if self.workers or self.replay_workers:
            import multiprocessing
            from concurrent.futures import ProcessPoolExecutor

            for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):  # inherited by the workers
                os.environ[key] = str(self.blas_threads)
            context = multiprocessing.get_context("spawn")
            self.pools = [ProcessPoolExecutor(n, mp_context=context, initializer=init) if n else None
                          for n, init in ((self.workers, _cell_worker), (self.replay_workers, _replay_worker))]
        return self

    def __exit__(self, *exc):
        for pool in self.pools:
            if pool is not None:
                pool.shutdown(wait=False, cancel_futures=True)
        self.pools = []

    def _ordered(self, pool, jobs) -> Iterator:
        """Results of ``jobs`` ((function, args) pairs) in order, keeping ``ahead`` submitted."""
        if pool is None:
            for function, args in jobs:
                yield function(*args)
            return
        pending = []
        jobs = iter(jobs)
        for function, args in jobs:
            pending.append(pool.submit(function, *args))
            if len(pending) >= self.ahead:
                break
        while pending:
            result = pending.pop(0).result()
            for function, args in jobs:
                pending.append(pool.submit(function, *args))
                break
            yield result

    def stream(self, start: int) -> Iterator[Table]:
        """Stream-slot tables from task index ``start`` on."""
        pool = self.pools[0] if self.pools else None
        if self.kind == "generic":
            chunks = ((prior_chunk, (c, self.generic_seed, True))
                      for c in range(start // CHUNK, -(-self.num_tasks // CHUNK)))
            for tables in self._ordered(pool, chunks):
                yield from (table for table in tables if start <= table.index < self.num_tasks)
            return
        jobs = ((dataset_tables, (self.cells.prior, plans, self.cells.schedule.age_start_dataset, self.tabicl))
                for plans in self.cells.jobs(start, self.num_tasks))
        waiting: dict = {}
        index = start
        for tables in self._ordered(pool, jobs):
            waiting.update((table.index, table) for table in tables)
            while index in waiting:
                yield waiting.pop(index)
                index += 1

    def replay(self, start: int) -> Iterator[Table]:
        """Replay tables from replay index ``start`` on (endless)."""
        pool = self.pools[1] if len(self.pools) > 1 else None

        def chunks():
            chunk = start // CHUNK
            while True:
                yield prior_chunk, (chunk, self.replay_seed)
                chunk += 1
        for tables in self._ordered(pool, chunks()):
            yield from (table for table in tables if table.index >= start)
