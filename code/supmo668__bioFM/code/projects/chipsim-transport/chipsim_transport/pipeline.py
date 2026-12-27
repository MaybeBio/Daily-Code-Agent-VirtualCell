"""The pipeline spine — the six stages of A&D §A1, wired together.

Each stage is traced and checkpointed by the same `@stage` decorator, so there
is no stage that writes a checkpoint by hand and therefore none that can forget
to. The CLI and the marimo notebook both drive *this* module: the notebook is a
view over the pipeline, never a second implementation of it, so it cannot drift
into showing something the pipeline does not do.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

from chipsim_transport.corpus.ingest import SOURCES, load_corpus
from chipsim_transport.corpus.scaffold import assign_scaffolds
from chipsim_transport.corpus.split import Split, scaffold_split
from chipsim_transport.corpus.units import assert_corpus_units
from chipsim_transport.eval.harness import (
    METRIC_RMSE,
    METRIC_SPEARMAN,
    EvalHarness,
    EvalReport,
)
from chipsim_transport.eval.nullbar import load_null_bar
from chipsim_transport.features.base import ARM_FALLBACK, ARM_LBM, FeatureArm, FeatureBlock
from chipsim_transport.features.cache import FeatureCache
from chipsim_transport.features.fallback import FallbackArm
from chipsim_transport.features.lbm import BoltzArm
from chipsim_transport.features.panel import load_panel
from chipsim_transport.obs.checkpoint import CheckpointStore
from chipsim_transport.obs.stage import StageContext, stage
from chipsim_transport.report import render_report
from chipsim_transport.runners.molab import MolabRunner
from chipsim_transport.runners.policy import RunnerPolicy
from chipsim_transport.runners.spend import SpendGuard

if TYPE_CHECKING:
    from collections.abc import Sequence

    from chipsim_transport.corpus.ingest import CompoundRecord

DEFAULT_SEEDS: tuple[int, ...] = (0, 1, 2, 3, 4)


@dataclass(frozen=True)
class PipelineConfig:
    """Everything that can change an output, in one place.

    One object so the checkpoint key sees every knob: a config field that lives
    outside this dataclass is a field the cache cannot notice changing, which
    is how a stale result gets served.
    """

    module_root: Path
    repo_root: Path
    data_dir: Path
    checkpoint_dir: Path
    cache_dir: Path
    ledger: Path
    sources: tuple[str, ...] = tuple(SOURCES)
    held_out_frac: float = 0.2
    val_frac: float = 0.1
    seeds: tuple[int, ...] = DEFAULT_SEEDS
    trace: bool = True
    metrics: tuple[str, ...] = (METRIC_RMSE, METRIC_SPEARMAN)
    limit: int | None = None
    """Cap the corpus. Used by the 5-compound sanity case (PVR item 1)."""

    @classmethod
    def default(cls, module_root: Path | None = None) -> PipelineConfig:
        root = Path(module_root) if module_root else Path(__file__).resolve().parents[1]
        repo = root.parents[1]
        return cls(
            module_root=root,
            repo_root=repo,
            data_dir=root / "data" / "tdc",
            checkpoint_dir=root / ".checkpoints",
            cache_dir=root / ".checkpoints" / "lbm-features",
            ledger=repo / "airdlc" / "context" / "chipsim-transport-poc" / "ledger.md",
        )

    @property
    def key(self) -> dict[str, object]:
        """The config as the checkpoint key sees it."""
        return {
            "sources": list(self.sources),
            "held_out_frac": self.held_out_frac,
            "val_frac": self.val_frac,
            "seeds": list(self.seeds),
            "metrics": list(self.metrics),
            "limit": self.limit,
        }


# ── Stage serialisers ────────────────────────────────────────────────────────
# Every checkpointed stage declares both halves. The checkpoint store refuses a
# payload it cannot serialise stably (rather than falling back to repr(), which
# would embed a memory address and make every key unique), so these are
# required rather than optional -- and giving only one half raises, because a
# cache hit would then return a different type than a cache miss.


def _records_out(records: Sequence[CompoundRecord]) -> list[dict]:
    return [
        {
            "compound_id": r.compound_id,
            "smiles": r.smiles,
            "source_id": r.source_id,
            "source": r.source,
            "target": r.target,
            "task": r.task,
            "scaffold": r.scaffold,
            "provenance": {
                "kind": str(r.provenance.kind),
                "source": r.provenance.source,
                "quote": r.provenance.quote,
                "width": r.provenance.width,
                "retrieved": r.provenance.retrieved.isoformat() if r.provenance.retrieved else None,
            },
        }
        for r in records
    ]


def _records_in(payload: list[dict]) -> list[CompoundRecord]:
    from datetime import date as _date

    from chipsim_transport.corpus.ingest import CompoundRecord as _CR
    from chipsim_transport.provenance import Kind, Provenance

    out = []
    for d in payload:
        p = d["provenance"]
        out.append(
            _CR(
                compound_id=d["compound_id"],
                smiles=d["smiles"],
                source_id=d["source_id"],
                source=d["source"],
                target=float(d["target"]),
                task=d["task"],
                scaffold=d["scaffold"],
                provenance=Provenance(
                    kind=Kind(p["kind"]),
                    source=p["source"],
                    quote=p["quote"],
                    width=p["width"],
                    retrieved=_date.fromisoformat(p["retrieved"]) if p["retrieved"] else None,
                ),
            )
        )
    return out


def _split_out(split: Split) -> dict:
    return {"train": list(split.train), "val": list(split.val), "held_out": list(split.held_out)}


def _split_in(payload: dict) -> Split:
    return Split(
        train=tuple(payload["train"]),
        val=tuple(payload["val"]),
        held_out=tuple(payload["held_out"]),
    )


def _blocks_out(blocks: dict[str, FeatureBlock]) -> dict:
    return {
        name: {
            "arm": b.arm,
            "compound_ids": list(b.compound_ids),
            "matrix": b.matrix.tolist(),
            "feature_names": list(b.feature_names),
            "status": str(b.status),
            "synthetic": b.synthetic,
            "reason": b.reason,
        }
        for name, b in blocks.items()
    }


def _blocks_in(payload: dict) -> dict[str, FeatureBlock]:
    import numpy as np

    from chipsim_transport.features.base import ArmStatus

    out: dict[str, FeatureBlock] = {}
    for name, d in payload.items():
        status = ArmStatus(d["status"])
        if status is ArmStatus.UNAVAILABLE:
            out[name] = FeatureBlock.unavailable(d["arm"], d["reason"] or "unavailable")
            continue
        out[name] = FeatureBlock(
            arm=d["arm"],
            compound_ids=tuple(d["compound_ids"]),
            matrix=np.asarray(d["matrix"], dtype=float).reshape(len(d["compound_ids"]), -1),
            feature_names=tuple(d["feature_names"]),
            status=status,
            synthetic=bool(d["synthetic"]),
            reason=d["reason"],
        )
    return out


@stage("ingest", serialise=_records_out, deserialise=_records_in)
def ingest(config: PipelineConfig) -> list[CompoundRecord]:
    records = load_corpus(list(config.sources), config.data_dir)
    assert_corpus_units(records)  # T4: the unit tripwire, before anything trains
    records = assign_scaffolds(records)
    if config.limit is not None:
        records = _take_compounds(records, config.limit)
    return records


def _take_compounds(records: Sequence[CompoundRecord], n: int) -> list[CompoundRecord]:
    """First `n` distinct compounds, with all of each compound's records.

    Whole compounds, not whole rows: truncating mid-compound would drop one
    task's record for a molecule and keep the other, which quietly changes what
    the sanity case exercises.
    """
    keep: list[str] = []
    for r in records:
        if r.compound_id not in keep:
            keep.append(r.compound_id)
        if len(keep) >= n:
            break
    wanted = set(keep)
    return [r for r in records if r.compound_id in wanted]


@stage("split", serialise=_split_out, deserialise=_split_in)
def build_split(records: Sequence[CompoundRecord], *, config: PipelineConfig) -> Split:
    # AM-6: the harness resamples the scaffold split per eval seed and no longer
    # takes a split. This representative split is for the report's Method-section
    # fold-size display only, derived from the first eval seed (CTO ruling,
    # 2026-12-19): with per-seed resampling there is no single canonical split,
    # so the report shows the seeds[0] split's fold sizes.
    return scaffold_split(
        records,
        held_out_frac=config.held_out_frac,
        val_frac=config.val_frac,
        seed=config.seeds[0],
    )


def build_arms(config: PipelineConfig) -> dict[str, FeatureArm]:
    """Both arms, wired to the molab-first policy."""
    policy = RunnerPolicy(
        config.ledger,
        SpendGuard(config.repo_root),
        molab=MolabRunner(),
    )
    panel = None
    panel_config = config.module_root / "configs" / "panel.yaml"
    try:
        panel = load_panel(panel_config)
    except Exception as exc:  # noqa: BLE001 - becomes an honest unavailable arm
        return {
            ARM_FALLBACK: FallbackArm(),
            ARM_LBM: _UnavailableArm(f"panel could not be resolved: {exc}"),
        }
    return {
        ARM_FALLBACK: FallbackArm(),
        ARM_LBM: BoltzArm(policy, panel, FeatureCache(config.cache_dir, panel=panel)),
    }


class _UnavailableArm:
    """Stands in for an arm whose prerequisites could not be resolved.

    Returns an UNAVAILABLE block with the reason -- it does not raise, because
    the pipeline must still complete and report, and it does not fabricate,
    because that is the one thing it must never do.
    """

    name = ARM_LBM

    def __init__(self, reason: str) -> None:
        self.reason = reason

    def featurize(self, records: Sequence[CompoundRecord]) -> FeatureBlock:
        return FeatureBlock.unavailable(ARM_LBM, self.reason)


@stage("features", serialise=_blocks_out, deserialise=_blocks_in)
def featurize(
    records: Sequence[CompoundRecord], *, config: PipelineConfig
) -> dict[str, FeatureBlock]:
    return {name: arm.featurize(records) for name, arm in build_arms(config).items()}


# NOT checkpointed, deliberately. Scoring is seconds of CPU once the features
# exist, so there is nothing to save; and a checkpointed *verdict* is a stale
# scientific conclusion waiting to be served. The null bar is verified against
# its stamp on every load (eval.nullbar), and caching the result would route
# around that check -- the one place in the pipeline where a stale hit would be
# a false finding rather than merely wasted work.
def evaluate(
    blocks: dict[str, FeatureBlock],
    records: Sequence[CompoundRecord],
    *,
    config: PipelineConfig,
    ctx: StageContext | None = None,
) -> EvalReport:
    # Still traced (R7), just not checkpointed -- see the note above.
    # AM-6: no split is passed; the harness resamples the scaffold split per seed.
    if ctx is not None:
        ctx.ensure_tracing()
    bar = load_null_bar(config.module_root / "configs" / "nullbar.yaml")
    return EvalHarness(bar).score(
        blocks,
        records,
        seeds=config.seeds,
        metrics=config.metrics,
    )


def run(config: PipelineConfig | None = None) -> tuple[EvalReport, str]:
    """Run the whole pipeline and render the report."""
    config = config or PipelineConfig.default()
    ctx = StageContext(CheckpointStore(config.checkpoint_dir), trace=config.trace)

    records = ingest(config, ctx=ctx)
    blocks = featurize(records, config=config, ctx=ctx)
    result = evaluate(blocks, records, config=config, ctx=ctx)

    # Representative split for the report's fold-size display only (AM-6; the
    # harness resamples the split per seed and does not use this one).
    split = build_split(records, config=config, ctx=ctx)
    text = render_report(
        result,
        blocks=blocks,
        corpus_size=len(records),
        split=split,
    )
    return result, text
