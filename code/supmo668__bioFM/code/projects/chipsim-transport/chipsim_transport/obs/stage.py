"""A&D §A4 — one decorator that makes a step traced (R7) and resumable (R8).

R7 and R8 wrap the same seam, so they are one concern in the code. The payoff is
that there is no stage which writes a checkpoint by hand, and therefore no stage
that can forget to -- which is what "checkpointed from the first run, not
retrofitted" actually requires in practice.

Usage::

    @stage("features.fallback")
    def featurize(records, *, config): ...

The wrapped function must be a pure function of its declared inputs. If it reads
hidden state, the content-addressed key will not see that state change and a
stale result will be served -- the one way to misuse this.
"""

from __future__ import annotations

import functools
import logging
from typing import TYPE_CHECKING, Any, TypeVar

from chipsim_transport.obs.checkpoint import CheckpointKey, CheckpointStore
from chipsim_transport.obs.weave import init_tracing

if TYPE_CHECKING:
    from collections.abc import Callable

log = logging.getLogger(__name__)

T = TypeVar("T")


class StageContext:
    """Per-run wiring handed to the decorated stages."""

    def __init__(
        self,
        store: CheckpointStore,
        *,
        trace: bool = True,
    ) -> None:
        self.store = store
        self.trace = trace
        self._traced = False

    def ensure_tracing(self) -> None:
        """Initialise tracing once per run. Raises if it is required and fails."""
        if self.trace and not self._traced:
            init_tracing()
            self._traced = True


def stage(
    name: str,
    *,
    serialise: Callable[[Any], Any] | None = None,
    deserialise: Callable[[Any], Any] | None = None,
) -> Callable[[Callable[..., T]], Callable[..., T]]:
    """Make a function a traced, checkpointed pipeline stage.

    The decorated function takes an optional `ctx: StageContext` keyword. With no
    context it runs plainly -- so a stage stays directly callable and unit-
    testable without a store or a backend.

    Args:
        name: stage name; part of the checkpoint key and the trace.
        serialise: convert the result to something JSON-serialisable.
        deserialise: rebuild the result from that form on a cache hit. Required
            whenever `serialise` is given: a checkpoint that cannot be rebuilt
            into the real type would hand the next stage a dict where it
            expected an object, which fails far from the cause.
    """
    if (serialise is None) != (deserialise is None):
        raise ValueError(
            f"stage {name!r}: serialise and deserialise must be given together, "
            "or a cache hit returns a different type than a cache miss"
        )

    def decorate(fn: Callable[..., T]) -> Callable[..., T]:
        @functools.wraps(fn)
        def wrapper(*args: Any, ctx: StageContext | None = None, **kwargs: Any) -> T:
            if ctx is None:
                return fn(*args, **kwargs)

            ctx.ensure_tracing()

            key = CheckpointKey.build(
                name,
                config=_reduce(kwargs.get("config")),
                inputs=_fingerprint(args, kwargs),
            )

            if ctx.store.has(key):
                log.info("stage %s: resuming from checkpoint %s", name, key.value)
                cached = ctx.store.get(key)
                return deserialise(cached) if deserialise else cached

            result = fn(*args, **kwargs)
            ctx.store.put(key, serialise(result) if serialise else result)
            return result

        # Marks this callable as a checkpointed stage. Introspectable so a
        # test can assert which functions are stages -- `evaluate` must NOT be
        # one, because a cached verdict is a stale scientific conclusion.
        wrapper.stage_name = name  # ty: ignore[missing-attribute]
        return wrapper

    return decorate


def _reduce(obj: Any) -> Any:
    """Reduce one object to a stable, serialisable value.

    An object that declares its own key view (`.key`) supplies it. That is how
    a config object gets into the checkpoint key: the alternative -- hashing
    the object itself -- fails on any field that is not JSON-serialisable, and
    hashing its repr would embed a memory address.
    """
    if isinstance(obj, (str, int, float, bool, type(None))):
        return obj
    if isinstance(obj, (list, tuple)):
        return [_reduce(o) for o in obj]
    if isinstance(obj, dict):
        return {str(k): _reduce(v) for k, v in sorted(obj.items(), key=lambda kv: str(kv[0]))}
    for attr in ("key", "compound_id", "value"):
        if hasattr(obj, attr):
            return _reduce(getattr(obj, attr))
    return repr(obj)


def _fingerprint(args: tuple[Any, ...], kwargs: dict[str, Any]) -> Any:
    """Reduce a call's inputs to something hashable and stable.

    Objects that declare their own identity (a `compound_id`, a `.value`) are
    reduced to it; everything else falls back to `repr`. The fallback is the
    risky half -- a repr that embeds a memory address would make every key
    unique and defeat resumption -- so the dataclasses this pipeline passes
    around are all frozen with value-based reprs.
    """

    return {"args": _reduce(list(args)), "kwargs": _reduce(kwargs)}
