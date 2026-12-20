"""R8 — save-progression checkpoints, content-addressed.

The board asked for checkpoints "from the first run, not retrofitted", and the
acceptance line is specific: a resumed run *continues from the last checkpoint*
and *does not re-issue a paid call for a compound already cached*.

**Why content-addressed rather than step-numbered.** A step number ("resume at
stage 4") resumes the wrong work the moment anything upstream changes: edit the
split seed, and step 4's cached output is now an answer to a different question,
but it still loads. A key over `(stage, code version, config, input digest)`
cannot do that -- change any of those and the key changes, so the stage re-runs.
The guarantee is not "we remembered to invalidate"; it is "a stale hit is
unreachable".

That same property is what makes the no-re-spend guarantee true by construction
rather than by discipline: the Boltz-2 feature cache is keyed by the compound,
so a resumed run physically cannot pay twice for one compound.
"""

from __future__ import annotations

import hashlib
import json
import os
from dataclasses import dataclass
from datetime import date, datetime
from decimal import Decimal
from pathlib import Path, PurePath
from typing import Any

#: Bumped by hand when a stage's semantics change in a way the config does not
#: capture -- a bug fix that makes old outputs wrong. Every key embeds it, so a
#: bump invalidates every checkpoint at once.
CODE_VERSION = "1"


class CheckpointError(RuntimeError):
    """A checkpoint could not be read or written."""


def _strict_default(obj: Any) -> str:
    """Encode the few non-JSON types a key may legitimately contain.

    Deliberately strict, and this is the important part. The obvious
    `default=str` is a trap: `str(object())` is
    `'<object object at 0x7f...>'`, which embeds a **memory address**. That
    serialises happily, so every key becomes unique across processes, every
    lookup misses, and the run silently re-computes and re-pays -- while the
    checkpoint directory fills with entries that are never read again. The
    failure is invisible because nothing errors.

    So unknown types raise, and the allowlist holds only types with a stable
    textual form.
    """
    if isinstance(obj, (date, datetime)):
        return obj.isoformat()
    if isinstance(obj, PurePath):
        return str(obj)
    if isinstance(obj, Decimal):
        return format(obj, "f")
    raise TypeError(
        f"{type(obj).__name__} has no stable serialisation for a checkpoint key. "
        "Reduce it to a value first -- do NOT fall back to str(), whose default "
        "repr embeds a memory address and would make every key unique"
    )


def digest(payload: Any) -> str:
    """Stable sha256 over a JSON-serialisable payload.

    Sorted keys and a fixed separator: two structurally equal configs must give
    one key regardless of how they were built, or the cache silently misses and
    the run re-pays.
    """
    try:
        encoded = json.dumps(
            payload, sort_keys=True, separators=(",", ":"), default=_strict_default
        )
    except (TypeError, ValueError) as exc:
        raise CheckpointError(f"payload is not serialisable for a checkpoint key: {exc}") from exc
    return hashlib.sha256(encoded.encode("utf-8")).hexdigest()[:32]


@dataclass(frozen=True)
class CheckpointKey:
    """Everything that can change a stage's output."""

    stage: str
    code_version: str
    config_digest: str
    input_digest: str

    @property
    def value(self) -> str:
        return f"{self.stage}-{self.code_version}-{self.config_digest}-{self.input_digest}"

    @classmethod
    def build(cls, stage: str, *, config: Any = None, inputs: Any = None) -> CheckpointKey:
        return cls(
            stage=stage,
            code_version=CODE_VERSION,
            config_digest=digest(config),
            input_digest=digest(inputs),
        )


class CheckpointStore:
    """A directory of completed stage outputs, addressed by `CheckpointKey`."""

    def __init__(self, root: Path | str) -> None:
        self.root = Path(root)

    @property
    def enabled(self) -> bool:
        """Checkpointing off is an explicit choice, never a silent default."""
        return os.environ.get("CHIPSIM_CHECKPOINTS", "on").lower() != "off"

    def _path(self, key: CheckpointKey) -> Path:
        return self.root / key.stage / f"{key.value}.json"

    def has(self, key: CheckpointKey) -> bool:
        return self.enabled and self._path(key).is_file()

    def get(self, key: CheckpointKey) -> Any:
        path = self._path(key)
        try:
            with path.open(encoding="utf-8") as fh:
                return json.load(fh)["result"]
        except (OSError, ValueError, KeyError) as exc:
            # A corrupt checkpoint must not read as "no checkpoint": that would
            # silently re-run (and re-spend) while hiding a real storage fault.
            raise CheckpointError(
                f"checkpoint {path} exists but could not be read: {exc}. Delete it "
                "deliberately if you mean to recompute"
            ) from exc

    def put(self, key: CheckpointKey, result: Any) -> None:
        if not self.enabled:
            return
        path = self._path(key)
        path.parent.mkdir(parents=True, exist_ok=True)
        payload = {"key": key.value, "stage": key.stage, "result": result}
        # Write-then-rename: an interrupted run must not leave a half-written
        # checkpoint that the next run reads as complete.
        tmp = path.with_suffix(".json.tmp")
        try:
            with tmp.open("w", encoding="utf-8") as fh:
                json.dump(payload, fh, default=_strict_default)
            tmp.replace(path)
        except (OSError, TypeError, ValueError) as exc:
            tmp.unlink(missing_ok=True)
            raise CheckpointError(f"could not write checkpoint {path}: {exc}") from exc
