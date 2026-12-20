"""R5 — the pre-registered null bar.

PVR R5: "Given the pre-registered null bar, when the delta falls inside it, then
the result is reported as a null, not as a positive finding."

**Why a hash and not a promise.** "We pre-registered the bar" is a claim about
something that happened before the result existed, and after the fact nobody can
tell a bar that was set in advance from one that was nudged once the delta came
in. The nudge does not even have to be dishonest -- it is extremely natural to
look at a delta of 1.8 SD against a 2.0 SD bar and think of a good reason the bar
should have been 1.5.

So the bar is stamped: the file records the sha256 of its own substantive
content at registration time, and `load_null_bar` refuses to return a bar whose
content no longer matches its stamp. Moving the bar after stamping is not
discouraged, it is an error, and re-stamping is a visible act in the diff.

**The bar itself (A&D D-4).** The LBM arm beats the fallback only if the mean
held-out improvement exceeds `sd_multiple` x the pooled across-seed SD, with the
right sign. Anything inside that band is a **null** -- which the PVR and R6 make
an accepted, publishable outcome, not a failure.

Using the seed spread as the yardstick is the point: a delta smaller than the
run-to-run noise of the measurement is not evidence of anything, however large it
looks in absolute terms.
"""

from __future__ import annotations

import hashlib
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from collections.abc import Mapping

VERDICT_POSITIVE = "positive"
VERDICT_NULL = "null"
VERDICT_NEGATIVE = "negative"

LOWER_IS_BETTER = "lower_is_better"
HIGHER_IS_BETTER = "higher_is_better"


class NullBarError(RuntimeError):
    """The pre-registered bar is missing, unstamped, or has moved since stamping."""


@dataclass(frozen=True)
class NullBar:
    """The decision rule, fixed before the first scored trial."""

    sd_multiple: float
    registered_sha256: str
    metrics: Mapping[str, str]

    def direction(self, metric: str) -> str:
        try:
            return self.metrics[metric]
        except KeyError as exc:
            raise NullBarError(
                f"metric {metric!r} has no pre-registered direction; it was not part "
                "of the registration, so no verdict can be given for it"
            ) from exc

    def threshold(self, spread: float) -> float:
        """The band half-width for a given pooled spread."""
        return self.sd_multiple * spread

    def verdict(self, value: float, spread: float, metric: str) -> str:
        """Classify a delta as positive, null or negative.

        `value` is (lbm - fallback) on `metric`. For a lower-is-better metric a
        negative value is an improvement, which is why the direction is part of
        the registration rather than inferred from the metric's name.
        """
        direction = self.direction(metric)
        bar = self.threshold(spread)

        # A zero spread means every seed agreed exactly. That is not licence to
        # call any non-zero delta significant -- with 5 seeds it much more often
        # means a degenerate setup -- so an exactly-zero spread gives a null
        # unless the delta is also exactly zero.
        if bar == 0.0:
            return VERDICT_NULL

        improvement = -value if direction == LOWER_IS_BETTER else value
        if improvement > bar:
            return VERDICT_POSITIVE
        if improvement < -bar:
            return VERDICT_NEGATIVE
        return VERDICT_NULL


def content_hash(sd_multiple: float, metrics: Mapping[str, str]) -> str:
    """Hash of the substantive content, excluding the stamp itself."""
    payload = f"sd_multiple={sd_multiple!r};metrics=" + ";".join(
        f"{k}={metrics[k]}" for k in sorted(metrics)
    )
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def load_null_bar(path: Path) -> NullBar:
    """Load and verify the stamped bar.

    Raises:
        NullBarError: absent, unstamped, or the content no longer matches the
            stamp -- i.e. the bar moved after registration.
    """
    import yaml

    path = Path(path)
    if not path.is_file():
        raise NullBarError(
            f"no pre-registered null bar at {path}. The bar is registered BEFORE the "
            "first scored trial; scoring without one would let the threshold be "
            "chosen after seeing the delta"
        )

    with path.open(encoding="utf-8") as fh:
        raw = yaml.safe_load(fh) or {}

    try:
        sd_multiple = float(raw["sd_multiple"])
        metrics = {str(k): str(v) for k, v in raw["metrics"].items()}
        stamp = str(raw["registered_sha256"])
    except (KeyError, TypeError, ValueError) as exc:
        raise NullBarError(
            f"null bar at {path} is missing sd_multiple, metrics or registered_sha256"
        ) from exc

    for metric, direction in metrics.items():
        if direction not in (LOWER_IS_BETTER, HIGHER_IS_BETTER):
            raise NullBarError(
                f"metric {metric!r} has direction {direction!r}; expected "
                f"{LOWER_IS_BETTER} or {HIGHER_IS_BETTER}"
            )

    actual = content_hash(sd_multiple, metrics)
    if actual != stamp:
        raise NullBarError(
            f"the null bar at {path} has changed since it was registered "
            f"(stamp {stamp[:12]}..., content {actual[:12]}...). A bar that moves "
            "after registration is not a pre-registered bar. If the change is "
            "deliberate, re-stamp it in a commit that says so"
        )

    return NullBar(sd_multiple=sd_multiple, registered_sha256=stamp, metrics=metrics)
