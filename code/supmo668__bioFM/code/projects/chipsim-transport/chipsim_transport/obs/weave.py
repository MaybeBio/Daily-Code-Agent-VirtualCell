"""R7 — W&B Weave tracing into project `wildcard-ml`.

The board's directive was "weave logging at wildcard-ml (a new project)". The PVR
carried `wildcard-ml` as an unconfirmed assumption and asked for it to be
checked. Measured 2026-12-18 against the bound `WANDB_API_KEY`:

    POST https://api.wandb.ai/graphql  { viewer { username entity } }
    -> {"username": "3m-m", "entity": "wildcard-ml"}

So `wildcard-ml` is the account's W&B **entity**, and the directive resolves with
no reinterpretation: traces go to `wildcard-ml/<project>`.

**Fail loud, and why it is worth the inconvenience.** R7's second acceptance line
requires that a run with no reachable Weave backend fails rather than silently
dropping traces. That looks unfriendly until you remember what the traces are
*for*: R9 makes the molab notebook the surface the owner follows along. A run
that quietly stops tracing leaves the owner watching a stale view and believing
it is live. A visibly broken run is strictly better than an invisibly broken one.

Tracing is therefore opt-*out*, and the opt-out is explicit
(`CHIPSIM_TRACING=off`) so that turning it off is a decision somebody made and
can be seen in a command line, not a default that quietly applied.
"""

from __future__ import annotations

import os
from dataclasses import dataclass

#: The W&B entity confirmed by measurement (see module docstring).
DEFAULT_ENTITY = "wildcard-ml"

#: One project per workstream under that entity.
DEFAULT_PROJECT = "chipsim-transport-poc"


class TracingError(RuntimeError):
    """Tracing was required and could not be established."""


@dataclass(frozen=True)
class TracingConfig:
    """How this run traces."""

    enabled: bool = True
    entity: str = DEFAULT_ENTITY
    project: str = DEFAULT_PROJECT

    @property
    def target(self) -> str:
        return f"{self.entity}/{self.project}"

    @classmethod
    def from_env(cls) -> TracingConfig:
        """Read the config from the environment.

        `CHIPSIM_TRACING=off` disables tracing. Anything else leaves it on --
        including the variable being unset, because the safe default for an
        observability requirement is "on and loud", not "off and quiet".
        """
        return cls(
            enabled=os.environ.get("CHIPSIM_TRACING", "on").lower() != "off",
            entity=os.environ.get("CHIPSIM_WANDB_ENTITY", DEFAULT_ENTITY),
            project=os.environ.get("CHIPSIM_WANDB_PROJECT", DEFAULT_PROJECT),
        )


_initialised: str | None = None


def init_tracing(config: TracingConfig | None = None) -> str | None:
    """Initialise Weave. Return the target traced to, or None when disabled.

    Raises:
        TracingError: tracing is enabled but cannot be established -- weave is
            not installed, no credential is present, or the backend refused.
            Never degrades to an untraced run.
    """
    global _initialised

    config = config or TracingConfig.from_env()
    if not config.enabled:
        return None

    if _initialised == config.target:
        return _initialised

    if not os.environ.get("WANDB_API_KEY"):
        raise TracingError(
            f"tracing to {config.target} is enabled but WANDB_API_KEY is not set. "
            "It lives in Infisical /dev/AI and is bindable by this agent. Set "
            "CHIPSIM_TRACING=off to run untraced -- deliberately, and on the record"
        )

    try:
        import weave
    except ImportError as exc:
        raise TracingError(
            "tracing is enabled but `weave` is not installed; install the 'obs' "
            "extra, or set CHIPSIM_TRACING=off to run untraced"
        ) from exc

    try:
        weave.init(config.target)
    except Exception as exc:
        raise TracingError(
            f"could not initialise Weave at {config.target}: {exc}. Refusing to run "
            "untraced: a run that silently stops tracing leaves the owner watching a "
            "stale view and believing it is live"
        ) from exc

    _initialised = config.target
    return _initialised


def reset_tracing_for_tests() -> None:
    """Clear the one-process-one-project latch. Tests only."""
    global _initialised
    _initialised = None
