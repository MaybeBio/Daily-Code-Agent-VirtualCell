"""The spend guard — `tools/spend check --cap 300` around any Vertex leg.

Two decisions here are deliberately paranoid, and both are the kind that look
like over-engineering right up until the day they are the only thing standing
between a loop and a bill.

**An absent `tools/spend` is a refusal, not a pass.** The natural implementation
("if the tool isn't there, skip the check") means that the guard silently stops
guarding the moment the repo layout changes, is vendored, or is run from an
unexpected directory. "The guard isn't installed" must never resolve to "spend
freely"; if the guard cannot run, the leg does not run.

**There is no `force`, no `warn_only`, and no exception branch.** A spend guard
with an override is a spend guard that will be overridden -- usually at 2am by
someone who is confident this particular run is fine. The only way past this
check is to change the cap deliberately, in a diff.

The PVR's wording is "passing it halts and asks". Halting is this module's job.
Asking is the agent's, on the issue, and it is a separate act from spending.
"""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

DEFAULT_CAP_USD = 300.0

#: Board-approved and not a default: the $300 is a ceiling on escalation, not a
#: budget. Expected spend on the planned (molab-first) path is $0.
CAP_SOURCE = "PVR section 4, board-approved 2026-12-18 (approval log row 6)"


class SpendRefused(RuntimeError):
    """The spend guard refused, or could not be run at all."""


class SpendGuard:
    """Wraps `tools/spend check --cap <cap>`."""

    def __init__(
        self,
        repo_root: Path,
        *,
        cap_usd: float = DEFAULT_CAP_USD,
        timeout_s: float = 60.0,
    ) -> None:
        self.repo_root = Path(repo_root)
        self.cap_usd = cap_usd
        self.timeout_s = timeout_s

    @property
    def tool(self) -> Path:
        return self.repo_root / "tools" / "spend"

    def check(self, *, usd: float) -> None:
        """Raise `SpendRefused` unless `usd` of new spend is authorised.

        Args:
            usd: the spend about to be incurred, for the record.
        """
        if usd < 0:
            raise SpendRefused(f"negative spend {usd} makes no sense")

        if not self.tool.is_file():
            raise SpendRefused(
                f"spend guard not found at {self.tool}. Refusing the leg: an absent "
                "guard means the spend is unchecked, and 'the guard is not installed' "
                "must never mean 'spend freely'"
            )
        if not shutil.which(str(self.tool)) and not self._executable():
            raise SpendRefused(f"spend guard at {self.tool} is not executable")

        # The documented invocation (A&D §7 / §A2) is `tools/spend check --cap
        # 300`: an integer, no trailing `.0`. The cap is a float internally, so
        # render an integral value without the decimal and keep the fraction
        # only when the cap genuinely has one.
        cap_arg = f"{self.cap_usd:.0f}" if float(self.cap_usd).is_integer() else f"{self.cap_usd}"

        try:
            proc = subprocess.run(
                [str(self.tool), "check", "--cap", cap_arg],
                cwd=self.repo_root,
                capture_output=True,
                text=True,
                timeout=self.timeout_s,
                check=False,
            )
        except (OSError, subprocess.SubprocessError) as exc:
            raise SpendRefused(
                f"could not run the spend guard ({exc}). Refusing the leg rather than "
                "proceeding unchecked"
            ) from exc

        if proc.returncode != 0:
            raise SpendRefused(
                f"spend guard refused (exit {proc.returncode}) for ${usd:.2f} against a "
                f"${self.cap_usd:.2f} cap [{CAP_SOURCE}].\n"
                f"stdout: {proc.stdout.strip()}\nstderr: {proc.stderr.strip()}\n"
                "The leg halts here. Escalating past the cap is outside the envelope "
                "and is the board's decision, not this process's"
            )

    def _executable(self) -> bool:
        import os

        return os.access(self.tool, os.X_OK)
