"""R1/R5/R7 — the provenance-tagged environment configuration (A&D §2.2).

`EnvConfig` composes the three landed config files (D-5): `env.yaml` (the new
ensemble/episode/Weave knobs), `barrier.yaml` (sandbox geometry, S6) and
`panel.yaml` (the LBM panel, D-5). Every numeric field keeps its provenance
(S8), like `BarrierParams`, so a bare numeric with no provenance is refused.

`config_digest` is the content-addressed view the `@stage` seam checkpoints
against (S1): two configs built from equal inputs share a digest, and a change
to *any* field -- `anchor_seeds` and `subsample` included -- changes it, so a
config change invalidates every downstream key and R5 replay stays exact.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass, field
from datetime import date
from pathlib import Path
from typing import TYPE_CHECKING

from chipsim_transport.env.outcome import EnvError
from chipsim_transport.features.panel import load_panel
from chipsim_transport.provenance import Kind, Provenance, ProvenanceError
from chipsim_transport.sandbox.barrier import load_barrier

if TYPE_CHECKING:
    from collections.abc import Callable, Mapping

    from chipsim_transport.features.panel import Panel
    from chipsim_transport.sandbox.barrier import BarrierParams

#: env.yaml numeric fields, each carrying a `{value, provenance}` block (S8).
#: `anchor_seeds` is a list; the rest are scalars.
_NUMERIC_FIELDS = (
    "seed",
    "ensemble_size",
    "subsample",
    "max_features",
    "dose_uM",
    "duration_s",
    "dt_s",
    "anchor_seeds",
)
#: Minimum pinned eval seeds for the frozen-anchor delta (M8, A&D §A5).
MIN_ANCHOR_SEEDS = 5


@dataclass(frozen=True)
class EnvConfig:
    """The full environment configuration; frozen so a run cannot edit it mid-flight."""

    # The A&D §2.2 field list, in order — the normative interface contract the
    # sealed suite is authored against. The constructor is exactly these fields.
    barrier: BarrierParams
    panel: Panel
    surrogate_model: str
    seed: int
    ensemble_size: int
    subsample: float
    anchor_seeds: tuple[int, ...]
    dose_uM: float
    duration_s: float
    dt_s: float
    limitation: str
    weave_project: str
    # Non-§2.2 extras, both optional so a construction from the §2.2 fields alone
    # succeeds. `max_features` is a §2.4 *fit-time* parameter (not a config/§2.6
    # field); its default (None) preserves the predecessor's single-model
    # behaviour. `provenance` is populated by `build()` from the YAML (S8); a
    # directly-constructed config (e.g. a test fixture) carries none.
    max_features: float | str | None = None
    provenance: Mapping[str, Provenance] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if self.ensemble_size < 2:
            raise EnvError(
                f"ensemble_size must be >= 2 (a between-member SD needs two members), "
                f"got {self.ensemble_size}"
            )
        if len(self.anchor_seeds) < MIN_ANCHOR_SEEDS:
            raise EnvError(
                f"anchor_seeds must pin >= {MIN_ANCHOR_SEEDS} seeds (M8), got "
                f"{len(self.anchor_seeds)}: {self.anchor_seeds}"
            )
        if len(set(self.anchor_seeds)) != len(self.anchor_seeds):
            raise EnvError(f"anchor_seeds must be distinct, got {self.anchor_seeds}")
        if not 0.0 < self.subsample <= 1.0:
            raise EnvError(f"subsample must be in (0, 1], got {self.subsample}")
        if self.dose_uM <= 0 or self.duration_s <= 0 or self.dt_s <= 0:
            raise EnvError(
                f"dose_uM, duration_s and dt_s must be positive, got "
                f"{self.dose_uM}, {self.duration_s}, {self.dt_s}"
            )
        if not self.limitation or not self.limitation.strip():
            raise EnvError(
                "the env limitation is empty: the intestinal->lung gap is on every "
                "result surface (R2), so a config cannot omit it"
            )
        if self.surrogate_model not in ("gbt", "linear"):
            raise EnvError(
                f"surrogate_model must be 'gbt' or 'linear', got {self.surrogate_model!r}"
            )
        # S8 — every numeric field keeps its provenance. A config loaded from the
        # YAML carries a full provenance map (populated by `build()`); the "bare
        # numeric is refused" gate lives in `build()` at ingestion. A
        # directly-constructed config (a test fixture, A&D §2.2) carries no
        # provenance and is allowed; but a partial map -- some fields attributed,
        # some not -- is a bug, so a non-empty map must cover every numeric field.
        if self.provenance:
            missing = [f for f in _NUMERIC_FIELDS if f not in self.provenance]
            if missing:
                raise ProvenanceError(
                    f"env config numeric field(s) {missing} have no provenance. Every "
                    "number a reader uses to interpret a result declares where it came "
                    "from -- assumed with a stated width"
                )

    def key(self) -> dict:
        """The content-addressed config view the `@stage` seam checkpoints on (S1).

        Includes every field that changes a downstream number, so a change to any
        of them invalidates the checkpoint. The panel enters as its genes and
        per-member sequence checksums (not the sequences themselves), and the
        barrier as its three geometry numbers.
        """
        return {
            "surrogate_model": self.surrogate_model,
            "seed": self.seed,
            "ensemble_size": self.ensemble_size,
            "subsample": self.subsample,
            "max_features": self.max_features,
            "anchor_seeds": list(self.anchor_seeds),
            "dose_uM": self.dose_uM,
            "duration_s": self.duration_s,
            "dt_s": self.dt_s,
            "limitation": self.limitation,
            "weave_project": self.weave_project,
            "barrier": {
                "area_cm2": self.barrier.area_cm2,
                "volume_apical_ml": self.barrier.volume_apical_ml,
                "volume_basolateral_ml": self.barrier.volume_basolateral_ml,
            },
            "panel": [
                {"gene": m.gene, "accession": m.accession, "checksum": m.checksum}
                for m in self.panel.members
            ],
        }

    @property
    def config_digest(self) -> str:
        """sha256 of the config view (S1). Equal inputs -> equal digest."""
        blob = json.dumps(self.key(), sort_keys=True, separators=(",", ":"))
        return hashlib.sha256(blob.encode("utf-8")).hexdigest()[:16]

    @classmethod
    def build(
        cls,
        *,
        module_root: Path,
        overrides: Mapping[str, object] | None = None,
        fetch: Callable[[str], str] | None = None,
        retrieved: date | None = None,
    ) -> EnvConfig:
        """Load env.yaml + barrier.yaml + panel.yaml into an `EnvConfig`.

        Args:
            module_root: the module directory holding `configs/`.
            overrides: per-run overrides for any env.yaml field (e.g. `seed`).
            fetch: panel sequence resolver, injected so a build can run offline
                (the LBM panel; the fallback arm never needs it). Defaults to the
                UniProt HTTP fetch.

        Raises:
            EnvError / ProvenanceError: a malformed or unattributed config.
        """
        import yaml

        module_root = Path(module_root)
        configs = module_root / "configs"
        raw = yaml.safe_load((configs / "env.yaml").read_text(encoding="utf-8")) or {}
        overrides = dict(overrides or {})

        values: dict[str, object] = {}
        prov: dict[str, Provenance] = {}
        for name in _NUMERIC_FIELDS:
            if name not in raw:
                raise EnvError(f"env.yaml is missing the {name!r} field")
            entry = raw[name]
            if not isinstance(entry, dict) or "value" not in entry:
                raise ProvenanceError(
                    f"env.yaml field {name!r} must be a {{value, provenance}} block; a "
                    "bare numeric with no provenance is refused"
                )
            values[name] = entry["value"]
            prov[name] = _provenance(entry.get("provenance") or {}, where=f"env.yaml:{name}")

        # Overrides apply after parsing; an overridden field keeps the file's
        # provenance (the run records which value produced a result via the digest).
        for name, value in overrides.items():
            if name in values:
                values[name] = value

        barrier = load_barrier(configs / "barrier.yaml")
        panel = load_panel(configs / "panel.yaml", fetch=fetch, retrieved=retrieved)

        anchor_seeds = tuple(int(s) for s in values["anchor_seeds"])  # type: ignore[arg-type]

        return cls(
            barrier=barrier,
            panel=panel,
            surrogate_model=str(
                overrides.get("surrogate_model", raw.get("surrogate_model", "gbt"))
            ),
            seed=int(values["seed"]),  # type: ignore[call-overload]
            ensemble_size=int(values["ensemble_size"]),  # type: ignore[call-overload]
            subsample=float(values["subsample"]),  # type: ignore[arg-type]
            max_features=values["max_features"],  # type: ignore[arg-type]
            anchor_seeds=anchor_seeds,
            dose_uM=float(values["dose_uM"]),  # type: ignore[arg-type]
            duration_s=float(values["duration_s"]),  # type: ignore[arg-type]
            dt_s=float(values["dt_s"]),  # type: ignore[arg-type]
            limitation=str(overrides.get("limitation", raw.get("limitation", ""))),
            weave_project=str(
                overrides.get("weave_project", raw.get("weave_project", "organ-chip-sim"))
            ),
            provenance=prov,
        )


def _provenance(raw: Mapping[str, object], *, where: str) -> Provenance:
    """Parse one `{kind, source, width|quote, retrieved}` block (mirrors barrier.yaml)."""
    if not raw:
        raise ProvenanceError(f"{where} has no provenance block")
    kind = Kind(str(raw["kind"]))
    retrieved = raw.get("retrieved")
    return Provenance(
        kind=kind,
        source=str(raw.get("source", "")),
        quote=str(raw["quote"]) if raw.get("quote") is not None else None,
        width=str(raw["width"]) if raw.get("width") is not None else None,
        retrieved=date.fromisoformat(str(retrieved)) if retrieved else None,
    )
