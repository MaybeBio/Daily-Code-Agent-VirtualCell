"""Barrier geometry for the transport sandbox, with provenance on every number.

A Transwell area or well volume is an **experimental setup number**. The standing
constraint is that no coding agent writes a biological number, and while a well
volume is not biology exactly, it is a measured property of an apparatus that a
reader will use to interpret a result. The honest treatment is the same one:
whoever supplies it declares whether it is `cited` (from a protocol or a
manufacturer's spec), `derived`, or `assumed` (a plausible stand-in, with its
width stated).

So `BarrierParams` refuses to exist without a provenance entry for each of its
numeric fields. The config file carries them; the dataclass enforces them.
"""

from __future__ import annotations

from dataclasses import dataclass, fields
from datetime import date
from pathlib import Path
from typing import TYPE_CHECKING

from chipsim_transport.provenance import Kind, Provenance, ProvenanceError

if TYPE_CHECKING:
    from collections.abc import Mapping

#: The numeric fields that each need a provenance entry.
NUMERIC_FIELDS = ("area_cm2", "volume_apical_ml", "volume_basolateral_ml")


@dataclass(frozen=True)
class BarrierParams:
    """Two-compartment Transwell geometry."""

    area_cm2: float
    volume_apical_ml: float
    volume_basolateral_ml: float
    provenance: Mapping[str, Provenance]

    def __post_init__(self) -> None:
        for name in NUMERIC_FIELDS:
            value = getattr(self, name)
            if value <= 0:
                raise ValueError(f"barrier parameter {name} must be positive, got {value}")
            if name not in self.provenance:
                raise ProvenanceError(
                    f"barrier parameter {name!r} has no provenance. Every number a "
                    "reader will use to interpret a result declares where it came "
                    "from -- cited, derived or assumed with a stated width"
                )

        extra = set(self.provenance) - {f.name for f in fields(self)}
        if extra:
            raise ProvenanceError(f"provenance given for unknown barrier field(s): {sorted(extra)}")


def load_barrier(path: Path) -> BarrierParams:
    """Load barrier geometry from YAML.

    Expected shape::

        area_cm2:
          value: 1.12
          provenance: {kind: assumed, source: "...", width: "..."}
    """
    import yaml

    with Path(path).open(encoding="utf-8") as fh:
        raw = yaml.safe_load(fh) or {}

    values: dict[str, float] = {}
    prov: dict[str, Provenance] = {}
    for name in NUMERIC_FIELDS:
        if name not in raw:
            raise ProvenanceError(f"barrier config {path} is missing {name!r}")
        entry = raw[name]
        values[name] = float(entry["value"])
        prov[name] = _provenance(entry.get("provenance") or {}, where=f"{path}:{name}")

    return BarrierParams(**values, provenance=prov)


def _provenance(raw: Mapping[str, object], *, where: str) -> Provenance:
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
