"""Shared fixtures.

The offline fixtures matter more than they look: every invariant test (split,
leakage, units) must run without the network so the suite is not flaky, while
the handful of tests that genuinely check *the real data* are marked `network`
and deselected by default (pyproject `addopts`), so the default suite is
hermetic and an offline machine skips them by selection rather than erroring on
a failed download. Opt into them with `-m network`.
"""

from __future__ import annotations

from datetime import date

import pytest

from chipsim_transport.corpus.ingest import (
    TASK_EFFLUX,
    TASK_PERMEABILITY,
    CompoundRecord,
)
from chipsim_transport.provenance import cited

RETRIEVED = date(2026, 12, 18)

#: Small, real, well-known SMILES with distinct Murcko scaffolds. These are
#: structure strings, not biological measurements -- the targets below are
#: arbitrary fixture values and never leave the test suite.
FIXTURE_SMILES: list[tuple[str, str]] = [
    ("benzene-ring", "c1ccccc1C(=O)O"),
    ("pyridine", "c1ccncc1C(=O)N"),
    ("naphthalene", "c1ccc2ccccc2c1O"),
    ("quinoline", "c1ccc2ncccc2c1"),
    ("indole", "c1ccc2[nH]ccc2c1"),
    ("ethanol-acyclic", "CCO"),
    ("butane-acyclic", "CCCC"),
    ("biphenyl", "c1ccc(-c2ccccc2)cc1"),
    ("furan", "c1ccoc1C"),
    ("thiophene", "c1ccsc1C"),
]


def make_record(
    compound_id: str,
    smiles: str,
    *,
    target: float = -6.0,
    task: str = TASK_PERMEABILITY,
    source: str = "Caco2_Wang",
) -> CompoundRecord:
    """Build a record with valid provenance. Targets are fixture values."""
    return CompoundRecord(
        compound_id=compound_id,
        smiles=smiles,
        source_id=compound_id,
        source=source,
        target=target,
        task=task,
        provenance=cited(
            source=f"TDC ADME(name={source!r})",
            quote=f"Drug_ID={compound_id!r}, Drug={smiles!r}, Y={target!r}",
            retrieved=RETRIEVED,
        ),
    )


@pytest.fixture
def permeability_records() -> list[CompoundRecord]:
    """Ten scaffold-distinct permeability records, offline."""
    return [
        make_record(cid, smi, target=-6.0 - (i % 5) * 0.4)
        for i, (cid, smi) in enumerate(FIXTURE_SMILES)
    ]


@pytest.fixture
def efflux_records() -> list[CompoundRecord]:
    """Ten binary-label efflux records, offline."""
    return [
        make_record(
            f"efflux-{cid}",
            smi,
            target=float(i % 2),
            task=TASK_EFFLUX,
            source="pgp_broccatelli",
        )
        for i, (cid, smi) in enumerate(FIXTURE_SMILES)
    ]


@pytest.fixture
def record_factory():
    """`make_record` as a fixture, for test modules that build their own corpus."""
    return make_record
