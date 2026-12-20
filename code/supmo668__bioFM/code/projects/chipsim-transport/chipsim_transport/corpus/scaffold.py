"""R1 — Bemis-Murcko scaffold assignment.

The scaffold is the join key the held-out split is built on, so this module is
where leakage is either prevented or quietly introduced.

**Why rdkit is pinned.** Scaffold perception changes across rdkit releases. An
unpinned rdkit can repartition the split while every recorded metric and every
test stays green -- the result moves and nothing says so. `pyproject.toml` pins
`rdkit==2023.9.6`, which is both what PyTDC 0.4.17 allows and the version the
A&D's scaffold counts (450 / 682, 0 unparsable) were measured on.

**Unparsable SMILES are an error, not a skip.** Measured on this corpus, zero of
2128 SMILES fail to parse. A silent skip would therefore hide a real change in
the source rather than absorb a known imperfection, and a compound dropped from
the corpus but present in a feature matrix is a row-alignment bug waiting to
happen.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from collections.abc import Sequence

    from chipsim_transport.corpus.ingest import CompoundRecord


class ScaffoldError(ValueError):
    """A molecule could not be parsed or scaffolded."""


#: The scaffold of an acyclic molecule. A real class, not an error: an acyclic
#: compound has an empty Murcko scaffold, and grouping every such compound
#: together is the correct behaviour for a scaffold split. Named rather than
#: inlined so a caller can test for it without matching a string literal.
ACYCLIC = "<acyclic>"


def scaffold_for_smiles(smiles: str) -> str:
    """Return the Bemis-Murcko scaffold SMILES for `smiles`.

    An acyclic molecule has an empty Murcko scaffold. That is a real class, not
    an error, so it is returned as the sentinel `ACYCLIC` -- grouping every
    acyclic compound together is correct for a scaffold split, whereas mapping
    them all to `""` would silently merge them with a parse failure.
    """
    from rdkit import Chem

    # ty cannot see this member: rdkit.Chem.Scaffolds populates MurckoScaffold
    # dynamically, so static analysis reports it missing while the import works
    # at runtime (the scaffold tests exercise it). Narrow ignore, not a blanket one.
    from rdkit.Chem.Scaffolds import MurckoScaffold  # ty: ignore[missing-module-member]

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ScaffoldError(
            f"rdkit could not parse SMILES {smiles!r}. All 2128 corpus SMILES parsed "
            "when measured; a failure here means the source changed and the corpus "
            "must be re-checked rather than the row skipped"
        )

    core = MurckoScaffold.MurckoScaffoldSmiles(mol=mol)
    return core if core else ACYCLIC


def assign_scaffolds(records: Sequence[CompoundRecord]) -> list[CompoundRecord]:
    """Return `records` with `scaffold` filled."""
    return [r.with_scaffold(scaffold_for_smiles(r.smiles)) for r in records]
