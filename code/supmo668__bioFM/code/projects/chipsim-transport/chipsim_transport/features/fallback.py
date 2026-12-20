"""R3 — the named non-LBM fallback arm: RDKit physicochemical descriptors.

This is the honest floor the LBM arm has to beat, so two things matter about it
beyond correctness.

**It gets no tuning the LBM arm does not also get.** The delta is supposed to
measure the arms' information content. If the baseline is hobbled, the delta
measures the attention paid to each arm instead, and a positive result means
nothing. The descriptor list below is fixed and conventional -- the quantities
anyone would reach for in a passive-permeability model (size, lipophilicity,
polar surface area, hydrogen bonding, flexibility) -- chosen before any score was
seen and not revised after.

**It is genuinely free.** CPU only, no network, no GPU, no spend. That is what
makes it available as a control on every trial and what makes a null result
cheap to establish.

A note on why these particular descriptors are the conventional ones: passive
transcellular permeability is, to first order, a partitioning problem. A molecule
has to leave water, cross a lipid bilayer and come back out. Lipophilicity
(MolLogP) governs the partitioning, polar surface area and hydrogen-bond counts
govern the desolvation penalty, and size and flexibility govern the diffusion
term. We are not claiming those are *sufficient* -- the whole experiment is
whether an LBM adds anything to them.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from chipsim_transport.features.base import (
    ARM_FALLBACK,
    FeatureBlock,
    FeatureError,
    distinct_compounds,
)

if TYPE_CHECKING:
    from collections.abc import Sequence

    from chipsim_transport.corpus.ingest import CompoundRecord

#: Fixed, named and ordered. Fixed because a descriptor list edited after seeing
#: a score is a hyperparameter tuned on the held-out set; ordered because the
#: column order is part of the cached feature contract.
DESCRIPTORS: tuple[str, ...] = (
    "MolWt",
    "MolLogP",
    "TPSA",
    "NumHDonors",
    "NumHAcceptors",
    "NumRotatableBonds",
    "RingCount",
    "NumAromaticRings",
    "FractionCSP3",
    "HeavyAtomCount",
    "LabuteASA",
    "MolMR",
    "NumHeteroatoms",
    "NHOHCount",
    "NOCount",
)


class FallbackArm:
    """RDKit physicochemical descriptors. Implements `FeatureArm`."""

    name = ARM_FALLBACK

    def __init__(self, descriptors: Sequence[str] = DESCRIPTORS) -> None:
        self.descriptors = tuple(descriptors)

    def featurize(self, records: Sequence[CompoundRecord]) -> FeatureBlock:
        """Compute descriptors for every distinct compound. Deterministic, CPU-only."""
        if not records:
            raise FeatureError("fallback arm was given no records")

        ids, smiles = distinct_compounds(records)
        funcs = self._resolve()
        rows = [[float(fn(self._mol(smi))) for fn in funcs] for smi in smiles]

        matrix = np.asarray(rows, dtype=float)
        if not np.isfinite(matrix).all():
            bad = int((~np.isfinite(matrix)).sum())
            raise FeatureError(
                f"fallback arm produced {bad} non-finite descriptor value(s). "
                "Silently imputing them would put an invented number into the "
                "baseline the whole delta is measured against"
            )

        return FeatureBlock(
            arm=self.name,
            compound_ids=ids,
            matrix=matrix,
            feature_names=self.descriptors,
        )

    def _resolve(self) -> list:
        from rdkit.Chem import Descriptors

        funcs = []
        for name in self.descriptors:
            fn = getattr(Descriptors, name, None)
            if fn is None:
                raise FeatureError(
                    f"rdkit {name!r} is not available in this build; the descriptor "
                    "list is part of the cached feature contract and cannot be "
                    "silently shortened"
                )
            funcs.append(fn)
        return funcs

    @staticmethod
    def _mol(smiles: str):
        from rdkit import Chem

        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise FeatureError(f"rdkit could not parse SMILES {smiles!r}")
        return mol
