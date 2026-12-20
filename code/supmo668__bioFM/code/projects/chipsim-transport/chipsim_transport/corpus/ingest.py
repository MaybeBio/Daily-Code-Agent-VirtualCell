"""R1 — ingest the two public TDC Caco-2 sets with per-source provenance.

Two decisions here are load-bearing and easy to get wrong later:

1. **Nothing is transformed on ingest.** The `Caco2_Wang` target arrives as the
   source gives it. Measured 2026-12-18 (A&D M-1): 910 rows with `Y` in
   [-7.76, -3.51], which is already log10(Papp / cm.s-1) -- Caco-2 permeability
   is of order 1e-6 cm/s, so log10 lands near -6. Applying "a log transform" to
   an already-logged column is the classic unit defect, and it is invisible: the
   model still fits, the metrics still look plausible, and every number is wrong.
   `assert_target_units` (T4) is the tripwire if TDC ever changes the column.

2. **The provenance quote is the verbatim source row.** For a dataset record the
   honest, checkable quote is what the loader actually returned, not a sentence
   about it. A reviewer can re-run the loader and compare.

3. **Chemical identity is the canonical SMILES, never TDC's `Drug_ID`.** This
   was found by the split's own leakage guard rather than reasoned about in
   advance, and the measurement is worth recording because every part of it is
   a trap (measured 2026-12-18):

   * `Drug_ID` is **not unique within a set**. `Caco2_Wang` has 910 rows but only
     831 distinct `Drug_ID`s -- the id `'2'` appears 5 times, and `'-'` is an id.
     Keying on it silently merges unrelated compounds.
   * `Drug_ID` is **not consistent across sets**. The two sets share 57 `Drug_ID`
     values but only 41 molecules, so roughly 16 ids name a *different* molecule
     in each set. Keying on it merges two different compounds into one.
   * Conversely those 41 genuinely shared molecules **must** land in the same
     fold, or the efflux task trains on a molecule the permeability task is
     held out on.

   Canonical SMILES fixes all three at once. It also explains the PVR's open
   question "906/910": 910 rows, 906 distinct molecules (4 replicate pairs);
   `pgp_broccatelli` likewise has 1218 rows over 1212 molecules.

   Replicate rows are **kept, not averaged**. Averaging would mint a new number
   that no source states; keeping them is honest, and leakage is closed anyway
   because the split allocates by `compound_id`, so replicates cannot straddle
   folds.

The dataset name for the efflux set is `pgp_broccatelli`, NOT `Pgp` (A&D M-2):
PyTDC 0.4.x raises `ValueError: ('pgp', 'does not match to available values')`
for the latter.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from datetime import date
from pathlib import Path
from typing import TYPE_CHECKING

from chipsim_transport.provenance import Provenance, cited

if TYPE_CHECKING:
    from collections.abc import Callable, Sequence

    from pandas import DataFrame

    Loader = Callable[[str, Path], DataFrame]


class CorpusError(RuntimeError):
    """The corpus could not be built as specified."""


#: Task labels. The two sets measure different things and are scored with
#: different metrics, so the task travels with the record.
TASK_PERMEABILITY = "permeability"
TASK_EFFLUX = "efflux"


@dataclass(frozen=True)
class SourceSpec:
    """One public dataset, and what it means."""

    tdc_name: str
    task: str
    description: str
    licence: str


#: The two sets the PVR fixes. Corpus expansion beyond these is explicitly out of
#: scope ("corpus expansion beyond the two TDC sets" stops and asks), so this
#: mapping is the whole authorised corpus.
SOURCES: dict[str, SourceSpec] = {
    "Caco2_Wang": SourceSpec(
        tdc_name="Caco2_Wang",
        task=TASK_PERMEABILITY,
        description="Caco-2 apparent passive permeability, log10(Papp / cm.s-1)",
        licence="CC BY 4.0",
    ),
    "pgp_broccatelli": SourceSpec(
        tdc_name="pgp_broccatelli",
        task=TASK_EFFLUX,
        description="P-glycoprotein (ABCB1) efflux inhibition, binary",
        licence="CC BY 4.0",
    ),
}


@dataclass(frozen=True)
class CompoundRecord:
    """One measurement of one compound from one source.

    Note the identity split between `compound_id` and `source_id`. It is not
    cosmetic -- see `canonical_id` and the module docstring.
    """

    compound_id: str
    """Chemical identity: the rdkit canonical SMILES. This is the key the split,
    the feature cache and every join use."""

    smiles: str
    """Canonical SMILES. Equal to `compound_id`; kept as its own field because
    "the identity" and "the structure to featurize" are different concepts that
    only happen to coincide."""

    source_id: str
    """The raw TDC `Drug_ID`. Provenance only -- it is NOT unique and must never
    be used as a key."""

    source: str
    target: float
    task: str
    provenance: Provenance
    scaffold: str | None = None
    """Filled by `chipsim_transport.corpus.scaffold`; None until then."""

    def with_scaffold(self, scaffold: str) -> CompoundRecord:
        """Return a copy carrying its Bemis-Murcko scaffold."""
        return replace(self, scaffold=scaffold)


def load_corpus(
    sources: Sequence[str],
    cache_dir: Path,
    *,
    retrieved: date | None = None,
    loader: Loader | None = None,
) -> list[CompoundRecord]:
    """Load the named TDC sets into `CompoundRecord`s.

    Args:
        sources: keys of `SOURCES`.
        cache_dir: where PyTDC puts its downloaded files.
        retrieved: retrieval date recorded in each record's provenance.
        loader: AM-4 (gap 1) — the offline seam, mirroring `load_panel(fetch=)`.
            Called once per source as `loader(spec.tdc_name, cache_dir)`, it
            returns a DataFrame with at least the columns `Drug_ID`, `Drug`,
            `Y`. Defaults to the PyTDC call, so the production path is
            unchanged. The seam changes WHERE THE ROWS COME FROM AND NOTHING
            ELSE: a record built from an injected loader carries exactly the
            same `cited` provenance as one built from the network, so R1 is
            testable offline. Refusals (unknown source, missing column, zero
            rows) are identical on both paths.

    Raises:
        CorpusError: an unknown source name, or a set that loaded empty.
    """
    unknown = [s for s in sources if s not in SOURCES]
    if unknown:
        raise CorpusError(
            f"unknown source(s) {unknown}; the PVR authorises only {sorted(SOURCES)} "
            "and corpus expansion beyond them is out of scope"
        )

    retrieved = retrieved or date.today()
    cache_dir.mkdir(parents=True, exist_ok=True)
    fetch = loader or _fetch

    records: list[CompoundRecord] = []
    for key in sources:
        records.extend(_load_one(SOURCES[key], cache_dir, retrieved, fetch))
    return records


def _load_one(
    spec: SourceSpec, cache_dir: Path, retrieved: date, loader: Loader
) -> list[CompoundRecord]:
    frame = loader(spec.tdc_name, cache_dir)

    missing = {"Drug_ID", "Drug", "Y"} - set(frame.columns)
    if missing:
        raise CorpusError(
            f"TDC set {spec.tdc_name!r} is missing column(s) {sorted(missing)}; "
            "the loader's schema changed and the ingest must be re-checked"
        )
    if frame.empty:
        raise CorpusError(f"TDC set {spec.tdc_name!r} loaded zero rows")

    source_label = f"TDC ADME(name={spec.tdc_name!r})"
    records: list[CompoundRecord] = []
    # Explicit column access rather than itertuples(): it is robust to extra
    # columns and to column names that are not valid identifiers, and it does
    # not depend on a namedtuple shape a type-checker cannot see through a seam.
    for drug_id_raw, smiles_raw, y_raw in zip(
        frame["Drug_ID"], frame["Drug"], frame["Y"], strict=True
    ):
        drug_id = str(drug_id_raw)
        raw_smiles = str(smiles_raw)
        # The value is carried across untouched. See the module docstring.
        target = float(y_raw)
        records.append(
            CompoundRecord(
                compound_id=canonical_id(raw_smiles),
                smiles=canonical_id(raw_smiles),
                source_id=drug_id,
                source=spec.tdc_name,
                target=target,
                task=spec.task,
                # The verbatim row IS the quote: re-running the loader reproduces
                # it. Note the quote records the RAW smiles, not the canonical
                # one -- the quote must match what the source actually says.
                provenance=cited(
                    source=source_label,
                    quote=f"Drug_ID={drug_id!r}, Drug={raw_smiles!r}, Y={target!r}",
                    retrieved=retrieved,
                ),
            )
        )
    return records


def canonical_id(smiles: str) -> str:
    """Return the rdkit canonical SMILES, the corpus's chemical identity.

    Raises:
        CorpusError: the SMILES does not parse. Not skipped: all 2128 corpus
            SMILES parsed when measured, so a failure means the source changed.
    """
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise CorpusError(
            f"rdkit could not parse SMILES {smiles!r}; the corpus cannot assign it an "
            "identity, and dropping it would misalign every downstream feature matrix"
        )
    return Chem.MolToSmiles(mol)


def _fetch(tdc_name: str, cache_dir: Path):
    """Call the PyTDC loader. Isolated so tests can monkeypatch one seam."""
    try:
        from tdc.single_pred import ADME
    except ImportError as exc:  # pragma: no cover - dependency is pinned
        raise CorpusError(
            "PyTDC is not importable. It is pinned to 0.4.17 with setuptools<81; "
            "see pyproject.toml for why both pins are load-bearing"
        ) from exc

    return ADME(name=tdc_name, path=str(cache_dir)).get_data()
