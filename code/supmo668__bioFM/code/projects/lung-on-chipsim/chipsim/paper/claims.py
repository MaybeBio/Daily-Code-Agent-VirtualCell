"""The claims manifest: every quantity the manuscript reports, derived from a tracked file (U-001).

A :class:`Claim` holds one reported quantity with its value, the noun naming what it counts
(PVR §6.1: every count names its subject in the same sentence), the repository-relative file it
was derived from, and whether that value is ratified. Values are computed by the project's own
derivers (``chipsim.eval.provenance_block.label_counts``, ``chipsim.harmonize.roster``) at build
time; this module holds no literal biological value.

The snapshot counts (distinct canonical identities and rows) describe an untracked build output
whose digest sidecar is tracked. Their claim records ``derivation="pinned"`` with the sidecar and
the pinning test as its source, and is re-derived from the parquet when its bytes match the
sidecar (``derivation="derived"``). The manifest never invents a value for an absent artifact.
"""

from __future__ import annotations

import ast
import hashlib
import json
from dataclasses import asdict, dataclass, fields
from pathlib import Path
from typing import Literal

import pandas as pd

from chipsim.eval.provenance_block import label_counts, pgp_groups_usable
from chipsim.harmonize.roster import load_poc_roster
from chipsim.paper.ledgers import (
    BAR_MEASURED,
    REAUDIT_LEDGER,
    evidence_bar_rows,
)

Derivation = Literal["derived", "pinned"]

#: Manifest keys the manuscript may reference. Adding a key is a design change (A&D §3).
#: The six ``*_literature`` / ``*_regulatory`` keys are the revised scope of 2026-12-08
#: (decision card 85fa7539, approvals row 6): the literature-only result is reported beside the
#: combined one, and each verdict names its source class.
CLAIM_KEYS: tuple[str, ...] = (
    "roster_compounds",
    "roster_searched",
    "pgp_yes",
    "pgp_no",
    "pgp_unknown",
    "pgp_yes_literature",
    "pgp_no_literature",
    "pgp_unknown_literature",
    "pgp_yes_regulatory",
    "pgp_no_regulatory",
    "roster_measured_target_site",
    "roster_wrong_source_defects",
    "snapshot_distinct_identities",
    "snapshot_rows",
    "simulation_runs",
    "fit_runs",
    "evaluation_runs",
)

#: Project-relative inputs.
ROSTER = Path("configs/poc_compounds.yaml")
ADJUDICATION = Path("configs/pgp_adjudication.csv")
SNAPSHOT_PARQUET = Path("data/processed/drugbank_compounds.parquet")
SNAPSHOT_DIGEST = Path("data/processed/drugbank_compounds.sha256")
SNAPSHOT_PIN_TEST = Path("tests/test_published_snapshot_claims.py")
JOURNAL = Path("journal")

#: A verdict's source class, read from ``evidence_doi``: an FDA review is cited by its NDA id
#: (approvals row 6); anything else non-empty is a literature DOI.
REGULATORY_PREFIX = "FDA NDA"

#: The journal commands that would make a simulation, fit or evaluation run. None is registered
#: in ``chipsim.pipeline`` today; the counts are what the journal holds, whatever it holds.
RUN_COMMANDS: dict[str, frozenset[str]] = {
    "simulation_runs": frozenset({"simulate", "simulation", "run-simulation"}),
    "fit_runs": frozenset({"fit", "transport-fit", "calibrate"}),
    "evaluation_runs": frozenset({"evaluate", "evaluation", "eval"}),
}

SUBJECTS: dict[str, str] = {
    "roster_compounds": "compounds in the roster",
    "roster_searched": "compounds searched",
    "pgp_yes": "compounds adjudicated P-gp substrate",
    "pgp_no": "compounds adjudicated P-gp non-substrate",
    "pgp_unknown": "compounds adjudicated P-gp unknown",
    "pgp_yes_literature": "compounds adjudicated P-gp substrate from the literature alone",
    "pgp_no_literature": "compounds adjudicated P-gp non-substrate from the literature alone",
    "pgp_unknown_literature": "compounds adjudicated P-gp unknown from the literature alone",
    "pgp_yes_regulatory": "compounds adjudicated P-gp substrate on an FDA review document",
    "pgp_no_regulatory": "compounds adjudicated P-gp non-substrate on an FDA review document",
    "roster_measured_target_site": "roster rows resting on measured target-site exposure",
    "roster_wrong_source_defects": "roster rows retained as disclosed wrong-source defects",
    "snapshot_distinct_identities": "distinct canonical identities",
    "snapshot_rows": "rows",
    "simulation_runs": "simulation runs",
    "fit_runs": "fit runs",
    "evaluation_runs": "evaluation runs",
}

#: The singular of every subject, keyed by its plural: a count of one reads "1 compound ...",
#: not "1 compounds ..." (HACA-524). Keyed by subject, not by claim key, so the form follows the
#: noun the claim carries; :func:`chipsim.paper.render.format_count` refuses a count of one whose
#: subject has no entry here rather than print a plural.
SINGULAR_SUBJECTS: dict[str, str] = {
    "compounds in the roster": "compound in the roster",
    "compounds searched": "compound searched",
    "compounds adjudicated P-gp substrate": "compound adjudicated P-gp substrate",
    "compounds adjudicated P-gp non-substrate": "compound adjudicated P-gp non-substrate",
    "compounds adjudicated P-gp unknown": "compound adjudicated P-gp unknown",
    "compounds adjudicated P-gp substrate from the literature alone": (
        "compound adjudicated P-gp substrate from the literature alone"
    ),
    "compounds adjudicated P-gp non-substrate from the literature alone": (
        "compound adjudicated P-gp non-substrate from the literature alone"
    ),
    "compounds adjudicated P-gp unknown from the literature alone": (
        "compound adjudicated P-gp unknown from the literature alone"
    ),
    "compounds adjudicated P-gp substrate on an FDA review document": (
        "compound adjudicated P-gp substrate on an FDA review document"
    ),
    "compounds adjudicated P-gp non-substrate on an FDA review document": (
        "compound adjudicated P-gp non-substrate on an FDA review document"
    ),
    "roster rows resting on measured target-site exposure": (
        "roster row resting on measured target-site exposure"
    ),
    "roster rows retained as disclosed wrong-source defects": (
        "roster row retained as a disclosed wrong-source defect"
    ),
    "distinct canonical identities": "distinct canonical identity",
    "rows": "row",
    "simulation runs": "simulation run",
    "fit runs": "fit run",
    "evaluation runs": "evaluation run",
}


@dataclass(frozen=True)
class Claim:
    """One reported quantity."""

    key: str
    value: int
    subject: str
    source: str
    ratified: bool
    derivation: Derivation = "derived"


_FIELDS = tuple(f.name for f in fields(Claim))


@dataclass(frozen=True)
class ClaimsManifest:
    """The ordered set of claims, keyed by :attr:`Claim.key`."""

    claims: tuple[Claim, ...]

    def get(self, key: str) -> Claim:
        """Return the claim for ``key``; raise ``KeyError`` naming the key when absent."""
        for claim in self.claims:
            if claim.key == key:
                return claim
        raise KeyError(f"no claim {key!r} in the manifest")

    def values(self) -> dict[str, int]:
        """``key -> value`` for every claim."""
        return {c.key: c.value for c in self.claims}

    def to_json(self) -> str:
        """Serialise deterministically (sorted keys, fixed order, trailing newline)."""
        doc = {"claims": [asdict(c) for c in self.claims]}
        return json.dumps(doc, sort_keys=True, indent=2, ensure_ascii=True) + "\n"

    @classmethod
    def from_json(cls, text: str) -> ClaimsManifest:
        """Inverse of :meth:`to_json`; refuse an unknown key or a missing field.

        Every malformation, a wrong type included, is refused with ``ValueError``: the input is
        parsed text, and one refusal type keeps every caller's handling the same.
        """
        doc = json.loads(text)
        if not isinstance(doc, dict) or set(doc) != {"claims"}:
            raise ValueError("a claims manifest is an object with exactly one key, `claims`")
        if not isinstance(doc["claims"], list):
            raise ValueError("`claims` must be a list")  # noqa: TRY004
        out: list[Claim] = []
        seen: set[str] = set()
        for index, entry in enumerate(doc["claims"]):
            if not isinstance(entry, dict):
                raise ValueError(f"claim {index} is not an object")  # noqa: TRY004
            missing = sorted(set(_FIELDS) - set(entry))
            unknown = sorted(set(entry) - set(_FIELDS))
            if missing or unknown:
                raise ValueError(f"claim {index}: missing field(s) {missing}, unknown {unknown}")
            if entry["key"] not in CLAIM_KEYS:
                raise ValueError(f"claim {index}: unknown key {entry['key']!r}")
            if entry["key"] in seen:
                raise ValueError(f"claim {index}: duplicate key {entry['key']!r}")
            seen.add(entry["key"])
            value = entry["value"]
            if not isinstance(value, int) or isinstance(value, bool):
                raise ValueError(f"claim {entry['key']!r}: value must be an integer")  # noqa: TRY004
            if not isinstance(entry["ratified"], bool):
                raise ValueError(f"claim {entry['key']!r}: ratified must be a boolean")  # noqa: TRY004
            if entry["derivation"] not in ("derived", "pinned"):
                raise ValueError(f"claim {entry['key']!r}: unknown derivation")
            out.append(Claim(**entry))
        return cls(tuple(out))


def _repo_root(project_root: Path) -> Path:
    """The repository root above the module (``projects/<module>``)."""
    for parent in project_root.resolve().parents:
        if (parent / REAUDIT_LEDGER).is_file():
            return parent
    raise ValueError(f"{project_root}: no repository root above it holds {REAUDIT_LEDGER}")


def _module_constants(path: Path, names: tuple[str, ...]) -> dict[str, int]:
    """Integer module-level constants read from a tracked file's AST (never imported)."""
    tree = ast.parse(path.read_text(encoding="utf-8"))
    found: dict[str, int] = {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1:
            target = node.targets[0]
            if isinstance(target, ast.Name) and target.id in names:
                value = ast.literal_eval(node.value)
                if isinstance(value, int) and not isinstance(value, bool):
                    found[target.id] = value
    missing = sorted(set(names) - set(found))
    if missing:
        raise ValueError(f"{path}: integer constant(s) not found: {missing}")
    return found


def _snapshot_claims(project_root: Path) -> list[Claim]:
    digest_path = project_root / SNAPSHOT_DIGEST
    pin_path = project_root / SNAPSHOT_PIN_TEST
    if not digest_path.is_file():
        raise ValueError(f"{digest_path}: tracked snapshot digest is missing")
    expected = digest_path.read_text(encoding="utf-8").split()[0].strip().lower()
    pins = _module_constants(pin_path, ("PUBLISHED_ROWS", "PUBLISHED_DISTINCT_KEYS"))
    distinct, rows = pins["PUBLISHED_DISTINCT_KEYS"], pins["PUBLISHED_ROWS"]
    # The generated bytes never depend on the untracked snapshot: the claims are always the
    # pinned values. A present snapshot whose digest matches only cross-checks the pins.
    source = f"{SNAPSHOT_PIN_TEST} pinned against {SNAPSHOT_DIGEST}"
    derivation: Derivation = "pinned"
    parquet = project_root / SNAPSHOT_PARQUET
    if parquet.is_file() and hashlib.sha256(parquet.read_bytes()).hexdigest() == expected:
        frame = pd.read_parquet(parquet, columns=["canonical_inchikey"])
        measured = (int(frame["canonical_inchikey"].nunique(dropna=False)), len(frame))
        if measured != (distinct, rows):
            raise ValueError(
                f"{parquet}: snapshot (distinct, rows) = {measured} disagree with the pins "
                f"{(distinct, rows)} in {SNAPSHOT_PIN_TEST}"
            )
    return [
        Claim(
            "snapshot_distinct_identities",
            distinct,
            SUBJECTS["snapshot_distinct_identities"],
            source,
            True,
            derivation,
        ),
        Claim("snapshot_rows", rows, SUBJECTS["snapshot_rows"], source, True, derivation),
    ]


def count_runs(journal: Path) -> dict[str, int]:
    """Simulation, fit and evaluation run records in the run journal, by their ``command``.

    The journal directory must exist (it is tracked by ``.gitkeep``); a missing root fails rather
    than reading as zero. A run record without a readable manifest fails too.
    """
    if not journal.is_dir():
        raise ValueError(f"{journal}: run-journal root is missing; refusing to count it as zero")
    counts = dict.fromkeys(RUN_COMMANDS, 0)
    for manifest in sorted(journal.glob("*/manifest.json")):
        try:
            command = str(json.loads(manifest.read_text(encoding="utf-8")).get("command", ""))
        except (OSError, json.JSONDecodeError) as exc:
            raise ValueError(f"{manifest}: unreadable run record: {exc}") from exc
        for key, commands in RUN_COMMANDS.items():
            if command in commands:
                counts[key] += 1
    return counts


def adjudication_frame(project_root: Path) -> pd.DataFrame:
    """The tracked adjudication file, every cell a string (an empty cell stays empty)."""
    return pd.read_csv(project_root / ADJUDICATION, dtype=str, keep_default_na=False)


def source_class(evidence: str) -> str:
    """``"regulatory"`` for an FDA NDA id, ``"literature"`` for a DOI, ``"none"`` when empty."""
    evidence = evidence.strip()
    if not evidence:
        return "none"
    if evidence.startswith(REGULATORY_PREFIX):
        return "regulatory"
    return "literature"


def build_manifest(project_root: Path) -> ClaimsManifest:
    """Derive every claim in :data:`CLAIM_KEYS` from the tracked files under ``project_root``."""
    project_root = Path(project_root)
    repo_root = _repo_root(project_root)

    roster = load_poc_roster(project_root / ROSTER)
    frame = adjudication_frame(project_root)
    counts = label_counts(frame["adjudicated_label"])
    if pgp_groups_usable(counts) != (counts["yes"] > 0 and counts["no"] > 0):
        raise AssertionError("pgp_groups_usable disagrees with its own counts")
    classes = frame["evidence_doi"].map(source_class)
    settled = frame["adjudicated_label"].isin(["yes", "no"])
    if (settled & (classes == "none")).any():
        raise ValueError(f"{ADJUDICATION}: a yes/no verdict has no evidence source")
    regulatory = frame["adjudicated_label"].where(classes == "regulatory")
    reg_yes = int((regulatory == "yes").sum())
    reg_no = int((regulatory == "no").sum())
    searched = int((frame["adjudicated_label"].str.strip() != "").sum())

    reaudit = repo_root / REAUDIT_LEDGER
    bar_rows = evidence_bar_rows(reaudit, roster=list(roster["name"]))
    measured = sum(1 for r in bar_rows if r.bar == BAR_MEASURED)
    defects = sum(1 for r in bar_rows if r.defect)
    runs = count_runs(project_root / JOURNAL)

    adj = str(ADJUDICATION)
    ledger = (
        f"{REAUDIT_LEDGER} (count ruled at lung approvals row 102; disposition ruled 2026-11-07)"
    )
    values: dict[str, tuple[int, str, bool, Derivation]] = {
        "roster_compounds": (len(roster), str(ROSTER), True, "derived"),
        "roster_searched": (searched, adj, True, "derived"),
        "pgp_yes": (counts["yes"], adj, True, "derived"),
        "pgp_no": (counts["no"], adj, True, "derived"),
        "pgp_unknown": (counts["unknown"], adj, True, "derived"),
        "pgp_yes_literature": (counts["yes"] - reg_yes, adj, True, "derived"),
        "pgp_no_literature": (counts["no"] - reg_no, adj, True, "derived"),
        "pgp_unknown_literature": (counts["unknown"] + reg_yes + reg_no, adj, True, "derived"),
        "pgp_yes_regulatory": (reg_yes, adj, True, "derived"),
        "pgp_no_regulatory": (reg_no, adj, True, "derived"),
        "roster_measured_target_site": (measured, ledger, True, "derived"),
        "roster_wrong_source_defects": (defects, ledger, True, "derived"),
    }
    claims = [
        Claim(key, value, SUBJECTS[key], source, ratified, derivation)
        for key, (value, source, ratified, derivation) in values.items()
    ]
    claims.extend(_snapshot_claims(project_root))
    claims.extend(
        Claim(key, runs[key], SUBJECTS[key], f"{JOURNAL}/*/manifest.json", True, "derived")
        for key in RUN_COMMANDS
    )
    by_key = {c.key: c for c in claims}
    if set(by_key) != set(CLAIM_KEYS):
        raise AssertionError(f"manifest keys drifted from CLAIM_KEYS: {sorted(by_key)}")
    return ClaimsManifest(tuple(by_key[k] for k in CLAIM_KEYS))


def write_manifest(manifest: ClaimsManifest, path: Path) -> Path:
    """Write ``manifest.to_json()`` to ``path`` and return it."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(manifest.to_json(), encoding="utf-8", newline="\n")
    return path
