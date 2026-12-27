"""Synthetic prediction artifacts for exercising the Phase 6A registry and loader.

Every artifact these builders write is **invented**: the gene symbols are real symbols but
the predictions are not CellGemma output, the abstracts of the world have nothing to say
about them, and no scientific claim may rest on them. Each manifest therefore carries
``synthetic: true`` and a ``synthetic_note``, the manifest schema refuses a synthetic
artifact that does not explain itself, and `load_artifact` prefixes the prediction source
with ``SYNTHETIC FIXTURE:`` and puts the same warning in the context notes.

Nothing here is committed as data. The builders write into a caller-supplied directory --
in practice a pytest ``tmp_path`` -- so a synthetic ``.npy`` never sits in the repository
where it could be mistaken for the reference run. The application can select a registered
artifact, but a synthetic one only under an explicit local opt-in, it is labelled a fixture
wherever it appears, and the execution path refuses to generate a report from one.

Every artifact this script writes is marked synthetic, and ``main`` checks that before it
prints a path. Valid artifacts that are deliberately *not* marked synthetic -- stand-ins for
somebody's genuinely imported prediction -- are test infrastructure, not fixtures, and live
in ``tests/imported_doubles.py``; no invocation of this script can produce one.

Run it to inspect a fixture:

    python scripts/phase6a_fixtures.py /tmp/fixtures --name drug_perturbation
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src.pipelines.prediction_artifacts import MANIFEST_NAME, MANIFEST_SCHEMA  # noqa: E402

CREATED = "2026-12-17T00:00:00Z"
GENES = ("HBZ", "HBG1", "GATA1", "WDR43", "NOP56", "RPL5", "TP53", "CDKN1A")
#: The same signed prediction, used by two fixtures with different biology. The point of
#: those two is that identical numbers must not produce one identity.
SHARED_TOKENS = (
    ("HBZ", "up"),
    ("HBG1", "up"),
    ("GATA1", "up"),
    ("WDR43", "down"),
    ("NOP56", "down"),
)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _tokens(pairs) -> list[dict]:
    return [
        {"symbol": symbol, "direction": direction, "rank": i}
        for i, (symbol, direction) in enumerate(pairs, start=1)
    ]


def _write_arrays(folder: Path, *, values: np.ndarray, baseline: np.ndarray | None) -> list[dict]:
    """Gene names as fixed-width strings, never an object array: an object ``.npy`` needs
    pickling to load, and the loader refuses pickling for imported artifacts."""
    files = []
    genes_path = folder / "genes.npy"
    np.save(genes_path, np.array(GENES, dtype="<U16"))
    files.append({"role": "genes", "path": "genes.npy", "sha256": _sha256(genes_path)})
    values_path = folder / "decoded_values.npy"
    np.save(values_path, values.astype("float32"))
    files.append(
        {"role": "decoded_values", "path": "decoded_values.npy", "sha256": _sha256(values_path)}
    )
    if baseline is not None:
        baseline_path = folder / "baseline.npy"
        np.save(baseline_path, baseline.astype("float32"))
        files.append({"role": "baseline", "path": "baseline.npy", "sha256": _sha256(baseline_path)})
    return files


def _manifest(folder: Path, data: dict) -> Path:
    (folder / MANIFEST_NAME).write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    return folder


def _base(prediction_id: str, note: str) -> dict:
    return {
        "manifest_schema": MANIFEST_SCHEMA,
        "prediction_id": prediction_id,
        "created_utc": CREATED,
        "synthetic": True,
        "synthetic_note": note,
        "model": {
            "name": "synthetic/test-model",
            "revision": "0" * 40,
            "decoding": "greedy",
            "generation_settings": {"max_new_tokens": 50},
        },
        "scientific_limitations": [
            "Synthetic fixture: the prediction is invented and supports no scientific claim."
        ],
    }


# --------------------------------------------------------------------------- builders


def genetic_perturbation(root: Path) -> Path:
    """A genetic knockdown with decoded values and a baseline: the reference shape."""
    folder = root / "genetic_perturbation"
    folder.mkdir(parents=True)
    values = np.array([1.4, 1.1, 0.8, -0.9, -1.3, 0.1, 0.0, 0.2])
    files = _write_arrays(folder, values=values, baseline=np.full(len(GENES), 0.05))
    data = _base("fixture-genetic-knockdown", "Invented genetic-knockdown prediction.")
    data.update(
        {
            "perturbation": {"kind": "genetic", "type": "CRISPRi knockdown", "target": "MYC"},
            "context": {
                "cell_line": "K562",
                "dataset": "synthetic fixture dataset",
                "control_cell_id": "0",
                "organism": "human",
                "notes": "Invented control cell.",
            },
            "decoder": {
                "name": "synthetic/test-decoder",
                "revision": "1" * 40,
                "files_sha256": {},
                "baseline_description": (
                    "Invented baseline: a flat 0.05 vector, not a dataset-wide mean shift."
                ),
            },
            "signed_tokens": _tokens(SHARED_TOKENS),
            "decoded_values_available": True,
            # Expression against an expression baseline: the one combination from which a
            # residual may be computed.
            "decoded_values_representation": "expression",
            "baseline_representation": "expression",
            "files": files,
            "source": {"operator": "scripts/phase6a_fixtures.py"},
            "metadata_not_recorded": [],
        }
    )
    return _manifest(folder, data)


def lfc_perturbation(root: Path) -> Path:
    """Decoded values declared as log2 fold change: they land in ``lfc`` and in
    ``top_abs_lfc``, and no baseline is subtracted from them."""
    folder = root / "lfc_perturbation"
    folder.mkdir(parents=True)
    values = np.array([1.4, 1.1, 0.8, -0.9, -1.3, 0.1, 0.0, 0.2])
    files = _write_arrays(folder, values=values, baseline=None)
    data = _base("fixture-lfc", "Invented log2 fold changes.")
    data.update(
        {
            "perturbation": {"kind": "genetic", "type": "CRISPRi knockdown", "target": "MYC"},
            "context": {
                "cell_line": "K562",
                "dataset": "synthetic fixture dataset",
                "control_cell_id": "2",
                "organism": "human",
                "notes": "",
            },
            "decoder": {
                "name": "synthetic/test-decoder",
                "revision": "1" * 40,
                "files_sha256": {},
                "baseline_description": "Invented: values are already fold changes.",
            },
            "signed_tokens": _tokens(SHARED_TOKENS),
            "decoded_values_available": True,
            "decoded_values_representation": "log2_fold_change",
            "files": files,
            "source": {"operator": "scripts/phase6a_fixtures.py"},
            "metadata_not_recorded": [],
        }
    )
    return _manifest(folder, data)


def expression_without_baseline(root: Path) -> Path:
    """Expression values with no baseline: an absolute level. No fold change, no residual,
    and nothing invented to fill either field."""
    folder = root / "expression_without_baseline"
    folder.mkdir(parents=True)
    values = np.array([5.1, 4.4, 3.9, 0.2, 0.1, 2.0, 1.0, 1.5])
    files = _write_arrays(folder, values=values, baseline=None)
    data = _base("fixture-expression-only", "Invented absolute expression values.")
    data.update(
        {
            "perturbation": {"kind": "genetic", "type": "CRISPRi knockdown", "target": "MYC"},
            "context": {
                "cell_line": "K562",
                "dataset": "synthetic fixture dataset",
                "control_cell_id": "5",
                "organism": "human",
                "notes": "",
            },
            "decoder": {
                "name": "synthetic/test-decoder",
                "revision": "1" * 40,
                "files_sha256": {},
                "baseline_description": "Invented: absolute levels, no reference recorded.",
            },
            "signed_tokens": _tokens(SHARED_TOKENS),
            "decoded_values_available": True,
            "decoded_values_representation": "expression",
            "files": files,
            "source": {"operator": "scripts/phase6a_fixtures.py"},
            "metadata_not_recorded": [],
        }
    )
    return _manifest(folder, data)


def byte_string_genes(root: Path) -> Path:
    """Gene names as ``|S`` bytes. ``str(b"HBZ")`` is ``"b'HBZ'"``, so a loader that does not
    decode them matches nothing and silently drops every magnitude."""
    folder = root / "byte_string_genes"
    folder.mkdir(parents=True)
    genes_path = folder / "genes.npy"
    np.save(genes_path, np.array([g.encode() for g in GENES], dtype="|S16"))
    values_path = folder / "decoded_values.npy"
    np.save(values_path, np.array([1.4, 1.1, 0.8, -0.9, -1.3, 0.1, 0.0, 0.2], dtype="float32"))
    data = _base("fixture-byte-genes", "Invented; gene names stored as bytes.")
    data.update(
        {
            "perturbation": {"kind": "genetic", "type": "CRISPRi knockdown", "target": "MYC"},
            "context": {
                "cell_line": "K562",
                "dataset": "synthetic fixture dataset",
                "control_cell_id": "0",
                "organism": "human",
                "notes": "",
            },
            "decoder": None,
            "signed_tokens": _tokens(SHARED_TOKENS),
            "decoded_values_available": True,
            "decoded_values_representation": "log2_fold_change",
            "files": [
                {"role": "genes", "path": "genes.npy", "sha256": _sha256(genes_path)},
                {
                    "role": "decoded_values",
                    "path": "decoded_values.npy",
                    "sha256": _sha256(values_path),
                },
            ],
            "source": {"operator": "scripts/phase6a_fixtures.py"},
            "metadata_not_recorded": ["baseline", "decoder"],
        }
    )
    return _manifest(folder, data)


def string_decoded_values(root: Path) -> Path:
    """A correctly checksummed ``.npy`` holding strings where numbers belong."""
    folder = root / "string_decoded_values"
    folder.mkdir(parents=True)
    genes_path = folder / "genes.npy"
    np.save(genes_path, np.array(GENES, dtype="<U16"))
    values_path = folder / "decoded_values.npy"
    np.save(values_path, np.array(["1.4"] * len(GENES), dtype="<U8"))
    data = _base("fixture-string-values", "Invented; decoded values deliberately strings.")
    data.update(
        {
            "perturbation": {"kind": "genetic", "type": "CRISPRi knockdown", "target": "MYC"},
            "context": {
                "cell_line": "K562",
                "dataset": "synthetic fixture dataset",
                "control_cell_id": "0",
                "organism": "human",
                "notes": "",
            },
            "decoder": None,
            "signed_tokens": _tokens(SHARED_TOKENS),
            "decoded_values_available": True,
            "decoded_values_representation": "log2_fold_change",
            "files": [
                {"role": "genes", "path": "genes.npy", "sha256": _sha256(genes_path)},
                {
                    "role": "decoded_values",
                    "path": "decoded_values.npy",
                    "sha256": _sha256(values_path),
                },
            ],
            "source": {"operator": "scripts/phase6a_fixtures.py"},
            "metadata_not_recorded": ["baseline", "decoder"],
        }
    )
    return _manifest(folder, data)


def two_dimensional_genes(root: Path) -> Path:
    """A correctly checksummed gene list of the wrong shape."""
    folder = root / "two_dimensional_genes"
    folder.mkdir(parents=True)
    genes_path = folder / "genes.npy"
    np.save(genes_path, np.array(GENES, dtype="<U16").reshape(2, 4))
    values_path = folder / "decoded_values.npy"
    np.save(values_path, np.zeros(len(GENES), dtype="float32"))
    data = _base("fixture-2d-genes", "Invented; gene list deliberately two-dimensional.")
    data.update(
        {
            "perturbation": {"kind": "genetic", "type": "CRISPRi knockdown", "target": "MYC"},
            "context": {
                "cell_line": "K562",
                "dataset": "synthetic fixture dataset",
                "control_cell_id": "0",
                "organism": "human",
                "notes": "",
            },
            "decoder": None,
            "signed_tokens": _tokens(SHARED_TOKENS),
            "decoded_values_available": True,
            "decoded_values_representation": "log2_fold_change",
            "files": [
                {"role": "genes", "path": "genes.npy", "sha256": _sha256(genes_path)},
                {
                    "role": "decoded_values",
                    "path": "decoded_values.npy",
                    "sha256": _sha256(values_path),
                },
            ],
            "source": {"operator": "scripts/phase6a_fixtures.py"},
            "metadata_not_recorded": ["baseline", "decoder"],
        }
    )
    return _manifest(folder, data)


def drug_perturbation(root: Path) -> Path:
    """A chemical perturbation with concentration, exposure and units -- fields the existing
    ``ExperimentContext`` has nowhere to put."""
    folder = root / "drug_perturbation"
    folder.mkdir(parents=True)
    values = np.array([0.2, 0.3, -0.1, -1.6, -1.2, 0.4, 1.9, 2.1])
    files = _write_arrays(folder, values=values, baseline=np.zeros(len(GENES)))
    data = _base("fixture-drug-exposure", "Invented small-molecule exposure.")
    data.update(
        {
            "perturbation": {
                "kind": "chemical",
                "type": "small-molecule inhibition",
                "target": "JQ1 (BRD4 inhibitor)",
                "drug_concentration": 0.5,
                "drug_concentration_units": "uM",
                "exposure_duration": 6.0,
                "exposure_duration_units": "hours",
            },
            "context": {
                "cell_line": "HepG2",
                "dataset": "synthetic fixture dataset",
                "control_cell_id": "DMSO-control-7",
                "organism": "human",
                "notes": "Invented vehicle control, named rather than indexed.",
            },
            "decoder": {
                "name": "synthetic/test-decoder-hepg2",
                "revision": "2" * 40,
                "files_sha256": {},
                "baseline_description": "Invented zero baseline.",
            },
            "signed_tokens": _tokens(
                [("TP53", "up"), ("CDKN1A", "up"), ("WDR43", "down"), ("NOP56", "down")]
            ),
            "decoded_values_available": True,
            "decoded_values_representation": "expression",
            "baseline_representation": "expression",
            "files": files,
            "source": {"operator": "scripts/phase6a_fixtures.py"},
            "metadata_not_recorded": [],
        }
    )
    return _manifest(folder, data)


def signed_tokens_only(root: Path) -> Path:
    """Declared signed-token-only: no decoded values anywhere, and none invented.

    Also the "missing optional metadata" fixture: no dataset, no decoder, no baseline, each
    named in ``metadata_not_recorded`` so the gap is stated rather than inferred.
    """
    folder = root / "signed_tokens_only"
    folder.mkdir(parents=True)
    data = _base("fixture-tokens-only", "Invented signed-token-only prediction.")
    data.update(
        {
            "perturbation": {"kind": "genetic", "type": "CRISPRa activation", "target": "GATA1"},
            "context": {
                "cell_line": "HUDEP-2",
                "dataset": None,
                "control_cell_id": "3",
                "organism": None,
                "notes": "",
            },
            "decoder": None,
            "signed_tokens": _tokens([("HBG1", "up"), ("HBZ", "up"), ("RPL5", "down")]),
            "decoded_values_available": False,
            "files": [],
            "source": {"operator": "scripts/phase6a_fixtures.py"},
            "metadata_not_recorded": ["baseline", "dataset", "decoder", "organism"],
        }
    )
    return _manifest(folder, data)


def other_cell_line_same_tokens(root: Path) -> Path:
    """The *same* signed prediction as ``genetic_perturbation``, in another cell line and
    control cell. Identical numbers, different biology: the identity must differ."""
    folder = root / "other_cell_line_same_tokens"
    folder.mkdir(parents=True)
    data = _base("fixture-same-tokens-other-context", "Invented; shares another fixture's tokens.")
    data.update(
        {
            "perturbation": {"kind": "genetic", "type": "CRISPRi knockdown", "target": "MYC"},
            "context": {
                "cell_line": "HepG2",
                "dataset": "synthetic fixture dataset",
                "control_cell_id": "4",
                "organism": "human",
                "notes": "Same tokens as the K562 fixture, different cell line and cell.",
            },
            "decoder": None,
            "signed_tokens": _tokens(SHARED_TOKENS),
            "decoded_values_available": False,
            "files": [],
            "source": {"operator": "scripts/phase6a_fixtures.py"},
            "metadata_not_recorded": ["baseline", "decoder"],
        }
    )
    return _manifest(folder, data)


def corrupted_checksum(root: Path) -> Path:
    """Valid manifest, edited array: the digest no longer matches."""
    folder = genetic_perturbation(root / "corrupted")
    values_path = folder / "decoded_values.npy"
    np.save(values_path, np.full(len(GENES), 9.9, dtype="float32"))
    return folder


def incompatible_dimensions(root: Path) -> Path:
    """Gene names and decoded values of different lengths."""
    folder = root / "incompatible_dimensions"
    folder.mkdir(parents=True)
    values = np.array([0.1, 0.2, 0.3])
    genes_path = folder / "genes.npy"
    np.save(genes_path, np.array(GENES, dtype="<U16"))
    values_path = folder / "decoded_values.npy"
    np.save(values_path, values.astype("float32"))
    data = _base("fixture-incompatible", "Invented; gene dimension deliberately wrong.")
    data.update(
        {
            "perturbation": {"kind": "genetic", "type": "CRISPRi knockdown", "target": "MYC"},
            "context": {
                "cell_line": "K562",
                "dataset": "synthetic fixture dataset",
                "control_cell_id": "0",
                "organism": "human",
                "notes": "",
            },
            "decoder": None,
            "signed_tokens": _tokens(SHARED_TOKENS),
            "decoded_values_available": True,
            "decoded_values_representation": "log2_fold_change",
            "files": [
                {"role": "genes", "path": "genes.npy", "sha256": _sha256(genes_path)},
                {
                    "role": "decoded_values",
                    "path": "decoded_values.npy",
                    "sha256": _sha256(values_path),
                },
            ],
            "source": {"operator": "scripts/phase6a_fixtures.py"},
            "metadata_not_recorded": ["baseline", "decoder"],
        }
    )
    return _manifest(folder, data)


def pickled_gene_array(root: Path) -> Path:
    """An object-dtype ``.npy``: loadable only with pickling, which executes code. The loader
    must refuse it rather than reach for ``allow_pickle=True``."""
    folder = root / "pickled_gene_array"
    folder.mkdir(parents=True)
    genes_path = folder / "genes.npy"
    np.save(genes_path, np.array(list(GENES), dtype=object), allow_pickle=True)
    values_path = folder / "decoded_values.npy"
    np.save(values_path, np.zeros(len(GENES), dtype="float32"))
    data = _base("fixture-pickled-genes", "Invented; gene array deliberately object-dtype.")
    data.update(
        {
            "perturbation": {"kind": "genetic", "type": "CRISPRi knockdown", "target": "MYC"},
            "context": {
                "cell_line": "K562",
                "dataset": "synthetic fixture dataset",
                "control_cell_id": "0",
                "organism": "human",
                "notes": "",
            },
            "decoder": None,
            "signed_tokens": _tokens(SHARED_TOKENS),
            "decoded_values_available": True,
            "decoded_values_representation": "log2_fold_change",
            "files": [
                {"role": "genes", "path": "genes.npy", "sha256": _sha256(genes_path)},
                {
                    "role": "decoded_values",
                    "path": "decoded_values.npy",
                    "sha256": _sha256(values_path),
                },
            ],
            "source": {"operator": "scripts/phase6a_fixtures.py"},
            "metadata_not_recorded": ["baseline", "decoder"],
        }
    )
    return _manifest(folder, data)


def escaping_path(root: Path) -> Path:
    """A manifest pointing outside the artifact. The checksum would even match."""
    folder = root / "escaping_path"
    folder.mkdir(parents=True)
    outside = root / "outside.npy"
    np.save(outside, np.zeros(len(GENES), dtype="float32"))
    genes_path = folder / "genes.npy"
    np.save(genes_path, np.array(GENES, dtype="<U16"))
    data = _base("fixture-escaping-path", "Invented; file path deliberately escapes.")
    data.update(
        {
            "perturbation": {"kind": "genetic", "type": "CRISPRi knockdown", "target": "MYC"},
            "context": {
                "cell_line": "K562",
                "dataset": "synthetic fixture dataset",
                "control_cell_id": "0",
                "organism": "human",
                "notes": "",
            },
            "decoder": None,
            "signed_tokens": _tokens(SHARED_TOKENS),
            "decoded_values_available": True,
            "decoded_values_representation": "log2_fold_change",
            "files": [
                {"role": "genes", "path": "genes.npy", "sha256": _sha256(genes_path)},
                {
                    "role": "decoded_values",
                    "path": "../outside.npy",
                    "sha256": _sha256(outside),
                },
            ],
            "source": {"operator": "scripts/phase6a_fixtures.py"},
            "metadata_not_recorded": ["baseline", "decoder"],
        }
    )
    return _manifest(folder, data)


def undeclared_missing_metadata(root: Path) -> Path:
    """A chemical perturbation with no concentration and no statement that none was
    recorded. A reader would infer one; the schema refuses instead."""
    folder = root / "undeclared_missing_metadata"
    folder.mkdir(parents=True)
    data = _base("fixture-undeclared-missing", "Invented; omission deliberately undeclared.")
    data.update(
        {
            "perturbation": {
                "kind": "chemical",
                "type": "small-molecule inhibition",
                "target": "JQ1",
            },
            "context": {
                "cell_line": "HepG2",
                "dataset": "synthetic fixture dataset",
                "control_cell_id": "1",
                "organism": "human",
                "notes": "",
            },
            "decoder": None,
            "signed_tokens": _tokens([("TP53", "up"), ("WDR43", "down")]),
            "decoded_values_available": False,
            "files": [],
            "source": {"operator": "scripts/phase6a_fixtures.py"},
            "metadata_not_recorded": ["baseline", "decoder"],
        }
    )
    return _manifest(folder, data)


def blank_cell_line(root: Path) -> Path:
    """A required identifier present but empty. An empty string is not a cell line."""
    folder = root / "blank_cell_line"
    folder.mkdir(parents=True)
    data = _base("fixture-blank-cell-line", "Invented; cell line deliberately blank.")
    data.update(
        {
            "perturbation": {"kind": "genetic", "type": "CRISPRi knockdown", "target": "MYC"},
            "context": {
                "cell_line": "   ",
                "dataset": "synthetic fixture dataset",
                "control_cell_id": "0",
                "organism": "human",
                "notes": "",
            },
            "decoder": None,
            "signed_tokens": _tokens([("HBZ", "up")]),
            "decoded_values_available": False,
            "files": [],
            "source": {"operator": "scripts/phase6a_fixtures.py"},
            "metadata_not_recorded": ["baseline", "decoder"],
        }
    )
    return _manifest(folder, data)


def undeclared_organism(root: Path) -> Path:
    """No organism and no statement that none was recorded."""
    folder = root / "undeclared_organism"
    folder.mkdir(parents=True)
    data = _base("fixture-undeclared-organism", "Invented; organism deliberately undeclared.")
    data.update(
        {
            "perturbation": {"kind": "genetic", "type": "CRISPRi knockdown", "target": "MYC"},
            "context": {
                "cell_line": "K562",
                "dataset": "synthetic fixture dataset",
                "control_cell_id": "0",
                "organism": None,
                "notes": "",
            },
            "decoder": None,
            "signed_tokens": _tokens([("HBZ", "up")]),
            "decoded_values_available": False,
            "files": [],
            "source": {"operator": "scripts/phase6a_fixtures.py"},
            "metadata_not_recorded": ["baseline", "decoder"],
        }
    )
    return _manifest(folder, data)


def undeclared_representation(root: Path) -> Path:
    """Decoded values shipped without saying what they represent."""
    folder = genetic_perturbation(root / "undeclared_representation")
    data = json.loads((folder / MANIFEST_NAME).read_text(encoding="utf-8"))
    data["prediction_id"] = "fixture-undeclared-representation"
    data["decoded_values_representation"] = None
    return _manifest(folder, data)


def drug_near_duplicate_dose(root: Path) -> Path:
    """``drug_perturbation``'s twin, at 0.5000001 uM rather than 0.5 uM.

    Two different concentrations that any display format rounding to six significant figures
    prints identically. The pair exists so a comparison that formats before it compares is
    caught by a test rather than by a reader.
    """
    folder = drug_perturbation(root / "near_duplicate_dose")
    data = json.loads((folder / MANIFEST_NAME).read_text(encoding="utf-8"))
    data["prediction_id"] = "fixture-drug-exposure-near-dose"
    data["synthetic_note"] = "Invented small-molecule exposure at a near-identical dose."
    data["perturbation"]["drug_concentration"] = 0.5000001
    return _manifest(folder, data)


def signed_tokens_only_twin(root: Path) -> Path:
    """``signed_tokens_only`` again, with a different id and its tokens reordered.

    Neither records a dataset, so the pair is what two silences look like. A selection fills
    an absent dataset in with the words "not recorded" for a reader; comparing those two
    filled-in strings would turn the silence into a match.
    """
    folder = signed_tokens_only(root / "tokens_only_twin")
    data = json.loads((folder / MANIFEST_NAME).read_text(encoding="utf-8"))
    data["prediction_id"] = "fixture-tokens-only-twin"
    data["synthetic_note"] = "Invented signed-token-only prediction; a twin of the first."
    data["signed_tokens"] = _tokens([("HBZ", "up"), ("HBG1", "up"), ("RPL5", "down")])
    return _manifest(folder, data)


def partial_generation_settings(root: Path) -> Path:
    """A chemical perturbation recording a generation setting with no value.

    ``temperature: null`` beside ``do_sample: false``: the key is there and the value is not.
    Serialising the whole set into one string and calling it recorded would let two such
    configurations establish matched conditions.
    """
    folder = drug_perturbation(root / "partial_generation")
    data = json.loads((folder / MANIFEST_NAME).read_text(encoding="utf-8"))
    data["prediction_id"] = "fixture-partial-generation"
    data["synthetic_note"] = "Invented exposure with a partially recorded generation config."
    data["model"]["generation_settings"] = {
        "max_new_tokens": 50,
        "do_sample": False,
        "temperature": None,
    }
    return _manifest(folder, data)


def partial_generation_settings_twin(root: Path) -> Path:
    """``partial_generation_settings`` again, so a pair of them can be compared."""
    folder = partial_generation_settings(root / "partial_generation_twin")
    data = json.loads((folder / MANIFEST_NAME).read_text(encoding="utf-8"))
    data["prediction_id"] = "fixture-partial-generation-twin"
    data["synthetic_note"] = "Invented; a twin of the partially recorded generation config."
    data["signed_tokens"] = _tokens(
        [("CDKN1A", "up"), ("TP53", "up"), ("NOP56", "down"), ("WDR43", "down")]
    )
    return _manifest(folder, data)


def other_kind_perturbation(root: Path) -> Path:
    """A perturbation recorded as ``other``: a kind that names no mechanism.

    It establishes neither that a drug concentration applies nor that none does, so the
    comparison leaves that field unknown rather than declaring it inapplicable.
    """
    folder = root / "other_kind_perturbation"
    folder.mkdir(parents=True)
    data = _base("fixture-other-kind", "Invented perturbation of an unspecified kind.")
    data.update(
        {
            "perturbation": {
                "kind": "other",
                "type": "unspecified perturbation",
                "target": "MYC",
            },
            "context": {
                "cell_line": "K562",
                "dataset": "synthetic fixture dataset",
                "control_cell_id": "0",
                "organism": "human",
                "notes": "Invented; the recorded kind names no mechanism.",
            },
            "decoder": None,
            "signed_tokens": _tokens(
                [("GATA1", "up"), ("HBZ", "up"), ("WDR43", "down"), ("NOP56", "down")]
            ),
            "decoded_values_available": False,
            "files": [],
            "source": {"operator": "scripts/phase6a_fixtures.py"},
            "metadata_not_recorded": ["baseline", "decoder"],
        }
    )
    return _manifest(folder, data)


def drug_perturbation_twin(root: Path) -> Path:
    """``drug_perturbation`` again, with a different id and one token moved.

    Every field in the comparison protocol's recorded-condition list is identical, and a
    chemical perturbation is the only kind that records a concentration *and* a duration, so
    this pair is what a fully matched recorded-condition set looks like. The moved token keeps
    the two artifacts from being one identity.
    """
    folder = drug_perturbation(root / "drug_twin")
    data = json.loads((folder / MANIFEST_NAME).read_text(encoding="utf-8"))
    data["prediction_id"] = "fixture-drug-exposure-twin"
    data["synthetic_note"] = "Invented small-molecule exposure; a twin of the first."
    data["signed_tokens"] = _tokens(
        [("CDKN1A", "up"), ("TP53", "up"), ("WDR43", "down"), ("NOP56", "down")]
    )
    return _manifest(folder, data)


def other_decoder_identity(root: Path) -> Path:
    """``lfc_perturbation``'s twin, decoded by a different decoder at a different revision.

    Everything else recorded is identical, so a comparison between the two isolates the
    decoder: numbers from two decoders are not on one scale, whatever their representation
    strings say.
    """
    folder = lfc_perturbation(root / "other_decoder")
    data = json.loads((folder / MANIFEST_NAME).read_text(encoding="utf-8"))
    data["prediction_id"] = "fixture-lfc-other-decoder"
    data["synthetic_note"] = "Invented log2 fold changes from a second invented decoder."
    data["decoder"] = {
        "name": "synthetic/test-decoder-mk2",
        "revision": "3" * 40,
        "files_sha256": {},
        "baseline_description": "Invented: values are already fold changes.",
    }
    return _manifest(folder, data)


def _comparison_fixture(
    root: Path, name: str, pid: str, note: str, pairs, cell_line="K562"
) -> Path:
    """A signed-token-only fixture built for the Phase 6C comparison examples.

    Token-only on purpose: the comparison metrics are computed from ranked signed tokens, and
    a fixture with no decoded values cannot be mistaken for one whose magnitudes are
    comparable. Symbols are free here because no gene array is written, which is what lets a
    disjoint pair exist at all. Synthetic like everything else in this file.
    """
    folder = root / name
    folder.mkdir(parents=True)
    data = _base(pid, note)
    data.update(
        {
            "perturbation": {"kind": "genetic", "type": "CRISPRi knockdown", "target": "MYC"},
            "context": {
                "cell_line": cell_line,
                "dataset": "synthetic fixture dataset",
                "control_cell_id": "0",
                "organism": "human",
                "notes": "",
            },
            "decoder": None,
            "signed_tokens": _tokens(pairs),
            "decoded_values_available": False,
            "files": [],
            "source": {"operator": "scripts/phase6a_fixtures.py"},
            "metadata_not_recorded": ["baseline", "decoder"],
        }
    )
    return _manifest(folder, data)


#: The reference shape for the comparison examples: five signed tokens in a fixed order.
COMPARE_BASE = (
    ("HBZ", "up"),
    ("HBG1", "up"),
    ("GATA1", "up"),
    ("WDR43", "down"),
    ("NOP56", "down"),
)


def compare_base(root: Path) -> Path:
    """The left-hand side of most comparison examples."""
    return _comparison_fixture(
        root,
        "compare_base",
        "fixture-compare-base",
        "Invented tokens for a comparison example.",
        COMPARE_BASE,
    )


def compare_identical(root: Path) -> Path:
    """The same five tokens in the same order, in another artifact: an identical signature."""
    return _comparison_fixture(
        root,
        "compare_identical",
        "fixture-compare-identical",
        "Invented: identical to compare_base, for the identical-signature example.",
        COMPARE_BASE,
    )


def compare_partial_overlap(root: Path) -> Path:
    """Three of five symbols shared, two of each unique, and the shared ones moved."""
    return _comparison_fixture(
        root,
        "compare_partial_overlap",
        "fixture-compare-partial",
        "Invented: partial overlap with compare_base.",
        (
            ("GATA1", "up"),
            ("HBZ", "up"),
            ("TP53", "down"),
            ("WDR43", "down"),
            ("CDKN1A", "up"),
        ),
    )


def compare_opposite_signs(root: Path) -> Path:
    """The same five symbols in the same ranks with every sign flipped."""
    return _comparison_fixture(
        root,
        "compare_opposite_signs",
        "fixture-compare-opposite",
        "Invented: compare_base with every token sign flipped.",
        tuple((s, "down" if d == "up" else "up") for s, d in COMPARE_BASE),
    )


def compare_disjoint(root: Path) -> Path:
    """No symbol in common with compare_base: an empty intersection."""
    return _comparison_fixture(
        root,
        "compare_disjoint",
        "fixture-compare-disjoint",
        "Invented: shares no symbol with compare_base.",
        (
            ("MYB", "up"),
            ("KLF1", "up"),
            ("RUNX1", "down"),
            ("SPI1", "down"),
            ("CEBPA", "up"),
        ),
    )


def compare_short(root: Path) -> Path:
    """Three tokens against compare_base's five: unequal ranking lengths."""
    return _comparison_fixture(
        root,
        "compare_short",
        "fixture-compare-short",
        "Invented: a three-token list, for the unequal-length example.",
        (("HBZ", "up"), ("WDR43", "down"), ("MYB", "up")),
    )


def compare_other_cell_line(root: Path) -> Path:
    """compare_base's tokens, recorded in another cell line."""
    return _comparison_fixture(
        root,
        "compare_other_cell_line",
        "fixture-compare-hepg2",
        "Invented: compare_base's tokens recorded in HepG2.",
        COMPARE_BASE,
        cell_line="HepG2",
    )


BUILDERS = {
    "genetic_perturbation": genetic_perturbation,
    "lfc_perturbation": lfc_perturbation,
    "expression_without_baseline": expression_without_baseline,
    "byte_string_genes": byte_string_genes,
    "string_decoded_values": string_decoded_values,
    "two_dimensional_genes": two_dimensional_genes,
    "blank_cell_line": blank_cell_line,
    "undeclared_organism": undeclared_organism,
    "undeclared_representation": undeclared_representation,
    "drug_perturbation": drug_perturbation,
    "signed_tokens_only": signed_tokens_only,
    "other_cell_line_same_tokens": other_cell_line_same_tokens,
    "compare_base": compare_base,
    "compare_identical": compare_identical,
    "compare_partial_overlap": compare_partial_overlap,
    "compare_opposite_signs": compare_opposite_signs,
    "compare_disjoint": compare_disjoint,
    "compare_short": compare_short,
    "compare_other_cell_line": compare_other_cell_line,
    "drug_near_duplicate_dose": drug_near_duplicate_dose,
    "drug_perturbation_twin": drug_perturbation_twin,
    "signed_tokens_only_twin": signed_tokens_only_twin,
    "partial_generation_settings": partial_generation_settings,
    "partial_generation_settings_twin": partial_generation_settings_twin,
    "other_kind_perturbation": other_kind_perturbation,
    "other_decoder_identity": other_decoder_identity,
    "corrupted_checksum": corrupted_checksum,
    "incompatible_dimensions": incompatible_dimensions,
    "pickled_gene_array": pickled_gene_array,
    "escaping_path": escaping_path,
    "undeclared_missing_metadata": undeclared_missing_metadata,
}
VALID_FIXTURES = (
    "genetic_perturbation",
    "lfc_perturbation",
    "expression_without_baseline",
    "byte_string_genes",
    "drug_perturbation",
    "signed_tokens_only",
    "other_cell_line_same_tokens",
    "compare_base",
    "compare_identical",
    "compare_partial_overlap",
    "compare_opposite_signs",
    "compare_disjoint",
    "compare_short",
    "compare_other_cell_line",
    "drug_near_duplicate_dose",
    "drug_perturbation_twin",
    "signed_tokens_only_twin",
    "partial_generation_settings",
    "partial_generation_settings_twin",
    "other_kind_perturbation",
    "other_decoder_identity",
)
#: Every artifact this module can build is a synthetic fixture. Stand-ins for a genuinely
#: imported artifact -- valid and *not* marked synthetic -- are test infrastructure and live
#: in ``tests/imported_doubles.py``, so no invocation of this script can produce one.
VALID = VALID_FIXTURES
INVALID = tuple(k for k in BUILDERS if k not in VALID)


def _assert_synthetic(name: str, folder: Path) -> None:
    """Refuse to hand back an artifact this script did not mark synthetic.

    The guarantee is not "we remembered to set the flag in each builder": it is checked on
    the written manifest, for every builder, on the way out.
    """
    data = json.loads((folder / MANIFEST_NAME).read_text(encoding="utf-8"))
    if data.get("synthetic") is not True or not str(data.get("synthetic_note") or "").strip():
        raise SystemExit(
            f"{name}: this generator writes synthetic fixtures only, and {folder} is not "
            "marked synthetic with a note saying so"
        )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--name", choices=sorted(BUILDERS), default=None)
    args = parser.parse_args()
    names = [args.name] if args.name else sorted(BUILDERS)
    for name in names:
        folder = BUILDERS[name](args.root)
        _assert_synthetic(name, folder)
        print(f"{name}: {folder}")


if __name__ == "__main__":
    main()
