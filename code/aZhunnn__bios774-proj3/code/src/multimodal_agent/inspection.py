"""Deterministic multimodal dataset inspection and pairing checks."""

from __future__ import annotations

from collections import Counter
from typing import Any, Mapping, Sequence

from .contracts import DatasetBundle, DatasetProfile, ModalityProfile, PairingReport


ALIASES = {
    "image": "image", "images": "image", "vision": "image",
    "text": "text", "report": "text", "reports": "text", "caption": "text",
    "rna": "scrna", "scrna": "scrna", "rna_seq": "scrna", "expression": "scrna",
    "atac": "scatac", "scratac": "scatac", "scatac": "scatac", "peaks": "scatac",
}


def _type(name: str, spec: Mapping[str, Any]) -> str:
    value = str(spec.get("modality_type", spec.get("type", name))).lower().replace("-", "_")
    return ALIASES.get(value, value)


def _ids(spec: Mapping[str, Any]) -> tuple[str, ...]:
    explicit = spec.get("sample_ids", spec.get("ids"))
    if explicit is not None:
        return tuple(str(item) for item in explicit)
    records = spec.get("records")
    if isinstance(records, Sequence) and not isinstance(records, (str, bytes)):
        values = []
        for index, record in enumerate(records):
            if isinstance(record, Mapping) and "sample_id" in record:
                values.append(str(record["sample_id"]))
            else:
                values.append(str(index))
        return tuple(values)
    n = int(spec.get("n_samples", 0))
    return tuple(str(index) for index in range(n))


def _missing(spec: Mapping[str, Any], n_samples: int) -> tuple[int, float]:
    if "missing_count" in spec:
        count = int(spec["missing_count"])
    elif "missing_values" in spec and isinstance(spec["missing_values"], Sequence):
        count = len(spec["missing_values"])
    else:
        records = spec.get("records", ())
        count = 0
        if isinstance(records, Sequence) and not isinstance(records, (str, bytes)):
            for record in records:
                if isinstance(record, Mapping) and any(value in (None, "", "NA", "N/A") for value in record.values()):
                    count += 1
    denominator = max(n_samples, 1)
    return count, min(1.0, count / denominator)


def _shape(spec: Mapping[str, Any], n_samples: int) -> tuple[int, ...]:
    raw = spec.get("feature_shape", spec.get("shape", ()))
    if raw:
        return tuple(int(value) for value in raw)
    features = spec.get("n_features", spec.get("feature_count"))
    return (n_samples, int(features)) if features is not None else ()


def _profile(name: str, spec: Mapping[str, Any]) -> ModalityProfile:
    ids = _ids(spec)
    n = int(spec.get("n_samples", len(ids)))
    if not ids and n:
        ids = tuple(str(index) for index in range(n))
    missing_count, missing_fraction = _missing(spec, n)
    labels = spec.get("labels", ())
    if isinstance(labels, Mapping):
        labels = tuple(str(value) for value in labels.values())
    elif isinstance(labels, Sequence) and not isinstance(labels, (str, bytes)):
        labels = tuple(str(value) for value in labels)
    else:
        labels = ()
    notes = list(spec.get("notes", ()))
    if _type(name, spec) in {"scrna", "scatac"} and spec.get("sparse", True):
        notes.append("Sparse omics input; avoid full densification.")
    return ModalityProfile(
        name=name,
        modality_type=_type(name, spec),
        data_format=str(spec.get("format", spec.get("data_format", "metadata"))),
        n_samples=n,
        feature_shape=_shape(spec, n),
        sample_ids=ids,
        missing_values=missing_count,
        missing_fraction=missing_fraction,
        labels=labels,
        label_count=len(set(labels)),
        sparse=bool(spec.get("sparse", _type(name, spec) in {"scrna", "scatac"})),
        nonnegative=spec.get("nonnegative"),
        feature_names_count=spec.get("n_features", spec.get("feature_count")),
        notes=tuple(str(note) for note in notes),
    )


def _pairing(profiles: Sequence[ModalityProfile]) -> PairingReport:
    if len(profiles) < 2:
        return PairingReport(False, "single_modality", profiles[0].n_samples if profiles else 0, 1.0 if profiles else 0.0, sample_id_source="single modality")
    sets = {profile.name: set(profile.sample_ids) for profile in profiles}
    duplicates = {name: tuple(sorted(item for item, count in Counter(profile.sample_ids).items() if count > 1)) for name, profile in ((p.name, p) for p in profiles)}
    shared = set.intersection(*sets.values()) if sets else set()
    union = set.union(*sets.values()) if sets else set()
    coverage = len(shared) / max(len(union), 1)
    unmatched = {name: tuple(sorted(ids - shared)) for name, ids in sets.items() if ids - shared}
    exact = coverage == 1.0 and not any(duplicates.values()) and len({len(ids) for ids in sets.values()}) == 1
    kind = "exact" if exact else ("partial" if shared else "unpaired")
    notes = () if exact else ("Only shared sample IDs can be used for paired objectives.",)
    return PairingReport(exact, kind, len(shared), coverage, duplicates, unmatched, "sample_ids", notes)


def inspect_dataset(dataset: DatasetBundle | Mapping[str, Any], objective: str = "") -> DatasetProfile:
    bundle = dataset if isinstance(dataset, DatasetBundle) else DatasetBundle.from_mapping(dataset, objective=objective)
    profiles = tuple(_profile(name, spec) for name, spec in sorted(bundle.modalities.items()))
    pairing = _pairing(profiles)
    characteristics: list[str] = []
    if pairing.paired:
        characteristics.append("exactly paired observations")
    elif pairing.shared_count:
        characteristics.append("partially paired observations")
    else:
        characteristics.append("no verified cross-modal pairing")
    if any(profile.sparse for profile in profiles):
        characteristics.append("sparse modality present")
    if any(profile.missing_fraction > 0 for profile in profiles):
        characteristics.append("missing values or observations present")
    if any(profile.label_count > 0 for profile in profiles) or bundle.labels:
        characteristics.append("supervision metadata available")
    if any(profile.n_samples < 64 for profile in profiles):
        characteristics.append("small-sample training caution")
    return DatasetProfile(
        modalities=profiles,
        pairing=pairing,
        missing_modalities=tuple(sorted(set(bundle.expected_modalities) - {profile.modality_type for profile in profiles} - {profile.name for profile in profiles})),
        objective_hint=objective or bundle.objective,
        characteristics=tuple(characteristics),
        available_labels=any(profile.label_count > 0 for profile in profiles) or bool(bundle.labels),
        n_modalities=len(profiles),
        total_samples=min((profile.n_samples for profile in profiles), default=0),
    )
