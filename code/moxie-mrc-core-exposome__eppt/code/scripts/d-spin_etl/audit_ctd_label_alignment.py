#!/usr/bin/env python3
"""Audit filtered d-SPIN CTD CSV labels against processed h5ad conditions.

This is report-only: it does not rename, copy, move, or edit any CSVs.
Review CURATED_LABEL_MAP below before using its proposals in any later rename step.

Example:
    python scripts/d-spin_etl/audit_ctd_label_alignment.py
    python scripts/d-spin_etl/audit_ctd_label_alignment.py --summary-only
"""

from __future__ import annotations

import argparse
import csv
import re
import unicodedata
from collections import defaultdict
from pathlib import Path

import pandas as pd
import scanpy as sc

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_H5AD = PROJECT_ROOT / "datasets/scrna-seq/d-spin/d-spin_processed.h5ad"
DEFAULT_EXACT_RAW_DIR = PROJECT_ROOT / "datasets/ctd_files/d-spin/ctd_files/exact"
DEFAULT_SYNONYM_RAW_DIR = PROJECT_ROOT / "datasets/ctd_files/d-spin/ctd_files/synonym"
DEFAULT_EXACT_DIR = PROJECT_ROOT / "datasets/ctd_files/d-spin/ctd_files/exact_filtered"
DEFAULT_SYNONYM_DIR = (
    PROJECT_ROOT / "datasets/ctd_files/d-spin/ctd_files/synonym_filtered"
)
MIN_FILTERED_GENES = 5
HUMAN_MOUSE_PATTERN = re.compile(r"Homo sapiens|Mus musculus")
DEFAULT_LABEL_WORKBOOK = Path("path/to/label_mapping.xlsx")

# Proposed manual mappings: key = actual h5ad condition_merged label,
# value = filtered CSV filename stem (without .csv). These are intentionally
# explicit so they can be checked before any future rename operation.
CURATED_LABEL_MAP: dict[str, str] = {
    "(+/-)-Sulfinpyrazone": "(+:-)-Sulfinpyrazone",  # punctuation/export variant
    "BMS202 (PD-1/PD-L1 inhibitor 2)": "BMS202 (PD-1_PD-L1 inhibitor 2)",
    "PD-1/PD-L1 inhibitor 1": "PD-1_PD-L1 inhibitor 1",
    "Dexrazoxane HCI": "Dexrazoxane HCl",  # likely capital I vs lowercase l typo
}

# These CSV stems appear to correspond to workbook conditions that are
# CD3-only, so they are explanatory candidates—not matches to the resting h5ad.
CURATED_CD3_ONLY_LABEL_MAP: dict[str, str] = {
    "2-Methoxyestradiol (2-MeOE2)_CD3": "2-Methoxyestradiol",
    "Afatinib (BIBW2992)_CD3": "Afatinib",
    "Agmatine sulfate_CD3": "Agmatine",
    "6-Mercaptopurine (6-MP) Monohydrate_CD3": "6-Mercaptopurine",
    "Vorinostat (SAHA and MK0683)_CD3": "Vorinostat",
}

# Potential same-drug aliases whose CSV stem would collide with an exact file
# if both were renamed to the same target label. Kept separate from the
# one-to-one map so the audit never silently overwrites or double-assigns.
POTENTIAL_ALIAS_COLLISIONS: dict[str, tuple[str, ...]] = {
    "Mercaptopurine": ("6-Mercaptopurine",),
}


def normalize_label(label: str) -> str:
    """Normalize case, Unicode accents, spaces, and punctuation for comparison."""
    ascii_label = (
        unicodedata.normalize("NFKD", label).encode("ascii", "ignore").decode()
    )
    return re.sub(r"[^a-z0-9]+", "", ascii_label.casefold())


def load_h5ad_conditions(path: Path) -> tuple[set[str], dict[str, int]]:
    if not path.is_file():
        raise FileNotFoundError(f"h5ad not found: {path}")
    adata = sc.read_h5ad(path, backed="r")
    try:
        if "condition_merged" not in adata.obs.columns:
            raise KeyError(f"No 'condition_merged' column in {path}")
        labels = [
            str(value).strip()
            for value in adata.obs["condition_merged"].dropna().tolist()
        ]
        counts = pd.Series(labels).value_counts().to_dict()
    finally:
        adata.file.close()
    counts_by_label = {str(label): int(count) for label, count in counts.items()}
    return set(counts_by_label), counts_by_label


def load_csv_stems(
    directories: dict[str, Path],
) -> tuple[dict[str, list[Path]], dict[str, int]]:
    paths_by_stem: dict[str, list[Path]] = defaultdict(list)
    files_per_dir: dict[str, int] = {}
    for folder, directory in directories.items():
        if not directory.is_dir():
            raise FileNotFoundError(f"CSV directory not found: {directory}")
        paths = sorted(directory.glob("*.csv"))
        files_per_dir[folder] = len(paths)
        for path in paths:
            paths_by_stem[path.stem].append(path)
    return dict(paths_by_stem), files_per_dir


def count_human_mouse_gene_symbols(path: Path) -> int:
    """Reproduce the distinct-gene count used by the CTD human/mouse filter."""
    with path.open(newline="", encoding="utf-8-sig") as source:
        reader = csv.DictReader(source)
        fields = reader.fieldnames or []
        if "Organisms" not in fields:
            raise ValueError(f"No 'Organisms' column in {path}")
        gene_column = next(
            (
                column
                for column in fields
                if column
                and column.replace(" ", "").replace("_", "").lower() == "genesymbol"
            ),
            None,
        )
        if gene_column is None:
            raise ValueError(f"No gene-symbol column in {path}")
        genes = {
            (row.get(gene_column) or "").strip()
            for row in reader
            if HUMAN_MOUSE_PATTERN.search(row.get("Organisms") or "")
        }
    genes.discard("")
    return len(genes)


def load_workbook_conditions(path: Path) -> set[str]:
    if not path.is_file():
        print(f"WARNING: workbook not found; CD3-only categorization skipped: {path}")
        return set()
    frame = pd.read_excel(path)
    if "condition_merged" not in frame.columns:
        raise KeyError(f"No 'condition_merged' column in {path}")
    return {
        str(value).strip()
        for value in frame["condition_merged"].dropna().tolist()
        if str(value).strip()
    }


def build_proposed_map(
    conditions: set[str], csv_paths: dict[str, list[Path]]
) -> tuple[dict[str, str], dict[str, str], list[tuple[str, list[str], list[str]]]]:
    """Create a one-to-one condition -> CSV-stem map without changing files."""
    csv_stems = set(csv_paths)
    proposed: dict[str, str] = {}
    match_kind: dict[str, str] = {}
    used_stems: set[str] = set()

    for condition, stem in CURATED_LABEL_MAP.items():
        if condition not in conditions:
            raise ValueError(f"Curated target is not in the h5ad: {condition!r}")
        if stem not in csv_stems:
            raise ValueError(
                f"Curated CSV stem does not exist in filtered folders: {stem!r}"
            )
        if stem in used_stems:
            raise ValueError(f"Curated CSV stem is assigned more than once: {stem!r}")
        proposed[condition] = stem
        match_kind[condition] = "curated"
        used_stems.add(stem)

    # Literal matches are preferred over any normalized match.
    for condition in sorted(conditions, key=str.casefold):
        if condition in proposed:
            continue
        if condition in csv_stems and condition not in used_stems:
            proposed[condition] = condition
            match_kind[condition] = "exact"
            used_stems.add(condition)

    # Match punctuation/spacing/case variants only when both sides are unique.
    targets_by_norm: dict[str, list[str]] = defaultdict(list)
    stems_by_norm: dict[str, list[str]] = defaultdict(list)
    for condition in conditions - proposed.keys():
        targets_by_norm[normalize_label(condition)].append(condition)
    for stem in csv_stems - used_stems:
        stems_by_norm[normalize_label(stem)].append(stem)

    for normalized, targets in targets_by_norm.items():
        stems = stems_by_norm.get(normalized, [])
        if len(targets) == 1 and len(stems) == 1:
            condition, stem = targets[0], stems[0]
            proposed[condition] = stem
            match_kind[condition] = "normalized"
            used_stems.add(stem)

    ambiguous = []
    for normalized, targets in targets_by_norm.items():
        stems = stems_by_norm.get(normalized, [])
        if stems and (len(targets) > 1 or len(stems) > 1):
            ambiguous.append((normalized, sorted(targets), sorted(stems)))

    return proposed, match_kind, ambiguous


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h5ad", type=Path, default=DEFAULT_H5AD)
    parser.add_argument("--exact-raw-dir", type=Path, default=DEFAULT_EXACT_RAW_DIR)
    parser.add_argument("--synonym-raw-dir", type=Path, default=DEFAULT_SYNONYM_RAW_DIR)
    parser.add_argument("--exact-dir", type=Path, default=DEFAULT_EXACT_DIR)
    parser.add_argument("--synonym-dir", type=Path, default=DEFAULT_SYNONYM_DIR)
    parser.add_argument("--label-workbook", type=Path, default=DEFAULT_LABEL_WORKBOOK)
    parser.add_argument(
        "--summary-only",
        action="store_true",
        help="Print counts only, without the full mapping and unmatched-label lists.",
    )
    args = parser.parse_args()

    conditions, cell_counts = load_h5ad_conditions(args.h5ad)
    csv_paths, files_per_dir = load_csv_stems(
        {"exact_filtered": args.exact_dir, "synonym_filtered": args.synonym_dir}
    )
    raw_csv_paths, raw_files_per_dir = load_csv_stems(
        {"exact": args.exact_raw_dir, "synonym": args.synonym_raw_dir}
    )
    workbook_conditions = load_workbook_conditions(args.label_workbook)
    proposed, match_kind, ambiguous = build_proposed_map(conditions, csv_paths)

    mapped_stems = set(proposed.values())
    unmatched_conditions = conditions - proposed.keys()
    unmatched_stems = set(csv_paths) - mapped_stems
    cd3_only_bases = {
        label[:-4]
        for label in workbook_conditions
        if label.endswith("_CD3") and label[:-4] not in conditions
    }
    cd3_norm = {normalize_label(label) for label in cd3_only_bases}
    cd3_only_csvs = {
        stem for stem in unmatched_stems if normalize_label(stem) in cd3_norm
    }
    curated_cd3_only_csvs = {
        stem
        for label, stem in CURATED_CD3_ONLY_LABEL_MAP.items()
        if label in workbook_conditions
        and label.endswith("_CD3")
        and label[:-4] not in conditions
        and stem in unmatched_stems
    }
    cd3_only_csvs |= curated_cd3_only_csvs
    csv_not_in_condition_or_cd3 = unmatched_stems - cd3_only_csvs

    raw_stems_by_norm: dict[str, list[Path]] = defaultdict(list)
    for paths in raw_csv_paths.values():
        for path in paths:
            raw_stems_by_norm[normalize_label(path.stem)].append(path)

    raw_label_audit: dict[str, list[tuple[str, int, bool]]] = {}
    for condition in unmatched_conditions:
        candidates = raw_stems_by_norm.get(normalize_label(condition), [])
        details = []
        for path in candidates:
            source_folder = path.parent.name
            filtered_dir = (
                args.exact_dir if source_folder == "exact" else args.synonym_dir
            )
            gene_count = count_human_mouse_gene_symbols(path)
            filtered_exists = (filtered_dir / path.name).is_file()
            details.append((source_folder, gene_count, filtered_exists))
        raw_label_audit[condition] = details

    raw_found = {
        label: details for label, details in raw_label_audit.items() if details
    }
    filtered_by_gene_threshold = {
        label: details
        for label, details in raw_found.items()
        if all(
            gene_count < MIN_FILTERED_GENES and not filtered_exists
            for _, gene_count, filtered_exists in details
        )
    }
    no_raw_filename_match = {
        label for label, details in raw_label_audit.items() if not details
    }
    other_raw_outcomes = set(raw_found) - set(filtered_by_gene_threshold)

    print("D-SPIN CTD label alignment audit (report only; no files changed)")
    print(f"h5ad condition_merged labels: {len(conditions)}")
    print(
        "filtered CSV files: "
        f"exact_filtered={files_per_dir['exact_filtered']}, "
        f"synonym_filtered={files_per_dir['synonym_filtered']}, "
        f"unique filename stems={len(csv_paths)}"
    )
    if workbook_conditions:
        print(f"workbook condition_merged labels: {len(workbook_conditions)}")
    print(
        "proposed label matches: "
        f"{len(proposed)} (exact={sum(k == 'exact' for k in match_kind.values())}, "
        f"normalized={sum(k == 'normalized' for k in match_kind.values())}, "
        f"curated={sum(k == 'curated' for k in match_kind.values())})"
    )
    print(f"h5ad labels with no filtered CSV: {len(unmatched_conditions)}")
    print(
        "  same/normalized raw filename found: "
        f"{len(raw_found)} (exact={sum(any(folder == 'exact' for folder, _, _ in details) for details in raw_found.values())}, "
        f"synonym={sum(any(folder == 'synonym' for folder, _, _ in details) for details in raw_found.values())})"
    )
    print(
        f"  raw files excluded by the <{MIN_FILTERED_GENES}-gene rule: "
        f"{len(filtered_by_gene_threshold)}"
    )
    print(f"  no same/normalized filename in raw folders: {len(no_raw_filename_match)}")
    print(f"  other raw/filter outcomes needing review: {len(other_raw_outcomes)}")
    print(f"CSV stems not assigned to a resting h5ad label: {len(unmatched_stems)}")
    print(
        f"  unmatched stems matching a CD3-only workbook label base: {len(cd3_only_csvs)}"
    )
    print(
        f"  unmatched stems with no CD3-only base match: {len(csv_not_in_condition_or_cd3)}"
    )
    print(f"ambiguous normalized matches: {len(ambiguous)}")
    duplicate_stems = {
        stem: paths for stem, paths in csv_paths.items() if len(paths) > 1
    }
    print(f"duplicate filename stems across source folders: {len(duplicate_stems)}")
    alias_collisions = {
        target: stems
        for target, stems in POTENTIAL_ALIAS_COLLISIONS.items()
        if target in proposed and any(stem in csv_paths for stem in stems)
    }
    print(
        "potential alias filename collisions with an already-mapped label: "
        f"{len(alias_collisions)}"
    )

    if args.summary_only:
        return

    print("\nPROPOSED MAP: condition_merged label -> CSV filename stem")
    for condition in sorted(proposed, key=str.casefold):
        print(f"{condition}\t{proposed[condition]}\t[{match_kind[condition]}]")

    print("\nH5AD labels with no mapped CSV")
    for condition in sorted(unmatched_conditions, key=str.casefold):
        details = raw_label_audit[condition]
        if not details:
            reason = "no same/normalized filename in raw folders"
        elif condition in filtered_by_gene_threshold:
            source_details = ", ".join(
                f"{folder}: {gene_count} genes" for folder, gene_count, _ in details
            )
            reason = f"below {MIN_FILTERED_GENES}-gene threshold ({source_details})"
        else:
            source_details = ", ".join(
                f"{folder}: {gene_count} genes, filtered_exists={filtered_exists}"
                for folder, gene_count, filtered_exists in details
            )
            reason = f"check raw/filter outcome ({source_details})"
        print(f"{condition}\t{cell_counts[condition]} cells\t{reason}")

    print("\nUnassigned CSV stems matching CD3-only workbook label bases")
    for stem in sorted(cd3_only_csvs, key=str.casefold):
        label = next(
            (
                candidate
                for candidate in workbook_conditions
                if candidate.endswith("_CD3")
                and candidate[:-4] not in conditions
                and normalize_label(candidate[:-4]) == normalize_label(stem)
            ),
            None,
        )
        if label is None:
            label = next(
                (
                    candidate
                    for candidate, csv_stem in CURATED_CD3_ONLY_LABEL_MAP.items()
                    if csv_stem == stem
                ),
                "(candidate workbook label not found)",
            )
        print(f"{stem}\t{label}")

    print("\nUnassigned CSV stems with no resting-label or CD3-only-base match")
    for stem in sorted(csv_not_in_condition_or_cd3, key=str.casefold):
        print(stem)

    if alias_collisions:
        print("\nPotential same-drug CSV aliases that would collide if renamed")
        for condition, stems in sorted(
            alias_collisions.items(), key=lambda item: item[0].casefold()
        ):
            print(
                f"{condition} <- {', '.join(stems)}; "
                "an exact-name CSV already maps to this label"
            )

    if ambiguous:
        print("\nAmbiguous normalized matches (not mapped automatically)")
        for normalized, targets, stems in ambiguous:
            print(f"{normalized}: conditions={targets}; CSV stems={stems}")
    if duplicate_stems:
        print("\nDuplicate CSV stems across source folders")
        for stem, paths in sorted(
            duplicate_stems.items(), key=lambda item: item[0].casefold()
        ):
            print(f"{stem}: {', '.join(path.parent.name for path in paths)}")


if __name__ == "__main__":
    main()
