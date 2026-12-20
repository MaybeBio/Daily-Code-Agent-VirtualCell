#!/usr/bin/env python3
"""Generate a Markdown outcome table for every d-SPIN condition_merged label.

The report compares the label-mapping workbook, CTD input list and manifest,
raw/filtered CSV output folders, and the resting processed h5ad. It is read-only
with respect to source data; only the Markdown report is written.

Run:
    python scripts/d-spin_etl/generate_ctd_condition_outcomes.py
"""

from __future__ import annotations

import argparse
import csv
import re
import unicodedata
from collections import defaultdict
from pathlib import Path
from urllib.parse import quote

import pandas as pd
import scanpy as sc

ROOT = Path(__file__).resolve().parents[2]
CTD_ROOT = ROOT / "datasets/ctd_files/d-spin"
WORKBOOK = Path("path/to/label_mapping.xlsx")
H5AD = ROOT / "datasets/scrna-seq/d-spin/d-spin_processed.h5ad"
MANIFEST = CTD_ROOT / "ctd_bulk/manifest.csv"
INPUT_LABELS = CTD_ROOT / "ctd_bulk/chemicals.csv"
FILTER_MIN_GENES = 5
HUMAN_MOUSE = re.compile(r"Homo sapiens|Mus musculus")
FOLDERS = {
    "exact": CTD_ROOT / "ctd_files/exact",
    "synonym": CTD_ROOT / "ctd_files/synonym",
    "combo": CTD_ROOT / "ctd_files/combo",
    "ancestor": CTD_ROOT / "ctd_files/ancestor",
    "exact_filtered": CTD_ROOT / "ctd_files/exact_filtered",
    "synonym_filtered": CTD_ROOT / "ctd_files/synonym_filtered",
}

# Explicit, reviewed filename differences for the four resting conditions.
CURATED_LABEL_MAP = {
    "(+/-)-Sulfinpyrazone": "(+:-)-Sulfinpyrazone",
    "BMS202 (PD-1/PD-L1 inhibitor 2)": "BMS202 (PD-1_PD-L1 inhibitor 2)",
    "PD-1/PD-L1 inhibitor 1": "PD-1_PD-L1 inhibitor 1",
    "Dexrazoxane HCI": "Dexrazoxane HCl",
}


def normalize(value: str) -> str:
    ascii_value = (
        unicodedata.normalize("NFKD", value).encode("ascii", "ignore").decode()
    )
    return re.sub(r"[^a-z0-9]+", "", ascii_value.casefold())


def markdown_cell(value: object) -> str:
    return str(value).replace("|", "\\|").replace("\n", "<br>").strip()


def repo_link(path: Path) -> str:
    relative = path.relative_to(ROOT).as_posix()
    target = quote(relative, safe="/._-()")
    display = relative.replace("|", "\\|")
    return f"[{display}]({target})"


def read_csv_rows(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open(newline="", encoding="utf-8-sig") as source:
        reader = csv.DictReader(source)
        return list(reader.fieldnames or []), list(reader)


def human_mouse_gene_count(path: Path) -> int:
    fields, rows = read_csv_rows(path)
    if "Organisms" not in fields:
        return 0
    gene_column = next(
        (
            field
            for field in fields
            if field and field.replace(" ", "").replace("_", "").lower() == "genesymbol"
        ),
        None,
    )
    if gene_column is None:
        return 0
    return len(
        {
            (row.get(gene_column) or "").strip()
            for row in rows
            if HUMAN_MOUSE.search(row.get("Organisms") or "")
            and (row.get(gene_column) or "").strip()
        }
    )


def index_csv_files() -> tuple[dict[str, list[Path]], dict[str, int]]:
    by_stem: dict[str, list[Path]] = defaultdict(list)
    counts = {}
    for folder, directory in FOLDERS.items():
        files = sorted(directory.glob("*.csv"))
        counts[folder] = len(files)
        for path in files:
            by_stem[path.stem].append(path)
    return dict(by_stem), counts


def add_manifest_candidates(
    source_condition: str,
    manifest_by_raw: dict[str, list[dict[str, str]]],
    manifest_by_raw_norm: dict[str, list[dict[str, str]]],
) -> list[dict[str, str]]:
    hits = manifest_by_raw.get(source_condition)
    if hits:
        return hits
    normalized = manifest_by_raw_norm.get(normalize(source_condition), [])
    return normalized if len(normalized) == 1 else []


def find_paths_for_stem(stem: str, csv_by_stem: dict[str, list[Path]]) -> list[Path]:
    exact = csv_by_stem.get(stem)
    if exact:
        return exact
    normalized_matches = [
        paths
        for candidate, paths in csv_by_stem.items()
        if normalize(candidate) == normalize(stem)
    ]
    if len(normalized_matches) == 1:
        return normalized_matches[0]
    return []


def load_h5ad_counts() -> dict[str, int]:
    adata = sc.read_h5ad(H5AD, backed="r")
    try:
        labels = [
            str(value).strip()
            for value in adata.obs["condition_merged"].dropna().tolist()
        ]
    finally:
        adata.file.close()
    return {
        str(label): int(count)
        for label, count in pd.Series(labels).value_counts().items()
    }


def make_report(output_path: Path) -> None:
    workbook = pd.read_excel(WORKBOOK).fillna("").astype(str)
    required = {"sample_batch", "condition", "condition_merged"}
    if not required.issubset(workbook.columns):
        raise ValueError(f"Workbook needs columns: {sorted(required)}")

    with MANIFEST.open(newline="", encoding="utf-8-sig") as source:
        manifest_rows = list(csv.DictReader(source))
    manifest_by_raw: dict[str, list[dict[str, str]]] = defaultdict(list)
    manifest_by_raw_norm: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in manifest_rows:
        raw_name = row.get("raw_name", "").strip()
        manifest_by_raw[raw_name].append(row)
        manifest_by_raw_norm[normalize(raw_name)].append(row)

    input_labels = {
        line.strip()
        for line in INPUT_LABELS.read_text(encoding="utf-8-sig").splitlines()
        if line.strip()
    }
    csv_by_stem, folder_counts = index_csv_files()
    h5ad_counts = load_h5ad_counts()
    grouped = workbook.groupby("condition_merged", sort=True, dropna=False)

    rows_out: list[list[str]] = []
    status_counts: dict[str, int] = defaultdict(int)
    resting_labels_with_filtered_csv: set[str] = set()
    resting_filtered_csv_paths: set[Path] = set()
    all_condition_labels = set(workbook["condition_merged"].astype(str))

    for merged_label, frame in grouped:
        merged_label = str(merged_label).strip()
        source_conditions = sorted(
            {value.strip() for value in frame["condition"] if value.strip()},
            key=str.casefold,
        )
        batches = sorted(
            {value.strip() for value in frame["sample_batch"] if value.strip()},
            key=str.casefold,
        )
        cd3_flags = [
            bool(re.search(r"(?:^|_)CD3(?:_|$)", value)) for value in source_conditions
        ]
        if cd3_flags and all(cd3_flags):
            only_cd3 = "Yes"
        elif any(cd3_flags):
            only_cd3 = "Mixed CD3 and resting"
        else:
            only_cd3 = "No"

        manifest_hits: list[dict[str, str]] = []
        for source_condition in source_conditions:
            manifest_hits.extend(
                add_manifest_candidates(
                    source_condition, manifest_by_raw, manifest_by_raw_norm
                )
            )
        # De-duplicate repeated manifest rows for source conditions collapsed into
        # one merged label while preserving resolution/canonical-name variants.
        unique_hits = {
            (
                hit.get("raw_name", ""),
                hit.get("resolution", ""),
                hit.get("cleaned", ""),
                hit.get("ctd_name", ""),
                hit.get("file", ""),
            ): hit
            for hit in manifest_hits
        }
        manifest_hits = list(unique_hits.values())

        candidate_stems: set[str] = set()
        for hit in manifest_hits:
            if hit.get("cleaned"):
                candidate_stems.add(hit["cleaned"].strip())
            if hit.get("file"):
                candidate_stems.add(Path(hit["file"]).stem)
        candidate_stems.add(merged_label)
        candidate_stems.update(source_conditions)
        if merged_label in CURATED_LABEL_MAP:
            candidate_stems.add(CURATED_LABEL_MAP[merged_label])

        current_paths: set[Path] = set()
        for stem in candidate_stems:
            current_paths.update(find_paths_for_stem(stem, csv_by_stem))
        # Workbook sometimes uses ? where the list uses an underscore.
        if not current_paths:
            for stem in candidate_stems:
                current_paths.update(
                    path
                    for candidate, paths in csv_by_stem.items()
                    if normalize(candidate) == normalize(stem)
                    for path in paths
                )

        filtered_paths = sorted(
            (
                path
                for path in current_paths
                if path.parent.name in {"exact_filtered", "synonym_filtered"}
            ),
            key=lambda path: path.as_posix().casefold(),
        )
        raw_paths = sorted(
            (
                path
                for path in current_paths
                if path.parent.name in {"exact", "synonym"}
            ),
            key=lambda path: path.as_posix().casefold(),
        )
        other_paths = sorted(
            (
                path
                for path in current_paths
                if path.parent.name in {"combo", "ancestor"}
            ),
            key=lambda path: path.as_posix().casefold(),
        )

        if filtered_paths:
            destination = "; ".join(repo_link(path) for path in filtered_paths)
            filtered_gene_counts = [
                human_mouse_gene_count(path) for path in filtered_paths
            ]
            filter_outcome = "Available in filtered exact/synonym"
            gene_count_text = ", ".join(str(value) for value in filtered_gene_counts)
        elif raw_paths:
            gene_counts = [human_mouse_gene_count(path) for path in raw_paths]
            destination = "; ".join(repo_link(path) for path in raw_paths)
            gene_count_text = ", ".join(str(value) for value in gene_counts)
            if all(value < FILTER_MIN_GENES for value in gene_counts):
                filter_outcome = (
                    f"Excluded: fewer than {FILTER_MIN_GENES} human/mouse genes"
                )
            else:
                filter_outcome = "Raw CSV exists; filtered output not found"
        elif other_paths:
            destination = "; ".join(repo_link(path) for path in other_paths)
            gene_count_text = ""
            filter_outcome = f"Only in {', '.join(sorted({p.parent.name for p in other_paths}))}; not filtered exact/synonym"
        else:
            destination = "—"
            gene_count_text = ""
            filter_outcome = "No current CSV file found"

        resolution_values = sorted(
            {
                hit.get("resolution", "").strip()
                for hit in manifest_hits
                if hit.get("resolution")
            },
            key=str.casefold,
        )
        canonical_names = sorted(
            {
                hit.get("ctd_name", "").strip()
                for hit in manifest_hits
                if hit.get("ctd_name")
            },
            key=str.casefold,
        )
        cleaned_labels = sorted(
            {
                hit.get("cleaned", "").strip()
                for hit in manifest_hits
                if hit.get("cleaned")
            },
            key=str.casefold,
        )
        if not manifest_hits:
            manifest_outcome = "No manifest row"
        else:
            manifest_outcome = "; ".join(resolution_values) or "Unknown"

        input_present = any(
            label in input_labels
            or normalize(label) in {normalize(x) for x in input_labels}
            for label in source_conditions
        )
        resting_present = merged_label in h5ad_counts
        has_resting_train_csv = resting_present and bool(filtered_paths)
        if has_resting_train_csv:
            resting_labels_with_filtered_csv.add(merged_label)
            resting_filtered_csv_paths.update(filtered_paths)
        status_counts[filter_outcome] += 1

        rows_out.append(
            [
                merged_label,
                "; ".join(source_conditions) or "—",
                str(len(batches)),
                only_cd3,
                "Yes" if resting_present else "No",
                str(h5ad_counts.get(merged_label, 0)),
                "Yes" if has_resting_train_csv else "No",
                "Yes" if input_present else "No",
                manifest_outcome,
                "; ".join(canonical_names) or "—",
                "; ".join(cleaned_labels) or "—",
                gene_count_text or "—",
                filter_outcome,
                destination,
            ]
        )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8") as report:
        report.write("# D-SPIN condition_merged → CTD CSV outcomes\n\n")
        report.write(
            "One row per unique `condition_merged` label from the label-mapping workbook. "
            "This is an inventory only: it does not rename, move, or rewrite CTD files.\n\n"
        )
        report.write("## Summary\n\n")
        report.write(
            f"- Workbook `condition_merged` labels: **{len(all_condition_labels)}**\n"
        )
        report.write(f"- Resting processed h5ad labels: **{len(h5ad_counts)}**\n")
        report.write(
            "- Resting h5ad labels with a filtered exact/synonym CSV: "
            f"**{len(resting_labels_with_filtered_csv)} / {len(h5ad_counts)}**\n"
        )
        report.write(
            "- Distinct filtered CSV files mapped to resting h5ad labels "
            f"(available for training): **{len(resting_filtered_csv_paths)}**\n"
        )
        report.write(f"- CTD manifest rows: **{len(manifest_rows)}**\n")
        report.write(
            "- Current CSV counts: "
            + "; ".join(f"{name}={folder_counts[name]}" for name in FOLDERS)
            + "\n"
        )
        report.write(
            f"- Minimum filtered distinct human/mouse genes: **{FILTER_MIN_GENES}**\n\n"
        )
        report.write("### Outcome counts by `condition_merged`\n\n")
        report.write("| Outcome | Labels |\n|---|---:|\n")
        for status, count in sorted(
            status_counts.items(), key=lambda item: item[0].casefold()
        ):
            report.write(f"| {markdown_cell(status)} | {count} |\n")

        report.write("\n## Full outcome table\n\n")
        report.write(
            "`Only CD3?` is based on all associated workbook `condition` variants. "
            "`Resting h5ad?` and `Resting cells` refer to the current processed h5ad, "
            "which excludes CD3-stimulated cells. `Resting train CSV?` is Yes when "
            "that resting h5ad label resolves to at least one current exact_filtered/"
            "synonym_filtered CSV. This counts files available to the training setup, "
            "not files necessarily used in every LODO fold. Filtered gene counts are distinct "
            "human/mouse gene symbols, using the same organism rule as the filter script.\n\n"
        )
        headers = [
            "condition_merged",
            "Workbook condition label(s)",
            "Sample batches",
            "Only CD3?",
            "Resting h5ad?",
            "Resting cells",
            "Resting train CSV?",
            "In CTD input list?",
            "Manifest resolution",
            "CTD canonical name(s)",
            "Manifest cleaned label(s)",
            "Filtered human/mouse genes",
            "CSV outcome",
            "End file location(s)",
        ]
        report.write("| " + " | ".join(headers) + " |\n")
        report.write("|" + "|".join("---" for _ in headers) + "|\n")
        for row in rows_out:
            report.write(
                "| " + " | ".join(markdown_cell(value) for value in row) + " |\n"
            )

    print(f"Wrote {len(rows_out)} condition rows to {output_path}")
    for status, count in sorted(
        status_counts.items(), key=lambda item: item[0].casefold()
    ):
        print(f"  {status}: {count}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        default=ROOT / "docs/dspin_ctd_condition_csv_outcomes.md",
        help="Markdown report output path",
    )
    args = parser.parse_args()
    make_report(args.output)


if __name__ == "__main__":
    main()
