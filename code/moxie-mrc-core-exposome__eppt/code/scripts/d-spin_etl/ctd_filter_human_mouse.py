"""Keep only rows whose Organisms column mentions a human or mouse.

Goes through every CSV in the exact/ folder, drops any row whose `Organisms`
value does not contain 'Homo sapiens' or 'Mus musculus' (simple regex,
presence of either or both keeps the row), and writes the result to a sibling
output folder. Files are processed in parallel.

Usage:
    python scripts/d-spin_etl/filter_human_mouse.py
    python scripts/d-spin_etl/filter_human_mouse.py --workers 8 --dry-run
"""

import argparse
import csv
import os
import re
from concurrent.futures import ProcessPoolExecutor, as_completed

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
DEFAULT_SRC = os.path.join(
    REPO, "datasets", "ctd_files", "ds-spin", "ctd_files", "exact"
)
PATTERN = re.compile(r"Homo sapiens|Mus musculus")


def filter_file(src_path, dst_path, dry_run=False, min_genes=5):
    """Filter one CSV; returns (path, kept, dropped, n_genes, written)."""
    with open(src_path, newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh)
        fieldnames = reader.fieldnames
        rows = list(reader)
    if not fieldnames or "Organisms" not in fieldnames:
        raise ValueError(f"no 'Organisms' column in {src_path}")
    gene_col = next(
        (
            c
            for c in fieldnames
            if c and c.replace(" ", "").replace("_", "").lower() == "gene symbol"
        ),
        None,
    )
    if gene_col is None:
        raise ValueError(f"no gene-symbol column in {src_path}")

    keep = []
    dropped = 0
    for row in rows:
        if PATTERN.search(row.get("Organisms") or ""):
            keep.append(row)
        else:
            dropped += 1

    n_genes = len({(row.get(gene_col) or "").strip() for row in keep})
    if n_genes < min_genes:
        # too few genes after the row drops: don't keep the file in the output
        if not dry_run and os.path.exists(dst_path):
            os.remove(dst_path)
        return src_path, len(keep), dropped, n_genes, False

    if not dry_run:
        os.makedirs(os.path.dirname(dst_path), exist_ok=True)
        with open(dst_path, "w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(keep)
    return src_path, len(keep), dropped, n_genes, True


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument(
        "--src", default=DEFAULT_SRC, help="input folder (default: %(default)s)"
    )
    ap.add_argument(
        "--dst",
        default=None,
        help="output folder (default: <src>_filtered next to src)",
    )
    ap.add_argument(
        "--workers",
        type=int,
        default=24,
        help="max parallel workers (default: %(default)s)",
    )
    ap.add_argument(
        "--min-genes",
        type=int,
        default=5,
        help="drop output files with fewer than N distinct genes kept "
        "(default: %(default)s)",
    )
    ap.add_argument("--dry-run", action="store_true", help="count only, write nothing")
    a = ap.parse_args()

    src = os.path.abspath(a.src)
    dst = os.path.abspath(a.dst) if a.dst else os.path.abspath(src + "_filtered")
    files = sorted(f for f in os.listdir(src) if f.endswith(".csv"))
    if not files:
        raise SystemExit(f"no .csv files in {src}")
    workers = max(1, min(a.workers, len(files)))
    print(f"{len(files)} files in {src} -> {dst} (workers={workers})")

    total_kept = total_dropped = 0
    written = 0
    too_small = []  # (filename, genes kept)
    errors = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = {
            ex.submit(
                filter_file,
                os.path.join(src, f),
                os.path.join(dst, f),
                a.dry_run,
                a.min_genes,
            ): f
            for f in files
        }
        for fut in as_completed(futs):
            f = futs[fut]
            try:
                _, kept, dropped, n_genes, was_written = fut.result()
            except Exception as e:  # keep going, report at the end
                errors.append((f, e))
                continue
            total_kept += kept
            total_dropped += dropped
            if was_written:
                written += 1
            else:
                too_small.append((f, n_genes))

    print(f"files written:        {written}")
    print(f"rows kept:            {total_kept}")
    print(f"rows dropped:         {total_dropped}")
    print(f"files removed (<{a.min_genes} genes): {len(too_small)}")
    for f, n in sorted(too_small):
        print(f"  {f} ({n} genes)")
    if errors:
        print(f"errors: {len(errors)}")
        for f, e in errors:
            print(f"  {f}: {e}")
    if a.dry_run:
        print("(dry run: nothing written)")


if __name__ == "__main__":
    main()
