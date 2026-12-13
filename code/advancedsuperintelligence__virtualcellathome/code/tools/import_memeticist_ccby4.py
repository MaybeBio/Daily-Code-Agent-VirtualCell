"""
VirtualCellAtHome — CC BY 4.0 Importer for @TheMemeticist's CellGemma Open Repurposing Dataset
Public Identity: @advancedsuperintelligence | License: 0BSD (code) / CC0-1.0 (VCAH data)

Imports all public fast-screen tables from github.com/TheMemeticist/cellgemma-open-repurposing
into a compact, zero-egress, explicitly attributed `external_fast_screen` tier asset:
  worker/public/assets/data/external_memeticist_v1.json

Preserves full CC BY 4.0 attribution, pinned commit SHA, file SHA-256 digests, and explicit
separation from VirtualCellAtHome's full 8,192-token ExpressionDecoder runs and wet-lab ground truth.
"""
import csv
import hashlib
import io
import json
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

REPO = "TheMemeticist/cellgemma-open-repurposing"
PINNED_COMMIT_SHA = "63f1c1b78f7f6f78c90555f1f775d4a259d18f04"
HEADERS = {"User-Agent": "VirtualCellAtHome-ExternalImporter/1.1"}


def fetch_bytes(url: str) -> bytes:
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=30) as r:
        return r.read()


def parse_csv_bytes(raw: bytes) -> list[dict[str, str]]:
    text = raw.decode("utf-8", errors="replace")
    return list(csv.DictReader(io.StringIO(text)))


def to_num(val: str | None) -> float | None:
    if val is None:
        return None
    s = str(val).strip()
    if not s or s.lower() in ("nan", "none", "null", ""):
        return None
    try:
        return round(float(s), 3)
    except ValueError:
        return None


def normalize_row(r: dict[str, str], source_row: int) -> dict[str, object]:
    out: dict[str, object] = {"source_row": source_row}
    for k, v in r.items():
        if k is None or v is None:
            continue
        s = str(v).strip()
        if s == "":
            continue
        num = to_num(s)
        out[k] = num if num is not None else s
    return out


def main() -> None:
    # 1. Pin exact commit SHA of upstream repo (63f1c1b)
    commit_info = json.loads(fetch_bytes(f"https://api.github.com/repos/{REPO}/commits/{PINNED_COMMIT_SHA}").decode("utf-8"))
    commit_sha = commit_info["sha"]
    commit_date = commit_info["commit"]["committer"]["date"]
    raw_base = f"https://raw.githubusercontent.com/{REPO}/{commit_sha}/data"
    print(f"Pinned {REPO} @ {commit_sha[:12]} ({commit_date})", flush=True)

    files_to_fetch = [
        "screened_offpatent_library.csv",
        "generics_pan_oncology_192subtypes.csv",
        "generics_pan_oncology_18dimensions.csv",
        "generics_longcovid_primary_9endotypes.csv",
        "generics_12cancer_depmap.csv",
        "cell_lines_435_depmap_192subtypes_reference.csv",
        "cell_lines_36_reference.csv",
        "disease_signatures_reference.csv",
    ]

    raw_blobs: dict[str, bytes] = {}
    file_hashes: dict[str, str] = {}
    for fname in files_to_fetch:
        blob = fetch_bytes(f"{raw_base}/{fname}")
        raw_blobs[fname] = blob
        file_hashes[fname] = hashlib.sha256(blob).hexdigest()
        print(f"  Fetched {fname} ({len(blob):,} B, sha256={file_hashes[fname][:12]})", flush=True)

    # 2. Parse screened_offpatent_library.csv (compounds × 12 cancer programs)
    screened_rows = parse_csv_bytes(raw_blobs["screened_offpatent_library.csv"])
    cancer_cols = [c for c in (screened_rows[0].keys() if screened_rows else []) if c.startswith("cancer_")]
    screened_compact = []
    for idx, r in enumerate(screened_rows, start=1):
        name = (r.get("generic_name") or r.get("drug") or r.get("drug_name") or r.get("name") or "").strip()
        if not name:
            continue
        scores = {}
        for col in cancer_cols:
            v = to_num(r.get(col))
            if v is not None:
                scores[col.replace("cancer_", "")] = v
        best_prog = max(scores.items(), key=lambda kv: kv[1]) if scores else (None, None)
        screened_compact.append({
            "source_row": idx,
            "drug": name,
            "smiles": (r.get("canonical_smiles") or "").strip(),
            "best_program": best_prog[0],
            "best_score": best_prog[1],
            "scores": scores,
        })
    screened_compact.sort(key=lambda x: -(x["best_score"] if x["best_score"] is not None else -9999.0))

    # 3. Source-complete ranking tables (Task 1: 957 / 177 / 108 — exact source order, zero truncation)
    subtypes_rows = parse_csv_bytes(raw_blobs["generics_pan_oncology_192subtypes.csv"])
    subtypes_all = [normalize_row(r, idx) for idx, r in enumerate(subtypes_rows, start=1)]

    dim18_rows = parse_csv_bytes(raw_blobs["generics_pan_oncology_18dimensions.csv"])
    dim18_all = [normalize_row(r, idx) for idx, r in enumerate(dim18_rows, start=1)]

    lc_rows = parse_csv_bytes(raw_blobs["generics_longcovid_primary_9endotypes.csv"])
    lc_all = [normalize_row(r, idx) for idx, r in enumerate(lc_rows, start=1)]

    # 4. Task 2: generics_12cancer_depmap.csv (60 cohort finalist rows) & cell_lines_36_reference.csv (36 reference rows)
    finalists_rows = parse_csv_bytes(raw_blobs["generics_12cancer_depmap.csv"])
    finalists_all = [normalize_row(r, idx) for idx, r in enumerate(finalists_rows, start=1)]

    cells36_rows = parse_csv_bytes(raw_blobs["cell_lines_36_reference.csv"])
    cells36_all = [normalize_row(r, idx) for idx, r in enumerate(cells36_rows, start=1)]

    # 5. Reference metadata
    cells435_rows = parse_csv_bytes(raw_blobs["cell_lines_435_depmap_192subtypes_reference.csv"])
    subtypes_set = sorted({(r.get("subtype_name") or r.get("primary_disease") or "").strip() for r in cells435_rows if (r.get("subtype_name") or r.get("primary_disease"))})
    sigs_rows = parse_csv_bytes(raw_blobs["disease_signatures_reference.csv"])

    attribution = {
        "creator": "@TheMemeticist",
        "work": "CellGemma Open Repurposing",
        "repo_url": f"https://github.com/{REPO}",
        "commit_sha": commit_sha,
        "commit_date": commit_date,
        "license": "CC BY 4.0",
        "license_url": "https://creativecommons.org/licenses/by/4.0/",
        "file_sha256": file_hashes,
    }
    counts = {
        "screened_offpatent_compounds": len(screened_compact),
        "cancer_programs_12": len(cancer_cols),
        "pan_oncology_192subtype_rows": len(subtypes_all),
        "pan_oncology_18dim_rows": len(dim18_all),
        "longcovid_9endotype_rows": len(lc_all),
        "cohort_finalists_12cancer_rows": len(finalists_all),
        "cell_lines_36_reference_rows": len(cells36_all),
        "cell_lines_435": len(cells435_rows),
        "unique_subtypes": len(subtypes_set),
        "disease_signatures": len(sigs_rows),
    }

    payload = {
        "schema": "vcah-external-fast-screen-v1",
        "evidence_tier": "external_fast_screen",
        "tier_description": "High-speed approximate logit-screen cohort rankings imported from an external CC BY 4.0 source (DepMap 24Q4 bulk baseline). Kept strictly separate from exact-condition cell-line coverage, full CellGemma 8,192-token verification, wet-lab ground truth, and clinical safety evidence.",
        "imported_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "attribution": attribution,
        "counts": counts,
        "cancer_programs": [c.replace("cancer_", "") for c in cancer_cols],
        "screened_offpatent_library": screened_compact,
        "top_pan_oncology_192subtypes": subtypes_all[:100],
        "top_pan_oncology_18dimensions": dim18_all[:100],
        "top_longcovid_9endotypes": lc_all[:80],
    }

    collections_payload = {
        "schema": "vcah-external-collections-v1",
        "evidence_tier": "external_cohort_ranking",
        "attribution": attribution,
        "counts": counts,
        "collections": {
            "subtypes": {
                "title": "Pan-Oncology 192-Subtype Cohort Rankings",
                "source_file": "generics_pan_oncology_192subtypes.csv",
                "record_type": "cohort_ranking",
                "total_rows": len(subtypes_all),
                "rows": subtypes_all,
            },
            "dimensions": {
                "title": "Pan-Oncology 18-Dimension Cohort Rankings",
                "source_file": "generics_pan_oncology_18dimensions.csv",
                "record_type": "cohort_ranking",
                "total_rows": len(dim18_all),
                "rows": dim18_all,
            },
            "longcovid": {
                "title": "Long-COVID 9-Endotype Primary Cell Rankings",
                "source_file": "generics_longcovid_primary_9endotypes.csv",
                "record_type": "cohort_ranking",
                "total_rows": len(lc_all),
                "rows": lc_all,
            },
            "finalists": {
                "title": "12-Cancer DepMap Cohort Finalists",
                "source_file": "generics_12cancer_depmap.csv",
                "record_type": "cohort_ranking",
                "total_rows": len(finalists_all),
                "rows": finalists_all,
            },
            "cell_lines_36": {
                "title": "36-Cell-Line Cohort Reference Panel",
                "source_file": "cell_lines_36_reference.csv",
                "record_type": "cohort_reference",
                "total_rows": len(cells36_all),
                "rows": cells36_all,
            },
        },
    }

    data_dir = Path(__file__).resolve().parent.parent / "worker" / "public" / "assets" / "data"
    out_path = data_dir / "external_memeticist_v1.json"
    out_path.write_text(json.dumps(payload, separators=(",", ":")), encoding="utf-8")
    col_path = data_dir / "external_memeticist_collections_v1.json"
    col_path.write_text(json.dumps(collections_payload, separators=(",", ":")), encoding="utf-8")
    print(f"\nWrote {out_path} ({out_path.stat().st_size:,} B)", flush=True)
    print(f"Wrote {col_path} ({col_path.stat().st_size:,} B)", flush=True)
    print(json.dumps(counts, indent=2), flush=True)


if __name__ == "__main__":
    main()
