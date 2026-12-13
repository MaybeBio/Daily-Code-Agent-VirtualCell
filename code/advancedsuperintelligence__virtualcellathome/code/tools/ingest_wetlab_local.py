#!/usr/bin/env python3
"""
Local PC wet-lab distiller for VirtualCell@Home.

Downloads real primary public wet-lab metadata and one Tahoe-100M pseudobulk
differential expression shard from Hugging Face into E:\\wetlab-raw\\, distills
two ultra-compact browser-ready static JSON assets into:
  worker/public/assets/data/
    - wetlab_catalog.json   (< 600 KB)
    - wetlab_profiles.json  (< 400 KB)
and deletes the temporary E:\\wetlab-raw\\ directory immediately afterward so
zero multi-MB raw bloat remains on disk.
"""

from __future__ import annotations

import datetime as dt
import json
import math
import os
import re
import shutil
from collections import defaultdict
from pathlib import Path
from typing import Any

import pyarrow.parquet as pq
from huggingface_hub import hf_hub_download

RAW_DIR = Path(r"E:\wetlab-raw")
OUT_DIR = Path(__file__).resolve().parent.parent / "worker/public/assets/data"
PATHWAYS_TS = Path(__file__).resolve().parent.parent / "worker" / "src" / "pathways.ts"

TAHOE_REPO = "tahoebio/Tahoe-100M"
SCPERTURB_REPO = "AlphaSlayer/sc-perturb-collection"
TAHOE_SHARD = "metadata/pseudobulk_differential_expression/train-00000-of-01026.parquet"

MAX_PROFILES = 35
TOP_K_PER_DIRECTION = 40
PATHWAY_MIN_ABS_LFC = 0.15

# Priority list of well-known clinical oncology / pathway-defining drugs
# (used only to break ties / prioritize mechanistic diversity among complete profiles in the shard)
PRIORITY_DRUGS = {
    "Abemaciclib",
    "Bortezomib",
    "Oxaliplatin",
    "Binimetinib",
    "Gemcitabine",
    "Dabrafenib",
    "Irinotecan",
    "Everolimus",
    "Lapatinib ditosylate",
    "Ixazomib",
    "Infigratinib",
    "Futibatinib",
    "Erdafitinib",
    "Anastrozole",
    "Celecoxib",
    "Ipatasertib",
    "Lonafarnib",
    "Belumosudil (mesylate)",
    "Elimusertib hydrochloride",
    "Bimiralisib",
    "AZD-8055",
    "AZD1390",
    "AZD-7648",
    "BI-3406",
    "PF-06260933",
    "DTP3",
    "EX229",
    "NVP-BHG712",
    "HI-TOPK-032",
    "ERK5-IN-2",
    "MK-3903",
    "Minodronic acid",
    "LJI308",
    "BAY1125976",
    "OTS514",
    "Bentamapimod",
    "AT7519",
    "GSK1059615",
}

CONTROL_TOKENS = {
    "non-targeting",
    "pbs",
    "control",
    "no_stimulation",
    "dmso",
    "dmso_tf",
    "vehicle",
    "untreated",
}


def slugify(text: str) -> str:
    s = text.strip().lower().replace(".", "p")
    s = re.sub(r"[^a-z0-9]+", "-", s)
    return s.strip("-")


def clean_str(val: Any) -> str:
    if val is None:
        return ""
    s = str(val).strip()
    if s.lower() in {"none", "nan", "null"}:
        return ""
    return s


def clean_cid(val: Any) -> int | None:
    if val is None:
        return None
    try:
        f = float(val)
        if math.isnan(f) or math.isinf(f):
            return None
        return int(round(f))
    except (TypeError, ValueError):
        return None


def fmt_padj(val: float | None) -> float | None:
    if val is None:
        return None
    if math.isnan(val) or math.isinf(val):
        return None
    if val == 0.0:
        return 0.0
    if val < 1e-4:
        return float(f"{val:.2e}")
    return round(val, 5)


def fmt_dose(conc: float | None, unit: str) -> str:
    if conc is None:
        return "unknown"
    # Clean float representation (e.g. 0.05000000074505806 -> 0.05)
    rounded = round(float(conc), 4)
    if rounded == int(rounded):
        num_str = str(int(rounded))
    else:
        num_str = f"{rounded:g}"
    u = unit.strip() or "uM"
    return f"{num_str} {u}"


def download_file(repo_id: str, filename: str) -> Path:
    print(f"[download] {repo_id} :: {filename}")
    local_path = hf_hub_download(
        repo_id=repo_id,
        filename=filename,
        repo_type="dataset",
        local_dir=str(RAW_DIR),
    )
    return Path(local_path)


def extract_obs_values(json_path: Path, col: str, exclude_controls: bool = True) -> tuple[list[str], dict[str, Any]]:
    with open(json_path, "r", encoding="utf-8") as f:
        data = json.load(f)
    raw_entries = data["core_obs"][col]["values"]
    values: list[str] = []
    seen: set[str] = set()
    for entry in raw_entries:
        val = clean_str(entry["value"] if isinstance(entry, dict) else entry)
        if not val:
            continue
        if exclude_controls and val.lower() in CONTROL_TOKENS:
            continue
        if val not in seen:
            seen.add(val)
            values.append(val)
    values.sort(key=lambda x: x.lower())
    return values, data


def build_catalog() -> tuple[dict[str, Any], dict[str, dict[str, Any]], dict[str, dict[str, Any]]]:
    drug_pq = download_file(TAHOE_REPO, "metadata/drug_metadata.parquet")
    cell_pq = download_file(TAHOE_REPO, "metadata/cell_line_metadata.parquet")

    replogle_json = download_file(SCPERTURB_REPO, "Replogle-Nadig/docs/obs_unique.json")
    parse_json = download_file(SCPERTURB_REPO, "Parse_10M_PBMC/docs/obs_unique.json")
    sciplex_json = download_file(SCPERTURB_REPO, "sci-Plex3/docs/obs_unique.json")
    dong_json = download_file(SCPERTURB_REPO, "Dong/docs/obs_unique.json")

    # 1. Tahoe cell lines (deduplicated from driver-level table)
    t_cells = pq.read_table(cell_pq)
    cell_map: dict[str, dict[str, Any]] = {}
    for row in t_cells.to_pylist():
        name = clean_str(row.get("cell_name"))
        if not name:
            continue
        if name not in cell_map:
            cell_map[name] = {
                "name": name,
                "organ": clean_str(row.get("Organ")),
                "depmap_id": clean_str(row.get("Cell_ID_DepMap")),
                "cellosaur_id": clean_str(row.get("Cell_ID_Cellosaur")),
                "drivers": [],
            }
        driver = clean_str(row.get("Driver_Gene_Symbol"))
        if driver and driver not in cell_map[name]["drivers"]:
            cell_map[name]["drivers"].append(driver)

    tahoe_cell_lines = sorted(cell_map.values(), key=lambda x: x["name"].lower())

    # 2. Tahoe drugs
    t_drugs = pq.read_table(drug_pq)
    drug_map: dict[str, dict[str, Any]] = {}
    tahoe_drugs: list[dict[str, Any]] = []
    for row in t_drugs.to_pylist():
        name = clean_str(row.get("drug"))
        if not name or name.lower() in CONTROL_TOKENS:
            continue
        moa_fine = clean_str(row.get("moa-fine"))
        moa_broad = clean_str(row.get("moa-broad"))
        moa = moa_fine if (moa_fine and moa_fine.lower() != "unclear") else moa_broad
        entry = {
            "name": name,
            "smiles": clean_str(row.get("canonical_smiles")),
            "moa": moa,
            "targets": clean_str(row.get("targets")),
            "cid": clean_cid(row.get("pubchem_cid")),
        }
        approved = clean_str(row.get("human-approved"))
        if approved:
            entry["approved"] = approved
        drug_map[name.lower()] = entry
        tahoe_drugs.append(entry)

    tahoe_drugs.sort(key=lambda x: x["name"].lower())

    # 3. sc-perturb-collection datasets
    replogle_genes, replogle_meta = extract_obs_values(replogle_json, "gene")
    replogle_cell_lines = [
        clean_str(x["value"]) for x in replogle_meta["core_obs"]["cell_line"]["values"]
    ]

    parse_cytokines, parse_meta = extract_obs_values(parse_json, "cytokine")
    parse_cell_types = [
        clean_str(x["value"]) for x in parse_meta["core_obs"]["cell_type"]["values"]
    ]

    sciplex_drugs, sciplex_meta = extract_obs_values(sciplex_json, "perturbation")
    sciplex_cell_lines = [
        clean_str(x["value"]) for x in sciplex_meta["core_obs"]["cell_line"]["values"]
    ]

    dong_cytokines, dong_meta = extract_obs_values(dong_json, "perturbation")
    dong_cell_types = [
        clean_str(x["value"]) for x in dong_meta["core_obs"]["cell_type"]["values"]
    ]

    unique_perts = (
        {d["name"].lower() for d in tahoe_drugs}
        | {g.lower() for g in replogle_genes}
        | {d.lower() for d in sciplex_drugs}
        | {c.lower() for c in parse_cytokines}
        | {c.lower() for c in dong_cytokines}
    )

    catalog = {
        "generated_at": dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat().replace("+00:00", "Z"),
        "sources": {
            "tahoe_100m": {
                "repo": TAHOE_REPO,
                "url": f"https://huggingface.co/datasets/{TAHOE_REPO}",
                "paper": "Tahoe-100M (Zhang et al., 2025)",
                "files": ["metadata/drug_metadata.parquet", "metadata/cell_line_metadata.parquet"],
            },
            "replogle_nadig": {
                "repo": SCPERTURB_REPO,
                "url": f"https://huggingface.co/datasets/{SCPERTURB_REPO}",
                "file": "Replogle-Nadig/docs/obs_unique.json",
                "cells": replogle_meta.get("cells"),
                "cell_lines": replogle_cell_lines,
            },
            "parse_10m_pbmc": {
                "repo": SCPERTURB_REPO,
                "url": f"https://huggingface.co/datasets/{SCPERTURB_REPO}",
                "file": "Parse_10M_PBMC/docs/obs_unique.json",
                "cells": parse_meta.get("cells"),
                "n_cell_types": len(parse_cell_types),
            },
            "sciplex3": {
                "repo": SCPERTURB_REPO,
                "url": f"https://huggingface.co/datasets/{SCPERTURB_REPO}",
                "file": "sci-Plex3/docs/obs_unique.json",
                "cells": sciplex_meta.get("cells"),
                "cell_lines": sciplex_cell_lines,
            },
            "dong": {
                "repo": SCPERTURB_REPO,
                "url": f"https://huggingface.co/datasets/{SCPERTURB_REPO}",
                "file": "Dong/docs/obs_unique.json",
                "cells": dong_meta.get("cells"),
                "n_cell_types": len(dong_cell_types),
            },
        },
        "counts": {
            "tahoe_drugs": len(tahoe_drugs),
            "tahoe_cell_lines": len(tahoe_cell_lines),
            "replogle_genes": len(replogle_genes),
            "sciplex_drugs": len(sciplex_drugs),
            "parse_cytokines": len(parse_cytokines),
            "dong_cytokines": len(dong_cytokines),
            "total_unique_perturbations": len(unique_perts),
        },
        "tahoe_cell_lines": tahoe_cell_lines,
        "tahoe_drugs": tahoe_drugs,
        "replogle_genes": replogle_genes,
        "sciplex_drugs": sciplex_drugs,
        "parse_cytokines": parse_cytokines,
        "dong_cytokines": dong_cytokines,
    }
    return catalog, drug_map, cell_map


def load_canonical_pathway_genes(pathways_ts: Path = PATHWAYS_TS) -> set[str]:
    """Parse the exact 12 canonical pathway marker gene lists from worker/src/pathways.ts."""
    text = pathways_ts.read_text(encoding="utf-8")
    m = re.search(r"export\s+const\s+CANONICAL_PATHWAYS\b.*?=\s*\[(.*?)\n\];", text, re.S)
    if not m:
        raise RuntimeError(f"Could not find CANONICAL_PATHWAYS in {pathways_ts}")
    body = m.group(1)
    genes: set[str] = set()
    for block in re.findall(r"genes:\s*\[(.*?)\]", body, re.S):
        for g in re.findall(r'"([^"]+)"', block):
            g_clean = g.strip().upper()
            if g_clean:
                genes.add(g_clean)
    if len(genes) < 100:
        raise RuntimeError(f"Unexpectedly few canonical pathway genes ({len(genes)}) parsed from {pathways_ts}")
    print(f"[pathways] Loaded {len(genes)} unique canonical 12-gauge marker genes from {pathways_ts.name}")
    return genes


def build_profiles(
    drug_map: dict[str, dict[str, Any]],
    cell_map: dict[str, dict[str, Any]],
    pathway_gene_set: set[str],
) -> dict[str, Any]:
    shard_path = download_file(TAHOE_REPO, TAHOE_SHARD)

    print(f"[distill] Reading Tahoe pseudobulk shard: {shard_path.name}")
    table = pq.read_table(
        shard_path,
        columns=[
            "gene_name",
            "log2FoldChange",
            "padj",
            "n_cells_trt",
            "n_cells_ctrl",
            "drug",
            "concentration",
            "concentration_unit",
            "Cell_Name_Vevo",
            "plate",
        ],
    )

    genes_col = table["gene_name"].to_pylist()
    lfc_col = table["log2FoldChange"].to_pylist()
    padj_col = table["padj"].to_pylist()
    ntrt_col = table["n_cells_trt"].to_pylist()
    nctrl_col = table["n_cells_ctrl"].to_pylist()
    drug_col = table["drug"].to_pylist()
    conc_col = table["concentration"].to_pylist()
    unit_col = table["concentration_unit"].to_pylist()
    cell_col = table["Cell_Name_Vevo"].to_pylist()
    plate_col = table["plate"].to_pylist()

    # Group rows by (drug, cell_context, dose, plate)
    groups: dict[tuple[str, str, str, str], dict[str, Any]] = {}

    for g, lfc, padj, ntrt, nctrl, dr, conc, unit, cell, plate in zip(
        genes_col, lfc_col, padj_col, ntrt_col, nctrl_col, drug_col, conc_col, unit_col, cell_col, plate_col
    ):
        drug_clean = clean_str(dr)
        cell_clean = clean_str(cell)
        if not drug_clean or not cell_clean or drug_clean.lower() in CONTROL_TOKENS:
            continue
        dose_str = fmt_dose(conc, clean_str(unit))
        plate_str = clean_str(plate)
        key = (drug_clean, cell_clean, dose_str, plate_str)
        rec = groups.get(key)
        if rec is None:
            rec = {
                "drug": drug_clean,
                "cell_context": cell_clean,
                "dose": dose_str,
                "plate": plate_str,
                "n_cells_trt": int(ntrt) if ntrt is not None else None,
                "n_cells_ctrl": int(nctrl) if nctrl is not None else None,
                "n_rows": 0,
                "n_valid": 0,
                "n_sig": 0,
                "rows": [],  # (gene, lfc, padj)
            }
            groups[key] = rec

        rec["n_rows"] += 1
        if lfc is None or math.isnan(lfc) or math.isinf(lfc):
            continue
        g_clean = clean_str(g)
        if not g_clean:
            continue
        rec["n_valid"] += 1
        padj_val: float | None = None
        if padj is not None and not math.isnan(padj) and not math.isinf(padj):
            padj_val = float(padj)
            if padj_val < 0.05:
                rec["n_sig"] += 1
        rec["rows"].append((g_clean, float(lfc), padj_val))

    # Filter to complete profiles (>= 50,000 total rows in shard)
    complete = [rec for rec in groups.values() if rec["n_rows"] >= 50000 and rec["n_valid"] >= 1000]

    # Rank: priority well-known drugs first, then by n_sig descending
    complete.sort(
        key=lambda r: (
            1 if r["drug"] in PRIORITY_DRUGS else 0,
            r["n_sig"],
            r["n_valid"],
        ),
        reverse=True,
    )

    selected = complete[:MAX_PROFILES]
    # Sort final output cleanly by n_sig descending so strongest signatures appear first
    selected.sort(key=lambda r: (-r["n_sig"], r["drug"].lower()))

    profiles: list[dict[str, Any]] = []
    for rec in selected:
        drug = rec["drug"]
        cell = rec["cell_context"]
        dose = rec["dose"]
        dmeta = drug_map.get(drug.lower(), {})
        cmeta = cell_map.get(cell, {})

        rows = rec["rows"]
        # Separate significant (padj < 0.05) and fallback non-significant
        sig_up = [x for x in rows if x[1] > 0 and x[2] is not None and x[2] < 0.05]
        sig_down = [x for x in rows if x[1] < 0 and x[2] is not None and x[2] < 0.05]

        sig_up.sort(key=lambda x: (-x[1], x[2]))
        sig_down.sort(key=lambda x: (x[1], x[2]))

        if len(sig_up) < TOP_K_PER_DIRECTION:
            seen_u = {x[0] for x in sig_up}
            extra_u = [x for x in rows if x[1] > 0 and x[0] not in seen_u]
            extra_u.sort(key=lambda x: -x[1])
            sig_up.extend(extra_u[: TOP_K_PER_DIRECTION - len(sig_up)])

        if len(sig_down) < TOP_K_PER_DIRECTION:
            seen_d = {x[0] for x in sig_down}
            extra_d = [x for x in rows if x[1] < 0 and x[0] not in seen_d]
            extra_d.sort(key=lambda x: x[1])
            sig_down.extend(extra_d[: TOP_K_PER_DIRECTION - len(sig_down)])

        top_genes: list[dict[str, Any]] = []
        for rank, (gene, lfc, padj_val) in enumerate(sig_up[:TOP_K_PER_DIRECTION], start=1):
            top_genes.append(
                {
                    "gene": gene,
                    "direction": "up",
                    "predicted_lfc": round(lfc, 3),
                    "padj": fmt_padj(padj_val),
                    "rank": rank,
                }
            )
        for rank, (gene, lfc, padj_val) in enumerate(sig_down[:TOP_K_PER_DIRECTION], start=1):
            top_genes.append(
                {
                    "gene": gene,
                    "direction": "down",
                    "predicted_lfc": round(lfc, 3),
                    "padj": fmt_padj(padj_val),
                    "rank": rank,
                }
            )

        # Extract every measured canonical 12-gauge pathway marker gene
        # where abs(log2FoldChange) >= 0.15 or padj < 0.05 (deduplicated by largest |lfc|)
        pw_best: dict[str, tuple[str, float, float | None]] = {}
        for gene, lfc, padj_val in rows:
            g_upper = gene.upper()
            if g_upper not in pathway_gene_set:
                continue
            if abs(lfc) < PATHWAY_MIN_ABS_LFC and (padj_val is None or padj_val >= 0.05):
                continue
            prev = pw_best.get(g_upper)
            if prev is None or abs(lfc) > abs(prev[1]):
                pw_best[g_upper] = (g_upper, lfc, padj_val)

        pw_sorted = sorted(pw_best.values(), key=lambda x: -abs(x[1]))
        pathway_genes: list[dict[str, Any]] = [
            {
                "gene": gene,
                "direction": "up" if lfc >= 0 else "down",
                "predicted_lfc": round(lfc, 3),
                "padj": fmt_padj(padj_val),
            }
            for gene, lfc, padj_val in pw_sorted
        ]

        prof_id = f"wetlab-tahoe-{slugify(drug)}-{slugify(cell)}-{slugify(dose)}"
        profiles.append(
            {
                "id": prof_id,
                "dataset": "tahoe",
                "source_tier": "wet_lab_ground_truth",
                "source_paper": "Tahoe-100M (Zhang et al., 2025)",
                "source_url": f"https://huggingface.co/datasets/{TAHOE_REPO}",
                "cell_context": cell,
                "cell_organ": cmeta.get("organ", ""),
                "drug": drug,
                "dose": dose,
                "moa": dmeta.get("moa", ""),
                "targets": dmeta.get("targets", ""),
                "label": f"{drug} ({dose}) in {cell}",
                "n_cells_trt": rec["n_cells_trt"],
                "n_cells_ctrl": rec["n_cells_ctrl"],
                "n_genes_measured": rec["n_valid"],
                "n_genes_significant": rec["n_sig"],
                "top_genes": top_genes,
                "pathway_genes": pathway_genes,
            }
        )

    return {
        "generated_at": dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat().replace("+00:00", "Z"),
        "source_repo": TAHOE_REPO,
        "source_shard": TAHOE_SHARD,
        "source_paper": "Tahoe-100M (Zhang et al., 2025)",
        "source_url": f"https://huggingface.co/datasets/{TAHOE_REPO}",
        "count": len(profiles),
        "top_k_per_direction": TOP_K_PER_DIRECTION,
        "pathway_marker_universe": len(pathway_gene_set),
        "profiles": profiles,
    }


def write_compact_json(path: Path, payload: dict[str, Any]) -> int:
    path.parent.mkdir(parents=True, exist_ok=True)
    raw = json.dumps(payload, ensure_ascii=False, separators=(",", ":"))
    path.write_text(raw, encoding="utf-8")
    return path.stat().st_size


def main() -> None:
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    try:
        pathway_gene_set = load_canonical_pathway_genes()
        catalog, drug_map, cell_map = build_catalog()
        profiles_doc = build_profiles(drug_map, cell_map, pathway_gene_set)

        catalog_path = OUT_DIR / "wetlab_catalog.json"
        profiles_path = OUT_DIR / "wetlab_profiles.json"

        cat_bytes = write_compact_json(catalog_path, catalog)
        prof_bytes = write_compact_json(profiles_path, profiles_doc)

        print(f"[ok] Wrote {catalog_path} ({cat_bytes:,} bytes / {cat_bytes/1024:.1f} KB)")
        print(f"[ok] Wrote {profiles_path} ({prof_bytes:,} bytes / {prof_bytes/1024:.1f} KB)")
        print("[counts]", json.dumps(catalog["counts"], indent=2))
        print(f"[profiles] {profiles_doc['count']} distilled wet-lab ground-truth profiles")
    finally:
        if RAW_DIR.exists():
            shutil.rmtree(RAW_DIR, ignore_errors=True)
            print(f"[cleanup] Deleted temporary raw directory: {RAW_DIR}")


if __name__ == "__main__":
    main()
