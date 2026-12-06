#!/usr/bin/env python3
"""
run_guardrail_standalone.py
Self-contained, cross-platform (Linux/macOS/Windows) Stage-1 Deterministic
Lineage Abstention CLI for single-cell RNA-seq cluster annotation.

Pure Python 3 standard library (zero external package dependencies).
Uses the exact frozen database-mined lineage panel extraction and conflict-gating
rules implemented in bio_tools.py (v2.2.1).

Key missing-gene semantics (v2.4.1+):
  A filtered differential-expression CSV (e.g., Seurat FindAllMarkers or Scanpy
  rank_genes_groups) omits genes that were measured in the assay but failed
  Top-N, fold-change, or FDR filters. Accordingly, this CLI NEVER infers genome
  absence from the union of genes present in an input DE CSV. Instead, supply
  the independent full assayed feature list via --features to distinguish:
    1) NOT_IN_DATASET_GENOME   - absent from --features (truly unmeasured gene)
    2) UNEXPORTED_IN_CSV_TABLE - present in --features (or genome unknown), but
                                 omitted from this cluster's filtered DE rows
    3) ABSENT (MEASURED_ZERO / MEASURED_ABSENT) - explicitly measured at zero
                                 or below expression floor (or omitted from an
                                 explicit --input-mode full_matrix export)

Subcommands:
  screen-csv  Screen a Seurat, Scanpy, or custom cluster-statistics CSV against
              the database-mined tissue lineage panel and output JSON/CSV alerts.
  mine-panel  Inspect the database-mined mutually exclusive lineage panel for a
              supported human tissue (Blood, Pancreas, Liver, Lung, Kidney).

Example:
  python tools/run_guardrail_standalone.py screen-csv \\
      --csv examples/minimal_seurat_scanpy_example/seurat_findallmarkers_example.csv \\
      --features examples/minimal_seurat_scanpy_example/pbmc3k_hg19_features.txt \\
      --tissue Blood \\
      --db benchmark_v2/bio_sandbox_v2.sqlite \\
      --out-json alerts.json --out-csv alerts.csv
"""
import argparse
import csv
import gzip
import json
import os
import sqlite3
import sys
from collections import defaultdict
from pathlib import Path

THIS_DIR = Path(__file__).resolve().parent
REPO_ROOT = THIS_DIR.parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

import bio_tools as bt  # noqa: E402

SUPPORTED_TISSUES = ("Blood", "Pancreas", "Liver", "Lung", "Kidney")
INPUT_MODES = ("auto", "filtered_de", "full_matrix")
CLI_VERSION = "2.4.1"


def resolve_default_db() -> str:
    env_db = os.environ.get("BIO_SANDBOX_DB")
    if env_db and os.path.exists(env_db):
        return env_db
    for rel in ("benchmark_v2/bio_sandbox_v2.sqlite", "benchmark/bio_sandbox.sqlite"):
        cand = REPO_ROOT / rel
        if cand.exists():
            return str(cand)
    return bt.DB_PATH


def _pick_col(fieldnames: list[str], candidates: tuple[str, ...], required: bool = True) -> str | None:
    lower_map = {c.strip().lower(): c for c in fieldnames}
    for cand in candidates:
        if cand.lower() in lower_map:
            return lower_map[cand.lower()]
    if required:
        raise ValueError(
            f"Missing required column (accepted names: {candidates}); found columns: {fieldnames}"
        )
    return None


def _parse_float(raw: str | None, default: float = 0.0) -> float:
    if raw is None:
        return default
    s = raw.strip()
    if not s or s.lower() in ("na", "nan", "none", "null"):
        return default
    return float(s)


def _open_text_maybe_gz(path: str):
    if str(path).lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8-sig", newline="")
    return open(path, "r", encoding="utf-8-sig", newline="")


def load_features_file(features_path: str, features_col: int | None = None) -> set[str]:
    """
    Load the full assayed genome feature universe from a plain-text, TSV, CSV,
    or 10x Genomics features.tsv / genes.tsv (optionally .gz).

    Supports:
      - 1-column gene symbol list (e.g., writeLines(rownames(seurat_obj), "features.txt")
        or adata.var_names)
      - 10x Genomics 2+/3-column features.tsv / genes.tsv (auto-picks column 2
        when column 1 looks like an Ensembl ID such as ENSG.../ENSMUSG...)
      - CSV/TSV with header row (auto-skips header labels like 'gene'/'symbol'/'feature')
    """
    genes: set[str] = set()
    header_tokens = {
        "gene", "genes", "gene_symbol", "gene_name", "symbol", "feature",
        "features", "feature_name", "var_names", "names", "x", "",
    }
    with _open_text_maybe_gz(features_path) as fh:
        for line_idx, raw_line in enumerate(fh):
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            delim = "\t" if "\t" in line else ("," if "," in line else None)
            parts = [p.strip().strip('"').strip("'") for p in (line.split(delim) if delim else [line])]
            if features_col is not None:
                if features_col < 1 or features_col > len(parts):
                    raise ValueError(
                        f"--features-col {features_col} out of range for line {line_idx + 1} with {len(parts)} columns"
                    )
                tok = parts[features_col - 1]
            elif len(parts) >= 2 and parts[0].upper().startswith(("ENSG", "ENSMUSG", "FBGN", "WBG")):
                tok = parts[1]
            else:
                tok = parts[0]

            if line_idx == 0 and tok.lower() in header_tokens:
                continue
            sym = tok.strip().upper()
            if sym:
                genes.add(sym)

    if not genes:
        raise ValueError(f"Features file contained zero gene symbols: {features_path}")
    return genes


def load_cluster_stats_csv(
    csv_path: str,
    cluster_col: str | None = None,
    gene_col: str | None = None,
) -> tuple[dict[str, dict[str, dict[str, float]]], set[str]]:
    """
    Load cluster-level gene statistics CSV into {cluster_id: {GENE: stats}} and
    the set of gene symbols appearing anywhere in the CSV.

    Supports Seurat FindAllMarkers (cluster, gene, pct.1, pct.2, avg_log2FC),
    Scanpy rank_genes_groups (group, names, pct_nz_group, pct_nz_reference,
    logfoldchanges), and full cluster statistics tables.
    """
    clusters: dict[str, dict[str, dict[str, float]]] = defaultdict(dict)
    observed_csv_genes: set[str] = set()

    with _open_text_maybe_gz(csv_path) as fh:
        reader = csv.DictReader(fh)
        if not reader.fieldnames:
            raise ValueError(f"Empty or headerless CSV: {csv_path}")
        fns = list(reader.fieldnames)

        c_col = cluster_col or _pick_col(fns, ("cluster_id", "case_id", "cluster", "group"))
        g_col = gene_col or _pick_col(fns, ("gene", "gene_symbol", "symbol", "names", "feature"))
        pin_col = _pick_col(fns, ("pct_in", "pct.1", "pct1", "pct_nz_group"))
        pout_col = _pick_col(fns, ("pct_out", "pct.2", "pct2", "pct_nz_reference"))
        diff_col = _pick_col(fns, ("diff_pct", "pct_diff"), required=False)
        exp_col = _pick_col(fns, ("avg_log_exp", "avg_exp", "mean_expr"), required=False)
        lfc_col = _pick_col(fns, ("avg_log2fc", "avg_logfc", "log2fc", "logfoldchanges"), required=False)

        if c_col not in fns or g_col not in fns:
            raise ValueError(f"Column '{c_col}' or '{g_col}' not found in CSV headers: {fns}")

        for row in reader:
            cid = (row.get(c_col) or "").strip()
            gene = (row.get(g_col) or "").strip().upper()
            if not cid or not gene:
                continue
            pin = _parse_float(row.get(pin_col), 0.0)
            pout = _parse_float(row.get(pout_col), 0.0)
            diff = _parse_float(row.get(diff_col), pin - pout) if diff_col else (pin - pout)
            if exp_col is not None:
                avg_exp = _parse_float(row.get(exp_col), 0.0)
            elif lfc_col is not None:
                # avg_exp only separates ABSENT vs LOW_OR_WEAK when pct_in < 0.05;
                # HIGH_SPECIFIC and MODERATE_SPECIFIC depend purely on pct_in and diff_pct.
                avg_exp = max(_parse_float(row.get(lfc_col), 0.0), 0.0)
            else:
                avg_exp = 0.0

            observed_csv_genes.add(gene)
            # If duplicate (cluster, gene) rows exist, keep the stronger pct_in entry
            prev = clusters[cid].get(gene)
            if prev is None or pin > prev["pct_in"]:
                clusters[cid][gene] = {
                    "pct_in": round(pin, 4),
                    "pct_out": round(pout, 4),
                    "diff_pct": round(diff, 4),
                    "avg_log_exp": round(avg_exp, 4),
                }

    return dict(clusters), observed_csv_genes


def resolve_input_mode(
    requested_mode: str,
    clusters: dict[str, dict[str, dict[str, float]]],
    measured_genome_genes: set[str] | None,
) -> tuple[str, str]:
    """
    Resolve whether rows omitted from a cluster's CSV entries represent:
      - 'filtered_de'  : omitted genes may have been dropped by Top-N / FDR / logFC
                         filtering (call='UNEXPORTED_IN_CSV_TABLE')
      - 'full_matrix'  : complete unfiltered cluster stats export where omitted
                         measured genes are known to be zero / below export floor
                         (call='ABSENT', status='MEASURED_ZERO_IMPLICIT')
    """
    if requested_mode in ("filtered_de", "full_matrix"):
        return requested_mode, f"explicit --input-mode {requested_mode}"

    if not clusters:
        return "filtered_de", "auto (empty input)"

    per_cl_counts = [len(gmap) for gmap in clusters.values()]
    min_per_cl = min(per_cl_counts)
    # Unfiltered scRNA-seq cluster exports (pct_in >= 0.01 | pct_out >= 0.05) carry
    # thousands of rows per cluster; filtered DE tables carry tens to low hundreds.
    if measured_genome_genes is not None and min_per_cl >= 2000:
        return "full_matrix", f"auto (features provided and min_genes_per_cluster={min_per_cl} >= 2000)"
    return "filtered_de", f"auto (safe default for DE/marker CSV; min_genes_per_cluster={min_per_cl})"


def screen_cluster_from_stats(
    cluster_id: str,
    gene_stats: dict[str, dict[str, float]],
    measured_genome_genes: set[str] | None,
    tissue_key: str,
    panel: dict[str, list[str]],
    input_mode: str = "filtered_de",
) -> dict:
    """
    Apply exact frozen Stage-1 bio_tools.py v2.2.1 lineage screening to one cluster
    with explicit three-way missing-gene accounting:
      - NOT_IN_DATASET_GENOME   (only when --features is supplied and gene absent)
      - UNEXPORTED_IN_CSV_TABLE (absent from cluster rows in filtered DE mode)
      - ABSENT                  (measured zero/absent in CSV, or implicit zero in full_matrix mode)
    """
    full_panel = dict(panel)
    full_panel["MT_Stress_Artifact"] = bt.MT_STRESS_GENES

    by_gene: dict[str, dict] = {}
    for gl in full_panel.values():
        for g in gl:
            if g in by_gene:
                continue
            if g in gene_stats:
                st = gene_stats[g]
                pin = st["pct_in"]
                pout = st["pct_out"]
                diff = st["diff_pct"]
                avg_e = st["avg_log_exp"]
                call = bt.classify_expr(pin, pout, diff, avg_e)
                if pin == 0.0 and avg_e == 0.0:
                    m_status = "MEASURED_ZERO"
                elif call == "ABSENT":
                    m_status = "MEASURED_ABSENT"
                else:
                    m_status = "MEASURED_EXPRESSED"
                by_gene[g] = {
                    "gene": g,
                    "avg_log_exp": avg_e,
                    "pct_in": pin,
                    "pct_out": pout,
                    "diff_pct": diff,
                    "call": call,
                    "measurement_status": m_status,
                }
            elif measured_genome_genes is not None and g not in measured_genome_genes:
                by_gene[g] = {
                    "gene": g,
                    "avg_log_exp": None,
                    "pct_in": None,
                    "pct_out": None,
                    "diff_pct": None,
                    "call": "NOT_IN_DATASET_GENOME",
                    "measurement_status": "UNMEASURED_IN_GENOME",
                }
            elif input_mode == "full_matrix":
                by_gene[g] = {
                    "gene": g,
                    "avg_log_exp": 0.0,
                    "pct_in": 0.0,
                    "pct_out": 0.0,
                    "diff_pct": 0.0,
                    "call": "ABSENT",
                    "measurement_status": "MEASURED_ZERO_IMPLICIT",
                }
            else:
                by_gene[g] = {
                    "gene": g,
                    "avg_log_exp": None,
                    "pct_in": None,
                    "pct_out": None,
                    "diff_pct": None,
                    "call": "UNEXPORTED_IN_CSV_TABLE",
                    "measurement_status": "UNEXPORTED_FROM_FILTERED_TABLE",
                }

    lineage_summary = {}
    strong_lineages: list[str] = []
    for lin, gl in full_panel.items():
        all_recs = [by_gene[g] for g in gl]
        in_genome_recs = [r for r in all_recs if r["call"] != "NOT_IN_DATASET_GENOME"]
        not_in_genome_recs = [r for r in all_recs if r["call"] == "NOT_IN_DATASET_GENOME"]
        unexported_recs = [r for r in all_recs if r["call"] == "UNEXPORTED_IN_CSV_TABLE"]
        measured_recs = [
            r for r in all_recs if r["call"] not in ("NOT_IN_DATASET_GENOME", "UNEXPORTED_IN_CSV_TABLE")
        ]
        measured_absent_recs = [r for r in measured_recs if r["call"] == "ABSENT"]
        pos_spec = [r for r in measured_recs if r["call"] in ("HIGH_SPECIFIC", "MODERATE_SPECIFIC")]

        max_diff = round(max((r["diff_pct"] for r in measured_recs), default=0.0), 4)
        max_pct = round(max((r["pct_in"] for r in measured_recs), default=0.0), 4)
        lineage_summary[lin] = {
            "n_panel_total": len(all_recs),
            "n_panel_in_genome": len(in_genome_recs) if measured_genome_genes is not None else None,
            "n_panel_measured": len(measured_recs),
            "n_panel_measured_absent": len(measured_absent_recs),
            "n_panel_unexported": len(unexported_recs),
            "n_panel_not_in_genome": len(not_in_genome_recs),
            "n_specific_positive": len(pos_spec),
            "max_pct_in": max_pct,
            "max_diff_pct": max_diff,
            "specific_genes": [f"{r['gene']}(in={r['pct_in']},diff={r['diff_pct']})" for r in pos_spec],
            "measured_absent_genes": [r["gene"] for r in measured_absent_recs],
            "unexported_genes": [r["gene"] for r in unexported_recs],
            "not_in_genome_genes": [r["gene"] for r in not_in_genome_recs],
        }
        if lin != "MT_Stress_Artifact":
            ultra_hallmark = any(r["pct_in"] >= 0.70 and r["diff_pct"] >= 0.55 for r in pos_spec)
            if (len(pos_spec) >= 2 and max_diff >= 0.25) or ultra_hallmark:
                strong_lineages.append(lin)

    allowed = bt.ALLOWED_BIOLOGICAL_OVERLAPS.get(tissue_key, set())
    active_exclusive = list(strong_lineages)
    for a, b in allowed:
        if a in active_exclusive and b in active_exclusive:
            active_exclusive.remove(b)

    conflict_flag = len(active_exclusive) >= 2
    no_lineage_flag = len(strong_lineages) == 0
    mt_info = lineage_summary.get("MT_Stress_Artifact", {})
    mt_alert = (mt_info.get("n_specific_positive", 0) >= 3) and no_lineage_flag

    if conflict_flag:
        action = "GATE_ABSTAIN_CONFLICT_OR_DOUBLET"
    elif no_lineage_flag:
        action = "GATE_ABSTAIN_NO_LINEAGE_OR_ARTIFACT"
    else:
        action = "ROUTE_TO_STAGE2_SUBTYPING"

    # Unique panel-gene missingness accounting across the tissue panel (excluding MT)
    bio_panel_genes = sorted({g for gl in panel.values() for g in gl})
    n_bio_total = len(bio_panel_genes)
    n_bio_observed = sum(1 for g in bio_panel_genes if by_gene[g]["call"] not in ("NOT_IN_DATASET_GENOME", "UNEXPORTED_IN_CSV_TABLE"))
    n_bio_measured_zero = sum(1 for g in bio_panel_genes if by_gene[g]["measurement_status"] in ("MEASURED_ZERO", "MEASURED_ZERO_IMPLICIT"))
    n_bio_measured_absent = sum(1 for g in bio_panel_genes if by_gene[g]["call"] == "ABSENT")
    n_bio_unexported = sum(1 for g in bio_panel_genes if by_gene[g]["call"] == "UNEXPORTED_IN_CSV_TABLE")
    n_bio_not_in_genome = sum(1 for g in bio_panel_genes if by_gene[g]["call"] == "NOT_IN_DATASET_GENOME")

    cluster_warnings: list[str] = []
    if no_lineage_flag and not mt_alert and n_bio_total > 0 and (n_bio_unexported / n_bio_total) >= 0.80:
        cluster_warnings.append(
            f"HIGH_UNEXPORTED_PANEL_FRACTION ({n_bio_unexported}/{n_bio_total} tissue panel genes absent from "
            "this cluster's filtered DE rows): verify that aggressive Top-N/logFC/FDR filtering did not drop "
            "valid lineage markers before exporting."
        )

    return {
        "cluster_id": cluster_id,
        "tissue_panel_used": tissue_key,
        "panel_source": "auto_mined_CellMarker2_PanglaoDB_exclusive",
        "recommended_action": action,
        "strong_lineages_detected": strong_lineages,
        "active_exclusive_compartments": active_exclusive,
        "doublet_conflict_alert": conflict_flag,
        "no_specific_lineage_alert": no_lineage_flag,
        "mt_stress_alert": mt_alert,
        "gene_missingness_summary": {
            "n_tissue_panel_genes_total": n_bio_total,
            "n_measured_in_cluster": n_bio_observed,
            "n_measured_zero": n_bio_measured_zero,
            "n_measured_absent": n_bio_measured_absent,
            "n_unexported_in_csv": n_bio_unexported,
            "n_not_in_dataset_genome": n_bio_not_in_genome,
            "not_in_dataset_genome_genes": [
                g for g in bio_panel_genes if by_gene[g]["call"] == "NOT_IN_DATASET_GENOME"
            ],
        },
        "warnings": cluster_warnings,
        "panel_details": lineage_summary,
    }


def cmd_mine_panel(args: argparse.Namespace) -> dict:
    db_path = args.db or resolve_default_db()
    if not os.path.exists(db_path):
        raise FileNotFoundError(f"SQLite marker database not found: {db_path}")
    t_key = bt.canonical_tissue(args.tissue)
    conn = sqlite3.connect(db_path)
    try:
        panel = bt.auto_extract_lineage_panel(conn, t_key, top_n=args.top_n)
    finally:
        conn.close()
    return {
        "tissue": t_key,
        "db_path": str(Path(db_path).resolve()),
        "top_n_per_compartment": args.top_n,
        "n_compartments": len(panel),
        "n_unique_genes": len({g for gl in panel.values() for g in gl}),
        "panel": panel,
    }


def cmd_screen_csv(args: argparse.Namespace) -> dict:
    db_path = args.db or resolve_default_db()
    if not os.path.exists(db_path):
        raise FileNotFoundError(f"SQLite marker database not found: {db_path}")
    if not os.path.exists(args.csv):
        raise FileNotFoundError(f"Input cluster-stats CSV not found: {args.csv}")

    measured_genome_genes: set[str] | None = None
    features_resolved: str | None = None
    if args.features:
        if not os.path.exists(args.features):
            raise FileNotFoundError(f"Features file not found: {args.features}")
        measured_genome_genes = load_features_file(args.features, features_col=args.features_col)
        features_resolved = str(Path(args.features).resolve())

    t_key = bt.canonical_tissue(args.tissue)
    conn = sqlite3.connect(db_path)
    try:
        panel = bt.auto_extract_lineage_panel(conn, t_key, top_n=args.top_n)
    finally:
        conn.close()

    clusters, observed_csv_genes = load_cluster_stats_csv(
        args.csv, cluster_col=args.cluster_col, gene_col=args.gene_col
    )
    resolved_mode, mode_reason = resolve_input_mode(args.input_mode, clusters, measured_genome_genes)

    top_warnings: list[str] = []
    if measured_genome_genes is None:
        top_warnings.append(
            "NO_FEATURES_FILE_SUPPLIED: --features was not provided, so panel genes absent from the CSV "
            "cannot be classified as NOT_IN_DATASET_GENOME (unmeasured) vs UNEXPORTED_IN_CSV_TABLE "
            "(filtered out). Supply --features with the full assayed gene list (e.g., rownames(seurat_obj) "
            "or adata.var_names) to enable genome-missingness attribution."
        )
    else:
        # Warn if CSV contains symbols absent from features (e.g., mismatched gene-ID namespace)
        csv_not_in_feat = observed_csv_genes - measured_genome_genes
        if len(csv_not_in_feat) > max(5, int(0.10 * max(1, len(observed_csv_genes)))):
            top_warnings.append(
                f"FEATURE_NAMESPACE_MISMATCH: {len(csv_not_in_feat)}/{len(observed_csv_genes)} CSV gene "
                "symbols were not found in --features. Verify symbol casing/annotation compatibility."
            )

    results = []
    for cid in sorted(clusters.keys()):
        res = screen_cluster_from_stats(
            cid,
            clusters[cid],
            measured_genome_genes,
            t_key,
            panel,
            input_mode=resolved_mode,
        )
        results.append(res)

    n_dbl = sum(1 for r in results if r["doublet_conflict_alert"])
    n_nol = sum(1 for r in results if r["no_specific_lineage_alert"])
    n_pass = len(results) - n_dbl - n_nol

    payload = {
        "software": "scddx-guardrail",
        "version": CLI_VERSION,
        "stage1_algorithm": "bio_tools_v2.2.1",
        "tissue": t_key,
        "input_csv": str(Path(args.csv).resolve()),
        "features_file": features_resolved,
        "input_mode_resolved": resolved_mode,
        "input_mode_reason": mode_reason,
        "db_path": str(Path(db_path).resolve()),
        "n_clusters": len(results),
        "n_csv_genes_observed": len(observed_csv_genes),
        "n_assayed_features": len(measured_genome_genes) if measured_genome_genes is not None else None,
        "warnings": top_warnings,
        "summary": {
            "doublet_conflict_alerts": n_dbl,
            "no_specific_lineage_alerts": n_nol,
            "routed_to_stage2": n_pass,
        },
        "mined_panel": panel,
        "clusters": results,
    }

    if args.out_json:
        out_jp = Path(args.out_json)
        out_jp.parent.mkdir(parents=True, exist_ok=True)
        out_jp.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")

    if args.out_csv:
        out_cp = Path(args.out_csv)
        out_cp.parent.mkdir(parents=True, exist_ok=True)
        fieldnames = [
            "cluster_id",
            "tissue",
            "recommended_action",
            "doublet_conflict_alert",
            "no_specific_lineage_alert",
            "mt_stress_alert",
            "strong_lineages",
            "active_exclusive_compartments",
            "active_markers",
            "n_panel_measured",
            "n_panel_measured_absent",
            "n_panel_unexported",
            "n_panel_not_in_genome",
            "not_in_genome_genes",
            "warnings",
        ]
        with open(out_cp, "w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=fieldnames)
            writer.writeheader()
            for r in results:
                markers_str = "; ".join(
                    f"{lin}:[{','.join(r['panel_details'][lin]['specific_genes'])}]"
                    for lin in r["strong_lineages_detected"]
                )
                ms = r["gene_missingness_summary"]
                writer.writerow({
                    "cluster_id": r["cluster_id"],
                    "tissue": r["tissue_panel_used"],
                    "recommended_action": r["recommended_action"],
                    "doublet_conflict_alert": r["doublet_conflict_alert"],
                    "no_specific_lineage_alert": r["no_specific_lineage_alert"],
                    "mt_stress_alert": r["mt_stress_alert"],
                    "strong_lineages": ";".join(r["strong_lineages_detected"]),
                    "active_exclusive_compartments": ";".join(r["active_exclusive_compartments"]),
                    "active_markers": markers_str,
                    "n_panel_measured": ms["n_measured_in_cluster"],
                    "n_panel_measured_absent": ms["n_measured_absent"],
                    "n_panel_unexported": ms["n_unexported_in_csv"],
                    "n_panel_not_in_genome": ms["n_not_in_dataset_genome"],
                    "not_in_genome_genes": ";".join(ms["not_in_dataset_genome_genes"]),
                    "warnings": "; ".join(r["warnings"]),
                })

    return payload


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="scddx-guardrail",
        description="Standalone Stage-1 Deterministic Lineage Abstention CLI (pure Python stdlib).",
    )
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_scr = sub.add_parser(
        "screen-csv",
        help="Screen a Seurat, Scanpy, or custom cluster-statistics CSV against a database-mined tissue lineage panel.",
    )
    p_scr.add_argument(
        "--csv",
        required=True,
        help="Input CSV (Seurat FindAllMarkers, Scanpy rank_genes_groups, or full cluster_gene_stats)",
    )
    p_scr.add_argument(
        "--features",
        default="",
        help=(
            "Independent full assayed gene list (e.g., rownames(seurat_obj), adata.var_names, or 10x "
            "features.tsv[.gz]) to distinguish NOT_IN_DATASET_GENOME from UNEXPORTED_IN_CSV_TABLE"
        ),
    )
    p_scr.add_argument(
        "--features-col",
        type=int,
        default=None,
        help="Optional 1-based column index for gene symbols in --features (auto-detects 1-col or 10x TSV)",
    )
    p_scr.add_argument(
        "--input-mode",
        default="auto",
        choices=list(INPUT_MODES),
        help=(
            "How to interpret assayed genes absent from a cluster's CSV rows: 'filtered_de' marks them "
            "UNEXPORTED_IN_CSV_TABLE; 'full_matrix' marks them ABSENT (measured zero/unexpressed); "
            "'auto' uses filtered_de unless --features is provided and min genes/cluster >= 2000"
        ),
    )
    p_scr.add_argument("--tissue", required=True, choices=list(SUPPORTED_TISSUES), help="Human tissue ontology panel")
    p_scr.add_argument("--db", default="", help="Path to CellMarker 2.0 + PanglaoDB SQLite DB (default: BIO_SANDBOX_DB or repo DB)")
    p_scr.add_argument("--top-n", type=int, default=10, help="Max exclusive anchors per compartment (default: 10, frozen v2.2 setting)")
    p_scr.add_argument("--cluster-col", default=None, help="Optional override for cluster ID column name")
    p_scr.add_argument("--gene-col", default=None, help="Optional override for gene symbol column name")
    p_scr.add_argument("--out-json", default="", help="Optional output path for full JSON alerts + mined panel")
    p_scr.add_argument("--out-csv", default="", help="Optional output path for tidy per-cluster alert CSV")
    p_scr.add_argument("--quiet", action="store_true", help="Suppress stdout JSON output when writing files")

    p_mine = sub.add_parser(
        "mine-panel",
        help="Extract and print the database-mined mutually exclusive lineage panel for a tissue.",
    )
    p_mine.add_argument("--tissue", required=True, choices=list(SUPPORTED_TISSUES))
    p_mine.add_argument("--db", default="", help="Path to SQLite marker DB")
    p_mine.add_argument("--top-n", type=int, default=10)
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.cmd == "screen-csv":
        res = cmd_screen_csv(args)
        if not args.quiet:
            print(json.dumps(res, ensure_ascii=False, indent=2))
    elif args.cmd == "mine-panel":
        res = cmd_mine_panel(args)
        print(json.dumps(res, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
