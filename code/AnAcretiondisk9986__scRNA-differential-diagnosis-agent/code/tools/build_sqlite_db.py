"""
build_sqlite_db.py
Build a fast local SQLite knowledge & expression database (bio_sandbox.sqlite)
for Pi Agent and automated OpenCode GO API benchmark runs.
Zero third-party dependencies (Python stdlib only).
"""
import csv
import os
import sqlite3
from collections import defaultdict

BASE = r"D:\探索"
BENCH_DIR = os.path.join(BASE, "benchmark")
DB_PATH = os.path.join(BENCH_DIR, "bio_sandbox.sqlite")

CM_CSV = os.path.join(BASE, "data", "CellMarker", "CellMarker2.0_Human_markers.csv")
PD_CSV = os.path.join(BASE, "data", "PanglaoDB", "PanglaoDB_markers_human.csv")
EXPR_CSV = os.path.join(BENCH_DIR, "cluster_gene_stats_all27.csv")


def main():
    if os.path.exists(DB_PATH):
        os.remove(DB_PATH)
    conn = sqlite3.connect(DB_PATH)
    cur = conn.cursor()

    cur.executescript("""
    PRAGMA journal_mode = WAL;
    PRAGMA synchronous = NORMAL;

    CREATE TABLE cellmarker_gene (
        cell_name TEXT NOT NULL,
        sample_class TEXT NOT NULL,
        tissue_class TEXT NOT NULL,
        gene TEXT NOT NULL,
        pmid_count INTEGER NOT NULL
    );

    CREATE TABLE cellmarker_set_size (
        cell_name TEXT NOT NULL,
        sample_class TEXT NOT NULL,
        tissue_class TEXT NOT NULL,
        k_genes INTEGER NOT NULL,
        PRIMARY KEY (cell_name, sample_class, tissue_class)
    );

    CREATE TABLE panglaodb_gene (
        cell_type TEXT NOT NULL,
        organ TEXT NOT NULL,
        gene TEXT NOT NULL,
        canonical_marker INTEGER NOT NULL,
        ubiquitousness_index REAL
    );

    CREATE TABLE panglaodb_set_size (
        cell_type TEXT NOT NULL,
        organ TEXT NOT NULL,
        k_genes INTEGER NOT NULL,
        PRIMARY KEY (cell_type, organ)
    );

    CREATE TABLE cluster_expr (
        case_id TEXT NOT NULL,
        gene TEXT NOT NULL,
        avg_log_exp REAL NOT NULL,
        bg_log_exp REAL NOT NULL,
        pct_in REAL NOT NULL,
        pct_out REAL NOT NULL,
        diff_pct REAL NOT NULL,
        PRIMARY KEY (case_id, gene)
    );
    """)

    # 1. Load & deduplicate CellMarker 2.0 by (cell_name, sample_class, tissue_class, gene)
    print("[1/3] Indexing CellMarker 2.0 ...")
    cm_pmids = defaultdict(set)
    cm_genes_by_set = defaultdict(set)
    with open(CM_CSV, "r", encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            gene = r["gene"].strip().upper()
            cname = r["cell_name"].strip()
            sclass = r["sample_class"].strip()
            tclass = r["tissue_class"].strip()
            pmid = r.get("pmid", "").strip()
            if not gene or not cname:
                continue
            key = (cname, sclass, tclass, gene)
            if pmid:
                cm_pmids[key].add(pmid)
            else:
                cm_pmids[key].add("NA")
            cm_genes_by_set[(cname, sclass, tclass)].add(gene)

    cur.executemany(
        "INSERT INTO cellmarker_gene VALUES (?, ?, ?, ?, ?)",
        [(k[0], k[1], k[2], k[3], len(v)) for k, v in cm_pmids.items()],
    )
    cur.executemany(
        "INSERT INTO cellmarker_set_size VALUES (?, ?, ?, ?)",
        [(k[0], k[1], k[2], len(v)) for k, v in cm_genes_by_set.items()],
    )
    print(f"  CellMarker unique pairs: {len(cm_pmids):,} | sets: {len(cm_genes_by_set):,}")

    # 2. Load PanglaoDB
    print("[2/3] Indexing PanglaoDB ...")
    pd_rows = {}
    pd_genes_by_set = defaultdict(set)
    with open(PD_CSV, "r", encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            gene = r["gene"].strip().upper()
            ctype = r["cell_type"].strip()
            organ = r["organ"].strip()
            canon = 1 if r.get("canonical_marker", "").strip() == "1" else 0
            try:
                ubiq = float(r.get("ubiquitousness_index", "") or 0.0)
            except ValueError:
                ubiq = 0.0
            if not gene or not ctype:
                continue
            pd_rows[(ctype, organ, gene)] = (canon, ubiq)
            pd_genes_by_set[(ctype, organ)].add(gene)

    cur.executemany(
        "INSERT INTO panglaodb_gene VALUES (?, ?, ?, ?, ?)",
        [(k[0], k[1], k[2], v[0], v[1]) for k, v in pd_rows.items()],
    )
    cur.executemany(
        "INSERT INTO panglaodb_set_size VALUES (?, ?, ?)",
        [(k[0], k[1], len(v)) for k, v in pd_genes_by_set.items()],
    )
    print(f"  PanglaoDB unique pairs: {len(pd_rows):,} | sets: {len(pd_genes_by_set):,}")

    # 3. Load Cluster Expression Stats (all 27 cases)
    print("[3/3] Indexing cluster expression lookup (all 27 cases) ...")
    batch = []
    total_expr = 0
    with open(EXPR_CSV, "r", encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            batch.append((
                r["case_id"],
                r["gene"].strip().upper(),
                float(r["avg_log_exp"]),
                float(r["bg_log_exp"]),
                float(r["pct_in"]),
                float(r["pct_out"]),
                float(r["diff_pct"]),
            ))
            if len(batch) >= 10000:
                cur.executemany("INSERT OR REPLACE INTO cluster_expr VALUES (?,?,?,?,?,?,?)", batch)
                total_expr += len(batch)
                batch.clear()
    if batch:
        cur.executemany("INSERT OR REPLACE INTO cluster_expr VALUES (?,?,?,?,?,?,?)", batch)
        total_expr += len(batch)

    cur.executescript("""
    CREATE INDEX idx_cm_gene ON cellmarker_gene(gene, sample_class, tissue_class);
    CREATE INDEX idx_pd_gene ON panglaodb_gene(gene, organ);
    CREATE INDEX idx_expr_case_diff ON cluster_expr(case_id, diff_pct DESC);
    """)
    conn.commit()
    conn.close()
    size_mb = os.path.getsize(DB_PATH) / (1024 * 1024)
    print(f"  Expression lookup rows: {total_expr:,}")
    print(f"DONE -> {DB_PATH} ({size_mb:.2f} MB)")


if __name__ == "__main__":
    main()
