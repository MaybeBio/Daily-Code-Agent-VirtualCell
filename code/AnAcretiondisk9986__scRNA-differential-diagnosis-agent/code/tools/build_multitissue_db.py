r"""
build_multitissue_db.py
Merges all per-organ cohorts under D:\探索\benchmark_v2\cohorts\* into a single
globally shuffled, strictly blinded Multi-Tissue Benchmark + SQLite Knowledge &
Expression Database (bio_sandbox_v2.sqlite), including exact per-dataset measured
gene universes (`dataset_genes` + `case_dataset`) so `bio_tools.py` distinguishes
`NOT_IN_DATASET_GENOME` from biological `ABSENT`.
"""
import csv
import glob
import json
import os
import random
import sqlite3
from collections import defaultdict

BASE = r"D:\探索"
V2_DIR = os.path.join(BASE, "benchmark_v2")
COHORTS_DIR = os.path.join(V2_DIR, "cohorts")
DB_PATH = os.path.join(V2_DIR, "bio_sandbox_v2.sqlite")
BLINDED_JSON = os.path.join(V2_DIR, "benchmark_cases_blinded.json")
ANSWER_CSV = os.path.join(V2_DIR, "benchmark_answer_key.csv")

CM_CSV = os.path.join(BASE, "data", "CellMarker", "CellMarker2.0_Human_markers.csv")
PD_CSV = os.path.join(BASE, "data", "PanglaoDB", "PanglaoDB_markers_human.csv")


def main():
    cohort_dirs = sorted(
        d for d in glob.glob(os.path.join(COHORTS_DIR, "*")) if os.path.isdir(d)
    )
    if not cohort_dirs:
        raise SystemExit(f"No cohort folders found under {COHORTS_DIR}")

    print(f"Found {len(cohort_dirs)} cohorts: {[os.path.basename(d) for d in cohort_dirs]}")

    raw_cases = []
    raw_answers = []
    cohort_expr_files = []
    cohort_gene_sets = {}

    for cdir in cohort_dirs:
        cname = os.path.basename(cdir)
        cjson = os.path.join(cdir, "cases_raw.json")
        cans = os.path.join(cdir, "answer_key_raw.csv")
        cexpr = os.path.join(cdir, "cluster_gene_stats_raw.csv")
        cgenes = os.path.join(cdir, "dataset_genes.txt")
        if not (os.path.exists(cjson) and os.path.exists(cans) and os.path.exists(cexpr)):
            print(f"  [SKIP] Incomplete cohort folder: {cname}")
            continue

        with open(cjson, "r", encoding="utf-8") as f:
            cs = json.load(f)
        for c in cs:
            c.setdefault("dataset", cname)
            c["_uid"] = f"{cname}__{c['case_id']}"
            raw_cases.append(c)

        with open(cans, "r", encoding="utf-8-sig", newline="") as f:
            for r in csv.DictReader(f):
                r.setdefault("dataset", cname)
                r["_uid"] = f"{cname}__{r['case_id']}"
                raw_answers.append(r)

        cohort_expr_files.append((cname, cexpr))
        if os.path.exists(cgenes):
            with open(cgenes, "r", encoding="utf-8") as f:
                cohort_gene_sets[cname] = {line.strip().upper() for line in f if line.strip()}
        print(f"  Loaded cohort '{cname}': {len(cs)} cases, {len(cohort_gene_sets.get(cname, [])):,} measured genes")

    # Globally shuffle and assign opaque MT_001 .. MT_NNN IDs
    uids = [c["_uid"] for c in raw_cases]
    rng = random.Random(20261126)
    shuffled = list(uids)
    rng.shuffle(shuffled)
    id_map = {uid: f"MT_{i:03d}" for i, uid in enumerate(shuffled, 1)}

    # Write blinded JSON (stripped of internal _uid; sorted purely by MT_001..MT_NNN)
    blind_cases = []
    case_ds_rows = []
    for c in raw_cases:
        nc = {k: v for k, v in c.items() if k != "_uid"}
        nc["case_id"] = id_map[c["_uid"]]
        blind_cases.append(nc)
        case_ds_rows.append((nc["case_id"], nc["dataset"]))
    blind_cases.sort(key=lambda x: x["case_id"])
    with open(BLINDED_JSON, "w", encoding="utf-8") as f:
        json.dump(blind_cases, f, ensure_ascii=False, indent=2)

    # Write answer key
    ans_fields = [
        "case_id", "dataset", "tissue", "original_id", "condition",
        "source_cluster", "ground_truth", "acceptable_synonyms",
        "parent_class", "should_abstain", "perturbation_notes",
    ]
    ans_out = []
    for r in raw_answers:
        uid = r["_uid"]
        ans_out.append({
            "case_id": id_map[uid],
            "dataset": r.get("dataset", ""),
            "tissue": r.get("tissue", ""),
            "original_id": r["case_id"],
            "condition": r["condition"],
            "source_cluster": r.get("source_cluster", ""),
            "ground_truth": r["ground_truth"],
            "acceptable_synonyms": r.get("acceptable_synonyms", ""),
            "parent_class": r.get("parent_class", ""),
            "should_abstain": r["should_abstain"],
            "perturbation_notes": r.get("perturbation_notes", ""),
        })
    ans_out.sort(key=lambda x: x["case_id"])
    with open(ANSWER_CSV, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=ans_fields)
        w.writeheader()
        w.writerows(ans_out)

    # Build unified SQLite v2 database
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
    CREATE TABLE case_dataset (
        case_id TEXT PRIMARY KEY,
        dataset TEXT NOT NULL
    );
    CREATE TABLE dataset_genes (
        dataset TEXT NOT NULL,
        gene TEXT NOT NULL,
        PRIMARY KEY (dataset, gene)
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

    print("[1/4] Indexing CellMarker 2.0 ...")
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
            cm_pmids[(cname, sclass, tclass, gene)].add(pmid or "NA")
            cm_genes_by_set[(cname, sclass, tclass)].add(gene)
    cur.executemany("INSERT INTO cellmarker_gene VALUES (?,?,?,?,?)",
                    [(k[0], k[1], k[2], k[3], len(v)) for k, v in cm_pmids.items()])
    cur.executemany("INSERT INTO cellmarker_set_size VALUES (?,?,?,?)",
                    [(k[0], k[1], k[2], len(v)) for k, v in cm_genes_by_set.items()])

    print("[2/4] Indexing PanglaoDB ...")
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
    cur.executemany("INSERT INTO panglaodb_gene VALUES (?,?,?,?,?)",
                    [(k[0], k[1], k[2], v[0], v[1]) for k, v in pd_rows.items()])
    cur.executemany("INSERT INTO panglaodb_set_size VALUES (?,?,?)",
                    [(k[0], k[1], len(v)) for k, v in pd_genes_by_set.items()])

    print("[3/4] Indexing dataset gene universes & case mappings ...")
    cur.executemany("INSERT OR REPLACE INTO case_dataset VALUES (?,?)", case_ds_rows)
    for ds, gset in cohort_gene_sets.items():
        cur.executemany("INSERT OR IGNORE INTO dataset_genes VALUES (?,?)", [(ds, g) for g in gset])

    print("[4/4] Indexing multi-tissue cluster expression rows ...")
    total_expr = 0
    batch = []
    for cname, cexpr in cohort_expr_files:
        with open(cexpr, "r", encoding="utf-8-sig", newline="") as f:
            for r in csv.DictReader(f):
                uid = f"{cname}__{r['case_id']}"
                if uid not in id_map:
                    continue
                batch.append((
                    id_map[uid],
                    r["gene"].strip().upper(),
                    float(r["avg_log_exp"]),
                    float(r["bg_log_exp"]),
                    float(r["pct_in"]),
                    float(r["pct_out"]),
                    float(r["diff_pct"]),
                ))
                if len(batch) >= 20000:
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
    mb = os.path.getsize(DB_PATH) / (1024 * 1024)
    print(f"DONE -> {len(blind_cases)} globally blinded cases | {total_expr:,} expr rows | {DB_PATH} ({mb:.2f} MB)")


if __name__ == "__main__":
    main()
