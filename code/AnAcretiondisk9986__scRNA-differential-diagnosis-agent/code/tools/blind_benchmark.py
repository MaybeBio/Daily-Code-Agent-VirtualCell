"""
blind_benchmark.py
Idempotently assign opaque randomized blind IDs (CASE_01 .. CASE_27) to all 27 cases
so NO condition/lineage hint can ever leak through case_id into LLM prompts or SQLite.
"""
import csv
import json
import os
import random
import shutil

BASE = r"D:\探索"
BENCH_DIR = os.path.join(BASE, "benchmark")
ORIG_DIR = os.path.join(BENCH_DIR, "unblinded_backup")

BLINDED_JSON = os.path.join(BENCH_DIR, "benchmark_cases_blinded.json")
ANSWER_CSV = os.path.join(BENCH_DIR, "benchmark_answer_key.csv")
EXPR_CSV = os.path.join(BENCH_DIR, "cluster_gene_stats_all27.csv")


def main():
    os.makedirs(ORIG_DIR, exist_ok=True)
    orig_json = os.path.join(ORIG_DIR, "benchmark_cases_raw.json")
    orig_ans = os.path.join(ORIG_DIR, "benchmark_answer_key_raw.csv")
    orig_expr = os.path.join(ORIG_DIR, "cluster_gene_stats_raw.csv")

    # Back up unblinded originals once so script is 100% idempotent
    if not os.path.exists(orig_json):
        shutil.copy2(BLINDED_JSON, orig_json)
        shutil.copy2(ANSWER_CSV, orig_ans)
        shutil.copy2(EXPR_CSV, orig_expr)

    with open(orig_json, "r", encoding="utf-8") as f:
        cases = json.load(f)

    orig_ids = [c["case_id"] for c in cases]
    rng = random.Random(20261126)
    shuffled = list(orig_ids)
    rng.shuffle(shuffled)
    id_map = {old_id: f"CASE_{i:02d}" for i, old_id in enumerate(shuffled, 1)}

    # 1) Rewrite blinded JSON sorted by CASE_01..CASE_27 (zero hint of original order or condition!)
    blind_cases = []
    for c in cases:
        nc = dict(c)
        nc["case_id"] = id_map[c["case_id"]]
        blind_cases.append(nc)
    blind_cases.sort(key=lambda x: x["case_id"])
    with open(BLINDED_JSON, "w", encoding="utf-8") as f:
        json.dump(blind_cases, f, ensure_ascii=False, indent=2)

    # 2) Rewrite answer key with case_id = CASE_xx + original_id column
    with open(orig_ans, "r", encoding="utf-8-sig", newline="") as f:
        ans_rows = list(csv.DictReader(f))
    fieldnames = ["case_id", "original_id"] + [k for k in ans_rows[0].keys() if k != "case_id"]
    new_ans = []
    for r in ans_rows:
        old = r["case_id"]
        nr = dict(r)
        nr["original_id"] = old
        nr["case_id"] = id_map[old]
        new_ans.append(nr)
    new_ans.sort(key=lambda x: x["case_id"])
    with open(ANSWER_CSV, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(new_ans)

    # 3) Rewrite cluster_gene_stats_all27.csv with opaque CASE_xx IDs
    n_rows = 0
    with open(orig_expr, "r", encoding="utf-8-sig", newline="") as fin, \
         open(EXPR_CSV, "w", encoding="utf-8", newline="") as fout:
        reader = csv.DictReader(fin)
        writer = csv.DictWriter(fout, fieldnames=reader.fieldnames)
        writer.writeheader()
        for r in reader:
            r["case_id"] = id_map[r["case_id"]]
            writer.writerow(r)
            n_rows += 1

    print(f"Re-blinded {len(id_map)} cases -> CASE_01..CASE_{len(id_map):02d} | expr rows: {n_rows:,}")
    print("Sample mapping (kept ONLY in benchmark_answer_key.csv):")
    for r in new_ans[:5]:
        print(f"  {r['case_id']} <- {r['original_id']} ({r['condition']})")


if __name__ == "__main__":
    main()
