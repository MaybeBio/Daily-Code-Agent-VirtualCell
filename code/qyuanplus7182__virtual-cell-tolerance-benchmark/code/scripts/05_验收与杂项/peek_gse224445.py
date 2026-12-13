# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
import os
LOCAL_WORKPLACE = os.environ.get("VCTB_LOCAL_WORKPLACE", "./local_workplace")

"""窥探v2: 跳过#注释行, 找真实CSV表头。"""
import csv
import collections
import gzip

DL = os.path.join(LOCAL_WORKPLACE, "downloads/GSE224445")


def real_rows(path, n=3):
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        lines = [ln for ln in f if not ln.startswith("#")]
    return lines[:n]


p1 = DL + r"\GSM7022466_Bead0_Combined_SCMC_DBEC_MolsPerCell.csv.gz"
print("== MolsPerCell 真实头3行 ==")
for h in real_rows(p1):
    print("  ", h[:400].rstrip())

p2 = DL + r"\GSM7022466_Bead0_SCMC_Sample_Tag_Calls.csv.gz"
print("\n== Sample_Tag_Calls 真实头3行 ==")
for h in real_rows(p2):
    print("  ", h[:200].rstrip())

tags = collections.Counter()
for ln in real_rows(p2, 10 ** 9)[1:]:
    parts = ln.rstrip("\n").split(",")
    if len(parts) >= 3:
        tags[parts[2]] += 1
print("\n== Bead0 tag 分布 ==")
for k, v in tags.most_common(12):
    print(f"  {k}: {v}")
