# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
import os
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")

"""枚举字典里的 cytokine / celltype / contrast 取值, 定位 IFN-gamma 与 IL-10。"""
import csv
import collections

P = os.path.join(LOCAL_RUNTIME, "parse_truth/human_cytokine_dict_mini.csv")
cyto = collections.Counter()
ctype = collections.Counter()
contrast = collections.Counter()
n = 0
with open(P, encoding="utf-8", errors="replace") as f:
    rdr = csv.DictReader(f)
    for row in rdr:
        n += 1
        cyto[row["cytokine"]] += 1
        ctype[row["celltype"]] += 1
        contrast[row["contrast"]] += 1
        if n == 1:
            print("first contrast:", row["contrast"], "| ctype:",
                  row["celltype"], "| cyto:", row["cytokine"],
                  "| donors:", row["num_donors"])

print("\nrows:", n)
print("\n== cytokines(", len(cyto), ") ==")
for k, v in sorted(cyto.items()):
    print(f"  {k:24s} {v}")
print("\n== cell types(", len(ctype), ") ==")
for k, v in sorted(ctype.items()):
    print(f"  {k:32s} {v}")
print("\n== contrast 样式(前5) ==")
for k, v in list(contrast.items())[:5]:
    print("  ", k, v)
