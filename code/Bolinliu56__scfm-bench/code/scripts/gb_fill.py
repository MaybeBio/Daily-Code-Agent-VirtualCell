#!/usr/bin/env python3
"""Substitute computed statistics and generated tables into the manuscript template."""
import json
import os
import re

ROOT = "/Users/liubolin/Desktop/scfm_bench"
RES = os.path.join(ROOT, "results_gb")

src = open(os.path.join(ROOT, "manuscript_GB_template.md")).read()
T = json.load(open(os.path.join(RES, "tokens.json")))

for name in ("table1_datasets", "table2_metrics", "table3_ablation"):
    path = os.path.join(RES, name + ".md")
    table = open(path).read().strip() if os.path.exists(path) else "_table missing_"
    src = src.replace("{{%s}}" % name.upper(), table)

for k, v in T.items():
    src = src.replace("{{%s}}" % k, str(v))

left = sorted(set(re.findall(r"\{\{([A-Z0-9_]+)\}\}", src)))
if left:
    print("UNRESOLVED tokens:", left)
    for k in left:
        src = src.replace("{{%s}}" % k, "NA")

out = os.path.join(ROOT, "manuscript_GB_v1.md")
open(out, "w").write(src)
words = len(re.findall(r"\b\w+\b", src))
print(f"wrote {out} | ~{words} words | unresolved={len(left)}")
