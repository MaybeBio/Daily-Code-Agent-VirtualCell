# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")

"""跨实验候选名次总表: 所有retrieve运行中关键候选的名次。"""
import glob
import json
import os

d = os.path.join(LOCAL_RUNTIME, "orbitcell_crossval")
files = sorted(glob.glob(os.path.join(d, "t2*.json")))
watch = ["IL-10", "TGF-beta1", "IL-27", "IL-26", "IL-13", "IL-4",
         "IFN-gamma", "TNF-alpha", "BAFF", "CD40L", "LPS_TLR4",
         "Bestatin", "Dimethyl fumarate", "Pexidartinib", "Ribociclib",
         "Cilostazol", "Curcumin", "Tetracycline", "Glycyrrhizic acid"]
for f in files:
    try:
        j = json.load(open(f, encoding="utf-8"))
    except Exception:
        continue
    cands = j.get("candidates")
    if not cands:
        continue
    name = os.path.basename(f)
    rm = {c["name"]: c["rank"] for c in cands}
    n = len(cands)
    print(f"\n{name} (top{n})")
    for w in watch:
        hit = [k for k in rm if k.lower().find(w.lower()) >= 0]
        print(f"   {w:20s} {'#' + str(rm[hit[0]]) if hit else '—'}")
