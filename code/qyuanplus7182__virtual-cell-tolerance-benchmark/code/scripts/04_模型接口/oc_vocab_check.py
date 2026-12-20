# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
import os
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")

"""检查 Tamura Nectin-2+ 单核细胞签名基因在 OrbitCell 面板中的成员资格。"""
import gzip
import json

raw = open(os.path.join(LOCAL_RUNTIME, "orbitcell_crossval/vocab_mrna.json"), "rb").read()
if raw[:4] == b"\x28\xb5\x2f\xfd":
    from compression import zstd
    raw = zstd.decompress(raw)
d = json.loads(raw.decode("utf-8", "replace"))
syms = set()

def collect(o):
    if isinstance(o, dict):
        for v in o.values():
            collect(v)
    elif isinstance(o, list):
        for it in o:
            if isinstance(it, str):
                syms.add(it)

collect(d)
print("vocab total strings:", len(syms))
SIG_UP = ["NECTIN2", "HMOX1", "MERTK", "MARCO", "CD163", "IL1R2", "IL10",
          "THBS1", "S100A8", "S100A12", "PIM1", "PIM3", "IL1B", "CTSL",
          "NAMPT", "OSM", "GPR84", "TREM1", "EDNRB", "HIF1A", "ADM"]
SIG_DN = ["CLEC12A", "HLA-DMB", "CIITA", "OLIG1", "S1PR3", "LGALS2"]
print("\n-- Nectin-2+ 单核细胞签名(UP) --")
for g in SIG_UP:
    print(f"  {g:8s} in-panel={g in syms}")
print("-- 签名(DOWN侧) --")
for g in SIG_DN:
    print(f"  {g:8s} in-panel={g in syms}")
