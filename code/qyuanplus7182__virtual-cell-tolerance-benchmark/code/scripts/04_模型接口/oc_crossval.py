# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")

"""OrbitCell 交叉验证: 在 pbmc 预设上重跑 CellGemma 最后两个实验。
① IL10 单药(耐受样) ② IFN-gamma+IL-10 组合(攻击+耐受同给)
预设模式零上传, return_full_panel=false 拿轻量 JSON(top上下调榜)。
"""
import json
import os
import time
import urllib.error
import urllib.request

BASE = "https://api.orbitcell.cn"
KEY = open(r"orbitcell_key.txt",
           encoding="utf-8").read().strip()
OUT = os.path.join(LOCAL_RUNTIME, "orbitcell_crossval")
os.makedirs(OUT, exist_ok=True)

TOPK = 50


def predict(actions, hours=24.0, preset="pbmc", top_k=TOPK):
    payload = {
        "actions": actions,
        "hours": float(hours),
        "reference_mode": "paired_control",
        "time_steps": 1,
        "sampling_steps": 0,
        "top_k": int(top_k),
        "return_full_panel": False,
        "response_format": "json",
        "compact_wire": True,
        "preset_name": preset,
    }
    req = urllib.request.Request(
        BASE + "/v1/perturbation/predict",
        data=json.dumps(payload).encode("utf-8"),
        headers={"Content-Type": "application/json",
                 "Authorization": "Bearer " + KEY,
                 "User-Agent": "crossval/0.1"},
        method="POST")
    t0 = time.time()
    try:
        with urllib.request.urlopen(req, timeout=420) as r:
            body = r.read()
            dt = time.time() - t0
            print(f"  HTTP {r.status}, {len(body)} bytes, {dt:.1f}s")
            return json.loads(body.decode("utf-8", "replace"))
    except urllib.error.HTTPError as e:
        detail = e.read().decode("utf-8", "replace")[:800]
        print(f"  HTTP {e.code}: {detail}")
        return {"_error": detail, "_code": e.code}
    except Exception as e:
        print(f"  {type(e).__name__}: {e}")
        return {"_error": f"{type(e).__name__}: {e}"}


def show(tag, res):
    print(f"\n===== {tag} =====")
    if "_error" in res:
        print("ERROR:", res["_error"][:400])
        return
    # 打印顶层结构, 然后尽量人性化的上下调榜
    print("keys:", sorted(res.keys()))
    for k, v in res.items():
        if isinstance(v, (str, int, float, bool)):
            print(f"  {k} = {str(v)[:200]}")
    def dig(obj, path=""):
        if isinstance(obj, dict):
            for k, v in obj.items():
                if k.lower().find("up") >= 0 or k.lower().find("down") >= 0 \
                        or k.lower().find("top") >= 0 or k == "viability":
                    print(f"  {path}/{k}: {json.dumps(v, ensure_ascii=False)[:600]}")
                dig(v, path + "/" + k)
    dig(res)


JOBS = [
    ("IL10_single_pbmc", [{"type": "cytokine", "name": "IL-10"}]),
    ("IFNG_IL10_combo_pbmc", [{"type": "cytokine", "name": "IFN-gamma"},
                              {"type": "cytokine", "name": "IL-10"}]),
]

for name, actions in JOBS:
    print(f"\n>>> {name}: {actions}")
    res = predict(actions)
    with open(os.path.join(OUT, name + ".json"), "w",
              encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    print("  saved:", os.path.join(OUT, name + ".json"))
    show(name, res)

print("\nDONE")
