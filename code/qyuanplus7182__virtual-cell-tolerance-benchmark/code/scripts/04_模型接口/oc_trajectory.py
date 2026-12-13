# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
import os
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")

r"""
oc_trajectory.py — OrbitCell trajectory/forecast 时序驱动 · 主会话实现(2026-12-11)
================================================================================
用途: IL-27 时序窗实验——在 pbmc 预设上追踪细胞因子(单药或双药)在 0-240h 的
预测表达演化, 找 STAT1(促炎)/STAT3(耐受) 臂翻转窗口。

端点语义(wheel cli.py 实锤): POST /v1/trajectory/forecast, preset 模式纯 JSON:
  {hours:[float列表], time_steps:int, top_k_dynamic:int, return_full_panel:bool,
   response_format:"wire"|"json", compact_wire:true, actions:[可选],
   watch_genes:[可选], preset_name:"pbmc"}
  hours 范围 0-240; 响应 wire → decode_matrix_wire → matrix[n_timepoints, n_genes]
  (obs=时间点)。delta 口径 = 各时间点行 − 0h 行(0h≈基线)。

用法(Hy 执行):
  python -I -X utf8 oc_trajectory.py --name il27 ^
    --hours 0,6,12,24,48,72,120,168,240 --action cytokine=IL-27 ^
    --out <结果目录>\il27.json
预算: 主会话已下 3 发(IL-27单药 / IL-27+TGFB1 / 单药重复=确定性检验), 上限4发。
"""
import argparse
import io
import json
import sys
import urllib.error
import urllib.request

sys.path.insert(0, LOCAL_RUNTIME)
from compression import zstd  # noqa: F401  (decode_matrix_wire 内部用)
import oc_wire_upload as ow

BASE = "https://api.orbitcell.cn"
KEY_FILE = ow.KEY_FILE
UA = "oc-trajectory/1.0 (research)"


def traj_forecast(hours, actions, preset="pbmc", watch_genes=None,
                  time_steps=2, top_k_dynamic=15, return_full_panel=True,
                  keys=None, timeout=180):
    """时序预测。actions: OC action dict 列表或 None(无扰动演化)。"""
    payload = {"hours": [float(h) for h in hours],
               "time_steps": int(time_steps),
               "top_k_dynamic": int(top_k_dynamic),
               "return_full_panel": bool(return_full_panel),
               "response_format": "wire" if return_full_panel else "json",
               "compact_wire": True}
    if actions:
        payload["actions"] = actions
    if watch_genes:
        payload["watch_genes"] = [str(g) for g in watch_genes]
    if preset:
        payload["preset_name"] = str(preset)
    body = json.dumps(payload, ensure_ascii=False).encode("utf-8")

    order = list(keys)[-2:]  # 只用 key2/3(key1 日配额已死)
    last = None
    for att, key in enumerate(order * 2):
        req = urllib.request.Request(
            f"{BASE}/v1/trajectory/forecast", data=body, method="POST",
            headers={"Authorization": f"Bearer {key}",
                     "Content-Type": "application/json", "User-Agent": UA})
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                raw = r.read()
            ctype_w = raw[:4] == b"\x28\xb5\x2f\xfd"
            dec = ow.decode_matrix_wire(raw, as_dense=True) if ctype_w \
                else json.loads(raw.decode("utf-8"))
            return {"wire": ctype_w, "hours": hours, "actions": actions,
                    "preset": preset, "decode": dec}
        except urllib.error.HTTPError as e:
            last = e
            print(f"  HTTP {e.code}: {e.read(150)!r}", file=sys.stderr, flush=True)
            if e.code == 429:
                import time
                time.sleep(90)
                continue
            if e.code in (502, 503, 504, 524) and att < 3:
                import time
                time.sleep(2 * (att + 1))
                continue
            raise
    raise last


def save_run(res, out_path):
    import numpy as np
    dec = res["decode"]
    if res["wire"]:
        mat = dec["matrix"]
        rec = {"hours": res["hours"], "actions": res["actions"],
               "preset": res["preset"], "wire": True,
               "obs_names": [str(x) for x in (dec.get("obs_names") or [])],
               "n_tp": int(mat.shape[0]), "n_genes": int(mat.shape[1]),
               "meta": {k: v for k, v in dec["meta"].items()
                        if not isinstance(v, list)},
               # 全面板: 每时间点 {symbol: delta_vs_0h}(0h 行=基线)
               "delta_vs_0h": {
                   str(tp): {str(sym): float(mat[t, j] - mat[0, j])
                             for j, sym in enumerate(dec["feature_names"])}
                   for t, tp in enumerate(dec.get("obs_names")
                                          or res["hours"])}}
    else:
        rec = {"wire": False, "json": dec, "hours": res["hours"],
               "actions": res["actions"], "preset": res["preset"]}
    io.open(out_path, "w", encoding="utf-8").write(
        json.dumps(rec, ensure_ascii=False))
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--name", required=True)
    ap.add_argument("--hours", default="0,6,12,24,48,72,120,168,240")
    ap.add_argument("--action", action="append", default=None,
                    help="cytokine=IL-27 格式, 可重复(最多2)")
    ap.add_argument("--preset", default="pbmc")
    ap.add_argument("--time-steps", type=int, default=2)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    hours = [float(x) for x in args.hours.split(",")]
    assert all(0 <= h <= 240 for h in hours), "hours 须在 0-240"
    actions = [ow.parse_action(a) for a in args.action] if args.action else None
    keys = ow.load_keys()
    print(f"trajectory {args.name}: hours={hours}, actions={actions}", flush=True)
    res = traj_forecast(hours, actions, preset=args.preset, keys=keys)
    rec = save_run(res, args.out)
    if rec.get("wire"):
        print(f"OK wire {rec['n_tp']}时间点 × {rec['n_genes']}基因, "
              f"obs={rec['obs_names'][:9]} -> {args.out}", flush=True)
        # 哨兵基因速览(各时间点 delta_vs_0h)
        for g in ["GBP1", "CXCL10", "IDO1", "CD274", "IL10", "SOCS3", "HMOX1"]:
            vals = [rec["delta_vs_0h"][str(tp)].get(g) for tp in rec["obs_names"]]
            if any(v is not None for v in vals):
                print(f"  {g}: " + " ".join(
                    f"{tp}h={v:+.2f}" if v is not None else f"{tp}h=?"
                    for tp, v in zip(rec["obs_names"], vals)), flush=True)
    else:
        print(f"OK json -> {args.out}", flush=True)


if __name__ == "__main__":
    main()
