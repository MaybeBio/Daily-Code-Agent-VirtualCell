# -*- coding: utf-8 -*-


r"""
collect_factor_vectors.py — W5 逐因子预测向量 checkpoint 采集(2026-12-11)
==========================================================================
背景: 原 t2v3_blind.py 盲筛只落盘 corr 数值, 未存基因级向量, 导致 v4 轴重算不可行。
本脚本按主会话裁决包方案①重跑 88 因子 predict, 逐条落盘向量, 可断点续跑。

口径(逐位对齐原盲筛 t2v3_blind.py:164-180):
  payload = {actions:[{type:cytokine,name}], hours:24.0, reference_mode:paired_control,
             time_steps:1, sampling_steps:0, top_k:1324, return_full_panel:false,
             response_format:json, compact_wire:true, preset_name:pbmc}
  向量 = {e.symbol: e.delta_mean for e in d["top_upregulated"]}

用法:
  python314 -I -X utf8 collect_factor_vectors.py --selftest          # 上线自检: IFN-gamma 复现 0.254/0.137/n104
  python314 -I -X utf8 collect_factor_vectors.py --collect           # 正式采集(断点续跑)
  python314 -I -X utf8 collect_factor_vectors.py --collect --limit 10 # 试跑10发
纪律: 429 退避90s; 连续2次429立即停跑写状态(等主会话); key2/3; 预算88发。
"""
import argparse
import io
import json
import os
import random
import sys
import time
import urllib.error
import urllib.request

from scipy.stats import spearmanr

# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")
LOCAL_WORKSPACE = os.environ.get("VCTB_LOCAL_WORKSPACE", "./local_workspace")
BASE = "https://api.orbitcell.cn"
KEY_FILE = r"orbitcell_keys.txt"
SRC = os.path.join(LOCAL_RUNTIME, "orbitcell_crossval")
OUT = os.path.join(LOCAL_WORKSPACE, "research_work/results/factor_vectors")
os.makedirs(OUT, exist_ok=True)

BLIND = json.load(io.open(SRC + r"\t2v3_blindscreen.json", encoding="utf-8"))
TRUTH = json.load(io.open(SRC + r"\t2v3_blind_truth.json", encoding="utf-8"))
TB = TRUTH["tot_bpar_full"]
TS = TRUTH["tot_sta_full"]
GIDX = {g: i for i, g in enumerate(TRUTH["genes"])}
FACTORS = sorted(BLIND.keys())  # 88 (87因子+TGF-beta1)
UA = "t2v3-recollect/1.0 (research)"

keys = [ln.strip() for ln in io.open(KEY_FILE, encoding="utf-8") if ln.strip()][1:]  # key2/3


def predict(name, timeout=60):
    payload = {"actions": [{"type": "cytokine", "name": name}],
               "hours": 24.0, "reference_mode": "paired_control",
               "time_steps": 1, "sampling_steps": 0, "top_k": 1324,
               "return_full_panel": False, "response_format": "json",
               "compact_wire": True, "preset_name": "pbmc"}
    order = list(keys)
    random.shuffle(order)
    last = None
    consec429 = 0
    for key in order * 2:
        req = urllib.request.Request(
            BASE + "/v1/perturbation/predict",
            data=json.dumps(payload).encode("utf-8"),
            headers={"Content-Type": "application/json",
                     "Authorization": "Bearer " + key,
                     "User-Agent": UA}, method="POST")
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                d = json.loads(r.read().decode("utf-8", "replace"))
            return d, None
        except urllib.error.HTTPError as e:
            last = e
            code = e.code
            e.read(200)
            if code == 429:
                consec429 += 1
                print(f"    HTTP 429 (连续{consec429}) → sleep 90s", flush=True)
                if consec429 >= 2:
                    return None, "CONSEC_429x2_PAUSE"
                time.sleep(90)
                continue
            consec429 = 0
            if code in (502, 503, 504, 524):
                time.sleep(5)
                continue
            return None, f"HTTP{code}"
        except Exception as e:
            last = e
            return None, f"{type(e).__name__}:{str(e)[:60]}"
    return None, f"EXHAUSTED:{type(last).__name__}"


def vector_from(d):
    return {e["symbol"]: float(e["delta_mean"]) for e in (d.get("top_upregulated") or [])}


def corr_bpar_sta(vec):
    sh = [g for g in vec if g in GIDX]
    p = [vec[g] for g in sh]
    a = [TB[g] for g in sh]
    b = [TS[g] for g in sh]
    return (float(spearmanr(p, a).statistic), float(spearmanr(p, b).statistic), len(sh))


def selftest():
    """裁决包W5方向A: 自检判据=同刻self-repeat逐位一致(非vs旧值1e-6)。
    后端漂移已确认(⓪.5), 与旧值不一致是预期事实, 只记录不fail。"""
    print("=== 上线自检: 同刻self-repeat确定性 + 记录vs旧值漂移 ===", flush=True)
    d1, err = predict("IFN-gamma")
    d2, err2 = predict("IFN-gamma")
    if err or err2:
        print("SELFTEST_FAIL predict:", err, err2, flush=True)
        return False
    v1, v2 = vector_from(d1), vector_from(d2)
    sh = sorted(set(v1) & set(v2))
    maxdiff = max(abs(v1[g] - v2[g]) for g in sh)
    same = all(g in v1 and g in v2 for g in sh) and len(sh) == len(v1) == len(v2)
    cb, cs, n = corr_bpar_sta(v1)
    old = BLIND["IFN-gamma"]
    drift = {"old_blind": old,
             "new_backend_corr_bpar": round(cb, 3), "new_backend_corr_sta": round(cs, 3),
             "new_n": n, "vs_old": "DRIFTED (expected, see METHODS 0.5)"}
    print(f"  同刻repeat: n={len(sh)} max_abs_diff={maxdiff} same_keys={same}")
    print(f"  新后端 corr={cb:.3f}/{cs:.3f} n={n}; 旧值={old} → 漂移(预期)")
    print(f"  {'SELFTEST_PASS' if same and maxdiff < 1e-9 else 'SELFTEST_FAIL'}", flush=True)
    path = os.path.join(OUT, "IFN-gamma.json")
    json.dump({"factor": "IFN-gamma", "n_symbols": len(v1), "vector": v1,
               "backend": "20261211", "selftest": drift},
              io.open(path, "w", encoding="utf-8"), ensure_ascii=False)
    print("  自检向量已落盘:", path, flush=True)
    return same and maxdiff < 1e-9


def collect(limit=None):
    manifest = os.path.join(OUT, "_manifest.json")
    state = {"done": [], "failed": [], "paused": False, "started": time.strftime("%Y-%m-%d %H:%M:%S")}
    if os.path.exists(manifest):
        state = json.load(io.open(manifest, encoding="utf-8"))
    done = set(state["done"])
    todo = [f for f in FACTORS if f not in done]
    if limit:
        todo = todo[:limit]
    print(f"采集: 总{len(FACTORS)} 已完成{len(done)} 本轮待跑{len(todo)}", flush=True)
    for i, name in enumerate(todo, 1):
        path = os.path.join(OUT, f"{name}.json")
        if os.path.exists(path) and name not in done:
            done.add(name); state["done"] = sorted(done)
            json.dump(state, io.open(manifest, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
            continue
        d, err = predict(name)
        if err == "CONSEC_429x2_PAUSE":
            state["paused"] = True
            state["paused_at"] = time.strftime("%Y-%m-%d %H:%M:%S")
            state["paused_on"] = name
            json.dump(state, io.open(manifest, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
            print(f"[{i}/{len(todo)}] {name}: 连续2×429 → 暂停, 进度已保存({len(done)}/{len(FACTORS)})", flush=True)
            return
        if err:
            state["failed"].append({"factor": name, "err": err})
            json.dump(state, io.open(manifest, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
            print(f"[{i}/{len(todo)}] {name}: FAIL {err}", flush=True)
            continue
        vec = vector_from(d)
        json.dump({"factor": name, "n_symbols": len(vec), "vector": vec,
                   "backend": "20261211"},
                  io.open(path, "w", encoding="utf-8"), ensure_ascii=False)
        done.add(name)
        state["done"] = sorted(done)
        state["last"] = time.strftime("%Y-%m-%d %H:%M:%S")
        json.dump(state, io.open(manifest, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
        print(f"[{i}/{len(todo)}] {name}: OK {len(vec)} symbols ({len(done)}/{len(FACTORS)})", flush=True)
    print(f"COLLECT_DONE this round; done={len(done)}/{len(FACTORS)} failed={len(state['failed'])}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--collect", action="store_true")
    ap.add_argument("--limit", type=int)
    a = ap.parse_args()
    if a.selftest:
        if not selftest():
            sys.exit(3)
    elif a.collect:
        collect(a.limit)
    else:
        print("use --selftest or --collect")


if __name__ == "__main__":
    main()
