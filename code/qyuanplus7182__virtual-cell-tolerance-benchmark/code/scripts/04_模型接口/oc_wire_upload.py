# -*- coding: utf-8 -*-


"""
oc_wire_upload.py — OrbitCell 自定义基线(wire)上传模块 · 主会话实现(2026-12-10深夜)
================================================================================
用途: 绕过 pbmc 预设, 上传自己的基线表达矩阵(如 GSE173879 衰老成纤维细胞
pseudobulk)到 POST /v1/perturbation/predict, 做化合物扰动预测。

格式逆向自官方 wheel(orbitcell-0.1.0, orbitcell/wire.py + adapters.py +
client.py), 1:1 复刻, 零第三方依赖(multipart 手拼, zstd 用 Py3.14 标准库
compression.zstd, 服务器端 zstandard 包解标准帧互通)。

wire 编码(OCWIRE1):
  payload = np.savez( 无压缩 ):
     dense   float32   (dense 路径)  或  data/indices/indptr (csr 路径)
     feature_ids int32  = 词表行号(服务器按它对齐)
     meta_json   uint8  = JSON{magic:"OCWIRE1", modality:"mrna", format,
                        shape:[rows,cols], feature_names:[符号...], obs_names:[...]}
  整体 zstd(level=3) 压缩 → .ocwire 字节
上传:
  POST multipart/form-data:
     字段 payload_json = JSON 字符串{actions, hours, reference_mode,
                        time_steps:1, sampling_steps:0, top_k,
                        return_full_panel:false, response_format:"json",
                        compact_wire:true}
     文件 matrix_wire  = ("basal.ocwire", wire字节, application/octet-stream)
归一化(服务器期望 log1p(CP10k) 单细胞尺度, 负值拒绝):
  none    = 输入已是 log1p(CP10k) → 原样(controls_extra.json / 已归一数据)
  cp10k   = 单细胞/原始计数: 全基因 CP10k 行归一 → log1p → (多行则取均值
            = 单细胞 log1p 先归一再平均, 官方推荐路径, 无需 Jensen)
  jensen  = 预求和的 pseudobulk/bulk 原始 UMI: CP10k → NB-Jensen 解析校正
            E[log1p(CP10k_sc)] (wheel adapters.nb_jensen_expected_log1p 1:1 移植)

用法示例(衰老基线 senolytic 盲测):
  python -I -X utf8 oc_wire_upload.py ^
    --csv sen_baseline.csv --normalize none ^
    --action cytokine=IL-10 --hours 72 --top-k 1324 ^
    --out sen_il10.json
  --csv 格式: 首列组名, 其余列=基因符号, 每行一个 pseudobulk 组;
             多行时服务器视为多细胞基线(每行一个起始态)。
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
import uuid

import numpy as np
from compression import zstd  # Py3.14 标准库

# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")
BASE = "https://api.orbitcell.cn"
KEY_FILE = r"orbitcell_keys.txt"
VOCAB_FILE = os.path.join(LOCAL_RUNTIME, "orbitcell_crossval/vocab_mrna.json")
MAGIC = "OCWIRE1"
MIME = "application/octet-stream"
UA = "oc-wire-upload/1.0 (research)"


# ────────────────────────── 基础设施 ──────────────────────────
def load_keys(path=KEY_FILE):
    ks = [ln.strip() for ln in io.open(path, encoding="utf-8") if ln.strip()]
    assert ks, "key 文件为空"
    return ks


def load_vocab(path=VOCAB_FILE):
    """兼容旧签名: 只返回 (sym2i, count)。"""
    sym2i, _, n = load_vocab_full(path)
    return sym2i, n


def load_vocab_full(path=VOCAB_FILE):
    """返回 (sym2i, ens2i, count); ens2i 键已去版本号后缀(ENSG00000123456.5→...456)。"""
    raw = open(path, "rb").read()
    if raw[:4] == b"\x28\xb5\x2f\xfd":
        raw = zstd.decompress(raw)
    v = json.loads(raw)
    sym2i = {str(k).upper(): int(i) for k, i in v["symbol_to_idx"].items()}
    ens2i = {str(k).split(".")[0]: int(i) for k, i in v["ensembl_to_idx"].items()}
    return sym2i, ens2i, int(v.get("count", len(ens2i)))


def map_features(names, sym2i, ens2i):
    """官方adapters同序的基因映射: ENS前缀走Ensembl词表(去版本号), 其余走符号
    (大小写不敏感); 同一词表idx多列→由调用方对值取均值。
    返回 (fids升序, {fid: [列号...]}, stats)。"""
    agg = {}
    st = {"n_input": len(names), "by_ensembl": 0, "by_symbol": 0, "unmapped": 0}
    for j, nm in enumerate(names):
        s = str(nm).strip()
        fid = None
        if s.upper().startswith("ENS"):
            fid = ens2i.get(s.upper().split(".")[0])
            if fid is not None:
                st["by_ensembl"] += 1
        if fid is None:
            fid = sym2i.get(s.upper())
            if fid is not None:
                st["by_symbol"] += 1
        if fid is None:
            st["unmapped"] += 1
            continue
        agg.setdefault(fid, []).append(j)
    fids = sorted(agg)
    return fids, agg, st


# ────────────────────────── wire 编码 ──────────────────────────
def encode_matrix_wire(mat, feature_ids, feature_names, obs_names,
                       modality="mrna", zstd_level=3):
    """1:1 复刻 orbitcell.wire.encode_matrix_wire (dense 优先, 稀疏<30%自动转csr)。"""
    arr = np.asarray(mat, dtype=np.float32)
    if arr.ndim == 1:
        arr = arr[None, :]
    n_rows, n_cols = arr.shape
    meta = {"magic": MAGIC, "modality": str(modality)}

    nnz = int(np.count_nonzero(arr))
    csr_thresh = 0.30  # 官方: float32 且 cols>65535 时 0.30, 我们走同值
    if n_rows * n_cols >= 8192 and nnz / arr.size < csr_thresh:
        from scipy import sparse
        csr = sparse.csr_matrix(arr)
        meta.update(format="csr", shape=[n_rows, n_cols], nnz=int(csr.nnz))
        idx_dtype = np.uint16 if n_cols <= 65535 else np.uint32
        payload = {
            "data": np.asarray(csr.data, dtype=np.float32),
            "indices": np.asarray(csr.indices, dtype=idx_dtype),
            "indptr": np.asarray(csr.indptr, dtype=np.int64),
        }
    else:
        meta.update(format="dense", shape=[n_rows, n_cols])
        payload = {"dense": arr}

    payload["feature_ids"] = np.asarray(feature_ids, dtype=np.int32)
    payload["meta_json"] = np.frombuffer(
        json.dumps(dict(meta, feature_names=[str(x) for x in feature_names],
                        obs_names=[str(x) for x in obs_names]),
                   ensure_ascii=False).encode("utf-8"), dtype=np.uint8)
    buf = io.BytesIO()
    np.savez(buf, **payload)
    return zstd.compress(buf.getvalue(), level=zstd_level)


def decode_matrix_wire(wire_bytes, as_dense=False):
    """1:1 复刻 orbitcell.wire.decode_matrix_wire (return_full_panel=true 响应用)。"""
    raw = zstd.decompress(wire_bytes)
    with np.load(io.BytesIO(raw), allow_pickle=False) as npz:
        meta = json.loads(npz["meta_json"].tobytes().decode("utf-8"))
        assert meta.get("magic") == MAGIC, "非 OCWIRE1 载荷"
        shape = tuple(int(x) for x in meta["shape"])
        if meta["format"] == "csr":
            from scipy import sparse
            m = sparse.csr_matrix(
                (npz["data"].astype(np.float32, copy=False),
                 npz["indices"].astype(np.int32, copy=False),
                 npz["indptr"].astype(np.int64, copy=False)),
                shape=shape, dtype=np.float32)
            if as_dense:
                m = m.toarray()
        elif meta["format"] == "dense":
            m = npz["dense"].astype(np.float32, copy=False)
        else:
            raise ValueError("未知编码: " + meta["format"])
        return {"matrix": m, "feature_ids": npz["feature_ids"].astype(np.int64),
                "feature_names": meta.get("feature_names"),
                "obs_names": meta.get("obs_names"), "meta": meta}


# ────────────────────────── 归一化 ──────────────────────────
def nb_jensen_expected_log1p(cp10k_rate, s_quantum=4.5, r_disp=1.2):
    """1:1 移植 adapters.nb_jensen_expected_log1p (NB-Jensen 解析校正, scipy 实现)。"""
    from scipy.special import roots_genlaguerre, gammaln, digamma
    arr = np.maximum(np.asarray(cp10k_rate, dtype=np.float64), 0.0)
    if arr.size == 0:
        return arr.astype(np.float32)
    x_lag, w_lag = roots_genlaguerre(96, r_disp - 1.0)
    w_norm = w_lag / np.sum(w_lag)
    g_unit = x_lag / r_disp
    grid_x = np.concatenate([[0.0], np.geomspace(1e-6, 2e4, 2047)])
    m = (grid_x[:, None] * g_unit[None, :]) / s_quantum
    psi = np.zeros_like(m)
    small = m <= 30.0
    if np.any(small):
        ms = m[small][:, None]
        k = np.arange(1, 96, dtype=np.float64)[None, :]
        lpmf = -ms + k * np.log(np.maximum(ms, 1e-300)) - gammaln(k + 1.0)
        psi[small] = (np.exp(lpmf) * np.log1p(s_quantum * k)).sum(axis=1)
    if np.any(~small):
        mb = m[~small]
        sb = s_quantum * mb
        psi[~small] = (np.log1p(sb) - 0.5 * (s_quantum * sb) / np.square(1.0 + sb)
                       + (s_quantum ** 2 * sb * (2.0 * sb - 1.0))
                       / (6.0 * np.power(1.0 + sb, 4)))
    grid_y = (psi * w_norm[None, :]).sum(axis=1)
    out = np.interp(arr.ravel(), grid_x, grid_y).reshape(arr.shape)
    beyond = arr > grid_x[-1]
    if np.any(beyond):
        out[beyond] = np.log1p(arr[beyond]) + float(digamma(r_disp) - np.log(r_disp))
    return np.maximum(out, 0.0).astype(np.float32)


def normalize_matrix(rows, symbols, mode):
    """rows: list[dict symbol->value] 或 2D array; 返回归一化后的 float32 矩阵。
    cp10k/jensen 模式下必须先用【全部输入基因】归一, 再切到映射词表的列。"""
    X = np.asarray(rows, dtype=np.float64)
    if X.ndim == 1:
        X = X[None, :]
    if X.min() < -1e-4:
        raise ValueError(f"输入含负值(min={X.min():.4f}), 服务器拒绝 z-score 残差")
    mode = (mode or "none").lower()
    if mode == "none":
        return np.maximum(X, 0.0).astype(np.float32)
    if mode == "log2chip":
        # 已log化的芯片/RNA-seq值(如log2 RMA): 2^x 反变换回线性强度, 再走cp10k→log1p
        X = np.power(2.0, np.maximum(X, 0.0))
        mode = "cp10k"
    if mode not in ("cp10k", "jensen"):
        raise ValueError("normalize 仅支持 none/cp10k/log2chip/jensen")
    rs = X.sum(axis=1)
    scale = np.where(rs > 0, 1e4 / np.maximum(rs, 1e-8), 0.0)
    cp = X * scale[:, None]
    if mode == "jensen":
        cp = nb_jensen_expected_log1p(cp)
    else:
        cp = np.log1p(np.maximum(cp, 0.0))
    return cp.astype(np.float32)


# ────────────────────────── API 客户端 ──────────────────────────
def _multipart(fields, files):
    """手拼 multipart/form-data。files: {field: (filename, bytes, ctype)}"""
    b = "----ocwire" + uuid.uuid4().hex
    out = io.BytesIO()
    for k, v in fields.items():
        out.write(f"--{b}\r\nContent-Disposition: form-data; name=\"{k}\"\r\n\r\n".encode())
        out.write(v if isinstance(v, bytes) else str(v).encode("utf-8"))
        out.write(b"\r\n")
    for k, (fn, data, ct) in files.items():
        out.write((f"--{b}\r\nContent-Disposition: form-data; name=\"{k}\"; "
                   f"filename=\"{fn}\"\r\nContent-Type: {ct}\r\n\r\n").encode())
        out.write(data)
        out.write(b"\r\n")
    out.write(f"--{b}--\r\n".encode())
    return out.getvalue(), b


def predict_upload(actions, mat, feature_ids, feature_names, keys, vocab_n,
                   hours=24.0, top_k=50, return_full_panel=False,
                   reference_mode="paired_control", timeout=180):
    """上传自定义基线的 predict。mat: 已归一 float32 [n组, n映射基因]。"""
    payload = {"actions": actions, "hours": float(hours),
               "reference_mode": str(reference_mode), "time_steps": 1,
               "sampling_steps": 0, "top_k": int(top_k),
               "return_full_panel": bool(return_full_panel),
               "response_format": "wire" if return_full_panel else "json",
               "compact_wire": True}
    wire = encode_matrix_wire(mat, feature_ids, feature_names,
                              [f"basal_{i}" for i in range(mat.shape[0])])
    body, boundary = _multipart(
        {"payload_json": json.dumps(payload, ensure_ascii=False)},
        {"matrix_wire": ("basal.ocwire", wire, MIME)})
    order = list(keys)
    random.shuffle(order)  # 打散 key 负载
    last = None
    for attempt, key in enumerate(order * 2):  # 池轮换两圈
        req = urllib.request.Request(
            f"{BASE}/v1/perturbation/predict", data=body, method="POST",
            headers={"Authorization": f"Bearer {key}",
                     "Content-Type": f"multipart/form-data; boundary={boundary}",
                     "User-Agent": UA})
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return json.loads(r.read().decode("utf-8"))
        except urllib.error.HTTPError as e:
            last = e
            print(f"  HTTP {e.code} (key#{order.index(key) % len(order) + 1})"
                  f" {e.read(200)!r}", file=sys.stderr, flush=True)
            if e.code == 429:
                time.sleep(90 if attempt < len(order) else 600)
                continue
            if e.code in (502, 503, 504, 524) and attempt < 5:
                time.sleep(2 * (attempt + 1))
                continue
            raise
    raise last


# ────────────────────────── 高层入口 ──────────────────────────
def predict_from_gene_vector(actions, gene2val, keys, sym2i, hours=24.0,
                             top_k=50, normalize="none", tag="upload",
                             ens2i=None):
    """gene2val: dict 基因标识(符号或ENSG ID)→表达值(单个 pseudobulk 组)。"""
    fids, agg, mst = map_features(gene2val.keys(), sym2i, ens2i or {})
    items = list(gene2val.items())
    mat = np.array([[float(np.mean([items[c][1] for c in agg[i]]))
                     for i in fids]], dtype=np.float32)
    mat = normalize_matrix(mat, None, normalize)
    resp = predict_upload(actions, mat, fids, [f"fid{i}" for i in fids],
                          keys, len(fids), hours=hours, top_k=top_k)
    report = {"mapped": len(fids), "unmapped": mst["unmapped"],
              "by_ensembl": mst["by_ensembl"], "by_symbol": mst["by_symbol"],
              "tag": tag}
    return resp, report


# ────────────────────────── CLI ──────────────────────────
def parse_action(s):
    """'cytokine=IL-10' / 'drug=Dimethyl_fumarate' / 'gene=GBP1,knockdown'"""
    kind, rest = s.split("=", 1)
    a = {"type": kind}
    if "," in rest:
        name, op = rest.rsplit(",", 1)
        a["name"] = name
        a["direction" if kind == "gene" else "modality"] = op
    else:
        a["name"] = rest
    return a


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True, help="pseudobulk CSV: 首列组名+基因符号列")
    ap.add_argument("--action", action="append", required=True, help="见 parse_action")
    ap.add_argument("--hours", type=float, default=24.0)
    ap.add_argument("--top-k", type=int, default=1324)
    ap.add_argument("--normalize", default="none", choices=["none", "cp10k", "jensen"])
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    keys = load_keys()
    sym2i, ens2i, _ = load_vocab_full()
    lines = io.open(args.csv, encoding="utf-8-sig").read().strip().splitlines()
    header = lines[0].split(",")
    genes = header[1:]
    rows = [ln.split(",") for ln in lines[1:] if ln.strip()]
    groups = [r[0] for r in rows]
    X = np.array([[float(x) for x in r[1:]] for r in rows], dtype=np.float64)

    fids, agg, mst = map_features(genes, sym2i, ens2i)
    # 同fid多列取均值; 表达覆盖度=已映射列值和占总和比(比行数覆盖率更贴近预测质量)
    Xsub = np.stack([X[:, agg[i]].mean(axis=1) for i in fids], axis=1).astype(np.float32)
    total = float(X.sum())
    covered = float(sum(X[:, c].sum() for cols in agg.values() for c in cols))
    Xn = normalize_matrix(Xsub, None, args.normalize)
    actions = [parse_action(a) for a in args.action]
    print(f"上传: {Xn.shape[0]}组 × {len(fids)}映射基因 "
          f"(ens映射{mst['by_ensembl']}/符号{mst['by_symbol']}/未映射{mst['unmapped']}; "
          f"表达覆盖{covered / max(total, 1e-9) * 100:.1f}%), actions={actions}", flush=True)
    resp = predict_upload(actions, Xn, fids, [f"fid{i}" for i in fids],
                          keys, len(fids), hours=args.hours, top_k=args.top_k)
    io.open(args.out, "w", encoding="utf-8").write(
        json.dumps(resp, ensure_ascii=False, indent=1))
    up = resp.get("top_upregulated") or []
    dn = resp.get("top_downregulated") or []
    print(f"OK -> {args.out}  up{len(up)}/down{len(dn)}")
    if up:
        print("  top5↑:", [(d.get("symbol"), round(d.get("delta_mean", 0), 2))
                           for d in up[:5]])


if __name__ == "__main__":
    main()
