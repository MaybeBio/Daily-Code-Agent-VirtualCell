# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
LOCAL_WORKPLACE = os.environ.get("VCTB_LOCAL_WORKPLACE", "./local_workplace")

r"""
download_data.py — 研究原始数据分步下载器(2026-12-11) · W3 可用性包
====================================================================
只从原始来源(GEO FTP / GitHub)下载, 不转传、不镜像本项目私有文件。
所有直链已于 2026-12-11 用 urllib HEAD 核验(HTTP 200 + Content-Length)。

用法:
  python314\python.exe -I -X utf8 download_data.py --list        # 列出全部条目
  python314\python.exe -I -X utf8 download_data.py --group core  # 下载核心集
  python314\python.exe -I -X utf8 download_data.py --id GSE173879 # 下载单条
  python314\python.exe -I -X utf8 download_data.py --all --verify # 全部+校验大小
默认下载到 LOCAL_WORKSPACE/downloads（env VCTB_LOCAL_WORKSPACE，缺省
./local_workspace），可用 --dest 改。
curl 需带 --ssl-no-revoke(schannel 吊销离线报错); 本脚本用 urllib+unverified ctx 绕过。
"""
import argparse
import hashlib
import io
import os
import ssl
import sys
import urllib.request

CTX = ssl._create_unverified_context()
UA = {"User-Agent": "research-data-availability/1.0"}
DEFAULT_DEST = os.path.join(LOCAL_WORKPLACE, "downloads")

# id -> (url, 期望字节, 本地相对路径, MD5或None, 分组, 说明)
DATA = {
    "GSE173879_RAW": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE173nnn/GSE173879/suppl/GSE173879_RAW.tar",
        218112000, "GSE173879/GSE173879_RAW.tar",
        "ac7d5c08086dc2942e6634104422de0d", "core",
        "senolytic 真值队列 10x 原始 count(13 GSM, 含 3 个 navitoclax 臂)"),
    "GSE276742_h5ad": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE276nnn/GSE276742/suppl/GSE276742_final_total.h5ad",
        5387235866, "GSE276742/GSE276742_final_total.h5ad", None, "heavy",
        "E2 分解队列 88,940 细胞×21,799 基因; 注意另有 380MB 的 _cell.h5ad 内部损坏(EOF=2.58GB), 勿用"),
    "GSE276742_RAW": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE276nnn/GSE276742/suppl/GSE276742_RAW.tar",
        3604480, "GSE276742/GSE276742_RAW.tar", None, "core",
        "小补充包(实测内部是 TCR/BCR contig 表, 无细胞标签)"),
    "GSE22229_matrix": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE22nnn/GSE22229/matrix/GSE22229_series_matrix.txt.gz",
        17440014, "multi_cohort/GSE22229_series_matrix.txt.gz", None, "core",
        "TOL-SI / HV-SI 轴(GPL570, probe 级)"),
    "GSE28842_matrix": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE28nnn/GSE28842/matrix/GSE28842_series_matrix.txt.gz",
        15718359, "multi_cohort/GSE28842_series_matrix.txt.gz", None, "core",
        "TOL-NonTOL 轴(GPL570, probe 级)"),
    "GSE47755_matrix": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE47nnn/GSE47755/matrix/GSE47755_series_matrix.txt.gz",
        61852669, "multi_cohort/GSE47755_series_matrix.txt.gz", None, "core",
        "TOL-STA / TOL-CR / STA-CR 轴(GPL8798, 数字探针)"),
    "GSE224445_RAW": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE224nnn/GSE224445/suppl/GSE224445_RAW.tar",
        5765120, "GSE224445/GSE224445_RAW.tar", None, "core",
        "Bae2023 耐受盲测队列 4 bead 10x(399 基因 BD 面板)"),
    "GSE224445_matrix": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE224nnn/GSE224445/matrix/GSE224445_series_matrix.txt.gz",
        3113, "GSE224445/GSE224445_series_matrix.txt.gz", None, "core",
        "metadata only(3113 B)"),
    "GPL8798_SOFT": (
        "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL8nnn/GPL8798/soft/GPL8798_family.soft.gz",
        95093851, "GPL8798_family.soft.gz", None, "core",
        "MWG cancerochip 平台注释; GENE_SYMBOL 列是 GSE47755 符号映射唯一来源"),
    "GPL570_annot": (
        "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz",
        8471521, "GPL570.annot.gz", None, "core",
        "HG-U133 Plus 2.0 probe→gene 注释(GSE22229/GSE28842 轴)"),
    "Parse_mini_csv": (
        "https://raw.githubusercontent.com/theislab/HumanCytokineDict/main/data/human_cytokine_dict.csv",
        None, "parse_truth/human_cytokine_dict_mini.csv",
        "b7ded8753dee2134ffaed2655fe4d70b", "core",
        "T1 真值字典原集 90 种, mini 版收录 87 种(371424 行); GitHub raw 直链, 环境可能需代理"),
}

GROUPS = {"core": [k for k, v in DATA.items() if v[4] == "core"],
          "heavy": [k for k, v in DATA.items() if v[4] == "heavy"]}


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download(key, dest, verify=True, force=False):
    url, expect, rel, md5exp, _, desc = DATA[key]
    out = os.path.join(dest, rel)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    if os.path.exists(out) and not force:
        sz = os.path.getsize(out)
        ok = (expect is None or sz == expect)
        print(f"[skip] {key}: exists {sz} B {'OK' if ok else 'SIZE MISMATCH!'} -> {out}")
        if verify and md5exp and ok and md5(out) != md5exp:
            print("  [warn] MD5 mismatch!")
        return
    print(f"[get ] {key}: {url}")
    print(f"       expect {expect} B -> {out}")
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=600, context=CTX) as r, \
            open(out + ".part", "wb") as f:
        while True:
            chunk = r.read(1 << 20)
            if not chunk:
                break
            f.write(chunk)
    got = os.path.getsize(out + ".part")
    if expect is not None and got != expect:
        print(f"  [ERROR] size {got} != expected {expect}; 保留 .part 不提交")
        return
    os.replace(out + ".part", out)
    print(f"  [ok ] {got} B" + (f" md5={md5(out)}" if verify and md5exp else ""))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--group", choices=list(GROUPS))
    ap.add_argument("--id", action="append", choices=list(DATA))
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--dest", default=DEFAULT_DEST)
    ap.add_argument("--no-verify", action="store_true")
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    if a.list or not (a.group or a.id or a.all):
        print(f"{'ID':20s} {'SIZE':>12s} {'GROUP':6s} URL")
        for k, (url, expect, rel, md5exp, grp, desc) in DATA.items():
            print(f"{k:20s} {str(expect or '?'):>12s} {grp:6s} {url}")
        print("\nGroups:", {g: len(v) for g, v in GROUPS.items()})
        return
    keys = []
    if a.all:
        keys = list(DATA)
    if a.group:
        keys += GROUPS[a.group]
    if a.id:
        keys += a.id
    for k in dict.fromkeys(keys):
        download(k, a.dest, verify=not a.no_verify, force=a.force)


if __name__ == "__main__":
    main()
