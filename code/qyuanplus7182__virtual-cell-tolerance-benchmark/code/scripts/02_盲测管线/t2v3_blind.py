# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
import os
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")
LOCAL_WORKPLACE = os.environ.get("VCTB_LOCAL_WORKPLACE", "./local_workplace")

"""T2-v3 盲测管线:
A. GSE224445(Bae2023, 4TOT/4STA/4BPAR, BD免疫面板399基因)供者级伪bulk
   → TOT−BPAR / TOT−STA 盲测方向
B. 跨队列复现: corr(GSE217762靶, GSE224445盲测方向)
C. 91细胞因子全量盲筛: OrbitCell逐个predict → corr(pred, 盲测方向)
D. 逆推排名 vs 盲测相关性 一致性
"""
import csv
import gzip
import json
import time
import urllib.error
import urllib.request

import numpy as np
from scipy import stats

DL = os.path.join(LOCAL_WORKPLACE, "downloads/GSE224445")
OCX = os.path.join(LOCAL_RUNTIME, "orbitcell_crossval")
DICT = os.path.join(LOCAL_RUNTIME, "parse_truth/human_cytokine_dict_mini.csv")
BASE = "https://api.orbitcell.cn"
KEY = open(r"orbitcell_key.txt",
           encoding="utf-8").read().strip()

BEADS = {0: "GSM7022466", 1: "GSM7022467", 2: "GSM7022468",
         3: "GSM7022469"}
DONOR_MAP = {(0, "SampleTag05_hs"): "BPAR1", (0, "SampleTag06_hs"): "BPAR2",
             (0, "SampleTag07_hs"): "STA1", (0, "SampleTag08_hs"): "STA2",
             (1, "SampleTag01_hs"): "TOT1", (1, "SampleTag02_hs"): "TOT2",
             (1, "SampleTag04_hs"): "TOT3",
             (2, "SampleTag05_hs"): "BPAR3", (2, "SampleTag06_hs"): "BPAR4",
             (2, "SampleTag07_hs"): "STA3", (2, "SampleTag08_hs"): "STA4",
             (3, "SampleTag09_hs"): "TOT4"}

# BD面板fasta: >符号|登录号|... → 登录号→符号映射
FA = os.path.join(LOCAL_WORKPLACE, "downloads/GSE224445_BD_panel.fasta.gz")
ACC2SYM = {}
with gzip.open(FA, "rt", encoding="utf-8", errors="replace") as f:
    for ln in f:
        if ln.startswith(">"):
            p = ln[1:].split("|")
            if len(p) >= 2:
                ACC2SYM[p[1].strip()] = p[0].strip()
print(f"fasta映射: {len(ACC2SYM)} 条")

print("== A. 供者级伪bulk ==")
donor_vecs = {}
gene_syms = None
for bead, gsm in BEADS.items():
    mp = rf"{DL}\{gsm}_Bead{bead}_Combined_SCMC_DBEC_MolsPerCell.csv.gz"
    with gzip.open(mp, "rt", encoding="utf-8", errors="replace") as f:
        rows = [ln for ln in f if not ln.startswith("#")]
    hdr = rows[0].rstrip("\n").split(",")
    kinds = {}
    genes = []
    for j, name in enumerate(hdr[1:], start=1):
        parts = name.split("|")
        kind = parts[-1]
        if kind not in kinds:
            kinds[kind] = 0
        kinds[kind] += 1
        if kind in ("Reference_end", "mRNA"):
            sym = ACC2SYM.get(parts[1], parts[1])
            genes.append((j, sym))
    if bead == 0:
        print(f"  列类型统计: {kinds}")
        print(f"  mRNA特征数: {len(genes)}")
    tagf = rf"{DL}\{gsm}_Bead{bead}_SCMC_Sample_Tag_Calls.csv.gz"
    with gzip.open(tagf, "rt", encoding="utf-8", errors="replace") as f:
        trows = [ln for ln in f if not ln.startswith("#")]
    cell2tag = {}
    for ln in trows[1:]:
        p = ln.rstrip("\n").split(",")
        if len(p) >= 3:
            cell2tag[p[0]] = p[1]
    sums = {}
    counts = {}
    for ln in rows[1:]:
        p = ln.rstrip("\n").split(",")
        cid = p[0]
        tag = cell2tag.get(cid)
        if tag is None or tag in ("Multiplet", "Undetermined"):
            continue
        donor = DONOR_MAP.get((bead, tag))
        if donor is None:
            continue
        vals = np.array(p[1:], dtype=np.float64)
        sel = vals[[j - 1 for j, _ in genes]]
        if donor not in sums:
            sums[donor] = np.zeros(len(genes))
            counts[donor] = 0
        sums[donor] += sel
        counts[donor] += 1
    for donor, s in sums.items():
        v = np.log1p(s / max(s.sum(), 1) * 1e4)
        donor_vecs[donor] = v
        if bead == 0:
            gene_syms = [g for _, g in genes]
    print(f"  Bead{bead}: " + ", ".join(
        f"{d}({counts[d]})" for d in sorted(counts)))

gidx = {g: i for i, g in enumerate(gene_syms)}
def group_mean(prefix):
    vs = [v for d, v in donor_vecs.items() if d.startswith(prefix)]
    return np.mean(vs, axis=0)

d_tot_bpar = group_mean("TOT") - group_mean("BPAR")
d_tot_sta = group_mean("TOT") - group_mean("STA")
print(f"\n  供者数: TOT={sum(1 for d in donor_vecs if d.startswith('TOT'))} "
      f"STA={sum(1 for d in donor_vecs if d.startswith('STA'))} "
      f"BPAR={sum(1 for d in donor_vecs if d.startswith('BPAR'))}")
order = np.argsort(-d_tot_bpar)
print("  TOT−BPAR UP12: " + ", ".join(
    f"{gene_syms[i]}({d_tot_bpar[i]:+.2f})" for i in order[:12]))
print("  TOT−BPAR DN12: " + ", ".join(
    f"{gene_syms[i]}({d_tot_bpar[i]:+.2f})" for i in order[-12:]))

# ---- B. 跨队列复现(内联重建GSE217762靶) ----
print("\n== B. 跨队列复现(GSE217762靶 vs GSE224445盲测方向) ==")
from scipy import io as scio
DL2 = os.path.join(LOCAL_WORKPLACE, "downloads/GSE217762")
GSM2 = {"HC": "GSM6725862", "SoC": "GSM6725863", "Tol": "GSM6725864"}


def pb2(tag):
    feats = [l.rstrip("\n").split("\t")[1]
             for l in gzip.open(rf"{DL2}\{GSM2[tag]}_{tag}_features.tsv.gz",
                                "rt")]
    m = scio.mmread(rf"{DL2}\{GSM2[tag]}_{tag}_matrix.mtx.gz").tocsr().astype(
        np.float64)
    s = np.asarray(m.sum(axis=1)).ravel()
    return feats, np.log1p(s / s.sum() * 1e4)


f2, soc2 = pb2("SoC")
t2f, tol2 = pb2("Tol")
g2 = {g: i for i, g in enumerate(f2)}
d217 = tol2 - soc2
panel_syms = [e["symbol"] for e in json.load(
    open(rf"{OCX}\IFNG_full.json", encoding="utf-8"))["top_upregulated"]]
t_217 = {s: round(float(d217[g2[s]]), 3) for s in panel_syms
         if s in g2 and abs(d217[g2[s]]) >= 0.15}
print(f"  重建靶(GSE217762 Tol−SoC, 面板∩|Δ|≥0.15): {len(t_217)} 基因")
shared = [g for g in t_217 if g in gidx]
a = np.array([t_217[g] for g in shared])
b = np.array([d_tot_bpar[gidx[g]] for g in shared])
r = stats.spearmanr(a, b)
print(f"  corr(靶GSE217762 Tol−SoC, 盲测TOT−BPAR) = {r.statistic:+.3f} "
      f"(n={len(shared)})")
json.dump({"genes": shared, "tot_bpar": {g: float(d_tot_bpar[gidx[g]])
                                         for g in shared}},
          open(rf"{OCX}\t2v3_blind_truth.json", "w", encoding="utf-8"),
          ensure_ascii=False, indent=1)

# ---- C. 91细胞因子全量盲筛 ----
print("\n== C. 细胞因子全量盲筛(每个~2秒) ==")
cytos = set()
with open(DICT, encoding="utf-8", errors="replace") as f:
    for row in csv.DictReader(f):
        cytos.add(row["cytokine"])
cytos = sorted(cytos)
print(f"  字典共{len(cytos)}种细胞因子")


def predict(name):
    payload = {"actions": [{"type": "cytokine", "name": name}],
               "hours": 24.0, "reference_mode": "paired_control",
               "time_steps": 1, "sampling_steps": 0, "top_k": 1324,
               "return_full_panel": False, "response_format": "json",
               "compact_wire": True, "preset_name": "pbmc"}
    req = urllib.request.Request(
        BASE + "/v1/perturbation/predict",
        data=json.dumps(payload).encode("utf-8"),
        headers={"Content-Type": "application/json",
                 "Authorization": "Bearer " + KEY,
                 "User-Agent": "t2v3/0.1"}, method="POST")
    try:
        with urllib.request.urlopen(req, timeout=60) as r:
            d = json.loads(r.read().decode("utf-8", "replace"))
        return {e["symbol"]: float(e["delta_mean"])
                for e in d["top_upregulated"]}
    except urllib.error.HTTPError as e:
        return {"_err": f"HTTP{e.code}"}
    except Exception as e:
        return {"_err": f"{type(e).__name__}"}

screen = {}
fails = []
t0 = time.time()
for i, name in enumerate(cytos):
    v = predict(name)
    if "_err" in v:
        fails.append((name, v["_err"]))
        time.sleep(0.5)
        continue
    sh = [g for g in v if g in gidx]
    if len(sh) < 50:
        fails.append((name, "shared<50"))
        continue
    p = np.array([v[g] for g in sh])
    t1 = np.array([d_tot_bpar[gidx[g]] for g in sh])
    t2 = np.array([d_tot_sta[gidx[g]] for g in sh])
    screen[name] = {
        "corr_TOT_BPAR": round(float(stats.spearmanr(p, t1).statistic), 3),
        "corr_TOT_STA": round(float(stats.spearmanr(p, t2).statistic), 3),
        "n_shared": len(sh)}
    if (i + 1) % 20 == 0:
        print(f"  ...{i+1}/{len(cytos)} ({time.time()-t0:.0f}s)")
    time.sleep(0.2)
print(f"  完成: 成功{len(screen)} 失败{len(fails)} 用时{time.time()-t0:.0f}s")
if fails:
    print("  失败清单: " + ", ".join(f"{n}({e})" for n, e in fails[:15]))

rk = sorted(screen.items(), key=lambda kv: -kv[1]["corr_TOT_BPAR"])
print("\n== D. 盲筛排名: corr(推力, TOT−BPAR) = 推向耐受的程度 ==")
print(f"{'排名':>4s} {'细胞因子':14s} {'vs_BPAR':>8s} {'vs_STA':>8s} {'n':>5s}")
for i, (name, s) in enumerate(rk, 1):
    print(f"#{i:3d} {name:14s} {s['corr_TOT_BPAR']:+8.3f} "
          f"{s['corr_TOT_STA']:+8.3f} {s['n_shared']:5d}")
json.dump(screen, open(rf"{OCX}\t2v3_blindscreen.json", "w",
                       encoding="utf-8"), ensure_ascii=False, indent=1)
print("\nT2-v3 完成, 存 t2v3_blindscreen.json")
