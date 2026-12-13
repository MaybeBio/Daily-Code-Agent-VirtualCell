# -*- coding: utf-8 -*-

# --- portable path configuration (2026-12-12) ---
# Workstation absolute paths were parameterized; set these env vars
# to re-run against local originals. Defaults are neutral placeholders.
import os
LOCAL_RUNTIME = os.environ.get("VCTB_LOCAL_RUNTIME", "./local_runtime")
LOCAL_WORKPLACE = os.environ.get("VCTB_LOCAL_WORKPLACE", "./local_workplace")

"""T2-v3 补跑v2: 读C盘副本, 全346基因真值, 核心缺失项30s慢速。"""
import csv
import gzip
import json
import time
import urllib.error
import urllib.request

import numpy as np
from scipy import stats

DL = os.path.join(LOCAL_RUNTIME, "gse224445_copy")
OCX = os.path.join(LOCAL_RUNTIME, "orbitcell_crossval")
BASE = "https://api.orbitcell.cn"
KEY = open(r"orbitcell_key.txt",
           encoding="utf-8").read().strip()
GSM = {0: "GSM7022466", 1: "GSM7022467", 2: "GSM7022468", 3: "GSM7022469"}
DONOR_MAP = {(0, "SampleTag05_hs"): "BPAR1", (0, "SampleTag06_hs"): "BPAR2",
             (0, "SampleTag07_hs"): "STA1", (0, "SampleTag08_hs"): "STA2",
             (1, "SampleTag01_hs"): "TOT1", (1, "SampleTag02_hs"): "TOT2",
             (1, "SampleTag04_hs"): "TOT3",
             (2, "SampleTag05_hs"): "BPAR3", (2, "SampleTag06_hs"): "BPAR4",
             (2, "SampleTag07_hs"): "STA3", (2, "SampleTag08_hs"): "STA4",
             (3, "SampleTag09_hs"): "TOT4"}
FA = os.path.join(LOCAL_WORKPLACE, "downloads/GSE224445_BD_panel.fasta.gz")
ACC2SYM = {}
with gzip.open(FA, "rt", encoding="utf-8", errors="replace") as f:
    for ln in f:
        if ln.startswith(">"):
            p = ln[1:].split("|")
            if len(p) >= 2:
                ACC2SYM[p[1].strip()] = p[0].strip()

donor_vecs = {}
gene_syms = None
for bead, gsm in GSM.items():
    with gzip.open(rf"{DL}\{gsm}_Bead{bead}_Combined_SCMC_DBEC_MolsPerCell.csv.gz",
                   "rt", encoding="utf-8", errors="replace") as f:
        rows = [ln for ln in f if not ln.startswith("#")]
    hdr = rows[0].rstrip("\n").split(",")
    genes = [(j, ACC2SYM.get(n.split("|")[1], n.split("|")[1]))
             for j, n in enumerate(hdr[1:], 1)
             if n.split("|")[-1] == "Reference_end"]
    with gzip.open(rf"{DL}\{gsm}_Bead{bead}_SCMC_Sample_Tag_Calls.csv.gz",
                   "rt", encoding="utf-8", errors="replace") as f:
        trows = [ln for ln in f if not ln.startswith("#")]
    c2t = {}
    for ln in trows[1:]:
        p = ln.rstrip("\n").split(",")
        if len(p) >= 3:
            c2t[p[0]] = p[1]
    sums = {}
    for ln in rows[1:]:
        p = ln.rstrip("\n").split(",")
        donor = DONOR_MAP.get((bead, c2t.get(p[0])))
        if donor is None:
            continue
        vals = np.array(p[1:], dtype=np.float64)
        sel = vals[[j - 1 for j, _ in genes]]
        if donor not in sums:
            sums[donor] = np.zeros(len(genes))
        sums[donor] += sel
    for d, s in sums.items():
        donor_vecs[d] = np.log1p(s / max(s.sum(), 1) * 1e4)
    if bead == 0:
        gene_syms = [g for _, g in genes]

gidx_full = {g: i for i, g in enumerate(gene_syms)}
tot = np.mean([v for d, v in donor_vecs.items() if d.startswith("TOT")],
              axis=0)
bpar = np.mean([v for d, v in donor_vecs.items() if d.startswith("BPAR")],
               axis=0)
sta = np.mean([v for d, v in donor_vecs.items() if d.startswith("STA")],
              axis=0)
tot_bpar_full = {g: float(tot[i] - bpar[i]) for g, i in gidx_full.items()}
tot_sta_full = {g: float(tot[i] - sta[i]) for g, i in gidx_full.items()}
json.dump({"tot_bpar_full": tot_bpar_full, "tot_sta_full": tot_sta_full,
           "genes": gene_syms},
          open(rf"{OCX}\t2v3_blind_truth.json", "w", encoding="utf-8"),
          ensure_ascii=False, indent=1)
print(f"真值重建: {len(tot_bpar_full)} 基因(全部)")

screen = json.load(open(rf"{OCX}\t2v3_blindscreen.json", encoding="utf-8"))
cytos = set()
with open(os.path.join(LOCAL_RUNTIME, "parse_truth/human_cytokine_dict_mini.csv"),
          encoding="utf-8", errors="replace") as f:
    for row in csv.DictReader(f):
        cytos.add(row["cytokine"])
PRIORITY = ["IL-10", "IFN-gamma", "TGF-beta1", "IL-4", "IL-13", "IL-15",
            "IL-12", "IL-1-beta", "IL-5", "IL-6", "IL-7", "G-CSF",
            "GM-CSF", "IL-32-beta", "OSM"]
todo = [n for n in PRIORITY if n not in screen]
print(f"核心补跑: {len(todo)}")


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
                 "User-Agent": "t2v3r2/0.1"}, method="POST")
    try:
        with urllib.request.urlopen(req, timeout=60) as r:
            d = json.loads(r.read().decode("utf-8", "replace"))
        return {e["symbol"]: float(e["delta_mean"])
                for e in d["top_upregulated"]}
    except urllib.error.HTTPError as e:
        return {"_err": f"HTTP{e.code}"}
    except Exception as e:
        return {"_err": f"{type(e).__name__}"}


for i, name in enumerate(todo):
    ok = False
    for att in range(2):
        v = predict(name)
        if "_err" in v:
            print(f"  [{i+1}/{len(todo)}] {name}: {v['_err']} 等30s")
            time.sleep(30)
            continue
        sh = [g for g in v if g in gidx_full]
        p = np.array([v[g] for g in sh])
        t1 = np.array([tot_bpar_full[g] for g in sh])
        t2 = np.array([tot_sta_full[g] for g in sh])
        screen[name] = {"corr_TOT_BPAR":
                        round(float(stats.spearmanr(p, t1).statistic), 3),
                        "corr_TOT_STA":
                        round(float(stats.spearmanr(p, t2).statistic), 3),
                        "n_shared": len(sh)}
        print(f"  [{i+1}/{len(todo)}] {name}: "
              f"BPAR={screen[name]['corr_TOT_BPAR']:+.3f} "
              f"STA={screen[name]['corr_TOT_STA']:+.3f} (n={len(sh)})")
        ok = True
        break
    time.sleep(12)
    if not ok:
        print(f"  {name}: 两次失败, 稍后再补")

json.dump(screen, open(rf"{OCX}\t2v3_blindscreen.json", "w",
                       encoding="utf-8"), ensure_ascii=False, indent=1)
rk = sorted(screen.items(), key=lambda kv: -kv[1]["corr_TOT_BPAR"])
print(f"\n== 更新后排名(共{len(rk)}) ==")
for i, (name, s) in enumerate(rk, 1):
    mark = " ←" if name in ("IL-10", "IFN-gamma", "TNF-alpha", "IL-27",
                            "IL-21", "TGF-beta1", "IL-4", "IL-13") else ""
    print(f"#{i:3d} {name:14s} {s['corr_TOT_BPAR']:+8.3f}{mark}")
