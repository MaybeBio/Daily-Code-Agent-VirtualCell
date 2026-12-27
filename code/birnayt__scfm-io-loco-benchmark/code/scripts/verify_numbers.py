#!/usr/bin/env python3
"""Programmatic verification of all Study 5 metrics, assets, and typography."""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
errors = []


def check(cond: bool, msg: str) -> None:
    if not cond:
        errors.append(msg)
        print(f"[FAIL] {msg}")
    else:
        print(f"[OK]   {msg}")


lb = pd.read_csv(DATA / "study5_loco_leaderboard.csv")
leak = pd.read_csv(DATA / "study5_leakage_ablation.csv")
eff = pd.read_csv(DATA / "study5_efficiency.csv")
ctrl = pd.read_csv(DATA / "study5_matched_controls.csv")
full = json.loads((DATA / "study5_loco_full.json").read_text(encoding="utf-8"))

# 1. Shape and completeness checks
check(len(lb) == 372, f"Leaderboard rows == 372 (got {len(lb)})")
check(len(leak) == 5, f"Leakage ablation models == 5 (got {len(leak)})")
check(len(eff) == 5, f"Efficiency rows == 5 (got {len(eff)})")
check(len(ctrl) == 28, f"Matched control rows == 28 (got {len(ctrl)})")


def get_row(pool: str, comp: str, model: str, probe: str) -> pd.Series:
    sub = lb[(lb["pool"] == pool) & (lb["compartment"] == comp) & (lb["model"] == model) & (lb["probe"] == probe)]
    assert len(sub) == 1, f"Expected 1 row for {pool}/{comp}/{model}/{probe}, got {len(sub)}"
    return sub.iloc[0]


# 2. Primary DL9 AllCells headline metrics
cx = get_row("DL9", "all", "cxcl13_single_gene", "SingleGene_LogCP10k")
pb = get_row("DL9", "all", "classical_pb_pca", "Inductive_HVG2000_PCA64_L2")
sh = get_row("DL9", "all", "scgpt_human", "LP_Mean_L2")
sc = get_row("DL9", "all", "scgpt_cancer", "LP_Mean_L2")
gf = get_row("DL9", "all", "geneformer_v2_cancer", "LP_Mean_L2")
tf = get_row("DL9", "all", "transcriptformer", "LP_Mean_L2")
sh_ab = get_row("DL9", "all", "scgpt_human", "ABMIL_Gated")
sc_ab = get_row("DL9", "all", "scgpt_cancer", "ABMIL_Gated")

check(abs(cx["wN_auroc"] - 0.7058) < 1e-4 and int(cx["n_donors"]) == 177, "CXCL13 DL9 AllCells == 0.7058 (n=177)")
check(abs(pb["wN_auroc"] - 0.6281) < 1e-4, "Classical PB HVG+PCA DL9 AllCells == 0.6281")
check(abs(sh["wN_auroc"] - 0.5841) < 1e-4 and sh["wN_dP"] < 0.02, "scGPT whole-human LP_Mean_L2 == 0.5841 (p=0.0169)")
check(abs(sc["wN_auroc"] - 0.5576) < 1e-4 and sc["wN_dP"] < 0.003, "scGPT pan-cancer LP_Mean_L2 == 0.5576 (p=0.0027)")
check(abs(gf["wN_auroc"] - 0.5730) < 1e-4 and gf["wN_dP"] < 0.005, "Geneformer V2-104M-CLcancer LP_Mean_L2 == 0.5730 (p=0.0048)")
check(abs(tf["wN_auroc"] - 0.5733) < 1e-4 and int(tf["k"]) == 8 and int(tf["n_donors"]) == 145 and tf["wN_dP"] < 0.006, "TranscriptFormer LP_Mean_L2 == 0.5733 (k=8, n=145, p=0.0056)")
check(abs(sh_ab["wN_auroc"] - 0.6133) < 1e-4, "scGPT whole-human ABMIL_Gated == 0.6133")
check(abs(sc_ab["wN_auroc"] - 0.6175) < 1e-4, "scGPT pan-cancer ABMIL_Gated == 0.6175")

# 3. Zero significant wins over CXCL13 across all 348 model/probe/compartment/pool rows
non_cx = lb[lb["model"] != "cxcl13_single_gene"]
sig_wins = non_cx[(non_cx["wN_dAUC_vs_CXCL13"] > 0) & (non_cx["wN_dP"] < 0.05)]
check(len(non_cx) == 348 and len(sig_wins) == 0, f"Zero statistically significant wins over CXCL13 across all {len(non_cx)} non-CXCL13 evaluations")

# 4. Leakage ablation inflation checks
lk = leak.set_index("model")
check(abs(lk.loc["scgpt_human", "regime_A_cell_random_donor_wN"] - 0.9605) < 1e-4, "scGPT whole-human Regime A1 == 0.9605")
check(abs(lk.loc["scgpt_cancer", "regime_A_cell_random_donor_wN"] - 0.9587) < 1e-4, "scGPT pan-cancer Regime A1 == 0.9587")
check(abs(lk.loc["scgpt_human", "inflation_A_donor_minus_D"] - 0.3764) < 1e-4, "scGPT whole-human inflation == +0.3764")
check(abs(lk.loc["scgpt_cancer", "inflation_A_donor_minus_D"] - 0.4011) < 1e-4, "scGPT pan-cancer inflation == +0.4011")
check(abs(lk.loc["classical_pca", "inflation_A_donor_minus_D"] - 0.4384) < 1e-4, "Classical Cell PCA inflation == +0.4384")

# 5. BF16/FP32 fidelity checks
ef = eff.set_index("model")
for m in ("scgpt_human", "scgpt_cancer", "geneformer_v2_cancer"):
    check(float(ef.loc[m, "fp32_bf16_cos_mean"]) > 0.99999, f"{m} BF16/FP32 cosine > 0.99999")
check(all(ef["cxcl13_in_vocab"] == True), "CXCL13 verified in vocabulary of all models")

# 6. Figure files exist
for stem in [
    "fig1_loco_leaderboard",
    "fig2_leakage_ablation",
    "fig3_compartment_and_controls",
    "fig4_efficiency_and_heatmap",
]:
    for ext in ("png", "pdf"):
        p = ROOT / "figures" / f"{stem}.{ext}"
        check(p.exists() and p.stat().st_size > 10000, f"Asset exists: figures/{stem}.{ext}")

# 7. Typography check: zero forbidden dashes in public docs
forbidden = ["--", "\u2014", "\u2013"]
for rel in ("MANUSCRIPT.md", "README.md", "CITATION.cff"):
    p = ROOT / rel
    if p.exists():
        txt = p.read_text(encoding="utf-8")
        bad = [f for f in forbidden if f in txt]
        check(len(bad) == 0, f"Zero forbidden dashes in {rel} (found={bad})")

print(f"\nSUMMARY: {len(errors)} errors")
sys.exit(1 if errors else 0)
