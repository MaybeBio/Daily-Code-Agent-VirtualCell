"""
Compute three extra Round-2 reviewer sensitivity checks and append to analysis_summary_v2.json:
  1. Arm 4 two-sided BH-FDR q_0 across 24 active drugs for Wilcoxon vs zero.
  2. Arm 1 NTF3+JUN Repair module score sensitivity EXCLUDING prompted gene `JUN`.
  3. Arm 1 dual-gene vs single-gene DEG-count/truncation audit + Bonferroni family-wise
     p-value across the 7 NTF3 co-activation pairs on Mig2.
"""

from __future__ import annotations

import json
from pathlib import Path
import numpy as np
from scipy import stats

BASE = Path(__file__).resolve().parent
A2_PATH = BASE / "analysis" / "analysis_summary_v2.json"
A2 = json.loads(A2_PATH.read_text(encoding="utf-8"))
STUDY = json.loads((BASE / "study_design.json").read_text(encoding="utf-8"))
RES = BASE / "results_uncond"


def bh(pvals: list[float]) -> list[float]:
    n = len(pvals)
    order = np.argsort(pvals)
    q = np.empty(n, dtype=float)
    prev = 1.0
    for r in range(n - 1, -1, -1):
        i = order[r]
        q[i] = min(prev, pvals[i] * n / (r + 1))
        prev = q[i]
    return [float(x) for x in q]


# 1. Arm 4 Wilcoxon vs zero BH-FDR q_0 across 24 active drugs
arm4_act = [r for r in A2["arm4_drug_primary"]["conditions"] if not r["is_control"]]
p0_list = [r["axes"]["myelination_maturation"]["p_wilcoxon_vs_zero"] for r in arm4_act]
q0_list = bh(p0_list)
arm4_q0 = {}
for r, q0 in zip(arm4_act, q0_list):
    r["axes"]["myelination_maturation"]["q_fdr_vs_zero"] = round(q0, 5)
    arm4_q0[r["id"]] = {"p0": r["axes"]["myelination_maturation"]["p_wilcoxon_vs_zero"], "q0": round(q0, 5)}

print("=== 1. ARM 4 MYELINATION WILCOXON VS ZERO BH-FDR (24 active) ===")
for k, v in sorted(arm4_q0.items(), key=lambda x: x[1]["p0"])[:6]:
    print(f"  {k:30s}: p0={v['p0']:.5f}, q0={v['q0']:.5f}")

# 2. NTF3+JUN Repair sensitivity excluding prompted gene JUN
rep_genes = STUDY["gene_modules"]["repair_schwann_neurotrophic"]["genes"]
rep_no_jun = [g for g in rep_genes if g != "JUN"]
print(f"\n=== 2. NTF3+JUN REPAIR SENSITIVITY EXCLUDING JUN ({len(rep_no_jun)}/{len(rep_genes)} genes) ===")

def mean_mod_per_repeat(cid: str, genes: list[str]) -> np.ndarray:
    d = json.loads((RES / f"{cid}.json").read_text(encoding="utf-8"))
    tg = d["tracked_genes"]
    mats = [np.array(tg[g]["per_repeat_lfc"], dtype=float) if g in tg else np.zeros(10) for g in genes]
    return np.mean(mats, axis=0)

null_no_jun = np.concatenate([mean_mod_per_repeat("arm1_crispra_ALB", rep_no_jun), mean_mod_per_repeat("arm1_crispra_HBB", rep_no_jun)])
ntf3_jun_no_jun = mean_mod_per_repeat("arm1_crispra_NTF3_JUN", rep_no_jun)
jun_no_jun = mean_mod_per_repeat("arm1_crispra_JUN", rep_no_jun)
ntf3_no_jun = mean_mod_per_repeat("arm1_crispra_NTF3", rep_no_jun)
_, p_vs_null_nj = stats.mannwhitneyu(ntf3_jun_no_jun, null_no_jun, alternative="two-sided")
_, p_vs_ntf3_nj = stats.mannwhitneyu(ntf3_jun_no_jun, ntf3_no_jun, alternative="two-sided")
_, p_vs_jun_nj = stats.mannwhitneyu(ntf3_jun_no_jun, jun_no_jun, alternative="two-sided")
print(f"  NTF3+JUN Repair (excl. JUN): mean={ntf3_jun_no_jun.mean():+.5f} (vs incl. JUN +0.05098)")
print(f"  JUN alone (excl. JUN)      : mean={jun_no_jun.mean():+.5f}")
print(f"  NTF3 alone (excl. JUN)     : mean={ntf3_no_jun.mean():+.5f}")
print(f"  Null ALB+HBB (excl. JUN)   : mean={null_no_jun.mean():+.5f}")
print(f"  Two-sided MWU vs null={p_vs_null_nj:.5f}, vs NTF3={p_vs_ntf3_nj:.5f}, vs JUN={p_vs_jun_nj:.5f}")

# 3. Bonferroni across 7 NTF3 pairs + DEG length comparison (single vs dual prompts)
ntf3_pairs = [s for s in A2["arm1_combinatorial_synergy"] if s["g1"] == "NTF3"]
bonf_rows = []
for s in ntf3_pairs:
    p = s["axes"]["collective_migration_ecm_guidance"]["p_two_vs_g1"]
    bonf_rows.append({"combo": s["combo"], "p_two": p, "p_bonf_7": round(min(1.0, 7 * p), 5)})

singles = [r for r in A2["arm1_crispra_primary_inert_null"]["conditions"] if not r["is_control"] and "_" not in r["id"].replace("arm1_crispra_", "")]
pairs = [r for r in A2["arm1_crispra_primary_inert_null"]["conditions"] if "_" in r["id"].replace("arm1_crispra_", "")]
s_tot = [r["mean_n_up"] + r["mean_n_down"] for r in singles]
p_tot = [r["mean_n_up"] + r["mean_n_down"] for r in pairs]
ntf3_d = json.loads((RES / "arm1_crispra_NTF3.json").read_text(encoding="utf-8"))
print("\n=== 3. BONFERRONI (7 NTF3 PAIRS) & DEG OUTPUT LENGTH AUDIT ===")
for b in bonf_rows:
    print(f"  {b['combo']:24s}: p2={b['p_two']:.5f}, p_bonf7={b['p_bonf_7']:.5f}")
print(f"  Arm 1 singles (n={len(singles)}) mean total DEGs: {np.mean(s_tot):.1f} (NTF3 alone: {ntf3_d['mean_n_up']+ntf3_d['mean_n_down']:.1f})")
print(f"  Arm 1 pairs   (n={len(pairs)})   mean total DEGs: {np.mean(p_tot):.1f}")

A2["round2_sensitivity_checks"] = {
    "arm4_myel_q_fdr_vs_zero": arm4_q0,
    "ntf3_jun_repair_excluding_JUN": {
        "mean_ntf3_jun": round(float(ntf3_jun_no_jun.mean()), 5),
        "mean_jun": round(float(jun_no_jun.mean()), 5),
        "mean_ntf3": round(float(ntf3_no_jun.mean()), 5),
        "mean_null_alb_hbb": round(float(null_no_jun.mean()), 5),
        "p_two_vs_null": round(float(p_vs_null_nj), 5),
        "p_two_vs_ntf3": round(float(p_vs_ntf3_nj), 5),
        "p_two_vs_jun": round(float(p_vs_jun_nj), 5),
    },
    "ntf3_7pairs_bonferroni": bonf_rows,
    "arm1_single_vs_pair_mean_degs": {
        "singles_mean_total_degs": round(float(np.mean(s_tot)), 1),
        "ntf3_alone_total_degs": round(float(ntf3_d["mean_n_up"] + ntf3_d["mean_n_down"]), 1),
        "pairs_mean_total_degs": round(float(np.mean(p_tot)), 1),
    },
}
A2_PATH.write_text(json.dumps(A2, indent=2), encoding="utf-8")
print(f"\nUpdated {A2_PATH}")
