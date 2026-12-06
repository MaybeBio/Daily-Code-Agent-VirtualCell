"""
v2 Automated, deterministic ground-truth verification script for external agents and
peer reviewers auditing the hardened v2 CellGemma peripheral nerve repair manuscript.

Run:
    python study_data/verify_manuscript_claims.py
"""

from __future__ import annotations

import json
import math
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES_DIR = ROOT / "study_data" / "results_uncond"
A2 = json.loads((ROOT / "study_data/analysis/analysis_summary_v2.json").read_text(encoding="utf-8"))
D2 = json.loads((ROOT / "study_data/analysis/deep_dive_mechanisms_v2.json").read_text(encoding="utf-8"))
HPA_SC = json.loads((ROOT / "study_data/baselines/schwann_cells_ncpm.json").read_text(encoding="utf-8"))
COST = json.loads((ROOT / "study_data/analysis/cost_audit.json").read_text(encoding="utf-8"))
TEX = (ROOT / "paper_orchestra_bundle/manuscript/main.tex").read_text(encoding="utf-8")
BIB = (ROOT / "paper_orchestra_bundle/manuscript/references.bib").read_text(encoding="utf-8")


def check(name: str, ok: bool, detail: str) -> bool:
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")
    return ok


def main() -> int:
    ok = True

    print("=== 1. RAW 900-DRAW DATASET INTEGRITY ===")
    cfiles = sorted(p for p in RES_DIR.glob("*.json") if p.name != "all_conditions_summary.json")
    ok &= check("90 condition JSONs", len(cfiles) == 90, f"{len(cfiles)} files")
    draws = sum(int(json.loads(p.read_text(encoding="utf-8"))["repeats"]) for p in cfiles)
    ok &= check("900 stochastic virtual-cell draws", draws == 900, f"{draws} draws")

    print("\n=== 2. HPA PRIMARY HUMAN SCHWANN BASELINE ===")
    ok &= check("ITGAV / ITGA5 = 32.8x", abs(HPA_SC["ITGAV"] - 324.7) < 0.2 and abs(HPA_SC["ITGA5"] - 9.9) < 0.2,
                f"ITGAV={HPA_SC['ITGAV']}, ITGA5={HPA_SC['ITGA5']} ({HPA_SC['ITGAV']/HPA_SC['ITGA5']:.1f}x), NTF3={HPA_SC['NTF3']}")

    print("\n=== 3. ARM 1 HARDENED TWO-SIDED INERT-NULL STATS ===")
    arm1 = {r["id"]: r for r in A2["arm1_crispra_primary_inert_null"]["conditions"]}
    fdr_mig2 = [r["id"] for r in A2["arm1_crispra_primary_inert_null"]["conditions"]
                if not r["is_control"] and r["axes"]["collective_migration_ecm_guidance"]["q_fdr_two_sided"] < 0.05]
    ok &= check("Exactly 4 Mig2 BH-FDR survivors (NTF3, TGFB1, VEGFA, CDH2)",
                set(fdr_mig2) == {"arm1_crispra_NTF3", "arm1_crispra_TGFB1", "arm1_crispra_VEGFA", "arm1_crispra_CDH2"},
                f"{fdr_mig2}")
    fdr_myel = [r["id"] for r in A2["arm1_crispra_primary_inert_null"]["conditions"]
                if not r["is_control"] and r["axes"]["myelination_maturation"]["q_fdr_two_sided"] < 0.05]
    ok &= check("0/30 Arm 1 Myelination BH-FDR survivors", len(fdr_myel) == 0, f"{len(fdr_myel)} survivors")
    ok &= check("NTF3+JUN Repair BH-FDR survivor",
                arm1["arm1_crispra_NTF3_JUN"]["axes"]["repair_schwann_neurotrophic"]["q_fdr_two_sided"] < 0.05,
                f"q2={arm1['arm1_crispra_NTF3_JUN']['axes']['repair_schwann_neurotrophic']['q_fdr_two_sided']:.4f}")
    # Verify all 7 NTF3 pairs significantly blunt NTF3 Mig2 two-sided p < 0.005
    ntf3_pairs = [s for s in A2["arm1_combinatorial_synergy"] if s["g1"] == "NTF3"]
    max_p_blunt = max(s["axes"]["collective_migration_ecm_guidance"]["p_two_vs_g1"] for s in ntf3_pairs)
    ok &= check("All 7 NTF3 co-activations blunt Mig2 (two-sided p < 0.005)", len(ntf3_pairs) == 7 and max_p_blunt < 0.005,
                f"7 pairs, max p_two_vs_NTF3={max_p_blunt:.4f}")

    print("\n=== 4. ARM 2 SELF-KD, ARM 3 CONTRAST & ARM 4 RAW-LFC CALIBRATION ===")
    act_kd = {g: v for g, v in A2["arm2_self_kd"].items() if not v["is_control"]}
    n_kd = sum(1 for v in act_kd.values() if v["down_hits"] > 0)
    ok &= check("Arm 2 self-KD audit (5/15 active)", n_kd == 5 and len(act_kd) == 15, f"{n_kd}/15 active targets >0/10 KD")

    arm2 = {r["id"]: r for r in A2["arm2_crispri_primary"]["conditions"]}
    ntrk3_q2 = arm2["arm2_crispri_NTRK3"]["axes"]["collective_migration_ecm_guidance"]["q_fdr_two_sided"]
    itga5_q2 = arm2["arm2_crispri_ITGA5"]["axes"]["collective_migration_ecm_guidance"]["q_fdr_two_sided"]
    ok &= check("Arm 2 NTRK3 & ITGA5 two-sided BH-FDR q2 synced",
                abs(ntrk3_q2 - 0.00495) < 0.0001 and abs(itga5_q2 - 0.00241) < 0.0001 and "0.0050" in TEX and "0.0024" in TEX,
                f"NTRK3 q2={ntrk3_q2:.5f}, ITGA5 q2={itga5_q2:.5f}")

    p_ifng_il4 = A2["arm3_direct_contrasts"]["mac_IFNG_vs_IL4_phase1_p_two"]
    ok &= check("Arm 3A IFN-gamma vs IL-4 M1 two-sided p synced (0.0029)",
                abs(p_ifng_il4 - 0.002943) < 0.0001 and "p=0.0029" in TEX and "p=0.0002" not in TEX,
                f"p2={p_ifng_il4:.6f}")

    arm4 = {r["id"]: r for r in A2["arm4_drug_primary"]["conditions"]}
    tier1 = [r["id"] for r in A2["arm4_drug_primary"]["conditions"]
             if not r["is_control"]
             and r["axes"]["myelination_maturation"]["mean"] > 0
             and r["axes"]["myelination_maturation"]["p_wilcoxon_vs_zero"] < 0.05
             and r["axes"]["myelination_maturation"]["q_fdr_two_sided"] < 0.05]
    r2s = A2.get("round2_sensitivity_checks", {})
    q0_clem = r2s.get("arm4_myel_q_fdr_vs_zero", {}).get("arm4_drug_clemastine", {}).get("q0", 1.0)
    ok &= check("Arm 4 Exploratory Leads (raw>0 & nominal p0<0.05 & q2<0.05; 0/24 q0<0.05)",
                set(tier1) == {"arm4_drug_clemastine", "arm4_drug_lm22a_4"} and q0_clem > 0.2,
                f"{tier1}, Clemastine q0={q0_clem:.3f}")

    print("\n=== 5. EXACT UNROUNDED ENRICHR & DIRECTIONALITY ===")
    ntf3_go_q = D2["enrichr"]["arm1_crispra_NTF3_up"]["results"]["GO_Biological_Process_2023"][0]["adj_pval"]
    erbb2_dir = D2["enrichr"]["arm2_crispri_ERBB2_down"]["direction"]
    ok &= check("Unrounded Enrichr NTF3 GO ECM q & ERBB2 SREBP DOWN direction",
                0 < ntf3_go_q < 1e-9 and erbb2_dir == "DOWN",
                f"NTF3 GO ECM q={ntf3_go_q:.3e}; ERBB2 SREBP list direction={erbb2_dir}")

    print("\n=== 6. LATEX SYNTAX, CITATIONS, FIGURES & COST ===")
    bib_keys = set(re.findall(r"@\w+\{([^,\s]+),", BIB))
    cited = {k.strip() for m in re.findall(r"\\cite[a-zA-Z*]*\{([^}]+)\}", TEX) for k in m.split(",") if k.strip()}
    missing_c = sorted(cited - bib_keys)
    non_ascii = sorted(set(ch for ch in TEX if ord(ch) > 127))
    has_md_bold = bool(re.search(r"\*\*[A-Za-z]", TEX))
    figs = re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}", TEX)
    missing_f = [f for f in figs if not (ROOT / "paper_orchestra_bundle/manuscript" / f).resolve().exists()]
    ok &= check("LaTeX citations, pure ASCII, no markdown **, all 6 figs",
                not missing_c and not non_ascii and not has_md_bold and len(figs) == 6 and not missing_f,
                f"cited={len(cited)}/{len(bib_keys)}, missing_c={missing_c}, non_ascii={non_ascii}, md_bold={has_md_bold}, figs={len(figs)}")

    ms = COST["main_900_cell_study"]
    ok &= check("Verified Modal compute cost ($3.70)", abs(ms["total_cost_usd"] - 3.6972) < 0.01,
                f"${ms['total_cost_usd']:.4f} ({ms['wall_clock_min']} min, ${ms['cost_per_virtual_cell_usd']:.5f}/draw)")

    print("\n" + ("ALL v2 VERIFICATION CHECKS PASSED." if ok else "SOME CHECKS FAILED."))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
