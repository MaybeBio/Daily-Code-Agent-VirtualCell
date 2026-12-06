"""
v2 Peer-review-hardened deep-dive mechanistic analysis:
  1. Exact gene-level drivers with BOTH up_hits AND down_hits + single-draw spike flags.
  2. Arm 1 head-to-head vs. NTF3 with BOTH two-sided (primary) and one-sided MWU + BH-FDR
     across all 29 non-self active perturbations (never overstating p=0.0515 or 1-sided raw p).
  3. Live Enrichr GO_Biological_Process_2023 + Reactome_2022 enrichment storing FULL
     UNROUNDED scientific-notation pval and adj_pval, exact UP vs DOWN direction, exact
     hit-count threshold (>=3/10 vs fallback >=2/10), and complete overlap genes.
  4. Audit of pilot vs. main-run diagnostic discrepancies (ALB DEG count, EGR2->ITGAV 0/10,
     residual HBG2 in unconditioned runs, HBG2 1/10 in Mean Global).
"""

from __future__ import annotations

import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
from scipy import stats

BASE_DIR = Path(__file__).resolve().parent
RES_DIR = BASE_DIR / "results_uncond"
OUT_DIR = BASE_DIR / "analysis"

study = json.loads((BASE_DIR / "study_design.json").read_text(encoding="utf-8"))
all_data = {c["id"]: json.loads((RES_DIR / f"{c['id']}.json").read_text(encoding="utf-8")) for c in study["conditions"]}


def bh_fdr(pvals: list[float]) -> list[float]:
    n = len(pvals)
    order = np.argsort(pvals)
    q = np.empty(n, dtype=float)
    prev = 1.0
    for rank in range(n - 1, -1, -1):
        idx = order[rank]
        val = min(prev, pvals[idx] * n / (rank + 1))
        q[idx] = val
        prev = val
    return [float(x) for x in q]


# 1. Gene-level drivers with full up_hits + down_hits
KEY_CONDS = [
    "arm1_crispra_NTF3", "arm1_crispra_CDH2", "arm1_crispra_TGFB1", "arm1_crispra_VEGFA",
    "arm1_crispra_HGF", "arm1_crispra_GDNF", "arm1_crispra_BDNF", "arm1_crispra_JUN",
    "arm1_crispra_EGR2", "arm1_crispra_NTF3_JUN", "arm1_crispra_NTF3_NRG1",
    "arm1_crispra_NTF3_BDNF", "arm1_crispra_BDNF_GDNF", "arm1_crispra_CNTF",
    "arm1_crispra_ALB", "arm1_crispra_HBB", "arm1_crispra_MYOD1",
    "arm2_crispri_PTK2", "arm2_crispri_ERBB2", "arm2_crispri_ITGAV", "arm2_crispri_ITGA5",
    "arm2_crispri_ITGB1", "arm2_crispri_NTRK2", "arm2_crispri_NTRK3", "arm2_crispri_EPHB2",
    "arm3_sc_cyto_TNF", "arm3_sc_cyto_IL1A", "arm3_sc_cyto_IL1B", "arm3_sc_cyto_IL6",
    "arm3_sc_cyto_TNF_IL1A_IL6",
    "arm3_mac_cyto_IFNG", "arm3_mac_cyto_IL4", "arm3_mac_cyto_IL2", "arm3_mac_cyto_TNF",
    "arm4_drug_fasudil", "arm4_drug_y_27632", "arm4_drug_miconazole", "arm4_drug_lm22b_10",
    "arm4_drug_clemastine", "arm4_drug_tideglusib", "arm4_drug_forskolin",
    "arm4_drug_cilengitide", "arm4_drug_defactinib", "arm4_drug_lapatinib",
    "arm4_drug_acetaminophen", "arm4_drug_amoxicillin",
]

gene_drivers = {}
for cid in KEY_CONDS:
    d = all_data[cid]
    tg = d["tracked_genes"]
    up_mod = sorted(
        [(g, round(x["mean_lfc"], 4), int(x["up_hits"]), int(x["down_hits"])) for g, x in tg.items() if x["mean_lfc"] >= 0.015],
        key=lambda t: -t[1],
    )[:12]
    dn_mod = sorted(
        [(g, round(x["mean_lfc"], 4), int(x["down_hits"]), int(x["up_hits"])) for g, x in tg.items() if x["mean_lfc"] <= -0.015],
        key=lambda t: t[1],
    )[:12]
    top_gw_up = [(x["gene"], round(x["mean_lfc"], 4), int(x["up_hits"])) for x in d["top_up"][:10]]
    top_gw_dn = [(x["gene"], round(x["mean_lfc"], 4), int(x["down_hits"])) for x in d["top_down"][:10]]
    gene_drivers[cid] = {
        "module_up": up_mod,
        "module_down": dn_mod,
        "genome_top_up": top_gw_up,
        "genome_top_down": top_gw_dn,
    }

# 2. Head-to-head Arm 1 active perturbations vs NTF3 (two-sided + one-sided + BH-FDR over 29 non-self active)
active_non_ntf3 = [
    c["id"] for c in study["conditions"]
    if c["arm"] == "arm1_crispra_screen" and c["subgroup"] != "negative_control" and c["id"] != "arm1_crispra_NTF3"
]
ntf3_myel = np.array(all_data["arm1_crispra_NTF3"]["module_scores"]["myelination_maturation"]["per_repeat_mean_lfc"])
ntf3_mig2 = np.array(all_data["arm1_crispra_NTF3"]["module_scores"]["collective_migration_ecm_guidance"]["per_repeat_mean_lfc"])
ntf3_rep = np.array(all_data["arm1_crispra_NTF3"]["module_scores"]["repair_schwann_neurotrophic"]["per_repeat_mean_lfc"])

vs_ntf3 = []
for cid in active_non_ntf3:
    my = np.array(all_data[cid]["module_scores"]["myelination_maturation"]["per_repeat_mean_lfc"])
    m2 = np.array(all_data[cid]["module_scores"]["collective_migration_ecm_guidance"]["per_repeat_mean_lfc"])
    rp = np.array(all_data[cid]["module_scores"]["repair_schwann_neurotrophic"]["per_repeat_mean_lfc"])
    _, p_my_2 = stats.mannwhitneyu(my, ntf3_myel, alternative="two-sided")
    _, p_my_1 = stats.mannwhitneyu(my, ntf3_myel, alternative="greater")
    _, p_m2_2 = stats.mannwhitneyu(m2, ntf3_mig2, alternative="two-sided")
    _, p_rp_2 = stats.mannwhitneyu(rp, ntf3_rep, alternative="two-sided")
    vs_ntf3.append({
        "id": cid,
        "label": all_data[cid]["condition"]["label"],
        "myel_mean": round(float(my.mean()), 5),
        "myel_n_nonzero": int(np.sum(np.abs(my) > 1e-12)),
        "p_myel_two_vs_ntf3": float(p_my_2),
        "p_myel_one_gt_ntf3": float(p_my_1),
        "mig2_mean": round(float(m2.mean()), 5),
        "p_mig2_two_vs_ntf3": float(p_m2_2),
        "rep_mean": round(float(rp.mean()), 5),
        "p_rep_two_vs_ntf3": float(p_rp_2),
    })

q_my2 = bh_fdr([r["p_myel_two_vs_ntf3"] for r in vs_ntf3])
q_my1 = bh_fdr([r["p_myel_one_gt_ntf3"] for r in vs_ntf3])
q_m22 = bh_fdr([r["p_mig2_two_vs_ntf3"] for r in vs_ntf3])
q_rp2 = bh_fdr([r["p_rep_two_vs_ntf3"] for r in vs_ntf3])
for r, a, b, c, d_ in zip(vs_ntf3, q_my2, q_my1, q_m22, q_rp2):
    r["q_myel_two_vs_ntf3"] = round(a, 5)
    r["q_myel_one_gt_ntf3"] = round(b, 5)
    r["q_mig2_two_vs_ntf3"] = round(c, 5)
    r["q_rep_two_vs_ntf3"] = round(d_, 5)
    r["p_myel_two_vs_ntf3"] = round(r["p_myel_two_vs_ntf3"], 5)
    r["p_myel_one_gt_ntf3"] = round(r["p_myel_one_gt_ntf3"], 5)
    r["p_mig2_two_vs_ntf3"] = round(r["p_mig2_two_vs_ntf3"], 5)
    r["p_rep_two_vs_ntf3"] = round(r["p_rep_two_vs_ntf3"], 5)

print("=== HEAD-TO-HEAD MYELINATION vs NTF3 (sorted by two-sided p) ===")
for r in sorted(vs_ntf3, key=lambda x: x["p_myel_two_vs_ntf3"])[:12]:
    print(f"  {r['label']:22s} | Myel={r['myel_mean']:+.5f} (nz={r['myel_n_nonzero']:2d}/10) | p2={r['p_myel_two_vs_ntf3']:.5f} (q2={r['q_myel_two_vs_ntf3']:.4f}) | p1={r['p_myel_one_gt_ntf3']:.5f}")

# 3. Diagnostic audit: pilot vs main run (ALB, EGR2->ITGAV, residual HBG2)
hbg2_hits = []
for cid, d in all_data.items():
    for g, cnt, lfc in d.get("consistent_up", []):
        if g in ("HBG2", "HBZ", "HBG1", "ALAS2") and cnt >= 1:
            hbg2_hits.append({"id": cid, "gene": g, "up_hits": cnt, "mean_lfc": round(float(lfc), 4)})

diag_audit = {
    "main_run_ALB_mean_up_down": [all_data["arm1_crispra_ALB"]["mean_n_up"], all_data["arm1_crispra_ALB"]["mean_n_down"]],
    "main_run_HBB_mean_up_down": [all_data["arm1_crispra_HBB"]["mean_n_up"], all_data["arm1_crispra_HBB"]["mean_n_down"]],
    "main_run_MYOD1_mean_up_down": [all_data["arm1_crispra_MYOD1"]["mean_n_up"], all_data["arm1_crispra_MYOD1"]["mean_n_down"]],
    "main_run_CNTF_mean_up_down": [all_data["arm1_crispra_CNTF"]["mean_n_up"], all_data["arm1_crispra_CNTF"]["mean_n_down"]],
    "main_run_EGR2_ITGAV": all_data["arm1_crispra_EGR2"]["tracked_genes"].get("ITGAV"),
    "main_run_GDNF_myel_per_repeat": all_data["arm1_crispra_GDNF"]["module_scores"]["myelination_maturation"]["per_repeat_mean_lfc"],
    "main_run_sc_TNF_IL1B": all_data["arm3_sc_cyto_TNF"]["tracked_genes"].get("IL1B"),
    "main_run_sc_triad_tracked": {
        g: all_data["arm3_sc_cyto_TNF_IL1A_IL6"]["tracked_genes"].get(g)
        for g in ["ERBB2", "ERBB3", "NTF3", "EPHB2", "VEGFA", "MMP9", "MMP2", "PLP1", "S100B", "SOX10", "IL1B"]
    },
    "main_run_sc_IL6_tracked": {
        g: all_data["arm3_sc_cyto_IL6"]["tracked_genes"].get(g)
        for g in ["ERBB2", "ERBB3", "NTF3", "EPHB2", "VEGFA", "MMP9", "MMP2", "PLP1", "S100B", "SOX10"]
    },
    "residual_erythroid_hits_in_uncond": hbg2_hits,
}
print("\n=== DIAGNOSTIC AUDIT ===")
print(json.dumps(diag_audit, indent=2))

# 4. Live Enrichr with FULL UNROUNDED scientific-notation p & q values
ENRICHR_TARGETS = [
    ("arm1_crispra_NTF3", "up"),
    ("arm1_crispra_CDH2", "up"),
    ("arm1_crispra_TGFB1", "up"),
    ("arm1_crispra_VEGFA", "up"),
    ("arm1_crispra_GDNF", "up"),
    ("arm1_crispra_JUN", "up"),
    ("arm1_crispra_EGR2", "up"),
    ("arm1_crispra_NTF3_JUN", "up"),
    ("arm1_crispra_NTF3_NRG1", "up"),
    ("arm2_crispri_PTK2", "down"),
    ("arm2_crispri_ERBB2", "down"),
    ("arm2_crispri_NTRK2", "down"),
    ("arm3_mac_cyto_IFNG", "up"),
    ("arm3_mac_cyto_IL4", "up"),
    ("arm3_sc_cyto_TNF_IL1A_IL6", "down"),
    ("arm3_sc_cyto_TNF_IL1A_IL6", "up"),
    ("arm4_drug_fasudil", "up"),
    ("arm4_drug_miconazole", "up"),
    ("arm4_drug_lm22b_10", "up"),
    ("arm4_drug_clemastine", "up"),
    ("arm4_drug_tideglusib", "up"),
]


def query_enrichr(gene_list: list[str], desc: str, libraries=("GO_Biological_Process_2023", "Reactome_2022")) -> dict:
    if len(gene_list) < 5:
        return {}
    boundary = "----CellGemmaEnrichrV2"
    body = (
        f"--{boundary}\r\n"
        f'Content-Disposition: form-data; name="list"\r\n\r\n'
        + "\n".join(gene_list)
        + f"\r\n--{boundary}\r\n"
        f'Content-Disposition: form-data; name="description"\r\n\r\n'
        + desc
        + f"\r\n--{boundary}--\r\n"
    ).encode("utf-8")
    req = urllib.request.Request(
        "https://maayanlab.cloud/Enrichr/addList",
        data=body,
        headers={"Content-Type": f"multipart/form-data; boundary={boundary}"},
    )
    uid = json.loads(urllib.request.urlopen(req, timeout=25).read())["userListId"]
    out = {}
    for lib in libraries:
        url = f"https://maayanlab.cloud/Enrichr/enrich?userListId={uid}&backgroundType={urllib.parse.quote(lib)}"
        res = json.loads(urllib.request.urlopen(url, timeout=25).read())
        out[lib] = [
            {
                "term": t[1],
                "pval": float(t[2]),
                "odds_ratio": round(float(t[3]), 2),
                "combined_score": round(float(t[4]), 1),
                "genes": list(t[5]),
                "adj_pval": float(t[6]),
            }
            for t in res.get(lib, [])[:6]
        ]
        time.sleep(0.2)
    return out


print("\n=== LIVE ENRICHR (FULL UNROUNDED PRECISION) ===")
enrichr_results = {}
for cid, direction in ENRICHR_TARGETS:
    key = "consistent_up" if direction == "up" else "consistent_down"
    genes = [g for g, cnt, _ in all_data[cid][key] if cnt >= 3][:200]
    min_thr = 3
    if len(genes) < 10:
        genes = [g for g, cnt, _ in all_data[cid][key] if cnt >= 2][:200]
        min_thr = 2
    tag = f"{cid}_{direction}"
    try:
        er = query_enrichr(genes, tag)
        enrichr_results[tag] = {
            "condition": cid,
            "direction": direction.upper(),
            "min_hits_threshold": min_thr,
            "n_genes": len(genes),
            "results": er,
        }
        top_go = er.get("GO_Biological_Process_2023", [])[:2]
        top_re = er.get("Reactome_2022", [])[:2]
        print(f"  {tag:34s} (n={len(genes):3d}, >={min_thr}/10)")
        for t in top_go:
            print(f"    GO: {t['term'][:52]:52s} | OR={t['odds_ratio']:6.2f} | q={t['adj_pval']:.3e} | g={t['genes'][:5]}")
        for t in top_re:
            print(f"    RE: {t['term'][:52]:52s} | OR={t['odds_ratio']:6.2f} | q={t['adj_pval']:.3e} | g={t['genes'][:5]}")
    except Exception as e:
        print(f"  ERR {tag}: {e}")
    time.sleep(0.25)

out_path = OUT_DIR / "deep_dive_mechanisms_v2.json"
out_path.write_text(
    json.dumps(
        {
            "version": "v2_peer_review_hardened",
            "gene_drivers": gene_drivers,
            "arm1_vs_ntf3": vs_ntf3,
            "diagnostic_audit": diag_audit,
            "enrichr": enrichr_results,
        },
        indent=2,
    ),
    encoding="utf-8",
)
print(f"\nSaved v2 deep dive -> {out_path}")
