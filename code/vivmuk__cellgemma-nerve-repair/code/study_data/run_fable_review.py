"""
Run Fable (`claude-fable-5`) peer review via Venice API on a focused ~24K-token
review package (main.tex + key ground-truth tables from analysis_summary,
deep_dive_mechanisms, HPA baseline, and cost_audit).
"""

from __future__ import annotations

import json
import os
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = ROOT / "paper_orchestra_bundle" / "peer_reviews"
OUT_DIR.mkdir(parents=True, exist_ok=True)
API_KEY = os.environ["VENICE_API_KEY"]


def build_focused_tables() -> str:
    a = json.loads((ROOT / "study_data/analysis/analysis_summary.json").read_text(encoding="utf-8"))
    d = json.loads((ROOT / "study_data/analysis/deep_dive_mechanisms.json").read_text(encoding="utf-8"))
    cost = json.loads((ROOT / "study_data/analysis/cost_audit.json").read_text(encoding="utf-8"))
    hpa = json.loads((ROOT / "study_data/baselines/schwann_cells_ncpm.json").read_text(encoding="utf-8"))

    lines = []
    lines.append("### Arm 1 CRISPRa Rankings (all 33)")
    lines.append("id | grp | mig1 | mig2 | mig2_z | mig2_q | comb_p | rep | rep_z | myel | myel_z | myel_q | p_mig | p_joint")
    for r in a["arm1_crispra_rankings"]:
        ax = r["axes"]
        lines.append(
            f"{r['id']} | {r['subgroup']} | {ax['intrinsic_migration_cytoskeleton']['mean']:.4f} | "
            f"{ax['collective_migration_ecm_guidance']['mean']:.4f} | {ax['collective_migration_ecm_guidance']['z_vs_null']:.2f} | "
            f"{ax['collective_migration_ecm_guidance']['q_fdr']:.4f} | {ax['combined_migration']['p_mwu']:.4f} | "
            f"{ax['repair_schwann_neurotrophic']['mean']:.4f} | {ax['repair_schwann_neurotrophic']['z_vs_null']:.2f} | "
            f"{ax['myelination_maturation']['mean']:.4f} | {ax['myelination_maturation']['z_vs_null']:.2f} | "
            f"{ax['myelination_maturation']['q_fdr']:.4f} | {ax['combined_migration']['p_boot_success']:.3f} | {r['p_joint_mig_myel']:.3f}"
        )

    lines.append("\n### Arm 1 Inert-Null (ALB+HBB) & vs NTF3 Myelination")
    for r in d["arm1_vs_ntf3"]:
        lines.append(
            f"{r['id']}: z_mig2_inert={r['z_mig2_vs_inert']}, p_mig2_inert={r['p_mig2_vs_inert']}, "
            f"p_myel_gt_ntf3={r['p_myel_gt_ntf3']}"
        )

    lines.append("\n### Arm 1 Combinatorial Synergy")
    for r in a["arm1_combinatorial_synergy"]:
        lines.append(json.dumps(r, separators=(",", ":")))

    lines.append("\n### Arm 2 CRISPRi Rankings (all 17)")
    for r in a["arm2_crispri_rankings"]:
        ax = r["axes"]
        lines.append(
            f"{r['id']}: mig1={ax['intrinsic_migration_cytoskeleton']['mean']:.4f}, "
            f"mig2={ax['collective_migration_ecm_guidance']['mean']:.4f}, rep={ax['repair_schwann_neurotrophic']['mean']:.4f}, "
            f"myel={ax['myelination_maturation']['mean']:.4f}, erbb={ax['proliferative_dediff_erbb']['mean']:.4f}"
        )

    lines.append("\n### Arm 3A Macrophage & 3B Schwann Cytokines")
    for key in ["arm3_macrophage_rankings", "arm3_schwann_cytokine_rankings"]:
        lines.append(f"-- {key} --")
        for r in a[key]:
            lines.append(
                f"{r['id']}: " + ", ".join(f"{k}={v['mean']:.4f}" for k, v in r["axes"].items())
            )

    lines.append("\n### Arm 4 Small-Molecule Screen (all 26)")
    lines.append("id | grp | mig1_z | mig2_z | mig2_q | rep_z | myel_mean | myel_z | myel_q | p_joint")
    for r in a["arm4_drug_rankings"]:
        ax = r["axes"]
        lines.append(
            f"{r['id']} | {r['subgroup']} | {ax['intrinsic_migration_cytoskeleton']['z_vs_null']:.2f} | "
            f"{ax['collective_migration_ecm_guidance']['z_vs_null']:.2f} | {ax['collective_migration_ecm_guidance']['q_fdr']:.4f} | "
            f"{ax['repair_schwann_neurotrophic']['z_vs_null']:.2f} | {ax['myelination_maturation']['mean']:.4f} | "
            f"{ax['myelination_maturation']['z_vs_null']:.2f} | {ax['myelination_maturation']['q_fdr']:.4f} | {r['p_joint_mig_myel']:.3f}"
        )

    lines.append("\n### Enrichr Top-2 Terms per Signature (with exact direction up/down)")
    for cid, libs in d["enrichr"].items():
        if isinstance(libs, dict):
            compact = {lib: terms[:2] for lib, terms in libs.items() if isinstance(terms, list)}
            lines.append(f"{cid}: {json.dumps(compact, separators=(',', ':'))}")

    lines.append("\n### HPA Primary Schwann Baseline (nCPM)")
    hpa_keys = ["ITGAV", "ITGA5", "ITGB1", "PTK2", "NTF3", "NTRK2", "NTRK3", "NGFR", "CDH2", "EPHB2", "ERBB2", "ERBB3"]
    lines.append(json.dumps({k: hpa.get(k) for k in hpa_keys}, separators=(",", ":")))

    lines.append("\n### Compute Cost Audit")
    lines.append(json.dumps(cost["main_900_cell_study"], separators=(",", ":")))
    lines.append(json.dumps(cost["end_to_end_total"], separators=(",", ":")))

    return "\n".join(lines)


def main():
    main_tex = (ROOT / "paper_orchestra_bundle/manuscript/main.tex").read_text(encoding="utf-8")
    tables = build_focused_tables()

    system_prompt = (
        "You are an independent academic peer reviewer for Nature Biomedical Engineering and Biomaterials, "
        "specializing in peripheral nerve regeneration, Schwann cell biology, biomaterials, and single-cell "
        "foundation models. Perform a rigorous, factual peer review of the manuscript against the provided "
        "statistical tables, Enrichr pathway outputs (check UP vs DOWN list direction carefully), HPA baselines, "
        "and cost audit.\n\n"
        "Organize your report into:\n"
        "1. Executive Verdict & Scores (1-10 for Scientific Rigor, Statistical Validity, Biological Accuracy, Reproducibility).\n"
        "2. Numerical & Statistical Audit (discrepancies, FDR vs raw p, null controls ALB/MYOD1/Acetaminophen, pseudo-replication).\n"
        "3. Biological & Mechanistic Accuracy Audit (receptor-ligand specificity, directionality of ERBB2->SREBP, causal vs transcriptional claims).\n"
        "4. Critical / Major Revisions Required Before Submission (concrete line-level fixes).\n"
        "5. Strengths & Responsible Framing (including what can and cannot be claimed publicly or on LinkedIn)."
    )

    user_text = f"# MANUSCRIPT (`main.tex`)\n```latex\n{main_tex}\n```\n\n# GROUND-TRUTH TABLES\n{tables}"
    print(f"[fable] Focused payload: {len(user_text):,} chars (~{len(user_text)//4:,} est tok)")

    for model_id in ["claude-fable-5", "claude-fable-5-2"]:
        payload = {
            "model": model_id,
            "messages": [
                {"role": "system", "content": system_prompt},
                {"role": "user", "content": user_text},
            ],
            "temperature": 0.2,
            "max_completion_tokens": 12000,
        }
        req = urllib.request.Request(
            "https://api.venice.ai/api/v1/chat/completions",
            data=json.dumps(payload).encode("utf-8"),
            headers={
                "Authorization": f"Bearer {API_KEY}",
                "Content-Type": "application/json",
                "User-Agent": "CellGemmaPeerReview/1.0",
            },
            method="POST",
        )
        t0 = time.time()
        print(f"[fable] Trying `{model_id}`...")
        with urllib.request.urlopen(req, timeout=360) as resp:
            obj = json.loads(resp.read().decode("utf-8"))
        dt = time.time() - t0
        choice = obj["choices"][0]
        finish = choice.get("finish_reason")
        msg = choice["message"]
        content = msg.get("content") or msg.get("reasoning_content") or ""
        usage = obj.get("usage", {})
        in_tok = usage.get("prompt_tokens", 0)
        out_tok = usage.get("completion_tokens", 0)
        rate_in = 10.0 if model_id == "claude-fable-5" else 8.0
        rate_out = 50.0 if model_id == "claude-fable-5" else 40.0
        est_usd = (in_tok / 1e6) * rate_in + (out_tok / 1e6) * rate_out
        print(f"[fable] `{model_id}` finished in {dt:.1f}s | finish={finish} | in={in_tok:,} out={out_tok:,} | chars={len(content):,} | est=${est_usd:.3f}")
        if content:
            out_md = OUT_DIR / f"fable_{model_id}_review.md"
            header = (
                f"# Independent Peer Review — FABLE (`{model_id}` via Venice API)\n\n"
                f"- **Model:** `{model_id}`\n"
                f"- **Finish Reason:** `{finish}`\n"
                f"- **Elapsed:** `{dt:.1f} s`\n"
                f"- **Usage:** `{in_tok:,}` prompt tokens, `{out_tok:,}` completion tokens "
                f"(estimated Venice cost: `${est_usd:.3f}`)\n\n---\n\n"
            )
            out_md.write_text(header + content, encoding="utf-8")
            print(f"[fable] Saved review to {out_md}")
            break


if __name__ == "__main__":
    main()
