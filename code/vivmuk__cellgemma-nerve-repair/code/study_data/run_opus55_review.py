"""
Run independent peer review using `claude-opus-5-5` via Venice API.
Feeds the complete manuscript (`main.tex`), compact ground-truth statistical & Enrichr
tables, HPA baselines, cost audit, thesis Appendix D summary, and all 6 publication figures
(if vision-supported).
"""

from __future__ import annotations

import base64
import io
import json
import os
import time
import urllib.request
from pathlib import Path
from PIL import Image

ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = ROOT / "paper_orchestra_bundle" / "peer_reviews"
OUT_DIR.mkdir(parents=True, exist_ok=True)
API_KEY = os.environ["VENICE_API_KEY"]


def encode_fig(path: Path, max_w: int = 1024) -> str:
    im = Image.open(path).convert("RGB")
    if im.width > max_w:
        h = int(im.height * (max_w / im.width))
        im = im.resize((max_w, h), Image.Resampling.LANCZOS)
    buf = io.BytesIO()
    im.save(buf, format="JPEG", quality=82)
    return "data:image/jpeg;base64," + base64.b64encode(buf.getvalue()).decode("ascii")


def build_tables() -> str:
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

    lines.append("\n### Arm 1 Inert-Null (ALB+HBB) & Head-to-Head vs NTF3")
    for r in d["arm1_vs_ntf3"]:
        lines.append(
            f"{r['id']}: z_mig2_inert={r['z_mig2_vs_inert']}, p_mig2_inert={r['p_mig2_vs_inert']}, "
            f"p_myel_gt_ntf3={r['p_myel_gt_ntf3']}"
        )

    lines.append("\n### Arm 1 Combinatorial Synergy")
    for r in a["arm1_combinatorial_synergy"]:
        lines.append(json.dumps(r, separators=(",", ":")))

    lines.append("\n### Arm 2 CRISPRi Rankings (all 17) + Self-KD")
    lines.append("self_kd: " + json.dumps(a["arm2_self_kd"], separators=(",", ":")))
    for r in a["arm2_crispri_rankings"]:
        ax = r["axes"]
        lines.append(
            f"{r['id']}: mig1={ax['intrinsic_migration_cytoskeleton']['mean']:.4f}, "
            f"mig2={ax['collective_migration_ecm_guidance']['mean']:.4f} (q={ax['collective_migration_ecm_guidance']['q_fdr']:.4f}), "
            f"rep={ax['repair_schwann_neurotrophic']['mean']:.4f}, myel={ax['myelination_maturation']['mean']:.4f}, "
            f"erbb={ax['proliferative_dediff_erbb']['mean']:.4f}, p_joint={r['p_joint_mig_myel']:.3f}"
        )

    lines.append("\n### Arm 3A Macrophage & 3B Schwann Cytokines")
    for key in ["arm3_macrophage_rankings", "arm3_schwann_cytokine_rankings"]:
        lines.append(f"-- {key} --")
        for r in a[key]:
            lines.append(f"{r['id']}: " + ", ".join(f"{k}={v['mean']:.4f}" for k, v in r["axes"].items()))

    lines.append("\n### Arm 4 Small-Molecule Screen (all 26)")
    lines.append("id | grp | mig1_mean | mig1_z | mig2_mean | mig2_z | mig2_q | rep_z | myel_mean | myel_z | myel_q | erbb_z | p_joint")
    for r in a["arm4_drug_rankings"]:
        ax = r["axes"]
        lines.append(
            f"{r['id']} | {r['subgroup']} | {ax['intrinsic_migration_cytoskeleton']['mean']:.5f} | {ax['intrinsic_migration_cytoskeleton']['z_vs_null']:.2f} | "
            f"{ax['collective_migration_ecm_guidance']['mean']:.5f} | {ax['collective_migration_ecm_guidance']['z_vs_null']:.2f} | "
            f"{ax['collective_migration_ecm_guidance']['q_fdr']:.4f} | {ax['repair_schwann_neurotrophic']['z_vs_null']:.2f} | "
            f"{ax['myelination_maturation']['mean']:.5f} | {ax['myelination_maturation']['z_vs_null']:.2f} | "
            f"{ax['myelination_maturation']['q_fdr']:.4f} | {ax['proliferative_dediff_erbb']['z_vs_null']:.2f} | {r['p_joint_mig_myel']:.3f}"
        )

    lines.append("\n### Enrichr Top-3 Terms per Signature (NOTE exact UP vs DOWN direction!)")
    for cid, libs in d["enrichr"].items():
        if isinstance(libs, dict):
            compact = {lib: terms[:3] for lib, terms in libs.items() if isinstance(terms, list)}
            lines.append(f"{cid}: {json.dumps(compact, separators=(',', ':'))}")

    lines.append("\n### HPA Primary Schwann Baseline (nCPM)")
    hpa_keys = ["ITGAV", "ITGA5", "ITGB1", "PTK2", "NTF3", "NTRK2", "NTRK3", "NGFR", "CDH2", "EPHB2", "ERBB2", "ERBB3", "PMP22", "MPZ", "S100B", "SOX10"]
    lines.append(json.dumps({k: hpa.get(k) for k in hpa_keys}, separators=(",", ":")))

    lines.append("\n### Verified Compute & Cost Audit")
    lines.append(json.dumps(cost["main_900_cell_study"], separators=(",", ":")))
    lines.append(json.dumps(cost["end_to_end_total"], separators=(",", ":")))

    return "\n".join(lines)


def main():
    main_tex = (ROOT / "paper_orchestra_bundle/manuscript/main.tex").read_text(encoding="utf-8")
    tables = build_tables()

    system_prompt = (
        "You are an independent Senior Peer Reviewer for Nature Biomedical Engineering and Biomaterials, "
        "with deep expertise in peripheral nerve regeneration, Schwann cell biology, biomaterials, and "
        "single-cell foundation models (CellGemma / Perturb-seq). "
        "Critically evaluate the manuscript (`main.tex`), the 6 attached publication figures, and the exact "
        "ground-truth statistical, Enrichr pathway, baseline, and cost tables.\n\n"
        "Be brutally honest, scientifically exact, and constructive. Organize your review as:\n"
        "1. Executive Verdict & Scores (1-10 for Scientific Rigor, Statistical Validity, Biological Accuracy, Reproducibility, Visual Quality).\n"
        "2. Critical / Major Scientific, Statistical & Biological Errors (exact lines/figures + exact fixes; scrutinize null controls, BH-FDR vs raw p, UP vs DOWN Enrichr directionality, receptor-ligand biology in Fig 2, Arm 2 self-KD, and Arm 4 negative controls).\n"
        "3. Minor Issues & Visual Critique of Figures 1-6.\n"
        "4. What Actually Holds Up Strongly (the rock-solid, defensible discoveries & methodological lessons).\n"
        "5. Plain-English Takeaway: How to explain what this data genuinely suggests (and its caveats) accurately to a non-expert / LinkedIn audience without overclaiming."
    )

    user_text = f"# MANUSCRIPT (`main.tex`)\n```latex\n{main_tex}\n```\n\n# GROUND-TRUTH TABLES\n{tables}\n\n# ATTACHED FIGURES\nImages 1-6 are `fig1` through `fig6` in order."
    fig_files = [
        "fig1_methodology_workflow.png",
        "fig2_cellular_mechanisms.png",
        "fig3_crispra_pareto_migration_myelination.png",
        "fig4_crispri_cytokine_validation.png",
        "fig5_small_molecule_pathways.png",
        "fig6_sequential_conduit_design.png",
    ]
    user_content: list[dict] = [{"type": "text", "text": user_text}]
    for fn in fig_files:
        user_content.append(
            {"type": "image_url", "image_url": {"url": encode_fig(ROOT / "paper_orchestra_bundle/figures" / fn)}}
        )

    print(f"[opus-5-5] Payload text: {len(user_text):,} chars + 6 images")
    payload = {
        "model": "claude-opus-5-5",
        "messages": [
            {"role": "system", "content": system_prompt},
            {"role": "user", "content": user_content},
        ],
        "temperature": 0.2,
        "max_completion_tokens": 12000,
        "reasoning_effort": "medium",
        "venice_parameters": {
            "include_venice_system_prompt": False,
        },
    }
    data = json.dumps(payload).encode("utf-8")
    req = urllib.request.Request(
        "https://api.venice.ai/api/v1/chat/completions",
        data=data,
        headers={
            "Authorization": f"Bearer {API_KEY}",
            "Content-Type": "application/json",
            "User-Agent": "CellGemmaPeerReview/1.0",
        },
        method="POST",
    )
    t0 = time.time()
    print(f"[opus-5-5] Calling claude-opus-5-5 ({len(data)/1e6:.2f} MB)...")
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
    est_usd = (in_tok / 1e6) * 4.0 + (out_tok / 1e6) * 20.0

    out_md = OUT_DIR / "opus_5_5_review.md"
    header = (
        f"# Independent Peer Review — OPUS 5.5 (`claude-opus-5-5` via Venice API)\n\n"
        f"- **Model:** `claude-opus-5-5` (reasoning_effort=`medium`)\n"
        f"- **Finish Reason:** `{finish}`\n"
        f"- **Elapsed:** `{dt:.1f} s`\n"
        f"- **Usage:** `{in_tok:,}` prompt tokens, `{out_tok:,}` completion tokens "
        f"(estimated Venice cost: `${est_usd:.3f}`)\n\n---\n\n"
    )
    out_md.write_text(header + content, encoding="utf-8")
    print(f"[opus-5-5] DONE in {dt:.1f}s | finish={finish} | in={in_tok:,} out={out_tok:,} | chars={len(content):,} | est=${est_usd:.3f}")


if __name__ == "__main__":
    main()
