"""
Run Round-2 Independent Peer Reviews of the REVISED v2 manuscript (`main.tex`),
updated Figures 1-6 (including corrected Figure 2 and v2 Figures 3-5), and hardened
v2 statistical & Enrichr tables (`analysis_summary_v2.json`, `deep_dive_mechanisms_v2.json`)
using TWO frontier reasoning + vision models in parallel on Venice API:
  1. `openai-gpt-62-astra-pro` (Round-2 re-review checking every Round-1 major issue)
  2. `grok-4-7` (Independent 3rd-family frontier reviewer)

Uses a lean ~35K-token structured dossier + compact 1024px JPEGs of all 6 figures
to keep review latency fast and cost low (~$0.50-$0.90 per reviewer).
"""

from __future__ import annotations

import base64
import io
import json
import os
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from PIL import Image

ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = ROOT / "paper_orchestra_bundle" / "peer_reviews"
OUT_DIR.mkdir(parents=True, exist_ok=True)
API_KEY = os.environ["VENICE_API_KEY"]

REVIEWERS = [
    ("astra_pro_round2", "openai-gpt-62-astra-pro", 8.0, 40.0),
    ("grok_4_7_round2", "grok-4-7", 2.27, 11.35),
]


def encode_fig(path: Path, max_w: int = 1024) -> str:
    im = Image.open(path).convert("RGB")
    if im.width > max_w:
        h = int(im.height * (max_w / im.width))
        im = im.resize((max_w, h), Image.Resampling.LANCZOS)
    buf = io.BytesIO()
    im.save(buf, format="JPEG", quality=84)
    return "data:image/jpeg;base64," + base64.b64encode(buf.getvalue()).decode("ascii")


def build_v2_tables() -> str:
    a2 = json.loads((ROOT / "study_data/analysis/analysis_summary_v2.json").read_text(encoding="utf-8"))
    d2 = json.loads((ROOT / "study_data/analysis/deep_dive_mechanisms_v2.json").read_text(encoding="utf-8"))
    cost = json.loads((ROOT / "study_data/analysis/cost_audit.json").read_text(encoding="utf-8"))
    hpa = json.loads((ROOT / "study_data/baselines/schwann_cells_ncpm.json").read_text(encoding="utf-8"))

    lines = []
    lines.append("### Arm 1 Primary (Strict Inert Null ALB+HBB, n=30 active, two-sided MWU + BH-FDR)")
    lines.append("id | grp | mig1 | mig2 | mig2_z | mig2_p2 | mig2_q2 | rep | rep_q2 | myel | myel_q2 | P_inert(Both)")
    for r in a2["arm1_crispra_primary_inert_null"]["conditions"]:
        ax = r["axes"]
        m2 = ax["collective_migration_ecm_guidance"]
        rp = ax["repair_schwann_neurotrophic"]
        my = ax["myelination_maturation"]
        lines.append(
            f"{r['id']} | {r['subgroup']} | {ax['intrinsic_migration_cytoskeleton']['mean']:.4f} | "
            f"{m2['mean']:.4f} | {m2['z_vs_null']:.2f} | {m2['p_mwu_two_sided']} | {m2['q_fdr_two_sided']} | "
            f"{rp['mean']:.4f} | {rp['q_fdr_two_sided']} | {my['mean']:.4f} | {my['q_fdr_two_sided']} | {r['p_joint_mig_myel']}"
        )

    lines.append("\n### Arm 1 Pairwise Synergy & Co-Activation Antagonism (two-sided vs both parents)")
    for s in a2["arm1_combinatorial_synergy"]:
        m2 = s["axes"]["collective_migration_ecm_guidance"]
        rp = s["axes"]["repair_schwann_neurotrophic"]
        my = s["axes"]["myelination_maturation"]
        lines.append(
            f"{s['combo']}: Mig2={m2['combo_mean']:.4f} (p2_g1={m2['p_two_vs_g1']}, p2_g2={m2['p_two_vs_g2']}) | "
            f"Rep={rp['combo_mean']:.4f} (d_max={rp['delta_vs_max']:.4f}, p2_g1={rp['p_two_vs_g1']}, p2_g2={rp['p_two_vs_g2']}, CI={rp['boot_ci95_delta_max']}) | "
            f"Myel={my['combo_mean']:.4f} (d_max={my['delta_vs_max']:.4f}, p2_g1={my['p_two_vs_g1']}, p2_g2={my['p_two_vs_g2']})"
        )

    lines.append("\n### Arm 2 CRISPRi Rankings + On-Target Self-KD Audit (5/15 active >0/10)")
    lines.append("self_kd: " + json.dumps(a2["arm2_self_kd"], separators=(",", ":")))
    for r in a2["arm2_crispri_primary"]["conditions"]:
        ax = r["axes"]
        lines.append(
            f"{r['id']}: mig1={ax['intrinsic_migration_cytoskeleton']['mean']:.4f}, "
            f"mig2={ax['collective_migration_ecm_guidance']['mean']:.4f} (q2={ax['collective_migration_ecm_guidance']['q_fdr_two_sided']}), "
            f"rep={ax['repair_schwann_neurotrophic']['mean']:.4f}, myel={ax['myelination_maturation']['mean']:.4f}, "
            f"erbb={ax['proliferative_dediff_erbb']['mean']:.4f} (p2={ax['proliferative_dediff_erbb']['p_mwu_two_sided']})"
        )

    lines.append("\n### Arm 3A Macrophages & Arm 3B Schwann Cytokines (vs Baseline 0 + IFNG vs IL4)")
    lines.append("contrasts: " + json.dumps(a2["arm3_direct_contrasts"], separators=(",", ":")))
    for key in ["arm3_macrophage_vs_zero", "arm3_schwann_cytokine_vs_zero"]:
        lines.append(f"-- {key} --")
        for r in a2[key]["conditions"]:
            lines.append(f"{r['id']}: " + ", ".join(f"{k}={v['mean']:.4f}(p0={v['p_wilcoxon_vs_zero']})" for k, v in r["axes"].items()))

    lines.append("\n### Arm 4 Small-Molecule Screen (Raw LFC + p0 vs 0 + Two-Sided BH-FDR q2 vs Comparators)")
    lines.append("id | grp | mig1_mean | mig1_z | mig2_mean | mig2_z | mig2_q2 | rep_z | myel_mean | myel_p0 | myel_q2 | erbb_z | P(Both)")
    for r in a2["arm4_drug_primary"]["conditions"]:
        ax = r["axes"]
        lines.append(
            f"{r['id']} | {r['subgroup']} | {ax['intrinsic_migration_cytoskeleton']['mean']:.5f} | {ax['intrinsic_migration_cytoskeleton']['z_vs_null']:.2f} | "
            f"{ax['collective_migration_ecm_guidance']['mean']:.5f} | {ax['collective_migration_ecm_guidance']['z_vs_null']:.2f} | "
            f"{ax['collective_migration_ecm_guidance']['q_fdr_two_sided']} | {ax['repair_schwann_neurotrophic']['z_vs_null']:.2f} | "
            f"{ax['myelination_maturation']['mean']:.5f} | {ax['myelination_maturation']['p_wilcoxon_vs_zero']} | "
            f"{ax['myelination_maturation']['q_fdr_two_sided']} | {ax['proliferative_dediff_erbb']['z_vs_null']:.2f} | {r['p_joint_mig_myel']}"
        )

    lines.append("\n### Exact Unrounded Enrichr Top-2 Terms per Signature (with Direction & Threshold)")
    for tag, info in d2["enrichr"].items():
        compact = {
            lib: [{"term": t["term"], "OR": t["odds_ratio"], "q": f"{t['adj_pval']:.3e}", "genes": t["genes"][:5]} for t in terms[:2]]
            for lib, terms in info["results"].items()
        }
        lines.append(f"{tag} (dir={info['direction']}, n={info['n_genes']}, >={info['min_hits_threshold']}/10): {json.dumps(compact, separators=(',', ':'))}")

    lines.append("\n### Trade-Off Correlations & Ligand-Receptor Cosine Bounds")
    lines.append("tradeoff: " + json.dumps(a2["tradeoff_correlations"], separators=(",", ":")))
    lines.append("lr_bounds: " + json.dumps({"min": a2["ligand_receptor_concordance"]["min_cosine"], "max": a2["ligand_receptor_concordance"]["max_cosine"], "matched": a2["ligand_receptor_concordance"]["matched_pairs"]}, separators=(",", ":")))

    lines.append("\n### Diagnostic Audit & Cost Summary")
    lines.append("diag_audit: " + json.dumps({k: v for k, v in d2["diagnostic_audit"].items() if k != "residual_erythroid_hits_in_uncond"}, separators=(",", ":"))[:2500])
    lines.append("cost_main: " + json.dumps(cost["main_900_cell_study"], separators=(",", ":")))
    lines.append("hpa_key: " + json.dumps({k: hpa.get(k) for k in ["ITGAV", "ITGA5", "ITGB1", "PTK2", "NTF3", "NTRK2", "NTRK3", "NGFR"]}, separators=(",", ":")))

    return "\n".join(lines)


def build_messages() -> list[dict]:
    main_tex = (ROOT / "paper_orchestra_bundle/manuscript/main.tex").read_text(encoding="utf-8")
    tables = build_v2_tables()
    r1_summary = (OUT_DIR / "UNIFIED_PEER_REVIEW_SUMMARY.md").read_text(encoding="utf-8")

    system_prompt = (
        "You are an independent Senior Peer Reviewer conducting a ROUND-2 PEER REVIEW of a heavily revised "
        "manuscript (`main.tex` v2) and updated Figures 1-6 for Nature Biomedical Engineering / Biomaterials "
        "(positioned as a Retrospective Wet-Lab Benchmark & Zero-Shot Virtual-Cell Calibration Case Study).\n\n"
        "You have been given: (1) the revised v2 `main.tex`, (2) the hardened v2 ground-truth statistical & "
        "unrounded Enrichr tables, (3) the Round-1 Peer-Review Summary listing all 9 critical issues that "
        "had to be fixed, and (4) ALL 6 updated publication figures (Images 1-6 = fig1..fig6).\n\n"
        "Evaluate ruthlessly and objectively:\n"
        "1. **Round-2 Executive Verdict & Updated Scores** (Accept / Minor Revision / Major Revision / Reject; 1-10 scores across Scientific Rigor, Statistical Validity, Biological Accuracy, Reproducibility, Visual Quality).\n"
        "2. **Resolution Audit of All 9 Round-1 Major Issues** (check each one PASS / PARTIAL / FAIL against `main.tex` AND the updated figures, especially Figure 2's GFRa1/RET, NRG1/ERBB2/3->SREBP, and macrophage arrows!).\n"
        "3. **Any Remaining Errors, Numerical Slips, Overstatements, or Visual Flaws** in v2 `main.tex` or Figures 1-6.\n"
        "4. **Suitability for Preprint (bioRxiv) / Peer-Reviewed Submission & Public/LinkedIn Dissemination** (exact verdict on whether the claims and \$3.70 compute framing are now scientifically bulletproof)."
    )

    user_text = (
        f"# REVISED v2 MANUSCRIPT (`main.tex`)\n```latex\n{main_tex}\n```\n\n"
        f"# HARDENED v2 GROUND-TRUTH STATISTICAL & ENRICHR TABLES\n{tables}\n\n"
        f"# ROUND-1 MAJOR ISSUES CHECKLIST TO VERIFY\n{r1_summary}\n\n"
        f"# ATTACHED UPDATED FIGURES (Images 1-6 = fig1..fig6 in order)\n"
        f"Inspect all 6 attached figures carefully, especially corrected Figure 2 and v2 Figures 3, 4, and 5."
    )

    fig_files = [
        "fig1_methodology_workflow.png",
        "fig2_cellular_mechanisms.png",
        "fig3_crispra_pareto_migration_myelination.png",
        "fig4_crispri_cytokine_validation.png",
        "fig5_small_molecule_pathways.png",
        "fig6_sequential_conduit_design.png",
    ]
    content: list[dict] = [{"type": "text", "text": user_text}]
    for fn in fig_files:
        content.append({"type": "image_url", "image_url": {"url": encode_fig(ROOT / "paper_orchestra_bundle/figures" / fn)}})

    print(f"Round-2 payload text: {len(user_text):,} chars (~{len(user_text)//4:,} est tok) + 6 images")
    return [
        {"role": "system", "content": system_prompt},
        {"role": "user", "content": content},
    ]


def call_reviewer(tag: str, model_id: str, rate_in: float, rate_out: float, messages: list[dict]) -> dict:
    payload = {
        "model": model_id,
        "messages": messages,
        "temperature": 0.2,
        "max_completion_tokens": 10000,
        "reasoning_effort": "medium",
        "venice_parameters": {
            "include_venice_system_prompt": False,
            "strip_thinking_response": True,
        },
    }
    data = json.dumps(payload).encode("utf-8")
    req = urllib.request.Request(
        "https://api.venice.ai/api/v1/chat/completions",
        data=data,
        headers={
            "Authorization": f"Bearer {API_KEY}",
            "Content-Type": "application/json",
            "User-Agent": "CellGemmaRound2Review/1.0",
        },
        method="POST",
    )
    t0 = time.time()
    print(f"[{tag}] Calling `{model_id}` ({len(data)/1e6:.2f} MB)...")
    try:
        with urllib.request.urlopen(req, timeout=420) as resp:
            obj = json.loads(resp.read().decode("utf-8"))
    except urllib.error.HTTPError as e:
        err = e.read().decode("utf-8", errors="ignore")
        print(f"[{tag}] HTTP {e.code}: {err[:400]}")
        return {"tag": tag, "model": model_id, "error": f"HTTP {e.code}: {err[:400]}"}
    except Exception as e:
        print(f"[{tag}] ERR: {e}")
        return {"tag": tag, "model": model_id, "error": str(e)}

    dt = time.time() - t0
    choice = obj["choices"][0]
    msg = choice["message"]
    text = msg.get("content") or msg.get("reasoning_content") or ""
    usage = obj.get("usage", {})
    in_tok = usage.get("prompt_tokens", 0)
    out_tok = usage.get("completion_tokens", 0)
    est_usd = (in_tok / 1e6) * rate_in + (out_tok / 1e6) * rate_out

    out_md = OUT_DIR / f"{tag}_review.md"
    header = (
        f"# Round-2 Independent Peer Review — {tag.upper()} (`{model_id}` via Venice API)\n\n"
        f"- **Model:** `{model_id}`\n"
        f"- **Finish Reason:** `{choice.get('finish_reason')}`\n"
        f"- **Elapsed:** `{dt:.1f} s`\n"
        f"- **Usage:** `{in_tok:,}` prompt tokens, `{out_tok:,}` completion tokens (est. `${est_usd:.3f}`)\n\n---\n\n"
    )
    out_md.write_text(header + text, encoding="utf-8")
    print(f"[{tag}] DONE in {dt:.1f}s | finish={choice.get('finish_reason')} | in={in_tok:,} out={out_tok:,} | chars={len(text):,} | est=${est_usd:.3f}")
    return {"tag": tag, "model": model_id, "finish": choice.get("finish_reason"), "in_tok": in_tok, "out_tok": out_tok, "est_usd": round(est_usd, 3), "chars": len(text), "file": str(out_md)}


def main():
    msgs = build_messages()
    res = []
    with ThreadPoolExecutor(max_workers=2) as pool:
        futs = [pool.submit(call_reviewer, tag, mid, ri, ro, msgs) for tag, mid, ri, ro in REVIEWERS]
        for f in futs:
            res.append(f.result())
    (OUT_DIR / "round2_review_meta.json").write_text(json.dumps(res, indent=2), encoding="utf-8")
    print("\n=== ROUND-2 REVIEWS COMPLETE ===")
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
