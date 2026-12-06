"""
Run independent, adversarial Nature Biomedical Engineering / Biomaterials peer reviews
of the CellGemma peripheral nerve repair study using BOTH:
  - Fable (`claude-fable-5-2`)
  - Astra (`openai-gpt-62-astra-pro`)
via the Venice API (POST /api/v1/chat/completions), passing the COMPLETE manuscript,
all raw statistical & pathway ground truth, pipeline code, bibliography, thesis excerpts,
and all 6 publication figures (multimodal vision).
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
THESIS_TXT = Path(
    Path(__file__).resolve().parent.parent / "vivek_thesis.txt"
)

API_KEY = os.environ["VENICE_API_KEY"]

MODELS = [
    ("fable", "claude-fable-5-2"),
    ("astra", "openai-gpt-62-astra-pro"),
]


def load_compact_json(path: Path, max_chars: int | None = None) -> str:
    obj = json.loads(path.read_text(encoding="utf-8"))
    s = json.dumps(obj, separators=(",", ":"))
    if max_chars and len(s) > max_chars:
        return s[:max_chars] + "...[TRUNCATED]"
    return s


def extract_thesis_verification_excerpts() -> str:
    if not THESIS_TXT.exists():
        return "(Thesis text scratch file not found.)"
    txt = THESIS_TXT.read_text(encoding="utf-8", errors="ignore")
    chunks = []
    # Find key numerical anchors in Ch. 3, Ch. 4, and Appendix D
    queries = [
        ("Ch. 4 Day 5 cytokines / TNF->IL1B", "p. 123" if "p. 123" in txt else "IL-1"),
        ("Ch. 4 Week 3 qRT-PCR / NTF3 CT>35", "ErbB2"),
        ("Appendix D NT-3 migration & 20-week NCV", "19.9"),
        ("Appendix D Schwann scratch 566 / 401", "566"),
        ("Appendix D Day 16 migration 3965 / 3172", "3965"),
    ]
    seen_spans = []
    for label, q in queries:
        idx = txt.find(q)
        if idx == -1 and q == "3965":
            idx = txt.find("3,965")
        if idx != -1:
            start = max(0, idx - 800)
            end = min(len(txt), idx + 1800)
            if not any(abs(start - s) < 1200 for s in seen_spans):
                seen_spans.append(start)
                chunks.append(f"### Thesis Excerpt ({label}):\n{txt[start:end]}")
    # Also grab Appendix D start
    app_d = txt.rfind("APPENDIX D")
    if app_d != -1:
        chunks.append(f"### Thesis Excerpt (Appendix D full section preview):\n{txt[app_d:app_d + 9000]}")
    return "\n\n".join(chunks)


def build_hpa_baseline_snippet() -> str:
    hpa = json.loads((ROOT / "study_data/baselines/schwann_cells_ncpm.json").read_text(encoding="utf-8"))
    key_genes = [
        "CDH19", "S100B", "PMP22", "MPZ", "MBP", "PLP1", "SOX10", "EGR2", "JUN",
        "ITGAV", "ITGB1", "ITGA5", "ITGA6", "PTK2", "FN1", "CDH2", "EPHB2", "VIM",
        "NTF3", "BDNF", "GDNF", "NGF", "NRG1", "NTRK2", "NTRK3", "NGFR",
        "ERBB2", "ERBB3", "POSTN", "MMP2", "MMP9", "LOX", "VEGFA", "QKI", "SYNE2", "ADGRG1",
    ]
    sub = {g: hpa.get(g) for g in key_genes if g in hpa}
    return json.dumps(sub, separators=(",", ":"))


def encode_figure_data_url(path: Path, max_w: int = 1400) -> str:
    im = Image.open(path).convert("RGB")
    if im.width > max_w:
        h = int(im.height * (max_w / im.width))
        im = im.resize((max_w, h), Image.Resampling.LANCZOS)
    buf = io.BytesIO()
    im.save(buf, format="JPEG", quality=88)
    b64 = base64.b64encode(buf.getvalue()).decode("ascii")
    return f"data:image/jpeg;base64,{b64}"


def build_review_messages() -> list[dict]:
    main_tex = (ROOT / "paper_orchestra_bundle/manuscript/main.tex").read_text(encoding="utf-8")
    refs_bib = (ROOT / "paper_orchestra_bundle/manuscript/references.bib").read_text(encoding="utf-8")
    study_design = load_compact_json(ROOT / "study_data/study_design.json")
    analysis_summary = load_compact_json(ROOT / "study_data/analysis/analysis_summary.json")
    deep_dive = load_compact_json(ROOT / "study_data/analysis/deep_dive_mechanisms.json")
    pilot_diag = load_compact_json(ROOT / "study_data/pilot_prompt_diagnostic.json")
    cost_audit = load_compact_json(ROOT / "study_data/analysis/cost_audit.json")
    modal_code = (ROOT / "study_nerve_repair_modal.py").read_text(encoding="utf-8")
    hpa_snip = build_hpa_baseline_snippet()
    thesis_excerpts = extract_thesis_verification_excerpts()

    system_prompt = (
        "You are a ruthless, deeply knowledgeable Senior Peer Reviewer for Nature Biomedical Engineering "
        "and Biomaterials with dual expertise in (1) peripheral nerve regeneration, Schwann cell biology, "
        "biomaterials/neurotrophins, and macrophage polarization, and (2) single-cell foundation models "
        "(CellGemma / Perturb-seq), biostatistics, and computational drug repurposing.\n\n"
        "You have been given the COMPLETE manuscript (main.tex), ALL 6 publication figures (as images), "
        "the complete BibTeX bibliography, the pre-registered study design, the exact Modal inference code, "
        "the raw statistical and Enrichr pathway analysis JSONs, the pilot prompt diagnostic, the HPA baseline, "
        "the cost audit, and verbatim excerpts from the author's 2011 PhD thesis.\n\n"
        "Your mandate is MAXIMUM SCIENTIFIC ACCURACY AND INTEGRITY. Do NOT be flattering or superficial. "
        "Audit EVERY numerical claim, p-value, FDR q-value, sample size, gene-to-pathway mechanism, "
        "receptor-ligand claim, citation accuracy, negative-control behavior, statistical framing, "
        "CellGemma methodological assumption, and figure visual/scientific accuracy.\n\n"
        "Structure your review as a formal peer-review report:\n"
        "1. **Executive Verdict & Overall Score** (Major Revision / Minor Revision / Accept / Reject; 1-10 scores on Scientific Rigor, Statistical Validity, Biological Accuracy, Reproducibility, Visual Quality).\n"
        "2. **Fact-Check & Numerical Verification Audit** (explicitly cross-check key numbers in Abstract, Tables 1-3, Results, and Cost Audit against the raw JSONs and Thesis excerpts; list EVERY exact match and EVERY discrepancy/rounding error).\n"
        "3. **Critical / Major Issues (Must Fix Before Submission or Publication)** — cite exact sections/lines/figures/equations and provide exact fixes.\n"
        "4. **Biological & Mechanistic Accuracy Audit** — specifically scrutinize receptor-ligand assignments (e.g., GDNF/GPR56 vs GFRa1/RET, NT-3/TrkC, BDNF/TrkB, N-cadherin, EphB2/QKI, ERBB2/SREBP, small-molecule targets), figure diagrams (Figs 1, 2, 6) and data plots (Figs 3, 4, 5), and whether any transcriptional correlation is overstated as direct causality.\n"
        "5. **Statistical & Computational Rigor Audit** — scrutinize one-sided vs two-sided tests, multiple-testing correction (raw p vs BH-FDR), inert control ALB having P(Mig)=0.78 / P(Both)=0.76, MYOD1 exclusion, small N=10 stochastic repeats as pseudo-replicates vs biological replicates, CellGemma zero-shot Schwann generalization, and unconditioned decoder channel 0 validity.\n"
        "6. **Minor Issues, Citation Checks & Polish**.\n"
        "7. **Strengths & What Should Be Highlighted (Including for a LinkedIn/Public Summary Without Overclaiming)**."
    )

    dossier_text = f"""# COMPLETE REVIEW DOSSIER

## 1. MANUSCRIPT (`main.tex`)
```latex
{main_tex}
```

## 2. BIBLIOGRAPHY (`references.bib`)
```bibtex
{refs_bib}
```

## 3. PRE-REGISTERED STUDY DESIGN (`study_design.json`)
```json
{study_design}
```

## 4. STATISTICAL ANALYSIS GROUND TRUTH (`analysis_summary.json`)
```json
{analysis_summary}
```

## 5. GENE-LEVEL, STRICT NULL, HEAD-TO-HEAD & ENRICHR GROUND TRUTH (`deep_dive_mechanisms.json`)
```json
{deep_dive}
```

## 6. PILOT PROMPT DIAGNOSTIC (`pilot_prompt_diagnostic.json`)
```json
{pilot_diag}
```

## 7. HUMAN PROTEIN ATLAS PRIMARY SCHWANN CELL BASELINE (KEY GENES, nCPM)
```json
{hpa_snip}
```

## 8. MODAL INFERENCE CODE (`study_nerve_repair_modal.py`)
```python
{modal_code}
```

## 9. VERIFIED COMPUTE & VENICE COST AUDIT (`cost_audit.json`)
```json
{cost_audit}
```

## 10. VERBATIM EXCERPTS FROM 2011 GEORGIA TECH PHD THESIS (`Vivek PhD Thesis.pdf`)
{thesis_excerpts}

## 11. ATTACHED PUBLICATION FIGURES (IN ORDER)
The 6 attached images are:
- Image 1: `fig1_methodology_workflow.png` (Figure 1)
- Image 2: `fig2_cellular_mechanisms.png` (Figure 2)
- Image 3: `fig3_crispra_pareto_migration_myelination.png` (Figure 3)
- Image 4: `fig4_crispri_cytokine_validation.png` (Figure 4)
- Image 5: `fig5_small_molecule_pathways.png` (Figure 5)
- Image 6: `fig6_sequential_conduit_design.png` (Figure 6)

Please inspect BOTH the text/data AND all 6 figures thoroughly and write your complete peer review.
"""

    fig_files = [
        "fig1_methodology_workflow.png",
        "fig2_cellular_mechanisms.png",
        "fig3_crispra_pareto_migration_myelination.png",
        "fig4_crispri_cytokine_validation.png",
        "fig5_small_molecule_pathways.png",
        "fig6_sequential_conduit_design.png",
    ]
    user_content: list[dict] = [{"type": "text", "text": dossier_text}]
    for fn in fig_files:
        p = ROOT / "paper_orchestra_bundle" / "figures" / fn
        user_content.append(
            {"type": "image_url", "image_url": {"url": encode_figure_data_url(p)}}
        )

    print(f"Prepared dossier text: {len(dossier_text):,} chars (~{len(dossier_text)//4:,} tokens) + {len(fig_files)} images.")
    return [
        {"role": "system", "content": system_prompt},
        {"role": "user", "content": user_content},
    ]


def call_venice_reviewer(tag: str, model_id: str, messages: list[dict]) -> dict:
    payload = {
        "model": model_id,
        "messages": messages,
        "temperature": 0.2,
        "max_completion_tokens": 12000,
        "reasoning_effort": "high",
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
            "User-Agent": "CellGemmaPeerReview/1.0",
        },
        method="POST",
    )
    t0 = time.time()
    print(f"[{tag}] Calling Venice `{model_id}` (payload {len(data)/1e6:.2f} MB)...")
    try:
        with urllib.request.urlopen(req, timeout=480) as resp:
            raw = resp.read().decode("utf-8")
            obj = json.loads(raw)
    except urllib.error.HTTPError as e:
        err_body = e.read().decode("utf-8", errors="ignore")
        print(f"[{tag}] HTTP {e.code} error: {err_body[:1000]}")
        return {"tag": tag, "model": model_id, "error": f"HTTP {e.code}: {err_body[:1000]}"}
    except Exception as e:
        print(f"[{tag}] Exception: {e}")
        return {"tag": tag, "model": model_id, "error": str(e)}

    dt = time.time() - t0
    msg = obj["choices"][0]["message"]
    content = msg.get("content", "")
    usage = obj.get("usage", {})
    # Estimate cost at $8/M input, $40/M output
    in_tok = usage.get("prompt_tokens", 0)
    out_tok = usage.get("completion_tokens", 0)
    est_usd = (in_tok / 1e6) * 8.0 + (out_tok / 1e6) * 40.0

    out_md = OUT_DIR / f"{tag}_{model_id}_review.md"
    header = (
        f"# Independent Peer Review — {tag.upper()} (`{model_id}` via Venice API)\n\n"
        f"- **Model:** `{model_id}`\n"
        f"- **Elapsed:** `{dt:.1f} s`\n"
        f"- **Usage:** `{in_tok:,}` prompt tokens, `{out_tok:,}` completion tokens "
        f"(estimated Venice cost: `${est_usd:.3f}`)\n\n---\n\n"
    )
    out_md.write_text(header + content, encoding="utf-8")
    print(f"[{tag}] DONE in {dt:.1f}s | in={in_tok:,} out={out_tok:,} | est=${est_usd:.3f} -> {out_md.name}")
    return {
        "tag": tag,
        "model": model_id,
        "elapsed_s": round(dt, 1),
        "usage": usage,
        "estimated_usd": round(est_usd, 4),
        "output_file": str(out_md),
        "chars": len(content),
    }


def main():
    messages = build_review_messages()
    results = []
    with ThreadPoolExecutor(max_workers=2) as pool:
        futs = [pool.submit(call_venice_reviewer, tag, mid, messages) for tag, mid in MODELS]
        for f in futs:
            results.append(f.result())
    meta_path = OUT_DIR / "venice_review_meta.json"
    meta_path.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print("\n=== ALL VENICE PEER REVIEWS COMPLETE ===")
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
