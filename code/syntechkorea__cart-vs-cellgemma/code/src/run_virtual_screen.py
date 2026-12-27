"""Step 5: Reverse-Translational Virtual Perturbation Screen on Clinical Non-Responder CAR-T.

Screens 3 classes of interventions on GSE151511 PD_mean:
  A. Novel single-gene KO candidates (8 genes) via `jurkat` decoder
  B. Combinatorial dual-KO pairs (4 pairs) via `jurkat` decoder
  C. Cytokine engineering & TME stress (3 cytokines: IL7, IL15, TGFB1) via `parse` PBMC decoder
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from cellgemma_engine import CellGemmaEngine
from run_benchmark import compute_metrics

RESULTS_DIR = Path("results")

SINGLE_CANDIDATES = [
    ("CBLB", "TCR signaling brake (E3 ubiquitin ligase)"),
    ("RASA2", "RasGAP signaling brake (Nature 2022)"),
    ("ZC3H12A", "Regnase-1 RNA-decay persistence brake (Nature 2019)"),
    ("DNMT3A", "Epigenetic exhaustion driver (Sci Transl Med 2021)"),
    ("SOCS1", "JAK/STAT cytokine signaling brake"),
    ("PTPN2", "Phosphatase brake on IFN/IL-2 signaling"),
    ("BATF", "AP-1 exhaustion/effector balance TF"),
    ("PDCD1", "PD-1 checkpoint (Jung, Science 2020)"),
]

DUAL_COMBINATIONS = [
    (["PRDM1", "NR4A3"], "Reciprocal TF pair (Jung, Sci Transl Med 2022)"),
    (["TET2", "NR4A3"], "Top benchmark synergy (Epigenetic + TF)"),
    (["TET2", "EGR2"], "Epigenetic + Type I IFN dysfunction rescue"),
    (["NR4A3", "CBLB"], "Stemness TF + TCR brake synergy"),
]

CYTOKINES = [
    ("IL7", "Homeostatic memory cytokine (Cytokine Engineering)"),
    ("IL15", "Stem/memory persistence cytokine (Cytokine Engineering)"),
    ("TGFB1", "Immunosuppressive solid-tumor TME signal"),
]


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    data = np.load("data/gse151511_processed.npz", allow_pickle=True)
    genes = [str(g) for g in data["genes"]]
    pd_mean = data["pd_mean"].astype(np.float32)
    delta_clinical = data["delta_clinical"].astype(np.float32)

    top_deg_idx = np.argsort(np.abs(delta_clinical))[::-1][:500]
    top_deg_mask = np.zeros(len(genes), dtype=bool)
    top_deg_mask[top_deg_idx] = True

    engine = CellGemmaEngine()
    kg = engine.kg_sentences

    records = []
    lfc_store = {}

    # --- Group A: Novel Single-Gene KOs ---
    print("=== Group A: Single-Gene Virtual KO Screen (jurkat decoder) ===")
    for gene, desc in SINGLE_CANDIDATES:
        if gene not in kg:
            print(f"  [Skip] {gene} not in kg_sentences.json")
            continue
        print(f"[Screen A] {gene} KO ({desc})...")
        res = engine.predict_from_profile(
            dataset="jurkat",
            perturbation_label=f"{gene}_KO",
            perturbation_text=engine.format_knockdown(gene),
            genes=genes,
            ctrl_expr=pd_mean,
            temperature=0.7,
            max_tokens=1024,
        )
        m = compute_metrics(res.predicted_lfc, res.up_genes, res.down_genes, genes, delta_clinical, top_deg_mask)
        lfc_store[f"KO_{gene}"] = res.predicted_lfc
        records.append({
            "group": "Single_KO",
            "label": f"{gene} KO",
            "description": desc,
            "decoder": "jurkat",
            "elapsed_sec": round(res.elapsed_sec, 2),
            "n_up": len(res.up_genes),
            "n_down": len(res.down_genes),
            "top_up": res.up_genes[:12],
            "top_down": res.down_genes[:12],
            **m,
        })
        print(f"  -> {res.elapsed_sec:.1f}s | cos={m['clinical_reversal_cosine']:+.4f} | "
              f"Stem={m['delta_stemness']:+.4f}, Exh={m['delta_exhaustion']:+.4f} | "
              f"TherScore={m['therapeutic_score']:+.4f} | Stage1Net={m['stage1_net_reversal']:+d}")

    # --- Group B: Combinatorial Dual-KO Pairs ---
    print("\n=== Group B: Combinatorial Dual-KO Screen (jurkat decoder) ===")
    for pair, desc in DUAL_COMBINATIONS:
        if any(g not in kg for g in pair):
            print(f"  [Skip] {pair} missing from kg_sentences.json")
            continue
        label = "+".join(pair) + " dKO"
        print(f"[Screen B] {label} ({desc})...")
        res = engine.predict_from_profile(
            dataset="jurkat",
            perturbation_label=label,
            perturbation_text=engine.format_combinatorial_knockdown(pair),
            genes=genes,
            ctrl_expr=pd_mean,
            temperature=0.7,
            max_tokens=1024,
        )
        m = compute_metrics(res.predicted_lfc, res.up_genes, res.down_genes, genes, delta_clinical, top_deg_mask)
        lfc_store[f"dKO_{'_'.join(pair)}"] = res.predicted_lfc
        records.append({
            "group": "Dual_KO",
            "label": label,
            "description": desc,
            "decoder": "jurkat",
            "elapsed_sec": round(res.elapsed_sec, 2),
            "n_up": len(res.up_genes),
            "n_down": len(res.down_genes),
            "top_up": res.up_genes[:12],
            "top_down": res.down_genes[:12],
            **m,
        })
        print(f"  -> {res.elapsed_sec:.1f}s | cos={m['clinical_reversal_cosine']:+.4f} | "
              f"Stem={m['delta_stemness']:+.4f}, Exh={m['delta_exhaustion']:+.4f} | "
              f"TherScore={m['therapeutic_score']:+.4f} | Stage1Net={m['stage1_net_reversal']:+d}")

    # --- Group C: Cytokine Perturbations (parse PBMC decoder) ---
    print("\n=== Group C: Cytokine Perturbation Screen (parse PBMC decoder) ===")
    for cyto, desc in CYTOKINES:
        if cyto not in kg:
            print(f"  [Skip] {cyto} not in kg_sentences.json")
            continue
        print(f"[Screen C] {cyto} ({desc})...")
        res = engine.predict_from_profile(
            dataset="parse",
            perturbation_label=f"Cytokine_{cyto}",
            perturbation_text=engine.format_cytokine(cyto),
            genes=genes,
            ctrl_expr=pd_mean,
            temperature=0.7,
            max_tokens=1024,
        )
        m = compute_metrics(res.predicted_lfc, res.up_genes, res.down_genes, genes, delta_clinical, top_deg_mask)
        lfc_store[f"Cyto_{cyto}"] = res.predicted_lfc
        records.append({
            "group": "Cytokine",
            "label": f"{cyto} stimulation",
            "description": desc,
            "decoder": "parse",
            "elapsed_sec": round(res.elapsed_sec, 2),
            "n_up": len(res.up_genes),
            "n_down": len(res.down_genes),
            "top_up": res.up_genes[:12],
            "top_down": res.down_genes[:12],
            **m,
        })
        print(f"  -> {res.elapsed_sec:.1f}s | cos={m['clinical_reversal_cosine']:+.4f} | "
              f"Stem={m['delta_stemness']:+.4f}, Exh={m['delta_exhaustion']:+.4f} | "
              f"TherScore={m['therapeutic_score']:+.4f} | Stage1Net={m['stage1_net_reversal']:+d}")

    # Save all results
    out_json = RESULTS_DIR / "step5_virtual_screen_results.json"
    out_json.write_text(
        json.dumps({"screen_results": records}, indent=2, ensure_ascii=False),
        encoding="utf-8",
    )
    np.savez_compressed("results/step5_screen_lfcs.npz", genes=np.array(genes), **lfc_store)

    # Print Top Leaderboard by Clinical Reversal Cosine
    print("\n=== Top Candidates Ranked by Clinical Reversal Cosine ===")
    for rank, r in enumerate(sorted(records, key=lambda x: x["clinical_reversal_cosine"], reverse=True), 1):
        print(f"  {rank:2d}. {r['label']:18s} [{r['group']:9s}] cos={r['clinical_reversal_cosine']:+.4f} | "
              f"TherScore={r['therapeutic_score']:+.4f} | Stem={r['delta_stemness']:+.4f} | "
              f"Exh={r['delta_exhaustion']:+.4f} | Stage1Net={r['stage1_net_reversal']:+d}")
    print(f"\n[Saved] {out_json}")


if __name__ == "__main__":
    main()
