"""Step 4: Positive & Negative Control Benchmark using Prof. In-Young Jung's landmark targets.

Runs CellGemma (MLX 8-bit Stage 1 + Jurkat human T-cell Stage 2 ExpressionDecoder)
on the real clinical Non-Responder (PD) CAR-T pseudobulk from GSE151511.

Evaluates:
  - Positive Controls (Exhaustion brakes whose KO improves CAR-T in Jung lab papers):
      PRDM1, NR4A3 (Sci Transl Med 2022)
      EGR2 (Cancer Discovery 2023)
      TET2 (Science Advances 2024)
      DGKA, DGKZ (Cancer Research 2018)
      TOX (Canonical exhaustion master TF)
  - Reverse / Loss-of-Function Control:
      FOXO1 (Nature 2024 — master memory regulator; KO should impair memory!)
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.stats import pearsonr

from cellgemma_engine import CellGemmaEngine

RESULTS_DIR = Path("results")

SIGNATURES = {
    "Stemness_Memory": ["TCF7", "LEF1", "CCR7", "SELL", "FOXO1", "IL7R", "BACH2", "MYB", "MAL"],
    "Exhaustion_Dysfunction": ["PDCD1", "HAVCR2", "LAG3", "TIGIT", "TOX", "PRDM1", "NR4A3", "EGR2", "ENTPD1", "CTLA4"],
    "TRM_Signature": ["ITGAE", "CD69", "ZNF683", "CXCR6", "ITGA1", "RGS1", "RUNX3"],
    "Effector_Cytotoxicity": ["GZMB", "PRF1", "IFNG", "TNF", "NKG7", "GNLY", "GZMA", "FASLG"],
}

BENCHMARK_TARGETS = [
    {"gene": "PRDM1", "role": "Positive (Jung, Sci Transl Med 2022)", "expected": "Rescue"},
    {"gene": "NR4A3", "role": "Positive (Jung, Sci Transl Med 2022)", "expected": "Rescue"},
    {"gene": "EGR2", "role": "Positive (Jung, Cancer Discov 2023)", "expected": "Rescue"},
    {"gene": "TET2", "role": "Positive (Jung, Sci Adv 2024)", "expected": "Rescue"},
    {"gene": "DGKA", "role": "Positive (Jung, Cancer Res 2018)", "expected": "Rescue"},
    {"gene": "DGKZ", "role": "Positive (Jung, Cancer Res 2018)", "expected": "Rescue"},
    {"gene": "TOX", "role": "Positive (Canonical Exhaustion TF)", "expected": "Rescue"},
    {"gene": "FOXO1", "role": "Negative/LoF (Jung, Nature 2024)", "expected": "Impair"},
]


def compute_metrics(
    lfc: np.ndarray,
    up_genes: list[str],
    down_genes: list[str],
    genes: list[str],
    delta_clinical: np.ndarray,
    top_deg_mask: np.ndarray,
) -> dict:
    gene_to_idx = {g: i for i, g in enumerate(genes)}

    # 1. Clinical reversal alignment (CR - PD) on top clinical DEGs
    a = lfc[top_deg_mask]
    b = delta_clinical[top_deg_mask]
    denom = float(np.linalg.norm(a) * np.linalg.norm(b))
    cos_sim = float(np.dot(a, b) / denom) if denom > 0 else 0.0
    r_val = float(pearsonr(a, b)[0]) if np.std(a) > 0 and np.std(b) > 0 else 0.0

    # 2. Signature LFC deltas (Stage 2)
    sig_deltas = {}
    for sname, slist in SIGNATURES.items():
        vals = [float(lfc[gene_to_idx[g]]) for g in slist if g in gene_to_idx]
        sig_deltas[sname] = float(np.mean(vals)) if vals else 0.0

    # 3. Stage 1 rank-based clinical directional agreement (independent of decoder)
    up_set = set(up_genes)
    down_set = set(down_genes)
    clinical_up = {genes[i] for i in np.argsort(delta_clinical)[::-1][:500]}
    clinical_dn = {genes[i] for i in np.argsort(delta_clinical)[:500]}
    concordant = len(up_set & clinical_up) + len(down_set & clinical_dn)
    discordant = len(up_set & clinical_dn) + len(down_set & clinical_up)
    stage1_net_reversal = concordant - discordant

    # Composite Therapeutic Score
    therapeutic_score = sig_deltas["Stemness_Memory"] - sig_deltas["Exhaustion_Dysfunction"]

    return {
        "clinical_reversal_cosine": round(cos_sim, 4),
        "clinical_reversal_pearson": round(r_val, 4),
        "delta_stemness": round(sig_deltas["Stemness_Memory"], 4),
        "delta_exhaustion": round(sig_deltas["Exhaustion_Dysfunction"], 4),
        "delta_trm": round(sig_deltas["TRM_Signature"], 4),
        "delta_effector": round(sig_deltas["Effector_Cytotoxicity"], 4),
        "therapeutic_score": round(therapeutic_score, 4),
        "stage1_concordant": concordant,
        "stage1_discordant": discordant,
        "stage1_net_reversal": stage1_net_reversal,
    }


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    data = np.load("data/gse151511_processed.npz", allow_pickle=True)
    genes = [str(g) for g in data["genes"]]
    pd_mean = data["pd_mean"].astype(np.float32)
    delta_clinical = data["delta_clinical"].astype(np.float32)

    # Top 500 clinical DEGs (CR vs PD) mask for reversal scoring
    top_deg_idx = np.argsort(np.abs(delta_clinical))[::-1][:500]
    top_deg_mask = np.zeros(len(genes), dtype=bool)
    top_deg_mask[top_deg_idx] = True

    engine = CellGemmaEngine()
    # Compute mean-shift baseline metrics for comparison
    _, mean_deltas = engine.load_decoder("jurkat")
    mean_vec = np.array([mean_deltas.get(g, 0.0) for g in genes], dtype=np.float32)
    baseline_lfc = np.maximum(0.0, pd_mean + mean_vec) - pd_mean
    baseline_metrics = compute_metrics(
        baseline_lfc, [], [], genes, delta_clinical, top_deg_mask
    )
    print(f"[Mean-Shift Baseline] cos={baseline_metrics['clinical_reversal_cosine']:+.4f}, "
          f"r={baseline_metrics['clinical_reversal_pearson']:+.4f}, "
          f"Stem={baseline_metrics['delta_stemness']:+.4f}, Exh={baseline_metrics['delta_exhaustion']:+.4f}")

    records = []
    lfc_matrix = {}

    for item in BENCHMARK_TARGETS:
        gene = item["gene"]
        pert_text = engine.format_knockdown(gene)
        print(f"\n[Benchmark] Simulating {gene} KO ({item['role']})...")
        res = engine.predict_from_profile(
            dataset="jurkat",
            perturbation_label=f"{gene}_KO",
            perturbation_text=pert_text,
            genes=genes,
            ctrl_expr=pd_mean,
            temperature=0.7,
            max_tokens=1024,
        )
        metrics = compute_metrics(
            res.predicted_lfc, res.up_genes, res.down_genes, genes, delta_clinical, top_deg_mask
        )
        lfc_matrix[gene] = res.predicted_lfc
        rec = {
            **item,
            "elapsed_sec": round(res.elapsed_sec, 2),
            "n_up": len(res.up_genes),
            "n_down": len(res.down_genes),
            "top_up": res.up_genes[:15],
            "top_down": res.down_genes[:15],
            **metrics,
        }
        records.append(rec)
        print(
            f"  -> {res.elapsed_sec:.1f}s | cos={metrics['clinical_reversal_cosine']:+.4f} "
            f"| Stem={metrics['delta_stemness']:+.4f}, Exh={metrics['delta_exhaustion']:+.4f} "
            f"| TherScore={metrics['therapeutic_score']:+.4f} "
            f"| Stage1Net={metrics['stage1_net_reversal']:+d}"
        )

    out_json = RESULTS_DIR / "step4_benchmark_results.json"
    out_json.write_text(
        json.dumps(
            {
                "baseline_cell": "GSE151511_PD_mean (4 non-responder patients, 19,277 CAR-T cells)",
                "decoder": "jurkat",
                "mean_shift_baseline": baseline_metrics,
                "benchmarks": records,
            },
            indent=2,
            ensure_ascii=False,
        ),
        encoding="utf-8",
    )
    np.savez_compressed("results/step4_benchmark_lfcs.npz", genes=np.array(genes), **lfc_matrix)
    print(f"\n[Saved] {out_json} and results/step4_benchmark_lfcs.npz")


if __name__ == "__main__":
    main()
