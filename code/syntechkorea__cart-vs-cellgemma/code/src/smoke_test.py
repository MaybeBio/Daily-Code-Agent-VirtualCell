"""Step 2 Smoke Test: Verify local CellGemma MLX + Jurkat T-cell ExpressionDecoder."""

from pathlib import Path
import json
import numpy as np

from cellgemma_engine import CellGemmaEngine


def main() -> None:
    engine = CellGemmaEngine()

    # Check which lab-relevant CAR-T targets are in kg_sentences.json
    lab_targets = [
        "PRDM1", "NR4A3", "EGR2", "TET2", "DGKA", "DGKZ",
        "FOXO1", "TOX", "PDCD1", "CBLB", "RASA2", "IFNG", "TGFB1", "IL2",
    ]
    kg = engine.kg_sentences
    present = [g for g in lab_targets if g in kg]
    missing = [g for g in lab_targets if g not in kg]
    print(f"[Check] Lab targets in kg_sentences.json ({len(present)}/{len(lab_targets)}): {present}")
    if missing:
        print(f"[Warn] Missing from kg_sentences.json: {missing}")

    # Check available sample control datasets
    controls = engine.controls_sample
    print(f"[Check] Available controls_sample datasets: {list(controls.keys())}")
    if "jurkat" in controls:
        print(f"[Check] Jurkat T-cell controls: {len(controls['jurkat']['cells'])} cells, {len(controls['jurkat']['genes'])} genes")

    # Smoke Test: PRDM1 (BLIMP1) knockdown on bundled k562 sample control
    # (Step 3 will load real clinical CAR-T / human T-cell scRNA-seq profiles!)
    print("\n[Smoke Test] Running PRDM1 (BLIMP1) knockdown on bundled k562 control...")
    pert_text = engine.format_knockdown("PRDM1")
    res = engine.predict_sample_control(
        dataset="k562",
        perturbation_label="PRDM1_KO",
        perturbation_text=pert_text,
        cell_idx=0,
        temperature=0.7,
        max_tokens=1024,
    )

    print(f"\n=== Smoke Test Result (elapsed: {res.elapsed_sec:.2f}s) ===")
    print(f"Predicted UP genes ({len(res.up_genes)}): {res.up_genes[:15]}")
    print(f"Predicted DOWN genes ({len(res.down_genes)}): {res.down_genes[:15]}")

    # Show top-5 positive and negative LFC genes
    lfc = res.predicted_lfc
    top_up_idx = np.argsort(lfc)[::-1][:10]
    top_dn_idx = np.argsort(lfc)[:10]
    print("\nTop 10 reconstructed LFC (+):")
    for idx in top_up_idx:
        print(f"  {res.genes[idx]:10s}  LFC = {lfc[idx]:+.4f}")
    print("\nTop 10 reconstructed LFC (-):")
    for idx in top_dn_idx:
        print(f"  {res.genes[idx]:10s}  LFC = {lfc[idx]:+.4f}")

    # Save smoke test result
    out_path = Path("results/smoke_test_prdm1_k562.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(
        json.dumps(
            {
                "perturbation": res.perturbation_label,
                "dataset": res.dataset,
                "elapsed_sec": round(res.elapsed_sec, 2),
                "n_up": len(res.up_genes),
                "n_down": len(res.down_genes),
                "top_up_genes": res.up_genes[:30],
                "top_down_genes": res.down_genes[:30],
                "raw_preview": res.raw_text[:500],
            },
            indent=2,
            ensure_ascii=False,
        ),
        encoding="utf-8",
    )
    print(f"\n[Saved] {out_path}")


if __name__ == "__main__":
    main()
