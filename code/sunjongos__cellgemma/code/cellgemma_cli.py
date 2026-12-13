"""
CellGemma Local CLI (Command Line Interface)
============================================
Examples:
  python cellgemma_cli.py status
  python cellgemma_cli.py drug --name Panobinostat --smiles "Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1" --conc "0.5 uM"
  python cellgemma_cli.py crispr --gene MYC --mode knockdown --dataset k562
  python cellgemma_cli.py test
"""
import argparse
import csv
import json
import os
import sys

# Fix Windows UTF-8 output
if sys.platform == "win32":
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass

from cellgemma_engine import (
    AVAILABLE_DECODERS,
    BASE_DIR,
    DATA_DIR,
    ENGINE_EXE,
    MODEL_GGUF,
    CellGemmaRunner,
)


def print_result(res, top_k: int = 12, save_csv: str = None):
    print("\n" + "=" * 74)
    print(f"🧬 [CellGemma Prediction Complete] Dataset={res.dataset.upper()} | Cell #{res.cell_idx}")
    print("=" * 74)
    first_line = res.perturbation_text.splitlines()[0][:70]
    print(f"• Perturbation : {first_line}")
    print(f"• Elapsed      : {res.elapsed_sec:.2f}s ({res.tokens_generated} tokens @ {res.tokens_per_sec:.1f} tok/s)")
    print(f"• Ranked DEGs  : +{len(res.upregulated_genes)} Upregulated / -{len(res.downregulated_genes)} Downregulated")
    print(f"• Total Genes  : {len(res.genes):,} continuous expression & LFC values reconstructed")
    print("-" * 74)

    changes = res.top_changes(k=top_k)
    print(f"\n🔼 Top {min(top_k, len(changes['upregulated']))} Upregulated Residual Genes (+GENE):")
    print(f"  {'Rank':<5} {'Gene':<12} {'Control':>10} {'Predicted':>10} {'Residual Δ':>12} {'Total LFC':>11}")
    for item in changes["upregulated"]:
        print(
            f"  #{item['rank']:<4d} {item['gene']:<12} "
            f"{item['control']:10.4f} {item['predicted']:10.4f} "
            f"{item['residual_delta']:+12.4f} {item['lfc']:+11.4f}"
        )

    print(f"\n🔽 Top {min(top_k, len(changes['downregulated']))} Downregulated Residual Genes (-GENE):")
    print(f"  {'Rank':<5} {'Gene':<12} {'Control':>10} {'Predicted':>10} {'Residual Δ':>12} {'Total LFC':>11}")
    for item in changes["downregulated"]:
        print(
            f"  #{item['rank']:<4d} {item['gene']:<12} "
            f"{item['control']:10.4f} {item['predicted']:10.4f} "
            f"{item['residual_delta']:+12.4f} {item['lfc']:+11.4f}"
        )
    print("=" * 74)

    if save_csv:
        out_path = os.path.abspath(save_csv)
        os.makedirs(os.path.dirname(out_path) or ".", exist_ok=True)
        with open(out_path, "w", newline="", encoding="utf-8") as f:
            writer = csv.writer(f)
            writer.writerow(["gene", "control_expr", "baseline_mean_shift", "predicted_expr", "residual_delta", "predicted_lfc"])
            for g, c, b, p, r, l in zip(
                res.genes, res.control_expr, res.baseline_expr, res.predicted_expr, res.residual_delta, res.predicted_lfc
            ):
                writer.writerow([g, f"{c:.6f}", f"{b:.6f}", f"{p:.6f}", f"{r:.6f}", f"{l:.6f}"])
        print(f"💾 Saved full {len(res.genes):,}-gene transcriptome table to: {out_path}")


def cmd_status(_args):
    print("=== CellGemma Local Installation Status ===")
    print(f"• Base Folder  : {BASE_DIR}")
    print(f"• Engine       : {'OK' if os.path.exists(ENGINE_EXE) else 'MISSING'} ({ENGINE_EXE})")
    if os.path.exists(MODEL_GGUF):
        print(f"• GGUF Weights : OK ({os.path.getsize(MODEL_GGUF)/1e9:.3f} GB) - {MODEL_GGUF}")
    else:
        print(f"• GGUF Weights : MISSING ({MODEL_GGUF})")
    dec_root = os.path.join(DATA_DIR, "decoders")
    installed_decs = sorted(os.listdir(dec_root)) if os.path.isdir(dec_root) else []
    print(f"• Stage 2 MLP  : {len(installed_decs)}/{len(AVAILABLE_DECODERS)} decoders ({', '.join(installed_decs)})")
    for fname in ("controls_sample.json", "kg_sentences.json"):
        fpath = os.path.join(DATA_DIR, fname)
        status = f"OK ({os.path.getsize(fpath)/1e6:.1f} MB)" if os.path.exists(fpath) else "MISSING"
        print(f"• {fname:<20}: {status}")


def cmd_drug(args):
    runner = CellGemmaRunner()
    lines = [f"Drug name: {args.name}"]
    if args.smiles:
        lines.append(f"Drug SMILES: {args.smiles}")
    if args.conc:
        lines.append(f"Concentration: {args.conc}")
    pert_text = "\n".join(lines)
    res = runner.predict(
        dataset=args.dataset,
        perturbation_text=pert_text,
        cell_idx=args.cell_idx,
        max_new_tokens=args.max_tokens,
        temperature=args.temperature,
        auto_stop=True,
    )
    print_result(res, top_k=args.top_k, save_csv=args.out)


def cmd_crispr(args):
    runner = CellGemmaRunner()
    pert_text = runner.format_gene_perturbation(args.gene, mode=args.mode)
    res = runner.predict(
        dataset=args.dataset,
        perturbation_text=pert_text,
        cell_idx=args.cell_idx,
        max_new_tokens=args.max_tokens,
        temperature=args.temperature,
        auto_stop=True,
    )
    print_result(res, top_k=args.top_k, save_csv=args.out)


def cmd_test(args):
    runner = CellGemmaRunner()
    try:
        print("[Test 1/2] Running Small-Molecule Drug Screen: Panobinostat (0.5 uM) on Tahoe Cancer Cell #0...")
        res1 = runner.predict(
            dataset="tahoe",
            perturbation_text=(
                "Drug name: Panobinostat\n"
                "Drug SMILES: Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1\n"
                "Concentration: 0.5 uM"
            ),
            cell_idx=0,
            max_new_tokens=args.max_tokens,
            auto_stop=False,
        )
        print_result(res1, top_k=8, save_csv=os.path.join(BASE_DIR, "outputs", "test_panobinostat_tahoe.csv"))

        print("\n[Test 2/2] Running CRISPRi Knockdown: MYC on K562 Leukemia Cell #0...")
        pert_myc = runner.format_gene_perturbation("MYC", mode="knockdown")
        res2 = runner.predict(
            dataset="k562",
            perturbation_text=pert_myc,
            cell_idx=0,
            max_new_tokens=args.max_tokens,
            auto_stop=True,
        )
        print_result(res2, top_k=8, save_csv=os.path.join(BASE_DIR, "outputs", "test_myc_knockdown_k562.csv"))
    finally:
        runner.stop_server()


def main():
    parser = argparse.ArgumentParser(description="Google DeepMind CellGemma Local CLI (Vulkan Accelerated)")
    sub = parser.add_subparsers(dest="command", required=True)

    p_status = sub.add_parser("status", help="Check local CellGemma installation integrity")
    p_status.set_defaults(func=cmd_status)

    p_drug = sub.add_parser("drug", help="Predict cellular transcriptional response to a drug perturbation")
    p_drug.add_argument("--name", required=True, help="Drug name (e.g., Panobinostat)")
    p_drug.add_argument("--smiles", default="Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1", help="Canonical SMILES string")
    p_drug.add_argument("--conc", default="0.5 uM", help="Concentration (e.g., '0.5 uM')")
    p_drug.add_argument("--dataset", default="tahoe", choices=AVAILABLE_DECODERS)
    p_drug.add_argument("--cell-idx", type=int, default=0)
    p_drug.add_argument("--max-tokens", type=int, default=2048)
    p_drug.add_argument("--temperature", type=float, default=0.7)
    p_drug.add_argument("--top-k", type=int, default=12)
    p_drug.add_argument("--out", default=None, help="Optional CSV output file path")
    p_drug.set_defaults(func=cmd_drug)

    p_crispr = sub.add_parser("crispr", help="Predict cellular transcriptional response to CRISPR gene knockdown/activation or cytokine")
    p_crispr.add_argument("--gene", required=True, help="Target human gene symbol (e.g., MYC, TP53, IFNG)")
    p_crispr.add_argument("--mode", default="knockdown", choices=["knockdown", "activation", "cytokine"])
    p_crispr.add_argument("--dataset", default="k562", choices=AVAILABLE_DECODERS)
    p_crispr.add_argument("--cell-idx", type=int, default=0)
    p_crispr.add_argument("--max-tokens", type=int, default=2048)
    p_crispr.add_argument("--temperature", type=float, default=0.7)
    p_crispr.add_argument("--top-k", type=int, default=12)
    p_crispr.add_argument("--out", default=None, help="Optional CSV output file path")
    p_crispr.set_defaults(func=cmd_crispr)

    p_test = sub.add_parser("test", help="Run end-to-end verification tests (Drug + CRISPR) and release RAM")
    p_test.add_argument("--max-tokens", type=int, default=1024)
    p_test.set_defaults(func=cmd_test)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()

