"""Command-line interface for scBridge-FM."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from scbridge_fm.paths import configure_local_caches
from scbridge_fm.pipeline import ScBridgePipeline


def main() -> None:
    for _stream in (sys.stdout, sys.stderr):
        _reconf = getattr(_stream, "reconfigure", None)
        if callable(_reconf):
            try:
                _reconf(encoding="utf-8", errors="replace")
            except Exception:
                pass
    configure_local_caches()
    parser = argparse.ArgumentParser(
        prog="scbridge",
        description="scBridge-FM: Cross-Platform Single-Cell Foundation Model CLI",
    )
    sub = parser.add_subparsers(dest="cmd", required=True)

    sub.add_parser("info", aliases=["status"], help="Show detected hardware, adaptive tier, and checkpoints")

    p_ann = sub.add_parser("annotate", help="Annotate an .h5ad single-cell file")
    p_ann.add_argument("--input", type=Path, required=True, help="Input .h5ad file")
    p_ann.add_argument("--output", type=Path, default=None, help="Output annotated .h5ad file")
    p_ann.add_argument("--dataset", default="hpancreas", help="Model dataset key (hpancreas / myeloid / ms)")
    p_ann.add_argument("--tier", default=None, help="Model tier override (light / base / large)")

    p_attr = sub.add_parser("attribute", help="Compute Integrated Gradients marker gene attribution")
    p_attr.add_argument("--input", type=Path, required=True, help="Input .h5ad file")
    p_attr.add_argument("--cell-type", required=True, help="Target cell type")
    p_attr.add_argument("--dataset", default="hpancreas")
    p_attr.add_argument("--tier", default=None, help="Model tier override (light / base / large)")
    p_attr.add_argument("--top-k", type=int, default=15, help="Number of top attributed genes")

    p_ko = sub.add_parser("perturb", help="Run in-silico single/double gene knockout")
    p_ko.add_argument("--input", type=Path, required=True, help="Input .h5ad file")
    p_ko.add_argument("--cell-type", required=True, help="Target cell type")
    p_ko.add_argument("--genes", nargs="+", required=True, help="Gene symbol(s) to knock out")
    p_ko.add_argument("--dataset", default="hpancreas")
    p_ko.add_argument("--tier", default=None, help="Model tier override (light / base / large)")
    p_ko.add_argument("--use-llm", action="store_true", help="Invoke local Ollama reasoning LLM")
    p_ko.add_argument("--model", default=None, help="Optional Ollama model name when --use-llm is set (e.g. deepseek-r1:32b)")

    p_name = sub.add_parser("gptcelltype", help="Zero-shot cell-type naming from a gene list")
    p_name.add_argument("--genes", nargs="+", required=True, help="Top marker/DEG gene symbols")
    p_name.add_argument("--tissue", default="Human Pancreas")
    p_name.add_argument("--model", default=None, help="Optional Ollama model name (e.g. qwen2.5:32b)")

    args = parser.parse_args()

    try:
        if args.cmd in {"info", "status"}:
            pipe = ScBridgePipeline()
            print(json.dumps(pipe.system_status(), ensure_ascii=False, indent=2))
        elif args.cmd == "annotate":
            pipe = ScBridgePipeline()
            res = pipe.annotate_h5ad(args.input, dataset=args.dataset, tier=args.tier, output_h5ad=args.output)
            summary = {k: v for k, v in res.items() if k != "points"}
            print(json.dumps(summary, ensure_ascii=False, indent=2))
        elif args.cmd == "attribute":
            pipe = ScBridgePipeline()
            res = pipe.attribute_cell_type(
                args.input,
                cell_type=args.cell_type,
                dataset=args.dataset,
                tier=args.tier,
                top_k=args.top_k,
            )
            print(json.dumps(res, ensure_ascii=False, indent=2))
        elif args.cmd == "perturb":
            pipe = ScBridgePipeline()
            res = pipe.perturb_genes(
                args.input,
                cell_type=args.cell_type,
                knockout_genes=args.genes,
                dataset=args.dataset,
                tier=args.tier,
                use_llm=args.use_llm,
                ollama_model=args.model,
            )
            res_clean = {k: v for k, v in res.items() if k != "umap_vectors"}
            print(json.dumps(res_clean, ensure_ascii=False, indent=2))
        elif args.cmd == "gptcelltype":
            pipe = ScBridgePipeline()
            res = pipe.name_genes_gptcelltype(args.genes, tissue=args.tissue, model=args.model)
            print(json.dumps(res, ensure_ascii=False, indent=2))
    except (FileNotFoundError, ValueError, OSError) as exc:
        print(f"[ERROR] {exc}", file=sys.stderr)
        raise SystemExit(1)


if __name__ == "__main__":
    main()
