"""Benchmark local Ollama 32B reasoning models (qwen2.5:32b & deepseek-r1:32b) on GPTCelltype tasks:
1. Zero-shot cell-type naming from scBridge-FM Top-10 attributed genes vs. Deep MLP Top-10 genes.
2. Zero-shot De Novo naming of the Open-Set held-out 'delta' cluster purely from its Wilcoxon DEGs.
3. Biological pathway interpretation of the IAPP + HADH double-gene in-silico knockout.
Explicitly unloads Ollama models (keep_alive=0) after evaluation so VRAM/RAM stays completely clean.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from scbridge_fm.markers import offline_match_celltype_from_genes
from scbridge_fm.ollama_bio import (
    gptcelltype_explain_perturbation,
    gptcelltype_name_cluster,
    list_ollama_models,
    unload_ollama_model,
)
from scbridge_fm.paths import configure_local_caches

SYNONYM_MAP: dict[str, set[str]] = {
    "alpha": {"alpha", "alpha cell", "pancreatic alpha", "α"},
    "beta": {"beta", "beta cell", "pancreatic beta", "β"},
    "delta": {"delta", "delta cell", "pancreatic delta", "δ"},
    "pp": {"pp", "gamma", "gamma cell", "pp cell", "pancreatic polypeptide", "γ"},
    "epsilon": {"epsilon", "epsilon cell", "ghrelin", "ε"},
    "acinar": {"acinar", "acinar cell", "exocrine acinar"},
    "ductal": {"ductal", "duct", "ductal cell", "pancreatic ductal"},
    "endothelial": {"endothelial", "endothelial cell", "vascular endothelial"},
    "psc": {"psc", "stellate", "pancreatic stellate", "activated stellate", "quiescent stellate", "fibroblast", "pericyte"},
    "macrophage": {"macrophage", "macrophages", "myeloid", "monocyte"},
    "mast": {"mast", "mast cell", "mast cells"},
    "schwann": {"schwann", "schwann cell", "glial"},
    "t_cell": {"t_cell", "t cell", "t lymphocyte", "t cells"},
}


def is_semantic_match(pred: str, truth: str) -> bool:
    p = pred.strip().lower()
    t = truth.strip().lower()
    if p == t or t in p:
        return True
    syns = SYNONYM_MAP.get(t, {t})
    return any(s in p for s in syns)


def main() -> None:
    parser = argparse.ArgumentParser(description="Benchmark local Ollama 32B models on GPTCelltype tasks.")
    parser.add_argument(
        "--models",
        nargs="*",
        default=None,
        help="Optional subset of Ollama model names to run (e.g. qwen2.5:32b deepseek-r1:32b).",
    )
    args = parser.parse_args()

    paths = configure_local_caches()
    summary_path = paths.outputs_summary / "experiment_summary.json"
    if not summary_path.exists():
        raise FileNotFoundError(f"Run scripts/run_experiments.py first ({summary_path} missing).")

    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    attr = summary.get("marker_attribution", {})
    sc_per = attr.get("scbridge_full", {}).get("per_class", {})
    mlp_per = attr.get("deep_mlp", {}).get("per_class", {})
    open_delta = summary.get("open_set_discovery", {}).get("hpancreas_holdout_delta", {})
    ko_beta = summary.get("in_silico_knockout", {}).get("beta", {})

    installed = list_ollama_models()
    requested = args.models if args.models else ["qwen2.5:32b", "deepseek-r1:32b"]
    target_models = [m for m in requested if m in installed]
    print(f"Installed Ollama models: {installed} | Selected for GPTCelltype 32B benchmark: {target_models}")

    cell_types = sorted(sc_per.keys())
    out_path = paths.outputs_summary / "gptcelltype_32b_benchmark.json"
    if out_path.exists():
        out: dict[str, Any] = json.loads(out_path.read_text(encoding="utf-8"))
        out.setdefault("evaluated_cell_types", cell_types)
        out.setdefault("offline_kb_baseline", {})
        out.setdefault("ollama_32b_results", {})
    else:
        out = {
            "evaluated_cell_types": cell_types,
            "offline_kb_baseline": {},
            "ollama_32b_results": {},
        }

    # 1. Deterministic Offline KB baseline on scBridge-FM vs MLP attributed genes
    for src_key, src_map in [("scbridge_genes", sc_per), ("mlp_genes", mlp_per)]:
        correct = 0
        details = {}
        for ct in cell_types:
            if src_key == "scbridge_genes":
                genes = [g["gene"] for g in src_map[ct]["top_genes"][:10]]
            else:
                genes = src_map[ct]["top_genes"][:10]
            matches = offline_match_celltype_from_genes(genes, tissue_hint="Human Pancreas", top_n=1)
            pred = matches[0]["cell_type"] if matches else "Unknown"
            ok = is_semantic_match(pred, ct)
            correct += int(ok)
            details[ct] = {"genes": genes, "predicted": pred, "correct": ok}
        out["offline_kb_baseline"][src_key] = {
            "accuracy": round(correct / max(len(cell_types), 1), 4),
            "correct": correct,
            "total": len(cell_types),
            "details": details,
        }

    # 2. Local 32B Ollama models (sequentially loaded & cleanly evicted via keep_alive=0)
    for model_name in target_models:
        print(f"\n=== Benchmarking Local 32B Model: {model_name} ===")
        m_res: dict[str, Any] = out["ollama_32b_results"].get(model_name, {})
        for src_key, src_map in [("scbridge_genes", sc_per), ("mlp_genes", mlp_per)]:
            prev_src = m_res.get(src_key, {})
            details = dict(prev_src.get("details", {}))
            for ct in cell_types:
                if ct in details and details[ct].get("predicted") not in (None, "", "Unknown"):
                    print(f"  [{model_name} | {src_key}] truth={ct:12s} -> cached={details[ct]['predicted']:16s} | ok={details[ct]['correct']}")
                    continue
                genes = [g["gene"] for g in src_map[ct]["top_genes"][:10]] if src_key == "scbridge_genes" else src_map[ct]["top_genes"][:10]
                r = gptcelltype_name_cluster(
                    genes=genes,
                    tissue="Human Pancreas",
                    candidate_types=cell_types,
                    model=model_name,
                    keep_alive="5m",
                    timeout=300.0,
                )
                ok = is_semantic_match(r["predicted_cell_type"], ct)
                details[ct] = {
                    "genes": genes,
                    "predicted": r["predicted_cell_type"],
                    "predicted_zh": r.get("predicted_cell_type_zh", ""),
                    "correct": ok,
                    "latency_sec": r.get("latency_sec", 0.0),
                    "rationale": r.get("biological_rationale", ""),
                }
                print(f"  [{model_name} | {src_key}] truth={ct:12s} -> pred={r['predicted_cell_type']:16s} | ok={ok} ({r.get('latency_sec', 0)}s)")
                correct = sum(int(v["correct"]) for v in details.values())
                latencies = [float(v.get("latency_sec", 0.0)) for v in details.values()]
                m_res[src_key] = {
                    "accuracy": round(correct / max(len(details), 1), 4),
                    "correct": correct,
                    "total": len(cell_types),
                    "mean_latency_sec": round(sum(latencies) / max(len(latencies), 1), 2),
                    "details": details,
                }
                out["ollama_32b_results"][model_name] = m_res
                out_path.write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8")
            correct = sum(int(details[c]["correct"]) for c in cell_types if c in details)
            latencies = [float(details[c].get("latency_sec", 0.0)) for c in cell_types if c in details]
            m_res[src_key] = {
                "accuracy": round(correct / max(len(cell_types), 1), 4),
                "correct": correct,
                "total": len(cell_types),
                "mean_latency_sec": round(sum(latencies) / max(len(latencies), 1), 2),
                "details": details,
            }

        # Open-set unseen 'delta' cluster de novo naming purely from Wilcoxon DEGs (NO candidate list!)
        if open_delta.get("top_degs") and "open_set_unseen_delta_naming" not in m_res:
            deg_genes = [d["gene"] for d in open_delta["top_degs"][:12]]
            r_open = gptcelltype_name_cluster(
                genes=deg_genes,
                tissue="Human Pancreas",
                candidate_types=None,  # Pure de novo zero-shot naming!
                model=model_name,
                keep_alive="5m",
                timeout=300.0,
            )
            r_open["truth"] = open_delta.get("held_out_cell_type", "delta")
            r_open["correct"] = is_semantic_match(r_open["predicted_cell_type"], r_open["truth"])
            r_open["input_degs"] = deg_genes
            m_res["open_set_unseen_delta_naming"] = r_open
            print(f"  [{model_name} | Open-Set De Novo] truth=delta -> pred={r_open['predicted_cell_type']} | ok={r_open['correct']}")

        # Double-gene knockout biological pathway explanation
        syn = ko_beta.get("double_gene_synergy")
        if syn and "double_knockout_reasoning" not in m_res:
            exp = gptcelltype_explain_perturbation(
                cell_type="beta",
                knocked_out_genes=[syn["gene_a"], syn["gene_b"]],
                latent_shift=syn["shift_ab"],
                confidence_drop=syn["prob_delta_ab"],
                top_affected_genes=[g["gene"] for g in syn["top_affected_genes"]],
                tissue="Human Pancreas",
                model=model_name,
                keep_alive=0,  # Release immediately after last query!
                timeout=300.0,
            )
            m_res["double_knockout_reasoning"] = exp

        unload_ollama_model(model_name)
        print(f"  [CLEANUP] Unloaded {model_name} from VRAM/RAM (keep_alive=0).")
        out["ollama_32b_results"][model_name] = m_res
        out_path.write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8")

    out_path.write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8")
    summary["gptcelltype_32b"] = out
    summary_path.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"\nSaved GPTCelltype 32B benchmark -> {out_path}")


if __name__ == "__main__":
    main()
