#!/usr/bin/env python3
"""Build and publish the segregated HAI-DEF EmbeddingGemma vitiligo audit dataset on Hugging Face.

Strictly segregated from our Apache-2.0 (`vitiligo-initiative/vitiligo-cellgemma-benchmark`) and
CC BY 4.0 (`vitiligo-initiative/vitiligo-knowledge-graph`) datasets to honor Google's Health AI Developer
Foundations (HAI-DEF) Terms of Use on `google/embeddinggemma-biomed`.

Usage:
    python scripts/release/publish_embeddinggemma_dataset.py           # dry build into exports/hf_embeddinggemma_audit/
    python scripts/release/publish_embeddinggemma_dataset.py --push    # build and push to Hugging Face Hub
"""

from __future__ import annotations

import argparse
import json
import shutil
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent.parent
DEFAULT_OUT_DIR = ROOT / "exports" / "hf_embeddinggemma_audit"
DEFAULT_REPO_ID = "vitiligo-initiative/vitiligo-embeddinggemma-biomed-audit"

SEAL28_JSON = (
    ROOT / "docs" / "embeddinggemma" / "data" / "embeddinggemma-biomed-vitiligo-validation.json"
)
FIGURE_SVG = ROOT / "docs" / "embeddinggemma" / "figures" / "fig_embeddinggemma_biomed_vitiligo.svg"


def _write_jsonl(path: Path, rows: list[dict[str, Any]]) -> int:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        for row in rows:
            fh.write(json.dumps(row, ensure_ascii=False, allow_nan=False) + "\n")
    return len(rows)


def build_embeddinggemma_dataset(out_dir: Path = DEFAULT_OUT_DIR) -> dict[str, int]:
    """Assemble all 6 viewer-ready JSONL configs, raw JSON, 4-panel SVG, and HAI-DEF README."""
    data = json.loads(SEAL28_JSON.read_text(encoding="utf-8"))
    a1 = data["arm1_literature"]
    a2 = data["arm2_singlecell"]
    a3 = data["arm3_crossmodal"]
    a4 = data["arm4_figures"]
    seal = data["seal"]

    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. gate_summary (9 rows: all locked Seal #28 gates)
    gate_rows: list[dict[str, Any]] = []
    arm_gate_map = [
        ("Arm 1 · Literature", a1["gates"]),
        ("Arm 2 · Single-Cell", a2["gates"]),
        ("Arm 3 · Cross-Modal Text->SC", a3["gates"]),
        ("Arm 4 · Multimodal Vision (440M)", a4["gates"]),
    ]
    for arm_name, gdict in arm_gate_map:
        for gid, gval in gdict.items():
            gate_rows.append(
                {
                    "prereg_id": data["prereg_id"],
                    "seal_number": int(seal["seal_number"]),
                    "seal_sha256_prefix": seal["sha256_prefix"],
                    "arm": arm_name,
                    "gate_id": gid,
                    "passed": bool(gval["pass"]),
                    "verdict": str(gval["verdict"]),
                    "details_json": json.dumps(
                        {k: v for k, v in gval.items() if k not in {"pass", "verdict"}},
                        sort_keys=True,
                    ),
                }
            )

    # 2. arm1_literature_mrl (7 rows: BGE, Base 768/512/256, Biomed 768/512/256)
    arm1_rows: list[dict[str, Any]] = []
    for key, rec in a1["models"].items():
        arm1_rows.append(
            {
                "config_key": key,
                "model": rec["model"],
                "dim": int(rec["dim"]),
                "exact_id_dense_hit1": float(rec["exact_id_dense"]["hit1"]),
                "exact_id_dense_hit5": float(rec["exact_id_dense"]["hit5"]),
                "exact_id_dense_recall10": float(rec["exact_id_dense"]["recall10"]),
                "exact_id_dense_mrr10": float(rec["exact_id_dense"]["mrr10"]),
                "exact_id_hybrid_hit1": float(rec["exact_id_hybrid"]["hit1"]),
                "exact_id_hybrid_recall10": float(rec["exact_id_hybrid"]["recall10"]),
                "exact_id_hybrid_mrr10": float(rec["exact_id_hybrid"]["mrr10"]),
                "conceptual_dense_human_share": float(
                    rec["conceptual_dense"]["human_clinical_share"]
                ),
                "conceptual_dense_mouse_decoy_leaks": int(
                    rec["conceptual_dense"]["mouse_decoy_top3_leaks"]
                ),
                "claim_factcheck_dense_hit1": float(rec["claim_factcheck_dense"]["hit1"]),
                "claim_factcheck_dense_mrr10": float(rec["claim_factcheck_dense"]["mrr10"]),
                "claim_factcheck_hybrid_hit1": float(rec["claim_factcheck_hybrid"]["hit1"]),
                "claim_factcheck_hybrid_mrr10": float(rec["claim_factcheck_hybrid"]["mrr10"]),
                "combined_dense_mrr10": float(rec["combined_dense_mrr10"]),
            }
        )

    # 3. arm2_singlecell_cohorts (15 rows across 4 cohorts/tasks x representations)
    arm2_rows: list[dict[str, Any]] = []
    for rep, rec in a2["eg2a_human_skin_6lineage"].items():
        arm2_rows.append(
            {
                "task": "EG2a_human_skin_6lineage",
                "cohort": "GSE298871",
                "representation": rep,
                "primary_metric_name": "macro_aupr",
                "primary_metric_value": float(rec["macro_aupr"]),
                "secondary_metric_name": "accuracy",
                "secondary_metric_value": float(rec["accuracy"]),
                "extra_json": json.dumps(rec["per_class_aupr"], sort_keys=True),
            }
        )
    for rep, rec in a2["eg2b_cross_cohort_disease_transfer"].items():
        arm2_rows.append(
            {
                "task": "EG2b_biopsy_depth_transfer",
                "cohort": "GSE298871<->GSE203262",
                "representation": rep,
                "primary_metric_name": "bidirectional_mean_sample_auroc",
                "primary_metric_value": float(rec["bidirectional_mean_sample_auroc"]),
                "secondary_metric_name": "whole_skin_to_blister_sample_auroc",
                "secondary_metric_value": float(
                    rec["transfer_whole_skin_to_blister"]["sample_auroc"]
                ),
                "extra_json": json.dumps(
                    {
                        "blister_to_whole_skin_sample_auroc": rec["transfer_blister_to_whole_skin"][
                            "sample_auroc"
                        ],
                        "within_gse298871_lopo": rec["within_gse298871_lopo"][
                            "sample_or_donor_auroc"
                        ],
                        "within_gse203262_lopo": rec["within_gse203262_lopo"][
                            "sample_or_donor_auroc"
                        ],
                    },
                    sort_keys=True,
                ),
            }
        )
    for rep, rec in a2["eg2c_pbmc_blood_negative_control"].items():
        arm2_rows.append(
            {
                "task": "EG2c_pbmc_blood_negative_control",
                "cohort": "GSE231794",
                "representation": rep,
                "primary_metric_name": "lodo_donor_auroc",
                "primary_metric_value": float(rec["sample_or_donor_auroc"]),
                "secondary_metric_name": "exact_permutation_p",
                "secondary_metric_value": float(rec["exact_permutation_p"]),
                "extra_json": json.dumps(
                    {
                        "cell_auroc": rec["cell_auroc"],
                        "n_exact_permutations": rec["n_exact_permutations"],
                    },
                    sort_keys=True,
                ),
            }
        )
    for rep, rec in a2["eg2d_mouse_ood_pmel_4organ"].items():
        arm2_rows.append(
            {
                "task": "EG2d_mouse_ood_pmel_4organ",
                "cohort": "GSE171161",
                "representation": rep,
                "primary_metric_name": "macro_aupr",
                "primary_metric_value": float(rec["macro_aupr"]),
                "secondary_metric_name": "accuracy",
                "secondary_metric_value": float(rec["accuracy"]),
                "extra_json": json.dumps(rec["per_class_aupr"], sort_keys=True),
            }
        )

    # 4. arm3_crossmodal_lineages (72 rows: 2 models x 6 modes x 6 lineages)
    arm3_lin_rows: list[dict[str, Any]] = []
    arm3_sum_rows: list[dict[str, Any]] = []
    modes = (
        ("setA_gene_free_search_raw", "SetA_gene_free", "SearchQuery", False),
        ("setA_gene_free_search_centered", "SetA_gene_free", "SearchQuery", True),
        ("setA_gene_free_bare_raw", "SetA_gene_free", "bare", False),
        ("setB_marker_anchored_search_raw", "SetB_markers", "SearchQuery", False),
        ("setB_marker_anchored_search_centered", "SetB_markers", "SearchQuery", True),
        ("setB_marker_anchored_bare_raw", "SetB_markers", "bare", False),
    )
    for mkey, mrec in a3["models"].items():
        mg = mrec["modality_gap"]
        s1 = mrec["setC_s1pr1_disambiguation"]
        for mode_key, query_set, prefix_mode, centered in modes:
            block = mrec[mode_key]
            arm3_sum_rows.append(
                {
                    "model": mkey,
                    "query_set": query_set,
                    "prefix_mode": prefix_mode,
                    "centroid_centered": centered,
                    "mean_auroc": float(block["mean_auroc"]),
                    "mean_aupr": float(block["mean_aupr"]),
                    "mean_top50_precision": float(block["mean_top50_precision"]),
                    "zero_shot_6way_accuracy": float(block["zero_shot_6way_accuracy"]),
                    "centroid_l2_gap": float(mg["centroid_l2_distance"]),
                    "s1pr1_endo_vs_tcell_auroc": float(
                        s1["centered_endo_vs_tcell_auroc"]
                        if centered
                        else s1["raw_endo_vs_tcell_auroc"]
                    ),
                }
            )
            for lin, lrec in block["per_lineage"].items():
                arm3_lin_rows.append(
                    {
                        "model": mkey,
                        "query_set": query_set,
                        "prefix_mode": prefix_mode,
                        "centroid_centered": centered,
                        "lineage": lin,
                        "auroc": float(lrec["auroc"]),
                        "aupr": float(lrec["aupr"]),
                        "top50_precision": float(lrec["top50_precision"]),
                    }
                )

    # 5. arm4_figure_retrieval (72 rows: 2 models x 2 directions x 18 figures)
    arm4_rows: list[dict[str, Any]] = []
    for mkey, mrec in a4["models"].items():
        for direction in ("i2t", "t2i"):
            for fig in mrec[direction]["per_figure"]:
                diag_c = float(fig["diag_cos"])
                wrong_c = float(fig["best_wrong_cos"])
                arm4_rows.append(
                    {
                        "model": mkey,
                        "direction": direction.upper(),
                        "figure_id": fig["figure_id"],
                        "rank": int(fig["rank"]),
                        "diag_cos": diag_c,
                        "best_wrong_cos": wrong_c,
                        "margin_vs_hardest_neg": round(diag_c - wrong_c, 4),
                        "top1_match_id": fig["top1_match_id"],
                    }
                )

    counts = {
        "gate_summary": _write_jsonl(out_dir / "data" / "gate_summary.jsonl", gate_rows),
        "arm1_literature_mrl": _write_jsonl(
            out_dir / "data" / "arm1_literature_mrl.jsonl", arm1_rows
        ),
        "arm2_singlecell_cohorts": _write_jsonl(
            out_dir / "data" / "arm2_singlecell_cohorts.jsonl", arm2_rows
        ),
        "arm3_crossmodal_summary": _write_jsonl(
            out_dir / "data" / "arm3_crossmodal_summary.jsonl", arm3_sum_rows
        ),
        "arm3_crossmodal_lineages": _write_jsonl(
            out_dir / "data" / "arm3_crossmodal_lineages.jsonl", arm3_lin_rows
        ),
        "arm4_figure_retrieval": _write_jsonl(
            out_dir / "data" / "arm4_figure_retrieval.jsonl", arm4_rows
        ),
    }

    (out_dir / "raw").mkdir(parents=True, exist_ok=True)
    shutil.copy2(SEAL28_JSON, out_dir / "raw" / SEAL28_JSON.name)
    (out_dir / "assets").mkdir(parents=True, exist_ok=True)
    shutil.copy2(FIGURE_SVG, out_dir / "assets" / FIGURE_SVG.name)

    readme = """---
license: other
license_name: hai-def
license_link: https://developers.google.com/health-ai-developer-foundations/terms
language:
  - en
task_categories:
  - feature-extraction
  - tabular-classification
  - text-retrieval
  - image-to-text
tags:
  - vitiligo
  - embeddinggemma
  - biomedical-embeddings
  - single-cell
  - cross-modal
  - dermatology
  - preregistered-audit
  - hai-def
pretty_name: Vitiligo EmbeddingGemma for Biomedicine Pre-Registered 4-Arm Audit (Seal 28)
configs:
  - config_name: default
    data_files:
      - split: train
        path: data/gate_summary.jsonl
  - config_name: arm1_literature_mrl
    data_files:
      - split: train
        path: data/arm1_literature_mrl.jsonl
  - config_name: arm2_singlecell_cohorts
    data_files:
      - split: train
        path: data/arm2_singlecell_cohorts.jsonl
  - config_name: arm3_crossmodal_summary
    data_files:
      - split: train
        path: data/arm3_crossmodal_summary.jsonl
  - config_name: arm3_crossmodal_lineages
    data_files:
      - split: train
        path: data/arm3_crossmodal_lineages.jsonl
  - config_name: arm4_figure_retrieval
    data_files:
      - split: train
        path: data/arm4_figure_retrieval.jsonl
---

# Vitiligo `EmbeddingGemma for Biomedicine` 4-Arm Pre-Registered Audit (Seal #28)

> **License & Governance Boundary:** Evaluation outputs for `google/embeddinggemma-biomed` are governed by Google's **Health AI Developer Foundations (HAI-DEF) Terms of Use** (`google/embeddinggemma-2` and `BAAI/bge-small-en-v1.5` are Apache-2.0). This dataset is strictly segregated from our Apache-2.0 Zenodo archival release (`10.5281/zenodo.25637393`) and `CC BY 4.0` Knowledge Graph. All outputs are computational research benchmarks and never medical advice.

![Four-panel multimodal audit of Google DeepMind EmbeddingGemma for Biomedicine on human vitiligo](assets/fig_embeddinggemma_biomed_vitiligo.svg)

## Overview

Cryptographically pre-registered 4-arm audit (**Seal #28**, `PREREG-EMBEDDINGGEMMA-BIOMED-VITILIGO-2026-V1`, SHA-256 `3659b86df307...`, sealed `2026-12-17T20:33:55Z` **prior to requesting gated model access**) evaluating Google DeepMind's [`google/embeddinggemma-biomed`](https://huggingface.co/google/embeddinggemma-biomed) head-to-head against Apache-2.0 [`google/embeddinggemma-2`](https://huggingface.co/google/embeddinggemma-2), `BAAI/bge-small-en-v1.5`, and leak-free fold-wise `StandardScaler + PCA-50` across:

1. **Arm 1 (`14,509` vitiligo documents):** `EG1a` PASS (`+0.2042` Exact-ID dense MRR@10 vs. BGE, $p = 0.0169$; `98.0%` human share, `0` mouse-decoy leaks, while BM25+RRF hybrid `0.7833` remains mandatory); `EG1b` honest miss (`FactChecking` claim MRR@10 `0.4392` vs. BGE `0.3910`, $p = 0.264$); `EG1c` PASS (`256-D` MRL retains `96.9%` combined dense MRR@10 and edges `768-D` on hybrid fact-checking `0.4908` vs. `0.4831`).
2. **Arm 2 (`2,000` full-fidelity `6,400`-token single cells across 4 cohorts):** Within a single human skin cohort (`GSE298871`), `StandardScaler + PCA-50` edges `biomed` (`0.8537` vs. `0.8366` Macro-AUPR; `EG2a` honest miss vs `0.85`). **Under real biopsy-depth domain shift (`EG2b` PASS: whole-skin punches `GSE298871` <-> suction blisters `GSE203262`), `PCA-50` collapses to `0.6083` AUROC while frozen `embeddinggemma-biomed` transfers zero-shot at `0.8695` AUROC (`+0.2612` over PCA-50).** Also passes mouse OOD 4-organ `Pmel` `CD8+` (`GSE171161`: `0.9063` vs. `PCA-50 0.8833` and `base 0.5429`) and honestly confirms our PBMC blood biological null (`GSE231794`: `0.6000`, exact 56-permutation $p = 0.3929$).
3. **Arm 3 (`EG3a` PASS — World-First Zero-Shot Cross-Modal `Text -> Single-Cell` & Modality-Gap Audit):** Gene-free biological prose (zero gene symbols) achieves **`0.7607` raw AUROC** (vs. `0.5487` base), rising to **`0.8236` AUROC** after modality centroid mean-centering removes the `0.5579` L2 gap (`Endothelial 0.9837` / `98%` top-50 precision, `Melanocyte` jumps `+0.263` from `0.6168 -> 0.8798`); marker-anchored prose reaches **`0.8663` AUROC** (`Melanocyte 0.9846` / `100%`, `Endothelial 0.9823` / `100%`); plain-English **`S1PR1+` vascular endothelium (`58`) vs. T-cell (`3`) disambiguation achieves `1.0000` perfect zero-shot AUROC** (vs. `0.7356` base).
4. **Arm 4 (`18` vitiligo manuscript SVGs at `440M` Text+Vision):** Both `embeddinggemma-biomed` and `embeddinggemma-2` achieve **`18/18` (`100.0%`) zero-shot `I2T` and `T2I` Recall@1 (`MRR = 1.0000` vs. `5.6%` random)**, formally tripping the strict `>` inequality of `EG4` on the ceiling tie while exposing biomedical cone compression (higher positive cosine `0.8710` vs. `0.8304`, narrower hardest-negative margin `+0.0605` vs. `+0.0779`).

## Dataset Configs

| Config | Rows | Description |
|---|---:|---|
| `default` (`gate_summary`) | `9` | All 9 locked pre-registered pass/fail gates and verdicts across Arms 1-4. |
| `arm1_literature_mrl` | `7` | `BAAI/bge-small-en-v1.5`, `google/embeddinggemma-2`, and `google/embeddinggemma-biomed` (`768/512/256-D`) across `14,509` vitiligo docs (Dense + Hybrid BM25+RRF). |
| `arm2_singlecell_cohorts` | `15` | 4-cohort single-cell probing (`GSE298871`, `GSE203262`, `GSE231794`, `GSE171161`), bidirectional biopsy-depth transfer, PBMC blood null, and `StandardScaler + PCA-50` baseline. |
| `arm3_crossmodal_summary` | `12` | Zero-shot `Text -> Single-Cell` summary across Set A (gene-free), Set B (markers), `SearchQuery` vs. bare prefix, raw vs. centroid-centered, modality gap, and `S1PR1+` disambiguation. |
| `arm3_crossmodal_lineages` | `72` | Full per-lineage (`Endothelial`, `Fibroblast`, `Melanocyte`, `T_Cell`, `Keratinocyte`, `Myeloid`) zero-shot `Text -> Single-Cell` AUROC, AUPR, and Top-50 precision breakdown. |
| `arm4_figure_retrieval` | `72` | Per-figure `I2T` and `T2I` rank, positive diagonal cosine, hardest-negative cosine, and margin across all `18` vitiligo manuscript SVGs (`440M` Biomed vs. Base). |

## Code & Reproducibility

- Full code, pre-registration SHA-256 seal (`3659b86df307`), and offline re-scoring script: [github.com/recepsirin/vitiligo-initiative/tree/master/docs/embeddinggemma](https://github.com/recepsirin/vitiligo-initiative/tree/master/docs/embeddinggemma)
- Core Apache-2.0 Archival Snapshot (Zenodo `v1.7.0`): [10.5281/zenodo.25637393](https://doi.org/10.5281/zenodo.25637393) (Concept DOI: [10.5281/zenodo.25288392](https://doi.org/10.5281/zenodo.25288392))
"""
    (out_dir / "README.md").write_text(readme, encoding="utf-8")
    return counts


def push_dataset(out_dir: Path, repo_id: str) -> str:
    from huggingface_hub import HfApi

    api = HfApi()
    api.create_repo(repo_id=repo_id, repo_type="dataset", exist_ok=True)
    commit = api.upload_folder(
        folder_path=str(out_dir),
        repo_id=repo_id,
        repo_type="dataset",
        commit_message="Publish Seal #28 EmbeddingGemma for Biomedicine 4-arm vitiligo audit (6 configs, 187 rows) + 4-panel SVG",
        delete_patterns=["data/*.jsonl", "raw/*.json", "assets/*.svg"],
    )
    return str(commit.oid)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out-dir", default=str(DEFAULT_OUT_DIR))
    parser.add_argument("--repo-id", default=DEFAULT_REPO_ID)
    parser.add_argument("--push", action="store_true")
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    counts = build_embeddinggemma_dataset(out_dir)
    print(
        f"Built {out_dir} ({sum(counts.values())} total JSONL rows across {len(counts)} configs): {counts}"
    )
    if args.push:
        oid = push_dataset(out_dir, args.repo_id)
        print(f"Pushed {args.repo_id} -> commit {oid}")


if __name__ == "__main__":
    main()
