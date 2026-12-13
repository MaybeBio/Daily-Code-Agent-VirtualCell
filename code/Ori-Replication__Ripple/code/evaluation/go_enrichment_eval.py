"""
GO enrichment agreement evaluation for DEG prediction results.

The script compares each model's predicted DEG gene sets with the matched
ground truth by running GO over-representation analysis (ORA) on both sides and
scoring the overlap between enriched GO terms.

Supported input row formats:
  - vLLM/model eval rows with ``pred_json`` and ``gt_json`` dicts.
  - CPU baseline rows with ``prediction`` and ``solution`` JSON strings.

Default paths mirror docs/case_study_model_eval_paths_20260511.md and the
latest gt-matched CPU baseline directory.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
import requests
from scipy.stats import fisher_exact


REPO_ROOT = Path(__file__).resolve().parents[1]

GO_BASIC_URL = "https://purl.obolibrary.org/obo/go/go-basic.obo"
GOA_HUMAN_GAF_URL = "https://current.geneontology.org/annotations/goa_human.gaf.gz"


DEFAULT_MODEL_FILES = [
    (
        "Base Qwen3.5-4B",
        "outputs/eval_at4/qwen35_4b_base_at4_seen_unseen_20260507_142436/best_of4_predictions.jsonl",
    ),
    (
        "JSON-answer SFT",
        "outputs/eval_at4/qwen35_4b_sft_json_answer_cellline_context_ckpt2414_at4_seen_unseen_20260507_162155/best_of4_predictions.jsonl",
    ),
    (
        "Teacher zero-shot SFT",
        "outputs/eval_at4/phase03_sft_full_qwen35_4b_ckpt225_at4_seen_unseen_no_top200_context_20260508/best_of4_predictions.jsonl",
    ),
    (
        "Teacher zero-shot SFT + GRPO",
        "outputs/eval_at4/qwen35_4b_grpo_v1_cellline_context_ckpt1600_at4_seen_unseen_20260507_153758/best_of4_predictions.jsonl",
    ),
    (
        "Pseudo-CoT SFT",
        "outputs/eval_at4/qwen35_4b_sft_at4_T070_P095_seen_unseen_20260508_rerun/best_of4_predictions.jsonl",
    ),
    (
        "Pseudo-CoT SFT + GRPO",
        "outputs/eval_at4/qwen35_4b_grpo_pair3184_cont2400_ckpt1592_t070_p095_at64_20260510/best_of4_predictions.jsonl",
    ),
    (
        "Qwen3-235B-A22B teacher",
        "outputs/eval_teacher/qwen235b_guided_ctrl200_val100_seed20260510/teacher_selected_predictions.jsonl",
    ),
]


@dataclass(frozen=True)
class GeneSet:
    upregulated: tuple[str, ...]
    downregulated: tuple[str, ...]

    def genes_for(self, direction: str) -> set[str]:
        up = set(self.upregulated)
        down = set(self.downregulated)
        if direction == "up":
            return up
        if direction == "down":
            return down
        if direction == "all":
            return up | down
        raise ValueError(f"unknown direction: {direction}")


@dataclass
class EnrichmentResult:
    terms: set[str]
    weights: dict[str, float]
    n_tested_terms: int


def _resolve(path: str | Path) -> Path:
    path = Path(path)
    if path.is_absolute():
        return path
    return REPO_ROOT / path


def _load_jsonl(path: Path) -> list[dict]:
    rows: list[dict] = []
    with path.open(encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line:
                rows.append(json.loads(line))
    return rows


def _parse_gene_dict(value: object) -> GeneSet:
    if isinstance(value, GeneSet):
        return value
    obj: dict
    if isinstance(value, dict):
        obj = value
    elif value is None:
        obj = {}
    else:
        try:
            parsed = json.loads(str(value))
            obj = parsed if isinstance(parsed, dict) else {}
        except Exception:
            obj = {}
    return GeneSet(
        upregulated=tuple(_clean_gene_list(obj.get("upregulated", []))),
        downregulated=tuple(_clean_gene_list(obj.get("downregulated", []))),
    )


def _clean_gene_list(values: Iterable[object]) -> list[str]:
    seen: set[str] = set()
    out: list[str] = []
    for value in values or []:
        gene = str(value).strip()
        if not gene or gene in seen:
            continue
        seen.add(gene)
        out.append(gene)
    return out


def _row_gene_sets(row: dict) -> tuple[GeneSet, GeneSet]:
    pred_raw = row.get("pred_json", row.get("prediction", {}))
    gt_raw = row.get("gt_json", row.get("solution", row.get("ground_truth_json", {})))
    return _parse_gene_dict(pred_raw), _parse_gene_dict(gt_raw)


def _download_if_missing(url: str, path: Path, timeout: int = 120) -> None:
    if path.exists() and path.stat().st_size > 0:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    print(f"Downloading {url} -> {path}", file=sys.stderr)
    with requests.get(url, stream=True, timeout=timeout) as resp:
        resp.raise_for_status()
        with tmp.open("wb") as f:
            for chunk in resp.iter_content(chunk_size=1024 * 1024):
                if chunk:
                    f.write(chunk)
    tmp.replace(path)


def _load_go_obo(obo_path: Path) -> tuple[dict[str, str], dict[str, set[str]]]:
    """解析 go-basic.obo，返回 (go_names, go_ancestors) 以支持 GO DAG 向上传播。"""
    names: dict[str, str] = {}
    parents: dict[str, set[str]] = defaultdict(set)
    current_id: str | None = None
    current_name: str | None = None
    current_parents: set[str] = set()
    obsolete = False

    def _flush() -> None:
        if current_id and current_name and not obsolete:
            names[current_id] = current_name
            if current_parents:
                parents[current_id].update(current_parents)

    with obo_path.open(encoding="utf-8") as f:
        for raw in f:
            line = raw.strip()
            if line == "[Term]":
                _flush()
                current_id = None
                current_name = None
                current_parents = set()
                obsolete = False
                continue
            if line.startswith("id: GO:"):
                current_id = line.split("id: ", 1)[1].strip()
            elif line.startswith("name: "):
                current_name = line.split("name: ", 1)[1].strip()
            elif line.startswith("is_a: GO:"):
                pid = line.split("is_a: ", 1)[1].split("!", 1)[0].strip()
                if pid.startswith("GO:"):
                    current_parents.add(pid)
            elif line.startswith("relationship: part_of GO:"):
                pid = line.split("part_of ", 1)[1].split("!", 1)[0].strip()
                if pid.startswith("GO:"):
                    current_parents.add(pid)
            elif line == "is_obsolete: true":
                obsolete = True
    _flush()

    # 闭包计算每个 GO term 的全部祖先集合（含自身）
    ancestors_cache: dict[str, set[str]] = {}

    def _get_ancestors(tid: str) -> set[str]:
        if tid in ancestors_cache:
            return ancestors_cache[tid]
        res = {tid}
        stack = list(parents.get(tid, ()))
        while stack:
            p = stack.pop()
            if p in res or p not in names:
                continue
            res.add(p)
            stack.extend(parents.get(p, ()))
        ancestors_cache[tid] = res
        return res

    ancestors = {tid: _get_ancestors(tid) for tid in names}
    return names, ancestors


def _load_go_annotations(
    gaf_path: Path,
    go_ancestors: dict[str, set[str]] | None = None,
) -> dict[str, set[str]]:
    """仅按官方大写基因符号统计 GO 注释（严禁把同义词当作独立基因膨胀背景宇宙），并沿 GO DAG 传播祖先通路。"""
    gene_to_terms: dict[str, set[str]] = defaultdict(set)
    opener = gzip.open if gaf_path.suffix == ".gz" else open
    with opener(gaf_path, "rt", encoding="utf-8", errors="replace") as f:
        reader = csv.reader(f, delimiter="\t")
        for row in reader:
            if not row or row[0].startswith("!"):
                continue
            if len(row) < 11:
                continue
            qualifier = row[3]
            if "NOT" in qualifier.split("|"):
                continue
            symbol = row[2].strip().upper()
            go_id = row[4].strip()
            obj_type = row[11].strip().lower() if len(row) > 11 else ""
            if not symbol or not go_id.startswith("GO:"):
                continue
            if obj_type and obj_type not in {"protein", "protein_complex"}:
                continue
            if go_ancestors is not None:
                if go_id in go_ancestors:
                    gene_to_terms[symbol].update(go_ancestors[go_id])
            else:
                gene_to_terms[symbol].add(go_id)
    return dict(gene_to_terms)


def _bh_fdr(pairs: list[tuple[str, float]], *, total_tests: int | None = None) -> dict[str, float]:
    if not pairs:
        return {}
    ordered = sorted(pairs, key=lambda x: x[1])
    m = max(int(total_tests or len(ordered)), len(ordered))
    adjusted: dict[str, float] = {}
    prev = 1.0
    for rank_from_end, (term, p_value) in enumerate(reversed(ordered), start=1):
        rank = len(ordered) - rank_from_end + 1
        q = min(prev, p_value * m / max(rank, 1))
        prev = q
        adjusted[term] = min(q, 1.0)
    return adjusted


def _enrich(
    genes: set[str],
    *,
    gene_to_terms: dict[str, set[str]],
    term_to_genes: dict[str, set[str]],
    universe: set[str],
    fdr_threshold: float,
    fallback_top_terms: int,
    min_genes: int,
) -> EnrichmentResult:
    norm_genes = {str(g).strip().upper() for g in genes if str(g).strip()}
    annotated = {g for g in norm_genes if g in universe and gene_to_terms.get(g)}
    if len(annotated) < min_genes:
        return EnrichmentResult(set(), {}, 0)

    query_terms: set[str] = set()
    for gene in annotated:
        query_terms.update(gene_to_terms.get(gene, set()))

    n_universe = len(universe)
    n_query = len(annotated)
    p_values: list[tuple[str, float]] = []
    for term in query_terms:
        term_genes = term_to_genes.get(term, set()) & universe
        # 过滤过宽（>500 基因的根/通用本体）或过窄（<3 基因）的 term 提升生物学特异性
        if len(term_genes) < 3 or len(term_genes) > 500:
            continue
        a = len(annotated & term_genes)
        if a == 0:
            continue
        b = n_query - a
        c = len(term_genes) - a
        d = n_universe - a - b - c
        if d < 0:
            continue
        _, p_value = fisher_exact([[a, b], [c, d]], alternative="greater")
        p_values.append((term, float(p_value)))

    eligible_total_tests = sum(1 for tg in term_to_genes.values() if 3 <= len(tg) <= 500)
    fdr = _bh_fdr(p_values, total_tests=eligible_total_tests)
    ordered = sorted(p_values, key=lambda x: (fdr.get(x[0], 1.0), x[1], x[0]))
    selected = [term for term, _ in ordered if fdr.get(term, 1.0) <= fdr_threshold]
    if not selected and fallback_top_terms > 0:
        selected = [term for term, _ in ordered[:fallback_top_terms]]
    elif fallback_top_terms > 0:
        selected = selected[:fallback_top_terms]

    weights = {
        term: -math.log10(max(fdr.get(term, 1.0), 1e-300))
        for term in selected
    }
    return EnrichmentResult(set(selected), weights, len(p_values))


def _weighted_overlap(pred: EnrichmentResult, gt: EnrichmentResult) -> dict[str, float]:
    pred_terms = pred.terms
    gt_terms = gt.terms
    inter = pred_terms & gt_terms
    precision = len(inter) / len(pred_terms) if pred_terms else 0.0
    recall = len(inter) / len(gt_terms) if gt_terms else 0.0
    f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
    jaccard = len(inter) / len(pred_terms | gt_terms) if pred_terms or gt_terms else 0.0

    pred_den = sum(pred.weights.values())
    gt_den = sum(gt.weights.values())
    pred_num = sum(pred.weights[t] for t in inter)
    gt_num = sum(gt.weights[t] for t in inter)
    weighted_precision = pred_num / pred_den if pred_den else 0.0
    weighted_recall = gt_num / gt_den if gt_den else 0.0
    weighted_f1 = (
        2 * weighted_precision * weighted_recall / (weighted_precision + weighted_recall)
        if weighted_precision + weighted_recall
        else 0.0
    )
    return {
        "go_precision": precision,
        "go_recall": recall,
        "go_f1": f1,
        "go_jaccard": jaccard,
        "go_weighted_precision": weighted_precision,
        "go_weighted_recall": weighted_recall,
        "go_weighted_f1": weighted_f1,
        "go_overlap_terms": float(len(inter)),
        "pred_go_terms": float(len(pred_terms)),
        "gt_go_terms": float(len(gt_terms)),
        "pred_tested_terms": float(pred.n_tested_terms),
        "gt_tested_terms": float(gt.n_tested_terms),
    }


def _gene_overlap(pred: set[str], gt: set[str]) -> dict[str, float]:
    inter = pred & gt
    precision = len(inter) / len(pred) if pred else 0.0
    recall = len(inter) / len(gt) if gt else 0.0
    f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
    return {
        "gene_precision": precision,
        "gene_recall": recall,
        "gene_f1": f1,
        "pred_gene_count": float(len(pred)),
        "gt_gene_count": float(len(gt)),
        "gene_overlap": float(len(inter)),
    }


def _cache_key(genes: set[str], direction: str, params: tuple[float, int, int]) -> str:
    digest = hashlib.sha1("\n".join(sorted(genes)).encode("utf-8")).hexdigest()
    return f"{direction}:{params}:{digest}"


def _evaluate_model(
    model_name: str,
    path: Path,
    *,
    gene_to_terms: dict[str, set[str]],
    term_to_genes: dict[str, set[str]],
    universe: set[str],
    fdr_threshold: float,
    fallback_top_terms: int,
    min_genes: int,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows = _load_jsonl(path)
    sample_records: list[dict] = []
    corpus_pred: dict[str, set[str]] = {"up": set(), "down": set(), "all": set()}
    corpus_gt: dict[str, set[str]] = {"up": set(), "down": set(), "all": set()}
    cache: dict[str, EnrichmentResult] = {}
    params = (fdr_threshold, fallback_top_terms, min_genes)

    for row_pos, row in enumerate(rows):
        pred_set, gt_set = _row_gene_sets(row)
        base = {
            "model": model_name,
            "source_path": str(path.relative_to(REPO_ROOT) if path.is_relative_to(REPO_ROOT) else path),
            "row": row_pos,
            "index": row.get("index", row_pos),
            "gene_target": row.get("gene_target", ""),
            "cell_line": row.get("cell_line", ""),
            "gene_split": row.get("gene_split", ""),
        }
        for direction in ("up", "down", "all"):
            pred_genes = pred_set.genes_for(direction)
            gt_genes = gt_set.genes_for(direction)
            corpus_pred[direction].update(pred_genes)
            corpus_gt[direction].update(gt_genes)

            pred_key = _cache_key(pred_genes, direction, params)
            gt_key = _cache_key(gt_genes, direction, params)
            if pred_key not in cache:
                cache[pred_key] = _enrich(
                    pred_genes,
                    gene_to_terms=gene_to_terms,
                    term_to_genes=term_to_genes,
                    universe=universe,
                    fdr_threshold=fdr_threshold,
                    fallback_top_terms=fallback_top_terms,
                    min_genes=min_genes,
                )
            if gt_key not in cache:
                cache[gt_key] = _enrich(
                    gt_genes,
                    gene_to_terms=gene_to_terms,
                    term_to_genes=term_to_genes,
                    universe=universe,
                    fdr_threshold=fdr_threshold,
                    fallback_top_terms=fallback_top_terms,
                    min_genes=min_genes,
                )
            record = dict(base)
            record["direction"] = direction
            record.update(_gene_overlap(pred_genes, gt_genes))
            record.update(_weighted_overlap(cache[pred_key], cache[gt_key]))
            sample_records.append(record)

    corpus_records: list[dict] = []
    for direction in ("up", "down", "all"):
        pred_genes = corpus_pred[direction]
        gt_genes = corpus_gt[direction]
        pred_enrich = _enrich(
            pred_genes,
            gene_to_terms=gene_to_terms,
            term_to_genes=term_to_genes,
            universe=universe,
            fdr_threshold=fdr_threshold,
            fallback_top_terms=fallback_top_terms,
            min_genes=min_genes,
        )
        gt_enrich = _enrich(
            gt_genes,
            gene_to_terms=gene_to_terms,
            term_to_genes=term_to_genes,
            universe=universe,
            fdr_threshold=fdr_threshold,
            fallback_top_terms=fallback_top_terms,
            min_genes=min_genes,
        )
        record = {"model": model_name, "direction": direction}
        record.update(_gene_overlap(pred_genes, gt_genes))
        record.update(_weighted_overlap(pred_enrich, gt_enrich))
        corpus_records.append(record)

    return pd.DataFrame(sample_records), pd.DataFrame(corpus_records)


def _summary(sample_df: pd.DataFrame) -> pd.DataFrame:
    metrics = [
        "go_f1",
        "go_jaccard",
        "go_precision",
        "go_recall",
        "go_weighted_f1",
        "go_weighted_precision",
        "go_weighted_recall",
        "go_overlap_terms",
        "pred_go_terms",
        "gt_go_terms",
        "gene_f1",
        "gene_precision",
        "gene_recall",
        "pred_gene_count",
        "gt_gene_count",
    ]
    grouped = sample_df.groupby(["model", "direction"], dropna=False)
    out = grouped[metrics].mean(numeric_only=True).reset_index()
    out["n_samples"] = grouped.size().to_numpy()
    return out.sort_values(["direction", "go_f1", "go_weighted_f1"], ascending=[True, False, False])


def _split_summary(sample_df: pd.DataFrame) -> pd.DataFrame:
    df = sample_df[sample_df["gene_split"].astype(str) != ""]
    if df.empty:
        return pd.DataFrame()
    metrics = ["go_f1", "go_jaccard", "go_weighted_f1", "gene_f1", "pred_go_terms", "gt_go_terms"]
    grouped = df.groupby(["model", "direction", "gene_split"], dropna=False)
    out = grouped[metrics].mean(numeric_only=True).reset_index()
    out["n_samples"] = grouped.size().to_numpy()
    return out.sort_values(["direction", "gene_split", "go_f1"], ascending=[True, True, False])


def _collect_default_files(baseline_dir: Path | None) -> list[tuple[str, Path]]:
    files: list[tuple[str, Path]] = []
    for name, rel_path in DEFAULT_MODEL_FILES:
        path = _resolve(rel_path)
        if path.exists():
            files.append((name, path))
        else:
            print(f"Missing model file, skipped: {path}", file=sys.stderr)
    if baseline_dir and baseline_dir.exists():
        for path in sorted(baseline_dir.glob("*.jsonl")):
            files.append((f"baseline:{path.stem}", path))
    return files


def _collect_custom_files(model_file_args: list[str]) -> list[tuple[str, Path]]:
    files: list[tuple[str, Path]] = []
    for spec in model_file_args:
        if "=" in spec:
            name, raw_path = spec.split("=", 1)
        else:
            raw_path = spec
            name = Path(raw_path).stem
        path = _resolve(raw_path)
        if not path.exists():
            raise SystemExit(f"prediction file not found: {path}")
        files.append((name, path))
    return files


def main() -> None:
    parser = argparse.ArgumentParser(description="Evaluate GO enrichment agreement against ground truth DEG sets.")
    parser.add_argument(
        "--baseline_dir",
        type=Path,
        default=Path("evaluation/results/cpu_baselines_gtmatched_20260507_130509"),
        help="Directory of baseline *.jsonl files to include with the default model paths.",
    )
    parser.add_argument(
        "--model_file",
        action="append",
        default=[],
        help="Optional NAME=path prediction JSONL. If any are given, defaults are not used.",
    )
    parser.add_argument("--go_data_dir", type=Path, default=Path("evaluation/go_data"))
    parser.add_argument("--output_dir", type=Path, default=Path("evaluation/results/go_enrichment_v2"))
    parser.add_argument("--fdr_threshold", type=float, default=0.05)
    parser.add_argument("--fallback_top_terms", type=int, default=0)
    parser.add_argument("--min_genes", type=int, default=2)
    args = parser.parse_args()

    go_data_dir = _resolve(args.go_data_dir)
    obo_path = go_data_dir / "go-basic.obo"
    gaf_path = go_data_dir / "goa_human.gaf.gz"
    try:
        _download_if_missing(GO_BASIC_URL, obo_path)
        _download_if_missing(GOA_HUMAN_GAF_URL, gaf_path)
    except Exception as exc:
        raise SystemExit(
            "GO data download failed. Please check network/proxy access, then rerun. "
            f"Original error: {exc}"
        ) from exc

    print("Loading GO DAG and GOA canonical human annotations...", file=sys.stderr)
    go_names, go_ancestors = _load_go_obo(obo_path)
    gene_to_terms = _load_go_annotations(gaf_path, go_ancestors=go_ancestors)
    term_to_genes: dict[str, set[str]] = defaultdict(set)
    for gene, terms in gene_to_terms.items():
        for term in terms:
            if term in go_names:
                term_to_genes[term].add(gene)
    universe = {gene for gene, terms in gene_to_terms.items() if terms}
    print(
        f"GO terms: {len(go_names)}; canonical symbols: {len(universe)}; "
        f"annotation terms with genes: {len(term_to_genes)}",
        file=sys.stderr,
    )

    files = (
        _collect_custom_files(args.model_file)
        if args.model_file
        else _collect_default_files(_resolve(args.baseline_dir) if args.baseline_dir else None)
    )
    if not files:
        raise SystemExit("No prediction files found.")

    all_samples: list[pd.DataFrame] = []
    all_corpus: list[pd.DataFrame] = []
    for model_name, path in files:
        print(f"Evaluating {model_name}: {path}", file=sys.stderr)
        sample_df, corpus_df = _evaluate_model(
            model_name,
            path,
            gene_to_terms=gene_to_terms,
            term_to_genes=dict(term_to_genes),
            universe=universe,
            fdr_threshold=args.fdr_threshold,
            fallback_top_terms=args.fallback_top_terms,
            min_genes=args.min_genes,
        )
        all_samples.append(sample_df)
        all_corpus.append(corpus_df)

    sample_df = pd.concat(all_samples, ignore_index=True)
    corpus_df = pd.concat(all_corpus, ignore_index=True)
    summary_df = _summary(sample_df)
    split_df = _split_summary(sample_df)

    output_dir = _resolve(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    sample_path = output_dir / "go_enrichment_sample_scores.csv"
    summary_path = output_dir / "go_enrichment_summary.csv"
    split_path = output_dir / "go_enrichment_gene_split_summary.csv"
    corpus_path = output_dir / "go_enrichment_corpus_scores.csv"
    sample_df.to_csv(sample_path, index=False)
    summary_df.to_csv(summary_path, index=False)
    corpus_df.to_csv(corpus_path, index=False)
    if not split_df.empty:
        split_df.to_csv(split_path, index=False)

    print(f"\nSaved sample scores: {sample_path}")
    print(f"Saved summary: {summary_path}")
    print(f"Saved corpus scores: {corpus_path}")
    if not split_df.empty:
        print(f"Saved gene_split summary: {split_path}")
    print("\n=== GO enrichment summary (mean sample-level scores) ===")
    display_cols = [
        "model",
        "direction",
        "go_f1",
        "go_jaccard",
        "go_weighted_f1",
        "gene_f1",
        "pred_go_terms",
        "gt_go_terms",
        "n_samples",
    ]
    print(summary_df[display_cols].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
