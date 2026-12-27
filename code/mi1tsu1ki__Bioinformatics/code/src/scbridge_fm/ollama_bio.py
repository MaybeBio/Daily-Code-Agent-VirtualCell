"""Optional local Ollama 32B GPTCelltype zero-shot marker-gene naming & perturbation reasoning.

Follows the Nature Methods (2024) GPTCelltype paradigm:
- Input: structured Top-K marker / DEG gene symbol list + tissue context (NO images).
- Runs only on demand at cluster level; explicitly releases VRAM via keep_alive=0 when requested.
- Gracefully degrades to offline curated Canonical Marker KB when Ollama is unavailable (e.g. Mac CPU).
"""

from __future__ import annotations

import json
import re
import time
from typing import Any

import httpx

from scbridge_fm.markers import offline_match_celltype_from_genes

PREFERRED_BIO_MODELS = (
    "qwen2.5:32b",
    "deepseek-r1:32b",
    "qwen2.5:14b",
    "qwen2.5:7b",
    "qwen2.5-coder:32b",
    "llama3.1:8b",
)


def list_ollama_models(base_url: str = "http://127.0.0.1:11434", timeout: float = 2.0) -> list[str]:
    try:
        with httpx.Client(trust_env=False, timeout=timeout) as client:
            r = client.get(f"{base_url.rstrip('/')}/api/tags")
            r.raise_for_status()
            data = r.json()
            return [m.get("name", "") for m in data.get("models", []) if m.get("name")]
    except Exception:
        return []


def select_best_text_model(
    installed: list[str],
    preferred: str | None = None,
) -> str | None:
    if preferred and preferred.lower() in {"offline", "none", "__offline__"}:
        return None
    if not installed:
        return None
    # Never pick VL (vision-language) models for gene-list text reasoning
    text_models = [m for m in installed if "vl" not in m.lower()]
    if not text_models:
        return None
    if preferred and preferred in text_models:
        return preferred
    for cand in PREFERRED_BIO_MODELS:
        if cand in text_models:
            return cand
    return text_models[0]


def unload_ollama_model(model: str, base_url: str = "http://127.0.0.1:11434") -> None:
    """Explicitly instruct Ollama to evict the model from VRAM/RAM (keep_alive=0)."""
    try:
        with httpx.Client(trust_env=False, timeout=15.0) as client:
            client.post(
                f"{base_url.rstrip('/')}/api/generate",
                json={"model": model, "prompt": "", "keep_alive": 0, "stream": False},
            )
    except Exception:
        pass


def _extract_json_block(text: str) -> dict[str, Any]:
    # Strip DeepSeek-R1 <think>...</think> blocks cleanly before parsing JSON
    cleaned = re.sub(r"<think>.*?</think>", "", text, flags=re.DOTALL).strip()
    m = re.search(r"\{.*\}", cleaned, flags=re.DOTALL)
    if m:
        try:
            return json.loads(m.group(0))
        except json.JSONDecodeError:
            pass
    return {"raw_text": cleaned}


def gptcelltype_name_cluster(
    genes: list[str],
    tissue: str = "Human Pancreas",
    candidate_types: list[str] | None = None,
    model: str | None = None,
    base_url: str = "http://127.0.0.1:11434",
    keep_alive: str | int = 0,
    timeout: float = 120.0,
) -> dict[str, Any]:
    """Zero-shot cell-type naming from Top-K attributed/DEG genes via local Ollama or offline KB."""
    offline_matches = offline_match_celltype_from_genes(genes, tissue_hint=tissue, top_n=3)
    if model and model.strip().lower() in {"offline_kb", "offline", "kb"}:
        chosen = None
    else:
        installed = list_ollama_models(base_url=base_url)
        chosen = select_best_text_model(installed, preferred=model)

    if chosen is None:
        top = offline_matches[0] if offline_matches else None
        return {
            "mode": "offline_kb",
            "model": "canonical_marker_kb",
            "predicted_cell_type": top["cell_type"] if top else "Unknown",
            "confidence": "high" if (top and len(top["matched_markers"]) >= 3) else ("medium" if top else "low"),
            "key_supporting_genes": top["matched_markers"] if top else genes[:5],
            "biological_rationale": (
                top["description_zh"]
                if top
                else "离线权威标志基因库无直接命中，请尝试补充更多差异基因或切换本地 32B 模型。"
            ),
            "offline_candidates": offline_matches,
            "latency_sec": 0.0,
        }

    cand_hint = ""
    if candidate_types:
        cand_hint = (
            f"\n参考候选细胞类型列表（若基因谱明确指向列表内类型请优先规范输出其标准英文名；"
            f"若属于列表外的新型稀有亚群请如实命名）：{', '.join(candidate_types)}"
        )

    prompt = (
        "你是一位资深单细胞转录组生物信息学专家，请严格遵循 Nature Methods (2024) GPTCelltype 规范，"
        "仅根据给定的高权重驱动基因/差异表达基因列表推断最可能的细胞类型与生物学功能。\n"
        f"组织背景：{tissue}\n"
        f"Top 标志/驱动基因（按重要性降序）：{', '.join(genes[:15])}"
        f"{cand_hint}\n\n"
        "请只返回一个严格合法的 JSON 对象（不要输出额外 Markdown 废话），包含字段：\n"
        '{"predicted_cell_type": "标准细胞类型英文名", '
        '"predicted_cell_type_zh": "中文规范名称", '
        '"confidence": "high|medium|low", '
        '"key_supporting_genes": ["基因1", "基因2", "基因3"], '
        '"biological_rationale": "简明中文生物学机理解释（60-120字，结合具体标志基因功能）"}'
    )

    t0 = time.time()
    is_reasoning = any(tok in chosen.lower() for tok in ("r1", "reason", "think"))
    num_pred = 1536 if is_reasoning else 512
    eff_timeout = max(float(timeout), 300.0) if is_reasoning else float(timeout)
    try:
        with httpx.Client(trust_env=False, timeout=eff_timeout) as client:
            resp = client.post(
                f"{base_url.rstrip('/')}/api/generate",
                json={
                    "model": chosen,
                    "prompt": prompt,
                    "stream": False,
                    "keep_alive": keep_alive,
                    "options": {"temperature": 0.1, "num_predict": num_pred},
                },
            )
            resp.raise_for_status()
            raw = resp.json().get("response", "")
        parsed = _extract_json_block(raw)
        elapsed = round(time.time() - t0, 2)
        return {
            "mode": "ollama_llm",
            "model": chosen,
            "predicted_cell_type": str(parsed.get("predicted_cell_type", "Unknown")),
            "predicted_cell_type_zh": str(parsed.get("predicted_cell_type_zh", "")),
            "confidence": str(parsed.get("confidence", "medium")),
            "key_supporting_genes": parsed.get("key_supporting_genes", genes[:5]),
            "biological_rationale": str(parsed.get("biological_rationale", parsed.get("raw_text", ""))),
            "offline_candidates": offline_matches,
            "latency_sec": elapsed,
        }
    except Exception as exc:
        if keep_alive == 0 or str(keep_alive) == "0":
            unload_ollama_model(chosen, base_url=base_url)
        top = offline_matches[0] if offline_matches else None
        return {
            "mode": "offline_kb_fallback",
            "model": f"fallback({chosen})",
            "error": str(exc),
            "predicted_cell_type": top["cell_type"] if top else "Unknown",
            "confidence": "medium" if top else "low",
            "key_supporting_genes": top["matched_markers"] if top else genes[:5],
            "biological_rationale": top["description_zh"] if top else "本地大模型调用超时，已降级为离线标志基因库匹配。",
            "offline_candidates": offline_matches,
            "latency_sec": round(time.time() - t0, 2),
        }


def gptcelltype_explain_perturbation(
    cell_type: str,
    knocked_out_genes: list[str],
    latent_shift: float,
    confidence_drop: float,
    top_affected_genes: list[str],
    tissue: str = "Human Pancreas",
    model: str | None = None,
    base_url: str = "http://127.0.0.1:11434",
    keep_alive: str | int = 0,
    timeout: float = 120.0,
) -> dict[str, Any]:
    """Use local 32B reasoning LLM (or deterministic fallback) to interpret an in-silico knockout."""
    installed = list_ollama_models(base_url=base_url)
    chosen = select_best_text_model(installed, preferred=model)
    if chosen is None:
        return {
            "mode": "offline_kb_fallback",
            "model": "deterministic_pathway_summary",
            "summary_zh": (
                f"（未检测到本地 Ollama 文本模型服务，已自动切换为离线确定性通路摘要）"
                f"在 {tissue} 的 {cell_type} 细胞群中虚拟敲除 {', '.join(knocked_out_genes)} 后，"
                f"基础模型潜空间状态漂移 Δz={latent_shift:.4f}，目标细胞身份置信度变化 {confidence_drop:+.2%}；"
                f"受共表达网络牵连变化最大的下游基因包括 {', '.join(top_affected_genes[:6])}。"
            ),
            "latency_sec": 0.0,
        }

    prompt = (
        "你是一位单细胞基因调控网络与计算生物学专家。请基于以下计算机虚拟基因敲除（In-Silico Knockout）实测结果，"
        "用简洁严谨的学术中文给出生物学通路与调控机制解读（100-160字）：\n"
        f"- 组织与目标细胞类型：{tissue} / {cell_type}\n"
        f"- 虚拟敲除基因：{', '.join(knocked_out_genes)}\n"
        f"- 潜在表示空间状态漂移 Δz：{latent_shift:.4f}\n"
        f"- 细胞身份置信度变化：{confidence_drop:+.2%}\n"
        f"- MLM 共表达头预测受扰动最显著的下游基因：{', '.join(top_affected_genes[:8])}\n"
        "请只返回 JSON：{\"summary_zh\": \"生物学机制解读\", \"pathway_keywords\": [\"通路1\", \"通路2\", \"通路3\"]}"
    )
    t0 = time.time()
    is_reasoning = any(tok in chosen.lower() for tok in ("r1", "reason", "think"))
    num_pred = 1536 if is_reasoning else 400
    eff_timeout = max(float(timeout), 300.0) if is_reasoning else float(timeout)
    try:
        with httpx.Client(trust_env=False, timeout=eff_timeout) as client:
            resp = client.post(
                f"{base_url.rstrip('/')}/api/generate",
                json={
                    "model": chosen,
                    "prompt": prompt,
                    "stream": False,
                    "keep_alive": keep_alive,
                    "options": {"temperature": 0.15, "num_predict": num_pred},
                },
            )
            resp.raise_for_status()
            parsed = _extract_json_block(resp.json().get("response", ""))
        return {
            "mode": "ollama_llm",
            "model": chosen,
            "summary_zh": str(parsed.get("summary_zh", parsed.get("raw_text", ""))),
            "pathway_keywords": parsed.get("pathway_keywords", []),
            "latency_sec": round(time.time() - t0, 2),
        }
    except Exception as exc:
        if keep_alive == 0 or str(keep_alive) == "0":
            unload_ollama_model(chosen, base_url=base_url)
        return {
            "mode": "offline_kb_fallback",
            "model": f"fallback({chosen})",
            "error": str(exc),
            "summary_zh": (
                f"虚拟敲除 {', '.join(knocked_out_genes)} 引起潜空间漂移 Δz={latent_shift:.4f}，"
                f"下游受影响基因：{', '.join(top_affected_genes[:6])}。"
            ),
            "latency_sec": round(time.time() - t0, 2),
        }
