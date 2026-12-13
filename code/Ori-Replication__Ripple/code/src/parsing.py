"""全仓单一真源（Single Source of Truth）DEG JSON 解析器。

统一规则：
1. 若存在 `</think>`，默认切分思维链 `thinking_text` 与最终作答 `answer_text`（取最后一个 `</think>` 之后）；
   `require_think_close=True` 时，缺失 `</think>` 直接判定 `parse_ok=False`。
2. 仅在 `answer_text`（若 `strip_think=True`）内按**倒序**优先提取最后一个合法 schema 的
   ` ```json ... ``` ` 代码块，再回退到全文与外层 `{...}`。
3. 严格 schema 校验：必须为 `dict`，同时包含 `"upregulated"` 和 `"downregulated"` 两个键，
   两者均必须是 `list` 且不含非法容器/空类型元素（仅允许非空 `str`）。
4. 默认执行 `.strip().upper()` 规范化与单列表保序去重，同时显式统计列表内重复 `intra_duplicates`
   与跨方向冲突 `cross_conflicts`（不静默掩盖冲突，交由 metrics / reward 显式扣分）。
"""

from __future__ import annotations

from dataclasses import dataclass
import json
import re
from typing import Any

_JSON_FENCE_RE = re.compile(r"```(?:json)?\s*([\s\S]*?)```", re.IGNORECASE)
_THINK_CLOSE_RE = re.compile(r"</think>", re.IGNORECASE)


@dataclass(frozen=True)
class ParsedDEG:
    upregulated: list[str]
    downregulated: list[str]
    parse_ok: bool
    raw_up_count: int = 0
    raw_down_count: int = 0
    intra_duplicates: int = 0
    cross_conflicts: frozenset[str] = frozenset()
    has_think_close: bool = False
    think_has_fence: bool = False
    thinking_text: str = ""
    answer_text: str = ""
    invalid_element_count: int = 0

    def to_pred_dict(self) -> dict[str, list[str]]:
        return {
            "upregulated": list(self.upregulated),
            "downregulated": list(self.downregulated),
        }


def _clean_gene_list(
    raw_items: Any,
    *,
    normalize_upper: bool = True,
) -> tuple[list[str], int, int, int]:
    """校验并清洗单方向基因列表。

    返回: (deduped_list, raw_len, intra_dup_count, invalid_elem_count)
    """
    if not isinstance(raw_items, list):
        return [], 0, 0, 1
    seen: set[str] = set()
    cleaned: list[str] = []
    invalid_count = 0
    intra_dups = 0
    for item in raw_items:
        if not isinstance(item, str):
            invalid_count += 1
            continue
        gene = item.strip()
        if normalize_upper:
            gene = gene.upper()
        if not gene:
            invalid_count += 1
            continue
        if gene in seen:
            intra_dups += 1
            continue
        seen.add(gene)
        cleaned.append(gene)
    return cleaned, len(raw_items), intra_dups, invalid_count


def _is_valid_deg_schema(obj: Any) -> bool:
    if not isinstance(obj, dict):
        return False
    if "upregulated" not in obj or "downregulated" not in obj:
        return False
    up = obj.get("upregulated")
    down = obj.get("downregulated")
    if not isinstance(up, list) or not isinstance(down, list):
        return False
    # 严禁嵌套容器、数字或 None 混充基因名
    for lst in (up, down):
        for item in lst:
            if not isinstance(item, str):
                return False
    return True


def _split_thinking(text: str) -> tuple[bool, str, str]:
    matches = list(_THINK_CLOSE_RE.finditer(text))
    if not matches:
        return False, "", text
    last = matches[-1]
    return True, text[: last.start()], text[last.end() :]


def _candidate_json_strings(text: str) -> list[str]:
    matches = [m.strip() for m in _JSON_FENCE_RE.findall(text) if m.strip()]
    candidates: list[str] = list(reversed(matches))
    stripped = text.strip()
    if stripped:
        candidates.append(stripped)
    start = stripped.find("{")
    end = stripped.rfind("}")
    if start >= 0 and end > start:
        span = stripped[start : end + 1].strip()
        if span and span not in candidates:
            candidates.append(span)
    return candidates


def parse_deg_output(
    raw: Any,
    *,
    require_think_close: bool = False,
    strip_think: bool = True,
    normalize_upper: bool = True,
) -> ParsedDEG:
    """严格解析模型输出、原始 JSON 字符串或 dict，返回完整的 `ParsedDEG`。"""
    if isinstance(raw, dict):
        valid = _is_valid_deg_schema(raw)
        up, raw_u, dup_u, inv_u = _clean_gene_list(
            raw.get("upregulated", []), normalize_upper=normalize_upper
        )
        down, raw_d, dup_d, inv_d = _clean_gene_list(
            raw.get("downregulated", []), normalize_upper=normalize_upper
        )
        if not valid:
            return ParsedDEG(
                upregulated=[],
                downregulated=[],
                parse_ok=False,
                raw_up_count=raw_u,
                raw_down_count=raw_d,
                intra_duplicates=dup_u + dup_d,
                invalid_element_count=inv_u + inv_d,
            )
        conflicts = frozenset(set(up) & set(down))
        return ParsedDEG(
            upregulated=up,
            downregulated=down,
            parse_ok=True,
            raw_up_count=raw_u,
            raw_down_count=raw_d,
            intra_duplicates=dup_u + dup_d,
            cross_conflicts=conflicts,
            invalid_element_count=inv_u + inv_d,
        )

    if raw is None:
        return ParsedDEG(upregulated=[], downregulated=[], parse_ok=False)

    text = str(raw)
    has_think_close, thinking_text, answer_text = _split_thinking(text)
    think_has_fence = "```" in thinking_text

    if require_think_close and not has_think_close:
        return ParsedDEG(
            upregulated=[],
            downregulated=[],
            parse_ok=False,
            has_think_close=False,
            think_has_fence=think_has_fence,
            thinking_text=thinking_text,
            answer_text=answer_text,
        )

    search_text = answer_text if (strip_think and has_think_close) else text
    for candidate in _candidate_json_strings(search_text):
        try:
            obj = json.loads(candidate)
        except Exception:
            continue
        if not _is_valid_deg_schema(obj):
            continue
        up, raw_u, dup_u, inv_u = _clean_gene_list(
            obj["upregulated"], normalize_upper=normalize_upper
        )
        down, raw_d, dup_d, inv_d = _clean_gene_list(
            obj["downregulated"], normalize_upper=normalize_upper
        )
        conflicts = frozenset(set(up) & set(down))
        return ParsedDEG(
            upregulated=up,
            downregulated=down,
            parse_ok=True,
            raw_up_count=raw_u,
            raw_down_count=raw_d,
            intra_duplicates=dup_u + dup_d,
            cross_conflicts=conflicts,
            has_think_close=has_think_close,
            think_has_fence=think_has_fence,
            thinking_text=thinking_text,
            answer_text=answer_text,
            invalid_element_count=inv_u + inv_d,
        )

    return ParsedDEG(
        upregulated=[],
        downregulated=[],
        parse_ok=False,
        has_think_close=has_think_close,
        think_has_fence=think_has_fence,
        thinking_text=thinking_text,
        answer_text=answer_text,
    )


# ---------------------------------------------------------------------------
# 向下兼容旧接口
# ---------------------------------------------------------------------------

def try_parse_json_obj(text: str, *, strip_think: bool = True) -> dict | None:
    parsed = parse_deg_output(text, strip_think=strip_think, normalize_upper=True)
    if parsed.parse_ok:
        return parsed.to_pred_dict()
    # 兜底：若调用方只需要解析任意 JSON dict（不限于 DEG schema）
    _, _, answer = _split_thinking(str(text))
    search_text = answer if (strip_think and "</think>" in str(text).lower()) else str(text)
    for candidate in _candidate_json_strings(search_text):
        try:
            obj = json.loads(candidate)
            if isinstance(obj, dict):
                return obj
        except Exception:
            continue
    return None


def pred_from_obj(obj: dict | None) -> dict[str, list[str]]:
    if obj is None:
        return {"upregulated": [], "downregulated": []}
    parsed = parse_deg_output(obj, normalize_upper=True)
    return parsed.to_pred_dict()


def parse_deg_prediction(
    raw_teacher_text: str,
    *,
    require_think_close: bool = False,
    strip_think: bool = True,
) -> dict[str, list[str]]:
    return parse_deg_output(
        raw_teacher_text,
        require_think_close=require_think_close,
        strip_think=strip_think,
        normalize_upper=True,
    ).to_pred_dict()
