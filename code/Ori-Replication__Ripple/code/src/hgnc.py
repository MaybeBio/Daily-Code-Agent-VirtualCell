"""加载 HGNC 蛋白编码基因集合与别名映射（环境变量 HGNC_GENE_FILE 可覆盖）。"""

from __future__ import annotations

import csv
import os
from functools import lru_cache
from pathlib import Path

_DEFAULT = (
    Path(__file__).resolve().parent.parent
    / "data"
    / "metadata"
    / "gene_with_protein_product.txt"
)


def _hgnc_path() -> Path:
    return Path(os.environ.get("HGNC_GENE_FILE", str(_DEFAULT)))


@lru_cache(maxsize=4)
def _load_hgnc_tables(path_str: str) -> tuple[frozenset[str], frozenset[str], dict[str, str]]:
    path = Path(path_str)
    if not path.exists():
        return frozenset(), frozenset(), {}
    symbols: set[str] = set()
    upper_symbols: set[str] = set()
    alias_candidates: dict[str, set[str]] = {}
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            sym = str(row.get("symbol", "")).strip()
            if not sym:
                continue
            sym_u = sym.upper()
            symbols.add(sym)
            upper_symbols.add(sym_u)
            for col in ("alias_symbol", "prev_symbol"):
                raw_aliases = str(row.get(col, "") or "").strip()
                if not raw_aliases:
                    continue
                for tok in raw_aliases.replace('"', "").split("|"):
                    a = tok.strip().upper()
                    if a and a != sym_u:
                        alias_candidates.setdefault(a, set()).add(sym_u)
    # 仅保留无歧义且不与现行官方 symbol 冲突的别名映射
    unambiguous_aliases = {
        a: next(iter(targets))
        for a, targets in alias_candidates.items()
        if len(targets) == 1 and a not in upper_symbols
    }
    return frozenset(symbols), frozenset(upper_symbols), unambiguous_aliases


def load_hgnc_symbols() -> frozenset[str]:
    """返回原始大小写的 HGNC 蛋白编码官方基因符号集合。"""
    return _load_hgnc_tables(str(_hgnc_path()))[0]


def load_hgnc_upper_symbols() -> frozenset[str]:
    """返回全部大写规范化的 HGNC 蛋白编码官方基因符号集合。"""
    return _load_hgnc_tables(str(_hgnc_path()))[1]


def load_hgnc_alias_map() -> dict[str, str]:
    """返回无歧义的旧名/别名（大写）-> 官方 symbol（大写）映射表。"""
    return dict(_load_hgnc_tables(str(_hgnc_path()))[2])
