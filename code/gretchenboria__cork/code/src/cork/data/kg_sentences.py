"""Byte-offset indexed mmap reader over kg_sentences.json (PLAN.md Phase 2).

Never calls json.load on the full 31 MB dictionary in production paths: scans line byte
offsets once, memory-maps the underlying UTF-8 file, and decodes only requested gene
entries on demand. Hard-fails on missing or legacy symbols rather than silently falling
back to a bare symbol.
"""
from __future__ import annotations

import json
import mmap
import pathlib
import re

_LINE_KEY_RE = re.compile(rb'^\s*"([A-Z0-9_-]+)"\s*:\s*("(?:[^"\\]|\\.)*")\s*,?\s*$')


class MissingKnowledgeGraphSymbolError(KeyError):
    """Raised when a gene symbol has no entry in CellGemma kg_sentences.json."""


class KgSentenceIndex:
    """Memory-mapped byte-offset index for CellGemma's kg_sentences.json."""

    def __init__(self, json_path: pathlib.Path) -> None:
        self._path = pathlib.Path(json_path)
        if not self._path.is_file():
            raise FileNotFoundError(f"KG sentences file not found: {self._path}")
        self._offsets: dict[str, tuple[int, int]] = {}
        self._build_offset_index()

    @property
    def path(self) -> pathlib.Path:
        return self._path

    def __len__(self) -> int:
        return len(self._offsets)

    def __contains__(self, symbol: str) -> bool:
        return symbol in self._offsets

    def keys(self) -> tuple[str, ...]:
        return tuple(self._offsets.keys())

    def _build_offset_index(self) -> None:
        offset = 0
        with self._path.open("rb") as fh:
            for line in fh:
                line_len = len(line)
                m = _LINE_KEY_RE.match(line)
                if m:
                    sym = m.group(1).decode("ascii")
                    val_start = offset + m.start(2)
                    val_end = offset + m.end(2)
                    self._offsets[sym] = (val_start, val_end)
                offset += line_len

    def get_sentence(self, symbol: str) -> str:
        """Return stripped KG interactome block (already begins with '{SYMBOL}\\n...')."""
        if symbol != symbol.upper():
            raise MissingKnowledgeGraphSymbolError(
                f"Gene symbol must be uppercase current HGNC, got {symbol!r}"
            )
        span = self._offsets.get(symbol)
        if span is None:
            raise MissingKnowledgeGraphSymbolError(
                f"Symbol {symbol!r} absent from {self._path.name}. "
                "Ensure current HGNC symbols are used (never legacy symbols)."
            )
        start, end = span
        with self._path.open("rb") as fh:
            with mmap.mmap(fh.fileno(), 0, access=mmap.ACCESS_READ) as mm:
                raw_json_str = mm[start:end].decode("utf-8")
        value = str(json.loads(raw_json_str)).strip()
        if not value.startswith(symbol):
            raise ValueError(
                f"Expected KG entry for {symbol!r} to start with {symbol!r}, got {value[:32]!r}"
            )
        return value
