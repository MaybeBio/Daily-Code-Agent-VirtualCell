"""Registry of CellGemma's 13 pretrained ExpressionDecoders.

NAMING RULE (PLAN.md): This file is the ONLY place in `src/` where the upstream
3-letter Virtual Cell Challenge directory path string appears; everywhere else in
Cork it is addressed exclusively as `virtualcell`.
"""
from __future__ import annotations

import pathlib

INTERNAL_TO_UPSTREAM_DECODER_PATH: dict[str, str] = {
    "dong": "dong",
    "emeraldbay": "emeraldbay",
    "hepg2": "hepg2",
    "jurkat": "jurkat",
    "k562": "k562",
    "l1000": "l1000",
    "norman": "norman",
    "parse": "parse",
    "rpe1": "rpe1",
    "sciplex": "sciplex",
    "tahoe": "tahoe",
    "tisch": "tisch",
    "virtualcell": "vcc",
}

EXPECTED_DECODER_COUNT = 13


def list_decoder_keys() -> tuple[str, ...]:
    return tuple(sorted(INTERNAL_TO_UPSTREAM_DECODER_PATH.keys()))


def resolve_upstream_decoder_subpath(decoder_key: str) -> str:
    if decoder_key not in INTERNAL_TO_UPSTREAM_DECODER_PATH:
        raise KeyError(
            f"Unknown decoder_key {decoder_key!r}. Valid keys: {list_decoder_keys()}"
        )
    upstream_name = INTERNAL_TO_UPSTREAM_DECODER_PATH[decoder_key]
    return f"decoders/{upstream_name}"


def resolve_local_decoder_dir(base_ref_dir: pathlib.Path, decoder_key: str) -> pathlib.Path:
    subpath = resolve_upstream_decoder_subpath(decoder_key)
    return pathlib.Path(base_ref_dir) / subpath
