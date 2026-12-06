"""Keyed random generators: every draw of the simulator comes from a generator whose seed hashes
(schema, root seed, namespace, keys). The namespace strings are part of the output; never rename them."""
from __future__ import annotations

import hashlib
import json
from typing import Any
from collections.abc import Mapping

import numpy as np


def _plain(value: Any) -> Any:
    if isinstance(value, Mapping):
        return {str(key): _plain(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_plain(item) for item in value]
    if isinstance(value, np.generic):
        return value.item()
    return value


def canonical_json(value: Any) -> bytes:
    return json.dumps(_plain(value), sort_keys=True, separators=(",", ":"), ensure_ascii=True,
                      allow_nan=False).encode("utf-8")


def child_seed(schema: int, root_seed: int, namespace: str, *keys: Any) -> int:
    payload = [schema, int(root_seed), str(namespace), *keys]
    return int.from_bytes(hashlib.sha256(canonical_json(payload)).digest()[:16], "big")


def keyed_rng(schema: int, root_seed: int, namespace: str, *keys: Any) -> np.random.Generator:
    return np.random.Generator(np.random.PCG64(child_seed(schema, root_seed, namespace, *keys)))
