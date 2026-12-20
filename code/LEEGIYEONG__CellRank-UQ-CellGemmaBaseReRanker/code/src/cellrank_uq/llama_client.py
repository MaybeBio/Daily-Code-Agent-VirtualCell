"""llama-server /completion HTTP client and durable JSONL inference cache."""

from __future__ import annotations

import json
import os
import threading
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import httpx

from .prompt_builder import wrap_gemma4_turn


def _cache_key(drug_id: str, dose_um: float, seed: int) -> tuple[str, float, int]:
    return (str(drug_id), float(dose_um), int(seed))


def _has_nan_or_garbled(text: str) -> bool:
    """Detect NaN/Inf tokens or Unicode replacement characters without flagging gene names like NANOG."""
    if not text or not text.strip():
        return True
    if "\ufffd" in text:
        return True
    for tok in text.split():
        core = tok.lstrip("+-").lower()
        if core in {"nan", "inf", "-inf", "+inf"}:
            return True
    return False


class InferenceCache:
    """Append-only, fsynced JSONL cache keyed by ``(drug_id, dose_um, seed)``."""

    def __init__(self, path: str | Path) -> None:
        self.path = Path(path)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self._lock = threading.Lock()
        self._records: dict[tuple[str, float, int], dict[str, Any]] = {}
        self._load()

    def _load(self) -> None:
        if not self.path.exists():
            return
        with open(self.path, encoding="utf-8") as f:
            for line_no, line in enumerate(f, start=1):
                stripped = line.strip()
                if not stripped:
                    continue
                try:
                    rec = json.loads(stripped)
                except json.JSONDecodeError as exc:
                    raise ValueError(
                        f"Corrupted JSONL line {line_no} in {self.path}: {exc}"
                    ) from exc
                key = _cache_key(rec["drug_id"], rec["dose_um"], rec["seed"])
                self._records[key] = rec

    def __len__(self) -> int:
        with self._lock:
            return len(self._records)

    def has(self, drug_id: str, dose_um: float, seed: int) -> bool:
        with self._lock:
            return _cache_key(drug_id, dose_um, seed) in self._records

    def get(
        self, drug_id: str, dose_um: float, seed: int
    ) -> dict[str, Any] | None:
        with self._lock:
            return self._records.get(_cache_key(drug_id, dose_um, seed))

    def append(self, record: dict[str, Any]) -> None:
        """Append a single record and flush + fsync immediately to disk."""
        key = _cache_key(record["drug_id"], record["dose_um"], record["seed"])
        payload = json.dumps(record, ensure_ascii=False)
        with self._lock:
            with open(self.path, "a", encoding="utf-8") as f:
                f.write(payload + "\n")
                f.flush()
                os.fsync(f.fileno())
            self._records[key] = record


class LlamaServerClient:
    """Client for CellGemma Stage 1 inference via ``llama-server /completion``."""

    def __init__(self, base_url: str = "http://127.0.0.1:8080") -> None:
        self.base_url = base_url.rstrip("/")

    def health(self, timeout: float = 5.0) -> bool:
        """Return True if ``llama-server /health`` reports HTTP 200 ok."""
        try:
            resp = httpx.get(f"{self.base_url}/health", timeout=timeout)
            if resp.status_code != 200:
                return False
            data = resp.json()
            return data.get("status", "ok") == "ok"
        except Exception:
            return False

    def complete(
        self,
        prompt: str,
        seed: int,
        n_predict: int = 512,
        temperature: float = 0.7,
        top_k: int = 64,
        top_p: float = 0.95,
        min_p: float = 0.0,
        samplers: list[str] | None = None,
        timeout: float = 600.0,
    ) -> dict[str, Any]:
        """Run raw ``/completion`` request against ``llama-server``."""
        if samplers is None:
            samplers = ["temperature", "top_k", "top_p"]
        body = {
            "prompt": wrap_gemma4_turn(prompt),
            "n_predict": int(n_predict),
            "temperature": float(temperature),
            "top_k": int(top_k),
            "top_p": float(top_p),
            "min_p": float(min_p),
            "samplers": samplers,
            "seed": int(seed),
            "stop": ["<turn|>"],
        }
        resp = httpx.post(
            f"{self.base_url}/completion", json=body, timeout=timeout
        )
        if resp.status_code != 200:
            raise RuntimeError(
                f"llama-server /completion failed with HTTP {resp.status_code}: {resp.text}"
            )
        data = resp.json()
        content = str(data.get("content", "")).strip()
        if _has_nan_or_garbled(content):
            raise ValueError(
                f"Invalid/NaN/garbled completion from llama-server: {content[:200]!r}"
            )
        return {
            "content": content,
            "tokens_predicted": int(data.get("tokens_predicted", len(content.split()))),
            "timings": data.get("timings", {}),
            "http_status": resp.status_code,
        }

    def run_or_load(
        self,
        cache: InferenceCache,
        drug_id: str,
        drug_name: str,
        smiles: str,
        dose_um: float,
        seed: int,
        prompt: str,
        track: str = "smoke_test",
        n_predict: int = 512,
        temperature: float = 0.7,
        top_k: int = 64,
        top_p: float = 0.95,
        min_p: float = 0.0,
        samplers: list[str] | None = None,
        timeout: float = 600.0,
    ) -> tuple[dict[str, Any], bool]:
        """Return ``(record, cache_hit)``; runs inference and checkpoints on miss."""
        cached = cache.get(drug_id, dose_um, seed)
        if cached is not None:
            return cached, True

        t0 = time.perf_counter()
        res = self.complete(
            prompt=prompt,
            seed=seed,
            n_predict=n_predict,
            temperature=temperature,
            top_k=top_k,
            top_p=top_p,
            min_p=min_p,
            samplers=samplers,
            timeout=timeout,
        )
        elapsed_s = time.perf_counter() - t0
        record: dict[str, Any] = {
            "drug_id": str(drug_id),
            "drug_name": str(drug_name),
            "smiles": str(smiles),
            "dose_um": float(dose_um),
            "seed": int(seed),
            "track": str(track),
            "n_predict": int(n_predict),
            "response_text": res["content"],
            "tokens_predicted": res["tokens_predicted"],
            "elapsed_s": round(elapsed_s, 3),
            "http_status": res["http_status"],
            "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        }
        cache.append(record)
        return record, False
