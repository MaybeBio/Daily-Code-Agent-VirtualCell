"""
Run Round-2 independent multimodal peer review of the revised v2 manuscript (`main.tex`),
hardened v2 statistical/Enrichr tables, and all 6 updated figures using
`gemini-4-carbon` on Venice API (as requested by user in place of Fable).
"""

from __future__ import annotations

import json
import os
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_round2_reviews import build_messages, OUT_DIR

API_KEY = os.environ["VENICE_API_KEY"]
MODEL_ID = "gemini-4-carbon"


def main():
    msgs = build_messages()
    payload = {
        "model": MODEL_ID,
        "messages": msgs,
        "temperature": 0.2,
        "max_completion_tokens": 10000,
        "reasoning_effort": "medium",
        "venice_parameters": {
            "include_venice_system_prompt": False,
            "strip_thinking_response": True,
        },
    }
    data = json.dumps(payload).encode("utf-8")
    req = urllib.request.Request(
        "https://api.venice.ai/api/v1/chat/completions",
        data=data,
        headers={
            "Authorization": f"Bearer {API_KEY}",
            "Content-Type": "application/json",
            "User-Agent": "CellGemmaCarbonReview/1.0",
        },
        method="POST",
    )
    t0 = time.time()
    print(f"[gemini-4-carbon] Calling `{MODEL_ID}` ({len(data)/1e6:.2f} MB)...")
    try:
        with urllib.request.urlopen(req, timeout=420) as resp:
            obj = json.loads(resp.read().decode("utf-8"))
    except urllib.error.HTTPError as e:
        err = e.read().decode("utf-8", errors="ignore")
        print(f"[gemini-4-carbon] HTTP {e.code}: {err[:600]}")
        raise SystemExit(1)

    dt = time.time() - t0
    choice = obj["choices"][0]
    msg = choice["message"]
    text = msg.get("content") or msg.get("reasoning_content") or ""
    usage = obj.get("usage", {})
    in_tok = usage.get("prompt_tokens", 0)
    out_tok = usage.get("completion_tokens", 0)
    est_usd = (in_tok / 1e6) * 5.0 + (out_tok / 1e6) * 25.0

    out_md = OUT_DIR / "gemini_4_carbon_round2_review.md"
    header = (
        f"# Round-2 Independent Peer Review — GEMINI 4 CARBON (`{MODEL_ID}` via Venice API)\n\n"
        f"- **Model:** `{MODEL_ID}`\n"
        f"- **Finish Reason:** `{choice.get('finish_reason')}`\n"
        f"- **Elapsed:** `{dt:.1f} s`\n"
        f"- **Usage:** `{in_tok:,}` prompt tokens, `{out_tok:,}` completion tokens (est. `${est_usd:.3f}`)\n\n---\n\n"
    )
    out_md.write_text(header + text, encoding="utf-8")
    print(f"[gemini-4-carbon] DONE in {dt:.1f}s | finish={choice.get('finish_reason')} | in={in_tok:,} out={out_tok:,} | chars={len(text):,} | est=${est_usd:.3f} -> {out_md.name}")


if __name__ == "__main__":
    main()
