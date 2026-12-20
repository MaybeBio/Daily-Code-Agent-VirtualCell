# OpenRouter activity log (`openrouter_activity.csv`)

Rows written: **87,934** to `openrouter_activity.csv` (22 model × setting runs across the 11 benchmarked LLMs, 3,997 calls per run).
Total spend across the 22 runs: **$1,193.77**.

Assembly from OpenRouter account activity exports:
- Exact-duplicate rows across overlapping exports were removed first.
- Each `(model, mode)` group holds 3,997 calls, matching the four 1,000-cell benchmark test sets (1,000 + 999 + 999 + 999 cells).
- Because OpenRouter's account activity export records timestamps, token counts, provider, finish reason, and cost without client-side cell IDs, runs that included interrupted or retried attempts were trimmed to 3,997 calls by contiguous run blocks (splitting attempts at a 45-minute idle gap, keeping completed dataset blocks most-recent first, and dropping aborted partial blocks, failed non-`stop` requests, and superseded attempts in that order).

`run attempts` lists the contiguous block sizes in the raw export (for example, `34+999+657+1999+1001` = five attempts).

| model | mode | rows before | run attempts | rows kept | dropped | of which failed | dropped $ | kept span | cost |
|---|---|---:|---|---:|---:|---:|---:|---|---:|
| `anthropic/claude-4.6-sonnet-20260217` | unconstrained | 3,997 | 3997 | 3,997 |  |  |  | 2026-05-15 13:40 → 2026-05-15 15:11 | $53.35 |
| `anthropic/claude-4.6-sonnet-20260217` | constrained | 3,997 | 1998+1000+999 | 3,997 |  |  |  | 2026-05-09 12:22 → 2026-05-09 15:59 | $42.02 |
| `anthropic/claude-4.7-opus-20260416` | unconstrained | 3,997 | 3997 | 3,997 |  |  |  | 2026-05-10 17:06 → 2026-05-10 17:16 | $27.36 |
| `anthropic/claude-4.7-opus-20260416` | constrained | 3,997 | 999+1000+999+999 | 3,997 |  |  |  | 2026-05-07 16:56 → 2026-05-08 11:21 | $32.62 |
| `deepseek/deepseek-v3.2-20251201` | unconstrained | 3,998 | 3998 | 3,997 | 1 | 1 | $0.00 | 2026-05-15 15:17 → 2026-05-15 21:55 | $3.37 |
| `deepseek/deepseek-v3.2-20251201` | constrained | 3,997 | 3997 | 3,997 |  |  |  | 2026-05-06 11:25 → 2026-05-06 22:24 | $4.94 |
| `google/gemini-3.1-pro-preview-20260219` | unconstrained | 3,997 | 3997 | 3,997 |  |  |  | 2026-05-15 13:40 → 2026-05-15 15:04 | $38.23 |
| `google/gemini-3.1-pro-preview-20260219` | constrained | 3,997 | 2789+1208 | 3,997 |  |  |  | 2026-05-07 05:07 → 2026-05-07 07:25 | $34.24 |
| `meta-llama/llama-3.1-70b-instruct` | unconstrained | 3,997 | 3997 | 3,997 |  |  |  | 2026-05-15 13:40 → 2026-05-15 14:55 | $1.31 |
| `meta-llama/llama-3.1-70b-instruct` | constrained | 3,997 | 3997 | 3,997 |  |  |  | 2026-05-06 10:55 → 2026-05-06 11:06 | $1.57 |
| `meta-llama/llama-3.3-70b-instruct` | unconstrained | 3,997 | 3997 | 3,997 |  |  |  | 2026-05-15 13:40 → 2026-05-15 14:55 | $0.33 |
| `meta-llama/llama-3.3-70b-instruct` | constrained | 3,997 | 3997 | 3,997 |  |  |  | 2026-05-06 10:55 → 2026-05-06 11:06 | $0.40 |
| `meta-llama/llama-4-maverick-17b-128e-instruct` | unconstrained | 3,997 | 3997 | 3,997 |  |  |  | 2026-05-15 13:40 → 2026-05-15 14:54 | $0.57 |
| `meta-llama/llama-4-maverick-17b-128e-instruct` | constrained | 3,997 | 3997 | 3,997 |  |  |  | 2026-05-06 10:55 → 2026-05-06 11:05 | $1.03 |
| `moonshotai/kimi-k2.6-20260420` | unconstrained | 4,678 | 2671+2007 | 3,997 | 681 | 460 | $35.07 | 2026-05-16 19:16 → 2026-05-19 17:14 | $176.46 |
| `moonshotai/kimi-k2.6-20260420` | constrained | 3,997 | 3997 | 3,997 |  |  |  | 2026-05-07 16:56 → 2026-05-09 00:48 | $96.68 |
| `openai/gpt-5.5-20260423` | unconstrained | 4,690 | 34+999+657+1999+1001 | 3,997 | 693 | 3 | $116.89 | 2026-05-22 17:53 → 2026-05-26 12:17 | $523.23 |
| `openai/gpt-5.5-20260423` | constrained | 3,997 | 3997 | 3,997 |  |  |  | 2026-05-07 09:15 → 2026-05-07 12:43 | $154.41 |
| `openai/gpt-oss-120b` | unconstrained | 3,997 | 999+1000+999+999 | 3,997 |  |  |  | 2026-05-15 15:17 → 2026-05-15 20:49 | $0.13 |
| `openai/gpt-oss-120b` | constrained | 3,997 | 3997 | 3,997 |  |  |  | 2026-05-09 18:33 → 2026-05-09 19:55 | $0.16 |
| `openai/gpt-oss-20b` | unconstrained | 3,997 | 999+1000+999+999 | 3,997 |  |  |  | 2026-05-15 15:17 → 2026-05-15 21:15 | $0.72 |
| `openai/gpt-oss-20b` | constrained | 3,997 | 3997 | 3,997 |  |  |  | 2026-05-09 12:22 → 2026-05-09 16:59 | $0.65 |
