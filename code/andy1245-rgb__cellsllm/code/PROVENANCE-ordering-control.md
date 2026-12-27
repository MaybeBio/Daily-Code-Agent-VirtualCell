# PROVENANCE — docs/ordering-control.md

Rows for every number quoted in `docs/ordering-control.md`. **All accessed 2026-12-21**
(America/Toronto). Session method: direct tools only, no subagents (tier nesting disabled for this
profile tier). Nothing was run against the weights; no Kaggle job was pushed; no quota spent.

"measured" = computed this session in Python against a released artefact fetched this session.
"quoted" = copied verbatim from a fetched page. Read level is stated in the last column where it is
not a direct artefact read.

Artefacts fetched this session: HF API
`https://huggingface.co/api/models/google/cellgemma-e4b`, the model card README, `config.json`,
`generation_config.json`, `controls_sample.json` (65,185,883 bytes), `kg_sentences.json` (30,786,275
bytes), `decoders/tahoe/mean_delta_global.json` (680,602 bytes),
`decoders/k562/mean_delta_global.json`, the tokenizer (via
`AutoTokenizer.from_pretrained("google/cellgemma-e4b")` under transformers 5.20.2 / tokenizers
0.23.3), PyPI's transformers JSON, the transformers repo on GitHub raw, the HF model-search API, and
the `kaggle` CLI's own `--help`.

## Repo artefacts (release side)

| # | value | source URL | date accessed |
|---|---|---|---|
| 1 | `safetensors.total = 7730531370` BF16 parameters; `totalFileSize = 15461196006` bytes (15.46 GB) | https://huggingface.co/api/models/google/cellgemma-e4b | 2026-12-21 |
| 2 | `gated: false`, `private: false`, `license: apache-2.0`, `lastModified 2026-12-01T13:21:17Z`, `createdAt 2026-09-27T03:08:55Z` | https://huggingface.co/api/models/google/cellgemma-e4b | 2026-12-21 |
| 3 | 51 files in the repo; weights as `model-0000{1,2,3}-of-00003.safetensors`; **13** per-dataset decoder directories, each with `config.json`, `mean_delta_global.json`, `model.safetensors`: dong, emeraldbay, hepg2, jurkat, k562, l1000, norman, parse, rpe1, sciplex, tahoe, tisch, vcc | https://huggingface.co/api/models/google/cellgemma-e4b (siblings list) | 2026-12-21 |
| 4 | `config.json`: `model_type = gemma4_text`, `architectures = ['Gemma4ForCausalLM']`, `dtype = bfloat16`, `transformers_version = 5.18.0.dev0` | https://huggingface.co/google/cellgemma-e4b/raw/main/config.json | 2026-12-21 |
| 5 | `config.json`: `vocab_size 282240`, `max_position_embeddings 131072`, `sliding_window 512`, `num_hidden_layers 42`, `hidden_size 2560`, `num_attention_heads 8`, `num_key_value_heads 2`, `head_dim 256`, `num_kv_shared_layers 18`, `final_logit_softcapping 30.0`, `tie_word_embeddings true` | same as #4 | 2026-12-21 |
| 6 | `layer_types`: 35 `sliding_attention` + 7 `full_attention`; `per_layer_config` gives `head_dim 512` on layers 05, 11, 17, 23, 29, 35, 41 | same as #4 | 2026-12-21 |
| 7 | `generation_config.json`: `do_sample: true`, `temperature: 1.0`, `top_k: 64`, `top_p: 0.95`, `eos_token_id: 1`, `pad_token_id: 0` | https://huggingface.co/google/cellgemma-e4b/raw/main/generation_config.json | 2026-12-21 |
| 8 | model card: effective parameters 4.5B, total 8B with embeddings, 42 layers, sliding window 512, context length 16K, vocab 282K | https://huggingface.co/google/cellgemma-e4b (README table) | 2026-12-21 |
| 9 | card Best Practices: `do_sample=True`, `temperature=0.7`, `max_new_tokens=8192` "matching the evaluation setup" | same card README, "1. Sampling Parameters" | 2026-12-21 |
| 10 | card prompt rules: exact label order preamble → perturbation → `Source:` → `Mean Global prediction:` → `Target:`; turn wrapper `<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n`; `add_special_tokens=False`; no system prompt and no `<|think|>` | same card README, "2. Prompt Format" | 2026-12-21 |
| 11 | card `PREAMBLE`, `build_prompt()`, `top_genes()`, `generate()`, `parse_genes()`, `reconstruct()` — pasted verbatim in `docs/ordering-control.md` §1 | same card README, "Getting Started" code block | 2026-12-21 |
| 12 | card: "Ranks carry meaning: genes listed earlier are predicted to have larger residual changes. Keep the order when passing outputs to the decoder." | same card README, "6. Output Handling" | 2026-12-21 |
| 13 | card: output is "a ranked list of residual differentially expressed genes relative to the mean-shift prediction (`+GENE` / `-GENE`)" | same card README, "Inputs and Outputs" | 2026-12-21 |
| 14 | card fine-tuning dataset list includes **Tahoe-100M**, **SciPlex 3**, **EmeraldBay**, **L1000**, **Parse**, **Dong**, **TISCH2**, **Norman**, **Nadig & Replogle**, **VCC** — i.e. `tahoe` and `k562` control cells sit in the fine-tuning distribution | same card README, "Training Dataset" | 2026-12-21 |
| 15 | technical report §M.1.1 quote "ranked by absolute residual magnitude and interleaved up/down (`+CD274 -MYC`)" | quoted in `docs/fix-candidates.md` §2; original https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf | 2026-12-21 (quoted, not re-fetched) |
| 16 | third-party eval: emitted list is not the prompt reordered, ρ = +0.30; coverage 73% in the first 25 → 14% past rank 400 | `alex00010/cellgemma-measured` README as quoted in `docs/fix-candidates.md` §2 | 2026-12-21 (quoted, not re-fetched) |

## Measured this session (direct counts against the artefacts above)

| # | value | source | date accessed |
|---|---|---|---|
| 17 | `controls_sample.json` = 65,185,883 bytes (the `/raw/` route returns a 133-byte LFS pointer; `/resolve/` serves the file) | https://huggingface.co/google/cellgemma-e4b/resolve/main/controls_sample.json | 2026-12-21 |
| 18 | `controls_sample.json` keys: `tahoe`, `k562`; **100 cells each, 200 total**; per cell `{cell_id, prompt_sentence, expression}` | measured, local JSON parse of #17 | 2026-12-21 |
| 19 | gene universes: `tahoe` 19,720, `k562` 18,238; genes with expression > 0 in cell 0: 7,723 / 6,219 | measured, #17 | 2026-12-21 |
| 20 | every `prompt_sentence` = **1,000** whitespace-separated symbols, all 200 cells | measured, #17 | 2026-12-21 |
| 21 | `prompt_sentence` is non-increasing in expression across its 1,000 symbols, all 200 cells, 0 exceptions | measured, #17 | 2026-12-21 |
| 22 | **`Source:` field = 1,999 tokens**, all 200 cells (1,000 gene tokens + 999 `▁` separator tokens) | measured, tokenizer #23 + #17 | 2026-12-21 |
| 23 | tokenizer loads as `GemmaTokenizer`, `vocab_size 282240` (transformers 5.20.2, tokenizers 0.23.3, CPU) | `AutoTokenizer.from_pretrained("google/cellgemma-e4b")` | 2026-12-21 |
| 24 | **0 multi-token gene symbols out of 200,000** occurrences (200 cells x 1,000) | measured, #23 + #17 | 2026-12-21 |
| 25 | full prompt **4,128 tokens** (tahoe) for all 100 cells; **4,484 tokens** (k562) for all 100 cells, including the `<bos><|turn>user\n…<turn|>\n<|turn>model\n` wrapper | measured, #23 + #17 + #26 + #29 | 2026-12-21 |
| 26 | preamble = 57 tokens; Panobinostat perturbation text = 49 tokens; `Gene knockdown: <MYC kg sentence>` = 405 tokens | measured, #23 | 2026-12-21 |
| 27 | regenerating `Source:` from `expression` via the card's `top_genes()` does **not** reproduce `prompt_sentence`: 1–84 differing symbols per tahoe cell (median 31), 0–187 per k562 cell (median 35); exact match on 0/100 and 1/100 cells | measured, #17 | 2026-12-21 |
| 28 | `kg_sentences.json` = 30,786,275 bytes, **19,881** entries; `MYC` value = 1,781 chars after `.strip()` (81 lines, starting `MYC\nMYC functional EP300`) | https://huggingface.co/google/cellgemma-e4b/resolve/main/kg_sentences.json | 2026-12-21 |
| 29 | `decoders/tahoe/mean_delta_global.json` = 680,602 bytes; covers **0 of 19,720** tahoe genes missing; `decoders/k562/mean_delta_global.json` covers 0 of 18,238 k562 genes missing | https://huggingface.co/google/cellgemma-e4b/resolve/main/decoders/tahoe/mean_delta_global.json and `.../decoders/k562/...` | 2026-12-21 |
| 30 | tokenizing `" ".join(top1000)` gives `['SERPINE1', '▁', 'FNDC3B', '▁', …]` — the gene tokens carry no leading space, the separators are their own tokens | measured, #23 | 2026-12-21 |
| 31 | permutations of cell 0's `Source:` under uniform shuffle (seeds 0–2), reversal, alphabetical, and block-64 shuffle: **all 1,999 tokens**, identical to the ordered field | measured, #23 + #17 | 2026-12-21 |
| 32 | block-64 split of 1,000 symbols → 16 blocks, sizes {64, 40} | measured, plain arithmetic | 2026-12-21 |
| 33 | local box: `torch 2.14.1+cpu`, `numpy 2.2.6`, `transformers 5.20.2`, `tokenizers 0.23.3`; **9.3 GB free** on `/home` (`df -h`) | local shell | 2026-12-21 |
| 34 | KV-cache arithmetic at 12,676 tokens: 35 sliding layers x ~1.0 MiB each (512 tokens x 2(K,V) x 2 heads x 256 x 2 B) ≈ 35 MiB, plus 7 full layers x 4,096 B/token x 12,676 ≈ 363 MB, so **~0.4 GB per sequence as an upper bound** with the 18 KV-shared layers not credited; batch 4 ≈ 1.6 GB | arithmetic from #5 + #6 | 2026-12-21 |

## Run-side facts

| # | value | source | date accessed |
|---|---|---|---|
| 35 | Kaggle CLI **2.2.5** at `~/.local/bin/kaggle`; `kaggle kernels push -h`: "`--accelerator ACC` … (e.g. 'NvidiaTeslaT4' for GPU T4 x2 …)" and "Retired accelerators such as 'NvidiaTeslaP100' are accepted but warn, since the session runs on a replacement instead"; `-t TIMEOUT` in seconds, "The global maximum time will not be exceeded" | `kaggle kernels push -h`, local CLI | 2026-12-21 |
| 36 | `kaggle config view`: `auth_method: ACCESS_TOKEN`, credentials under `~/.kaggle` (username not reproduced here) | `kaggle config view` | 2026-12-21 |
| 37 | transformers latest on PyPI = **5.27.1** | https://pypi.org/pypi/transformers/json | 2026-12-21 |
| 38 | `transformers/models/gemma4/modeling_gemma4.py` exists on `main` (HTTP 200) | https://raw.githubusercontent.com/huggingface/transformers/main/src/transformers/models/gemma4/modeling_gemma4.py | 2026-12-21 |
| 39 | HF search `cellgemma` returns **46** models; none is a `google/*` quant. GGUF: galinilin, tenzro, mradermacher (-GGUF, -i1-GGUF), Akkermansia, Sandeep4235, ggufvault, Omega-Factory-Turbo. MLX: bsisduck (bf16, 4bit), pratikgx (4bit, 8bit), joeynyc (6bit-mixed, 8bit-g32), galinilin (8bit), goodmai (4bit-affine). vLLM NVFP4/MXFP4: IteraCompute | https://huggingface.co/api/models?search=cellgemma&limit=50 | 2026-12-21 |

## Walls encountered (reported as walls, not as absence)

| # | what | what I did | verdict |
|---|---|---|---|
| W1 | Kaggle quota numbers (2x16 GB T4, 30 GB RAM, 12 h/session) | `curl` on https://www.kaggle.com/docs/efficient-gpu-usage returns a **5,765-byte JS shell**; `web-fetch` via nodriver returns 47 chars | **wall, not absence** — marked UNVERIFIED; the check is a rendered browser or an in-session `torch.cuda.get_device_properties(0)` |
| W2 | `/raw/` vs `/resolve/` on HF | `controls_sample.json` via `/raw/` served the 133-byte LFS pointer and json parsing failed | resolved by the `/resolve/` route; not a wall |
| W3 | whether the authors' evaluation perturbation text per cell is obtainable | `controls_sample.json` cell keys are only `{cell_id, prompt_sentence, expression}`; `PREREG.md` records no released split manifest or eval script | **not released** — noted; the field is held fixed across arms so it cannot bias the verdict |
