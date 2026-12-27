# PROVENANCE — docs/fix-candidates.md

Rows for every number quoted in `docs/fix-candidates.md`. **All accessed 2026-12-21**
(America/Toronto). Read level is stated where it is not a direct artefact read.

Session method: direct tools only, no subagents (tier nesting disabled for this profile tier).
Artefacts fetched this session: HF API (`/api/models/google/cellgemma-e4b`,
`/api/models/google/gemma-4-E4B`, `/api/models/google/gemma-4-E4B-it`,
`/api/models/google/cellgemma-e4b/tree/main`), `config.json`, `tokenizer.json` (40,629,537 bytes),
arXiv abs + html pages, `api.biorxiv.org`, a bioRxiv PDF, Research Square, `nature.com`,
`api.crossref.org`, and one GitHub raw README. Report-side quotes come from the cached extracted
text of the technical report PDF at `/tmp/cellgemma-report.txt` (717,155 bytes) — the PDF was not
re-downloaded this session.

| # | value | source URL | date accessed |
|---|---|---|---|
| 1 | CellGemma `config.json` `vocab_size = 282240` | https://huggingface.co/google/cellgemma-e4b/raw/main/config.json | 2026-12-21 |
| 2 | `config.json` `vocab_size_per_layer_input = 282240`, `tie_word_embeddings = true`, `model_type = gemma4_text`, 42 layers, hidden 2560, 8 heads, 2 KV heads, head_dim 256, `sliding_window = 512`, `max_position_embeddings = 131072` | https://huggingface.co/google/cellgemma-e4b/raw/main/config.json | 2026-12-21 |
| 3 | `tokenizer.json` = 40,629,537 bytes (the `/raw/` route served a 133-byte LFS pointer; `/resolve/` served the file) | https://huggingface.co/google/cellgemma-e4b/resolve/main/tokenizer.json | 2026-12-21 |
| 4 | `len(model.vocab) = 282240`, ids 0–282239 contiguous, BPE | same as #3 (direct count with a local JSON parse) | 2026-12-21 |
| 5 | 19,721 new gene-symbol rows, ids 262,144–281,864 (contiguous) | same as #3 | 2026-12-21 |
| 6 | 375 `<unused_extra_N>` placeholder rows, ids 281,865–282,239 | same as #3 | 2026-12-21 |
| 7 | 160 gene-like added tokens with id < 262,144 whose id already holds the identical string in the base vocab (e.g. AR, TH, SON, SET, ACE, APP, MAX, HR, GC) | same as #3 | 2026-12-21 |
| 8 | `added_tokens` = 20,279 total; 20,096 have id ≥ 262,144; 183 have id < 262,144 | same as #3 | 2026-12-21 |
| 9 | 262,144 base Gemma 4 vocabulary tokens; 19,881 dedicated gene tokens (stated) | report §M.1.1 (cellgemma-report.pdf, 2026-12-01) https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf | 2026-12-21 |
| 10 | "single-gene knockdowns of all **19,880** protein-coding genes" | report §M.4.1 | 2026-12-21 |
| 11 | "19,881 dedicated single-gene tokens for up to fivefold sequence compression" | report Figure M.1 caption | 2026-12-21 |
| 12 | Gene tokens "initialized randomly following the same normalization strategy as original Gemma 4 tokens"; CD274 decomposes to `CD, 2, 7, 4` under the base tokenizer; genes use 3–4 tokens | report §M.1.1 | 2026-12-21 |
| 13 | Cell sentence = top-K_source = 1,000 genes, ranked descending by expression; rank formulation "invariant to absolute sequencing depth" | report §M.1.1 eq. M.1 | 2026-12-21 |
| 14 | Output = signed alternating residual sequence (+GENE / -GENE), ranked by |δ_res|, interleaved up/down | report §M.1.1 | 2026-12-21 |
| 15 | Stage-2 decoders are per-dataset MLP decoders, asymmetric MSE with overprediction penalty α = 50, trained per dataset and per cell line | report §M.1.2 eq. M.10; model card https://gemma.ai/models/cellgemma/model-card | 2026-12-21 |
| 16 | 13 shipped decoder directories: dong, emeraldbay, hepg2, jurkat, k562, l1000, norman, parse, rpe1, sciplex, tahoe, tisch, vcc | HF file listing https://huggingface.co/api/models/google/cellgemma-e4b/tree/main | 2026-12-21 |
| 17 | "CellGemma is fine-tuned from a Gemma 4 instruction-tuned checkpoint"; all backbone parameters and expanded vocabulary embeddings get full joint gradient updates | report §M.1.2 (Training Setup) | 2026-12-21 |
| 18 | Report prose says "built on Gemma 4 E4B" (no `-it`) in §M.1.2 architecture, Figure M.1, Table A.3 | report §M.1.2; Figure M.1; Table A.3 | 2026-12-21 |
| 19 | Loss = NLL over target tokens with input tokens masked | report §M.1.2 (SFT stage) | 2026-12-21 |
| 20 | Stochastic metadata dropout: fields dropped at p = 0.5 | report §M.1.1 | 2026-12-21 |
| 21 | Ablations in §A.3.2: (i) residual formulation, (ii) STRING KG conditioning, (iii) asymmetric loss of the reconstruction decoder — and no others | report §A.3.2 | 2026-12-21 |
| 22 | CPT = 445.7 M raw cells → 245.1 M emitted examples; SFT = 119.4 M raw cells → 10.7 M emitted examples | report Figure A.1 caption | 2026-12-21 |
| 23 | "more than 564 million single-cell profiles" / "500 billion tokens" | bioRxiv abstract, https://api.biorxiv.org/details/biorxiv/10.64898/2026.12.02.770332 | 2026-12-21 |
| 24 | "the deduplicated census of 15,905 unique perturbations" (perturbations, not cells) | report Figure A.2 caption | 2026-12-21 |
| 25 | Corpus mix 45% CZ CELLxGENE & HCA / 45% scBaseCount / 10% WikiCrow; 717 curated datasets; scBaseCount 24 species, 10 task distributions | report Figure M.1 caption; §M.2.2; §M.4.3 dataset weights | 2026-12-21 |
| 26 | Preprocessing: pseudobulk, library-size normalize, log1p, uppercase HGNC; genes outside the vocabulary tokenized with the base tokenizer | report §M.2.2; model card §3 | 2026-12-21 |
| 27 | "paired with plate-matched vehicle controls to account for technical batch effects and carrier solvent variation"; "batch-matched non-targeting sgRNA controls" | report §M.2.2 | 2026-12-21 |
| 28 | The word "batch" occurs 10 times in the report text; only these two concern experimental batch, none batch correction as a method | local count over /tmp/cellgemma-report.txt | 2026-12-21 |
| 29 | Depth scaling: 5% NR 0.453 (BS 0.395); 100% NR 0.489 (BS 0.426); +0.036 for 20× data; chemical modality 0.477 at 5% vs 0.474 at 100% | report §2.3 / Figure 4 | 2026-12-21 |
| 30 | Breadth: perturbation subsample 0.416 at 5% vs random 0.453; Rhaister 0.429; genetic perturbation subsample 0.441 vs mean-shift 0.457; cell-line subsample 0.448 vs 0.453; clinical gap 0.027 at 5% → 0.045 at 25% | report §2.3 / Figure 4 | 2026-12-21 |
| 31 | Matched compute 6.9×10^19 → 1.3×10^21 FLOPs; 700 / 1,300 / 3,300 / 13,000 steps; batch 256; 16,384-token packing | report §M.3.4 | 2026-12-21 |
| 32 | CellGemma inference cost 9.3×10^12 FLOPs per cell (Table A.3); "Gemma 4, 4B"; 4.5B effective / 8B total params | report Table A.3; §M.1.2 | 2026-12-21 |
| 33 | 7,730,531,370 BF16 params / 15,461,196,006 bytes in the shipped safetensors | https://huggingface.co/api/models/google/cellgemma-e4b (siblings) | 2026-12-21 |
| 34 | `google/gemma-4-E4B`: created 2026-03-02, downloads **367,201**, likes 570; `google/gemma-4-E4B-it`: created 2026-03-02, downloads 3,247,217, likes 2,139, base_model `google/gemma-4-E4B`; `google/cellgemma-e4b`: createdAt 2026-09-27, downloads 32,612, likes 975, `base_model:finetune:google/gemma-4-E4B-it` | https://huggingface.co/api/models/google/gemma-4-E4B ; https://huggingface.co/api/models/google/gemma-4-E4B-it ; https://huggingface.co/api/models/google/cellgemma-e4b | 2026-12-21 |
| 35 | Chronos: "vocabulary size, V_ts, to 4096, including the special tokens (PAD and EOS)"; uniform bins over [c_1 = −15, c_B = +15]; T5 family 20M–710M; 42 datasets | https://arxiv.org/html/2403.07815v3 ; https://arxiv.org/abs/2403.07815 | 2026-12-21 |
| 36 | TEMPO: "four-step patches to a 625-code vocabulary" (FSQ, frozen tokenizer); Qwen3-4B; macro-F1 89.0% activity / 85.0% sleep / 86.0% bearing-fault | https://arxiv.org/abs/2611.04482 | 2026-12-21 |
| 37 | 2511.11622: tokenizer config "primarily governs the representational capacity and stability"; "misaligned tokenization can diminish or even invert the benefits of pretraining"; pretrained models leverage well-designed tokenizers "particularly at smaller vocabulary sizes" | https://arxiv.org/abs/2511.11622 | 2026-12-21 |
| 38 | "Rank or Value?": 2,638 PBMCs, 18,974 genes; 5 folds; 30 paired realizations per depth; thinning 75/50/25/10/5%; at 25% retention value-bin macro-F1 0.857 vs corpus-median rank 0.776; +5.9 points (95% bootstrap CI 5.6–6.3; Holm p < 10⁻⁸); unscaled rank control 0.799; half of the top-128 corpus-median tokens supported by a single UMI vs <1% for plain count ranks; "These results do not compare pretrained transformers" | https://www.researchsquare.com/article/rs-10461235/v1 (abstract) | 2026-12-21 |
| 39 | Nature Methods 2026: 22.2 million cells corpus, 400 models, 6,400 experiments; "single-cell foundation models show no clear data scaling laws"; "tend to plateau … at a fraction of the size of current training corpora" | https://www.nature.com/articles/s41592-026-03120-y (abstract + figure captions; body paywalled) | 2026-12-21 |
| 40 | Batch effects: "current scFMs fail to effectively remove batch effects, with batch signals persisting in pretrained embeddings. Post-hoc batch-centering partially improves alignment"; posted 2025-12-22; DOI 10.64898/2025.12.19.695371 (the 10.1101 prefix returns "no posts found" from the bioRxiv API) | https://www.biorxiv.org/content/biorxiv/early/2025/12/22/2025.12.19.695371.full.pdf (20 pages, 1,849,060 bytes) | 2026-12-21 |
| 41 | 2410.10739 (Samsung Research; 14 Oct 2024): "continuous pre-training of instruction models may lead to catastrophic forgetting of instruction capabilities, a more efficient approach is to continuously pre-train the base model with new data, followed by instruction tuning"; tested on LLaMA 3/3.1 and Qwen 2/2.5 base and instruction models | https://arxiv.org/abs/2410.10739 ; https://arxiv.org/html/2410.10739v1 | 2026-12-21 |
| 42 | 2601.13244 (submitted 19 Jan 2026): base models surpass instruction-tuned variants on the domain-specific MedCalc benchmark; zero-shot CoT GSM8K drops "as high as 32.67% (Llama3-70B)" | https://arxiv.org/abs/2601.13244 | 2026-12-21 |
| 43 | bioRxiv 10.64898/2026.07.06.736700 (posted 2026-07-16): Gemma-4-26B-A4B, CPT from the **instruction-tuned** checkpoint on 8.7B tokens of biological sequence lifts MMLU +13, MBPP pass@1 0.33 → 0.63, BixBench MCC 0.23 → 0.92; TruthfulQA −8.8; vocabulary-expansion ablation < 0.4 pt | https://api.biorxiv.org/details/biorxiv/10.64898/2026.07.06.736700 | 2026-12-21 |
| 44 | alex00010/cellgemma-measured: rank takes 85–91% of variance / cell 1%; rank moves the delta 17–23× more than the baseline percentile; emitted sign right 86.4% vs decoder's own `mean_delta_global` 88.0%; where they differ 31 vs 22 (p = 0.27); gold standard 13/20 always-up vs 11/20 CellGemma (McNemar bound p = 0.50); emitted list ρ = +0.30 vs prompt order; prompt coverage 73% in first 25 → 14% past rank 400; 13 decoders median ρ = +0.013 over 91 pairs, brain max +0.032; two halves of one perturbation ρ = +0.949 | https://raw.githubusercontent.com/alex00010/cellgemma-measured/main/README.md | 2026-12-21 |
| 45 | scContam: PBMC-3k 80.4% and CELLxGENE pancreatic islet 77.0% of cells with pretraining-overlap evidence (fingerprint p < 0.05) vs 0% for AIDA v2 / Tahoe-100M; contaminated cells embed more tightly (permutation p = 0.030, 0.014, <0.002) | https://arxiv.org/abs/2607.20572 | 2026-12-21 |
| 46 | fmaudit: "Within a species, FM embeddings annotated cells as accurately as principal components" | https://www.biorxiv.org/content/10.64898/2026.11.03.763968v1 | 2026-12-21 |
| 47 | Souza & Mehta: careful normalization + linear methods reach SOTA/near-SOTA "including outperforming foundation models on out-of-distribution tasks" | https://arxiv.org/abs/2602.16696 | 2026-12-21 |
| 48 | Sundial: flow-matching pretraining on 1 trillion time points "without discrete tokenization"; Moirai 2.0: decoder-only + single patch + quantile loss, 2× faster / 30× smaller than Moirai 1.0-Large, ablation attributes most gain to the decoder-only backbone | https://arxiv.org/abs/2502.00816 ; https://arxiv.org/abs/2511.11698 | 2026-12-21 |
| 49 | SCMBench: FMs fall short of state-of-the-art domain-specific methods on multi-omics integration | https://www.nature.com/articles/s41467-026-72570-x | 2026-12-21 |
| 50 | UCE loss: "trained using masked binary prediction, where the model distinguishes between genes that were truly expressed … versus genes that had expression equal to 0" | https://virtualcellmodels.cziscience.com/model/uce | 2026-12-21 |
| 51 | CellLM (arXiv 2306.04371) uses divide-and-conquer contrastive learning rather than masked LM — **existence + objective only, no independent evaluation found** | https://arxiv.org/abs/2306.04371 | 2026-12-21 |
| 52 | AuditCell (ChemRxiv) — **existence only**: search hit on chemrxiv.org; `api.crossref.org/works/10.26434/chemrxiv.15013466` returned HTTP 404; body not read | https://chemrxiv.org (search hit) | 2026-12-21 |
| 53 | CellGemma is "strictly non-conversational and cannot be made conversational through prompt engineering" | https://huggingface.co/google/cellgemma-e4b/raw/main/README.md | 2026-12-21 |
| 54 | Gemma 4 technical report citation (arXiv 2607.02770) is the report's reference for the backbone | report §M.1.2 / references | 2026-12-21 |

## Dropped or not repeated

- No benchmark score was quoted for a paper whose body was not read (AuditCell, the ACM systematic
  evaluation, LeakageHunter-SCFM) — existence-only where named.
- No GPU price is quoted: none of the ranked falsifiers requires a rented GPU; the one memory-bound
  step (rank 5) is flagged UNVERIFIED rather than costed.
- No token-count target is asserted for a value-bin vocabulary (rank 4) — the recommended size is a
  proposal, not a measured number.
- No "fix wins" claim is made anywhere: no source in this session shows any of the nine candidates
  beating CellGemma on its own benchmark.
