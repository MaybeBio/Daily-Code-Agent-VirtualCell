# PROVENANCE — CellGemma tokenizer audit

Every number below traces to a downloaded file and a command whose output was pasted in
`docs/tokenizer-audit.md`. No number here is from memory.

Notation: "local path" means the file was downloaded to `/tmp/cg/` on 2026-12-21 from the URL given.
Local files are ephemeral; re-download from the URL and check the sha256 to reproduce.

| number | value | source URL | how measured (field / command) | date accessed |
|---|---|---|---|---|
| CellGemma repo revision | `6212145e0131d3744171739ea5232afc6aaa7c76` | `https://huggingface.co/api/models/google/cellgemma-e4b` | JSON field `sha` | 2026-12-21 |
| CellGemma repo siblings | 51 entries | same API URL (`?blobs=true`) | `len(siblings)`; `gated: false`, `private: false` | 2026-12-21 |
| Base repo revision (`google/gemma-4-E4B`) | `11b8250ef59eb3ebc5dae7b21144d7b84f2c06dd` | `https://huggingface.co/api/models/google/gemma-4-E4B` | JSON field `sha` | 2026-12-21 |
| `config.json` bytes | 2,754 | `https://huggingface.co/google/cellgemma-e4b/resolve/main/config.json` | curl `%{size_download}` | 2026-12-21 |
| `tokenizer_config.json` bytes | 822 | `…/google/cellgemma-e4b/resolve/main/tokenizer_config.json` | curl `%{size_download}` | 2026-12-21 |
| `generation_config.json` bytes | 182 | `…/resolve/main/generation_config.json` | curl `%{size_download}` | 2026-12-21 |
| `README.md` (model card) bytes | 28,148 | `…/resolve/main/README.md` | curl `%{size_download}` | 2026-12-21 |
| `tokenizer.json` bytes | 40,629,537 | `…/resolve/main/tokenizer.json` | curl `%{size_download}`; sha256 `5a30584f1062c75d8817ebf2abc46f94293ecd38d0ad2de2b6a8fc9df8879bfe` | 2026-12-21 |
| base `tokenizer.json` bytes | 32,156,872 | `…/google/gemma-4-E4B/resolve/main/tokenizer.json` | curl `%{size_download}`; sha256 `7b512484de7440c449024ae8686cb8dbab12f2cf59bb53aaa89760cd6d86320a` | 2026-12-21 |
| base `config.json` bytes | 5,105 | `…/google/gemma-4-E4B/resolve/main/config.json` | curl `%{size_download}` | 2026-12-21 |
| base `tokenizer_config.json` bytes | 881 | `…/resolve/main/tokenizer_config.json` | curl `%{size_download}` | 2026-12-21 |
| `hgnc_complete_set.txt` bytes | 17,077,322 | `https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt` | curl `%{size_download}`; sha256 `fc4222387a3a348f28f535ceb61155ac4924812ce980af51b7a36c9db09a2165` | 2026-12-21 |
| `withdrawn.txt` bytes | 259,064 | `https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/withdrawn.txt` | curl `%{size_download}` | 2026-12-21 |
| `config.json vocab_size` | **282,240** | CellGemma `config.json` | JSON field `vocab_size` | 2026-12-21 |
| `config.json vocab_size_per_layer_input` | 282,240 | CellGemma `config.json` | JSON field `vocab_size_per_layer_input` | 2026-12-21 |
| base vocab size | **262,144** | `google/gemma-4-E4B` `config.json` | JSON field `text_config.vocab_size` (also `text_config.vocab_size_per_layer_input`) | 2026-12-21 |
| base `model.vocab` length | 262,144 (ids 0–262,143) | base `tokenizer.json` | `len(json['model']['vocab'])` | 2026-12-21 |
| `model.vocab` length (CellGemma) | **282,240** (ids 0–282,239, bijective) | CellGemma `tokenizer.json` | `len(json['model']['vocab'])`, `len(set(vocab.values()))` | 2026-12-21 |
| `model.merges` count | 514,906 | CellGemma `tokenizer.json` | `len(json['model']['merges'])` | 2026-12-21 |
| `added_tokens` total | **20,279** | CellGemma `tokenizer.json` | `len(json['added_tokens'])` | 2026-12-21 |
| added tokens, `special: true` | 23 | CellGemma `tokenizer.json` | `sum(t['special'] for t in added_tokens)` | 2026-12-21 |
| added tokens, gene-symbol entries | **19,881** | CellGemma `tokenizer.json` | `added_tokens` minus `special` minus `^<unused_extra_\d+>$` | 2026-12-21 |
| placeholder tokens `<unused_extra_N>` | **375** (names 0–374, ids 281,865–282,239, contiguous) | CellGemma `tokenizer.json` | regex count; `sorted(nums)==list(range(375))` → True | 2026-12-21 |
| gene tokens with id < 262,144 | **160** | CellGemma `tokenizer.json` | `sum(1 for t in gene if t['id']<262144)` | 2026-12-21 |
| gene tokens with id ≥ 262,144 | **19,721** (contiguous 262,144–281,864) | CellGemma `tokenizer.json` | `sum(1 for t in gene if t['id']>=262144)`; contiguity check → True | 2026-12-21 |
| the 160 already in base vocab, same id | 160 / 160 | base + CellGemma `tokenizer.json` | `base_vocab.get(t['content'])==t['id']` for all 160 | 2026-12-21 |
| high-id gene tokens already in base vocab | 0 | base + CellGemma `tokenizer.json` | `sum(1 for t in high if t['content'] in base_vocab)` | 2026-12-21 |
| ids ≥ 262,144 in `model.vocab` | 20,096 | CellGemma `tokenizer.json` | `sum(1 for i in vocab.values() if i>=262144)` = 19,721 + 375 | 2026-12-21 |
| stated sum 262,144 + 19,881 | 282,025 | — | arithmetic on the two source numbers | 2026-12-21 |
| gap vs `vocab_size` | **215** | — | `282240 − 282025` = `375 − 160` | 2026-12-21 |
| corrected sum 262,144 + 19,721 + 375 | 282,240 | CellGemma `tokenizer.json` | arithmetic; equals `len(model.vocab)` | 2026-12-21 |
| `tokenizer.get_vocab_size()` | 282,240 (with_added_tokens=True also 282,240) | CellGemma `tokenizer.json` | `tokenizers 0.23.3` `Tokenizer.from_file(...).get_vocab_size()` | 2026-12-21 |
| `282240 mod 128` | 0 (`282,240 = 128 × 2205`); `262,144 = 2^18` | — | python arithmetic; alignment *target* unstated → UNVERIFIED | 2026-12-21 |
| gene tokens, uppercase | 19,881 / 19,881 (`s==s.upper()`) | CellGemma `tokenizer.json` | python check; zero lowercase chars | 2026-12-21 |
| gene tokens matching `^[A-Z0-9]+$` | 19,332 | CellGemma `tokenizer.json` | regex count | 2026-12-21 |
| gene tokens containing `-` | 547 | CellGemma `tokenizer.json` | `'-' in s` | 2026-12-21 |
| gene tokens containing `_` | 2 (`GTF2H2C_2`, `C4B_2`) | CellGemma `tokenizer.json` | regex complement | 2026-12-21 |
| duplicate gene-token contents | 0 | CellGemma `tokenizer.json` | `len(list) − len(set)` | 2026-12-21 |
| added-token flags (gene tokens) | lstrip=False, rstrip=False, single_word=False, normalized=True, special=False (19,881/19,881) | CellGemma `tokenizer.json` | `collections.Counter` of the 5 flags | 2026-12-21 |
| `+` token id / `-` token id | 236,862 / 236,772 | CellGemma `tokenizer.json` | `Tokenizer.encode('+TP53').ids == [236862, 278352]`, `encode('-TP53').ids == [236772, 278352]` | 2026-12-21 |
| `TP53` token id | 278,352 | CellGemma `tokenizer.json` | `Tokenizer.encode('TP53').ids == [278352]` | 2026-12-21 |
| `GAPDH` token id | 267,394 | CellGemma `tokenizer.json` | `Tokenizer.encode('GAPDH').ids == [267394]` | 2026-12-21 |
| `CD4` token id | 263,061 | CellGemma `tokenizer.json` | `Tokenizer.encode('CD4').ids == [263061]` | 2026-12-21 |
| `AR` token id | 1,425 | CellGemma `tokenizer.json` | `Tokenizer.encode('AR').ids == [1425]`; same id in base vocab | 2026-12-21 |
| `INS` token id | 27,412 | CellGemma `tokenizer.json` | `Tokenizer.encode('INS').ids == [27412]` | 2026-12-21 |
| `C10ORF105` / `C10orf105` tokenization | 1 id (278,869) / 7 ids | CellGemma `tokenizer.json` | `Tokenizer.encode(...).tokens` | 2026-12-21 |
| HGNC complete-set data rows | 45,633 (45,634 lines incl. header) | `hgnc_complete_set.txt` | `wc -l`; `len(csv.DictReader(...))` | 2026-12-21 |
| HGNC unique `symbol` | 45,633 | `hgnc_complete_set.txt` | `len({r['symbol']})` | 2026-12-21 |
| HGNC protein-coding symbols | **19,302** | `hgnc_complete_set.txt` | `locus_group == 'protein-coding gene'` | 2026-12-21 |
| added tokens matching HGNC protein-coding (case-insensitive) | **19,088** (18,891 exact case + 197 upper-cased) | CellGemma `tokenizer.json` + `hgnc_complete_set.txt` | upper-case join on `symbol` | 2026-12-21 |
| added tokens matching any HGNC `symbol` (case-insensitive) | 19,725 | same | same join, any `locus_group` | 2026-12-21 |
| added tokens, HGNC other locus group exact | 604 | same | `locus_group != protein-coding` at exact case | 2026-12-21 |
| added tokens, HGNC other locus group, case differs | 5 | same | same | 2026-12-21 |
| added tokens, HGNC pseudogene | 18 | same | `locus_group == pseudogene` | 2026-12-21 |
| added tokens, HGNC non-coding RNA | 10 | same | `locus_group == non-coding RNA` | 2026-12-21 |
| added tokens matching only HGNC `prev_symbol` | 149 | same | `prev_symbol` split on `\|` | 2026-12-21 |
| added tokens matching no HGNC record | 7 (`IFNAR2-IL10RB`, `IQCD`, `POLR2J2-UPK3BL1`, `EFNA4-EFNA3`, `MIURF`, `TARP`, `IQCA1`) | same + `withdrawn.txt` | join miss on symbol/alias/prev/name; not in `WITHDRAWN_SYMBOL` | 2026-12-21 |
| HGNC protein-coding symbols missing from tokenizer | **214** (19,302 − 19,088) | same | set difference | 2026-12-21 |
| HGNC `withdrawn.txt` rows | 5,292 | `withdrawn.txt` | `len(csv.DictReader(...))` | 2026-12-21 |
| the 7 tokens as NCBI Gene symbols | 7/7 found (1 hit each) | `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gene&term="<SYM>"[sym]+AND+human[orgn]&retmode=json` | `esearchresult.count == 1` each; control `TP53[sym]` → 1 (GeneID 7157) | 2026-12-21 |
| NCBI identities of the 7 | IFNAR2-IL10RB→readthrough (GeneID 127882475); POLR2J2-UPK3BL1→readthrough (123258400); EFNA4-EFNA3→readthrough (125467750); TARP→"TCR gamma alternate reading frame protein" (445347); IQCD→**DRC10** (115811); MIURF→**LYRM11** (127898561); IQCA1→**DRC11** (79781) | `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gene&id=…&retmode=json` | fields `name`, `description`, `chromosome` | 2026-12-21 |
| stale-symbol check | `DRC10`, `LYRM11`, `DRC11` in HGNC but **not** in added vocab; `IQCD`, `MIURF`, `IQCA1` in added vocab, not in HGNC | CellGemma `tokenizer.json` + `hgnc_complete_set.txt` | membership test printed for all 7 | 2026-12-21 |
| strings differing between base and CellGemma below id 262,144 | 6,228 of 262,144 | both `tokenizer.json` | position-wise comparison `base_id2tok[i] != cellgemma_id2tok[i]` | 2026-12-21 |
| those differences are `<unusedN>` → control/vision tokens | `<ctrlN>` 3,343; `<y_bin_N>` 1,001; `<x_bin_N>` 1,001; `<seg_N>` 512; `<rotation_N>` 360; 1 each `[toxicity=0]`, `<start_of_box>`, `<start_of_mask>`, `<start_of_video>`, `<end_of_video>`, `<start_of_visual_reasoning>`, `<end_of_visual_reasoning>` | both `tokenizer.json` | pattern counter over the 6,228 positions | 2026-12-21 |
| model card vocab wording | "extends the base tokenizer with **20K** human protein-coding gene symbols" | `https://huggingface.co/google/cellgemma-e4b/resolve/main/README.md` line 54 (also line 35 / 334) | grep of the fetched `README.md` | 2026-12-21 |
| software used | `tokenizers 0.23.3`, `transformers 5.20.2`, `huggingface_hub 2.4.0`, python3 | local install | `python3 -c "import …; print(__version__)"`; nothing installed for this audit | 2026-12-21 |

## UNVERIFIED (stated as such, with the field that would settle it)

| item | status | what would settle it |
|---|---|---|
| whether the 375 `<unused_extra_*>` slots have trained embeddings and are used | UNVERIFIED | the embedding matrix in `model-00001-of-00003.safetensors` (`vocab_size_per_layer_input = 282,240` rows) or the training config. Weights excluded by the brief. |
| the alignment target that chose 375 placeholders (why 282,240) | UNVERIFIED | a vocabulary-construction script or training config; only `282,240 % 128 == 0` is observed. No repo file names a target. |
| the exclusion criterion for the 214 missing HGNC protein-coding symbols | UNVERIFIED | the tokenizer-construction script, not published in the HF repo. |
| whether `+`/`-` prefixes were ever trained as fused tokens | UNVERIFIED | probe shows `+GENE` is 2 ids in the released tokenizer; a training-time fusing would need the training config. |
