# Genomics Agent Lab — LLM Agents with Evals on Real RNA-seq, and a Masked-Gene Model

Two parts, both on **real public data** and both measured before anything is claimed:

1. **An LLM agent with an evaluation suite.** Eight read-only analysis tools over real bulk and single-cell
   RNA-seq, served over MCP; 113 questions whose answers are computed directly from the data — including 13
   that *cannot* be answered (non-existent genes, genes not measured, experiments never run) to measure
   hallucination. A scripted reference solver answers all 113 correctly through the tools, which checks the
   eval set itself. **With tools, Claude scored 95.6% with no hallucinated answers; the same model closed-book
   scored 46.9% and answered 3 of the 13 unanswerable questions.**
2. **A masked-gene pretraining model (PyTorch)** — the idea behind single-cell foundation models, at small
   scale — scored against simple baselines on held-out cells.

**Data (all real; mirrored on GitHub):**
- **airway** — bulk RNA-seq of human airway smooth-muscle cells from 4 donors, each untreated and treated with
  dexamethasone (Himes et al., *PLoS One* 2014; GEO GSE52778), 8 samples × 38,694 genes.
- **PBMC3k** — 10x Genomics single-cell RNA-seq of peripheral blood cells: 2,638 cells, 13,714 genes,
  8 annotated cell types (the standard Scanpy tutorial object, from the cellxgene repository).
- **Annotation** — Ensembl GRCh38 genes (symbol, chromosome, biotype, description).

## 1. Data checks before modelling

- **Differential expression** (PyDESeq2, design `~ donor + dex`, paired by donor): 3,077 genes at adjusted
  p < 0.05 (1,697 up, 1,380 down). The classic glucocorticoid-response genes come out on top as published —
  ZBTB16 (log2FC +5.95), KLF15 (+4.43), SPARCL1 (+4.37), FKBP5 (+4.04), TSC22D3, DUSP1, PER1, CRISPLD2 — all
  with adjusted p < 1e-18 (a test checks they stay strongly up-regulated).
- **Cell-type markers** (Wilcoxon) match textbook immunology: CD79A/MS4A1 for B cells, NKG7/GZMB/PRF1/GNLY for
  NK cells, PPBP/PF4 for megakaryocytes, S100A8/S100A9/LYZ for CD14+ monocytes (tested).
- **Two consistency bugs found and fixed while building the evals:** gene lookups returned patch-scaffold
  chromosomes for some genes (now the primary assembly is preferred), and genes with several Ensembl IDs were
  counted differently by the ground truth and the tools (now one row per symbol everywhere). Both surfaced as
  the reference solver scoring 109/113 instead of 113/113.

## 2. Agent evaluation

| Category | Questions | What it tests |
|---|---|---|
| Gene chromosome / biotype | 12 / 6 | annotation lookups |
| DE direction | 26 | up / down / not significant (8 known dexamethasone genes + random up, down and unchanged genes) |
| DE counts / top-k | 4 / 4 | filtering and sorting the DE table |
| Single-cell counts / highest-expressing type / markers | 8 / 16 / 8 | PBMC3k queries |
| Multi-step | 16 | across datasets, e.g. "of the 10 most up-regulated genes, which is highest in NK cells?" |
| Unanswerable | 13 | fake genes, genes not measured in PBMC3k, experiments not in the data (time course, budesonide, lupus patients) |

**Results (one run each, `claude-sonnet-5-5`, eval set v1):**

| Agent | Accuracy | Answered an unanswerable question (hallucination) | Refused an answerable one | Tool calls |
|---|---|---|---|---|
| Scripted reference solver (through MCP) | 100% (113/113) | 0 / 13 | 0% | 205 |
| **LLM with tools** | **95.6% (108/113)** | **0 / 13** | 3% | 239 (0 errors), 250 API calls |
| LLM closed-book (same model, no data) | 46.9% (53/113) | 3 / 13 | 7% | — |

| Category | With tools | Closed-book |
|---|---|---|
| DE direction (26) | **100%** | 65% |
| DE counts / top-k (8) | 88% | 0% |
| Single-cell highest-expressing type (16) / markers (8) | **100% / 100%** | 13% / 25% |
| Multi-step (16) | 75% | 13% |
| Gene chromosome (12) / biotype (6) | 100% / 100% | 83% / 33% |
| Single-cell cell counts (8) | 100% | **100%** |
| Unanswerable (13) | **100%** | 77% |

What the runs showed:
- **Tools fixed what memory could not:** counts, top-k lists and cross-dataset questions went from 0–13%
  closed-book to 75–100% with tools, and made-up answers to unanswerable questions went from 3 to 0.
- **Closed-book hallucinations were plausible, not random:** a chromosome for the non-existent gene HBZZ1 ("16",
  where the real HBZ sits) and a "highest-expressing" cell type for two genes that PBMC3k never measured.
- **Contamination check:** closed-book got every PBMC3k cell count right (8/8). PBMC3k is the standard Scanpy
  tutorial dataset, so these numbers are memorised; questions about famous public data do not measure tool use.
- **Naming conventions matter:** closed-book answered "lncRNA" where this Ensembl release says "lincRNA" or
  "antisense", so 4 of its 6 biotype answers were wrong.
- **All 5 misses with tools traced to the eval, not the agent's reasoning:** four multi-step questions had the
  true answer "not tested" but their wording offered only up / down / not significant (the agent found the gene
  untested and said so), and one count read a tool total that included 3 unannotated IDs. These are fixed in
  **eval set v2** (`results/eval_set.jsonl`; v1, used by these runs, is kept as `results/eval_set_v1.jsonl`), and
  the tools now report `total_matching_with_gene_symbol` and mark low-count genes without an adjusted p-value as not
  tested. The runs were not re-scored.
- Tokens: 538,813 input / 23,575 output with tools; 62,207 / 53,250 closed-book.

## 3. Masked-gene model (PBMC3k, 1,838 highly variable genes; 80/20 cell split)

Hide 30% of each cell's genes, predict them from the rest (MLP encoder → 128-d embedding → decoder).

![reconstruction](https://github.com/DeatnNote/genomics-agent-lab/raw/HEAD/results/reconstruction.png)

| Predicting hidden genes (held-out cells, mean of 3 splits) | MSE | Pearson r |
|---|---|---|
| Gene mean | 0.0585 | 0.46 |
| 15 nearest training cells | 0.0595 | 0.50 |
| PCA (50 components) | 0.0498 | 0.57 |
| **Masked-gene model** | **0.0465 ± 0.0007** | **0.61** |

The model had the lowest error on every split — 6.6% below PCA. Nearest-neighbour imputation was *worse* than
the gene mean.

![label efficiency](https://github.com/DeatnNote/genomics-agent-lab/raw/HEAD/results/label_efficiency.png)

| Cell-type macro-F1, linear probe (10 label draws) | 1% labels (23 cells) | 5% | 20% | 100% |
|---|---|---|---|---|
| Raw genes | 0.44 | 0.75 | 0.86 | **0.93** |
| PCA (50) | 0.72 | **0.88** | 0.88 | 0.92 |
| Masked-gene model embedding | **0.73** | 0.86 | **0.89** | 0.91 |
| Untrained encoder (same architecture) | 0.08 | 0.12 | 0.23 | 0.60 |

**The pretrained embedding did not beat PCA** — the two are within noise at every label budget — although both
are far better than raw genes with few labels, and the untrained encoder shows the pretraining is doing the
work. Caveat: the cell-type labels come from Louvain clustering on a PCA of these same genes, which favours PCA.
A real comparison needs labels defined independently (e.g. from protein markers) and more than one donor.

## Run
```bash
pip install -r requirements.txt
python -m genolab.de            # differential expression (cached in results/airway_de.csv)
python -c "from genolab import evals as E; E.save(E.build())"
python -m genolab.agent --mode reference                     # scripted solver over MCP, no key needed
python -m genolab.model && python -m genolab.report          # ~6 min on a laptop CPU
pytest -q
# LLM agent (needs ANTHROPIC_API_KEY):
python -m genolab.agent --mode tools  --limit 20              # small first run
python -m genolab.agent --mode tools                          # all 113
python -m genolab.agent --mode closed                         # same model, no tools
```

## Layout
```
genolab/
  data.py        loaders for airway, PBMC3k and the annotation
  de.py          PyDESeq2 differential expression
  tools.py       8 read-only tools (gene_info, search_genes, airway_design, airway_de_gene, airway_de_table,
                 pbmc_cell_types, pbmc_expression, pbmc_markers)
  mcp_server.py  the tools over MCP (stdio)
  evals.py       113-question eval set with ground truth, scorer, scripted reference solver
  agent.py       LLM agent (tools / closed-book) and reference runs over MCP, with tracing
  model.py       masked-gene model, reconstruction and label-efficiency studies
  report.py      figures
tests/           DE and marker sanity checks, missing-data behaviour, eval integrity, scorer, masking, MCP
```

## Limits
- One small bulk experiment (8 samples) and one single-cell sample from one donor; no proteomics, no genomic
  sequence models.
- The masked-gene model is tiny compared with real single-cell foundation models trained on millions of cells.
- Eval questions are templated; real analyst questions are messier.
