# Awesome Single-Cell Skills [![Awesome](https://awesome.re/badge.svg)](https://awesome.re)

> Agent skills and LLM tools for single-cell omics, from finding a cohort to answering reviewers.

**Start with your data**

- **A study accession** → [Find the dataset](#public-datasets-and-metadata) and [count distinct donors](https://github.com/Khreat0205/awesome-single-cell-skills/blob/HEAD/examples.md#cohort).
- **A count matrix** → [Choose a QC workflow](#rna-analysis-and-quality-control) and [review cell type labels](#cell-type-annotation).
- **A case–control cohort** → [Audit the replicates](https://github.com/Khreat0205/awesome-single-cell-skills/blob/HEAD/examples.md#replicates) and [compare expression or abundance](#condition-comparisons-and-cell-states).
- **A draft manuscript** → [Check the figures](#figures-and-visual-checks) and [organize reviewer requests](#manuscripts-and-peer-review).

[Example prompts · 한국어 가이드](https://github.com/Khreat0205/awesome-single-cell-skills/blob/HEAD/examples.md) · [Suggest a resource](https://github.com/Khreat0205/awesome-single-cell-skills/blob/HEAD/CONTRIBUTING.md)

## Contents

- [Research questions and literature](#research-questions-and-literature)
- [Public datasets and metadata](#public-datasets-and-metadata)
- [RNA analysis and quality control](#rna-analysis-and-quality-control)
- [Cell type annotation](#cell-type-annotation)
- [Condition comparisons and cell states](#condition-comparisons-and-cell-states)
- [Multiomics and spatial analysis](#multiomics-and-spatial-analysis)
- [Figures and visual checks](#figures-and-visual-checks)
- [Manuscripts and peer review](#manuscripts-and-peer-review)
- [LLM tools and benchmarks](#llm-tools-and-benchmarks)
- [MCP servers](#mcp-servers)

**How to use this list** · Each [agent skill](https://agentskills.io/home) links to its original `SKILL.md` file. Read the surrounding folder for scripts, references and dependencies. Follow the source project's setup guide for your agent. Standalone tools, benchmarks and MCP servers are listed separately.

**Review scope** · Links and descriptions checked on 2026-12-16. Inclusion does not imply that a skill has been run or scientifically validated. Check what a tool sends to external services before using sensitive data.

## Research questions and literature

- [Scientific problem selection](https://github.com/anthropics/knowledge-work-plugins/blob/main/bio-research/skills/scientific-problem-selection/SKILL.md) (Anthropic) - Narrow a broad atlas project to a question that the available cohorts could answer.
- [Europe PMC](https://github.com/google-deepmind/science-skills/blob/main/skills/literature_search_europepmc/SKILL.md) (Google DeepMind) - Search open-access studies and retrieve full text to check tissue, assay and cohort definitions.
- [Literature review](https://github.com/K-Dense-AI/scientific-agent-skills/blob/main/skills/literature-review/SKILL.md) (K-Dense) - Plan a search, screen papers against explicit criteria and retain a record of exclusions.
- [Citation management](https://github.com/K-Dense-AI/scientific-agent-skills/blob/main/skills/citation-management/SKILL.md) (K-Dense) - Resolve identifiers, check bibliographic metadata and export BibTeX.

## Public datasets and metadata

Use Discover to locate a collection and Census to query cells. Keep study accessions, sample IDs and donor IDs separate.

- [NCBI Entrez](https://github.com/openai/plugins/blob/main/plugins/life-science-research/skills/ncbi-entrez-skill/SKILL.md) (OpenAI) - Trace a publication to its GEO records and inspect study metadata.
- [CELLxGENE Discover](https://github.com/openai/plugins/blob/main/plugins/life-science-research/skills/cellxgene-skill/SKILL.md) (OpenAI) - Look up collections and dataset descriptions before downloading matrices.
- [CELLxGENE Census](https://github.com/K-Dense-AI/scientific-agent-skills/blob/main/skills/cellxgene-census/SKILL.md) (K-Dense) - Query cell metadata and expression slices from a specified Census release.
- [ENCODE single-cell data](https://github.com/ammawla/encode-toolkit/blob/main/skills/single-cell-encode/SKILL.md) (ENCODE Toolkit) - Find scRNA-seq and scATAC-seq experiments by biosample and assay.
- [Metadata dictionary](https://github.com/wolf5996/agentic-skills/blob/main/reporting-metadata-columns/SKILL.md) (wolf5996) - Document columns in Seurat, SingleCellExperiment or AnnData and flag missing descriptions.

## RNA analysis and quality control

- [AnnData](https://github.com/K-Dense-AI/scientific-agent-skills/blob/main/skills/anndata/SKILL.md) (K-Dense) - Inspect the contents of an H5AD or Zarr object, including layers and observation metadata.
- [FASTQ to counts](https://github.com/openai/plugins/blob/main/plugins/ngs-analysis/skills/ngs-scrna-seq/SKILL.md) (OpenAI) - Choose a counting workflow for single-cell or single-nucleus RNA-seq FASTQs based on assay chemistry, barcode layout and reference files.
- [RNA quality control](https://github.com/anthropics/knowledge-work-plugins/blob/main/bio-research/skills/single-cell-rna-qc/SKILL.md) (Anthropic) - Inspect QC distributions and flag outliers using median absolute deviations in H5AD or 10x H5 data.
- [Single-cell and single-nucleus QC](https://github.com/openai/plugins/blob/main/plugins/ngs-analysis/skills/scrna-seq-qc/SKILL.md) (OpenAI) - Plan per-capture doublet checks with scDblFinder and record why cells were filtered.
- [Scanpy](https://github.com/K-Dense-AI/scientific-agent-skills/blob/main/skills/scanpy/SKILL.md) (K-Dense) - Work from a count matrix through normalization, clustering, embeddings and exploratory marker ranking in Python.
- [Seurat](https://github.com/fotocanvas/singlecell-rnaseq-analysis/blob/main/SKILL.md) (fotocanvas) - Run a checkpointed R workflow with a human review step for cluster labels.
- [Batch integration](https://github.com/omicverse/omicverse-skills/blob/main/src/omicverse_skills/skills/single-cell-batch-integration/SKILL.md) (OmicVerse) - Choose among Harmony, Scanorama, scVI and other methods for preprocessed AnnData.
- [SCLLMManager](https://github.com/omicverse/omicverse-skills/blob/main/src/omicverse_skills/skills/single-cell-foundation-model/SKILL.md) (OmicVerse) - Generate single-cell embeddings with foundation models such as scGPT, Geneformer or UCE. Check the gene identifiers and checkpoint requirements for the selected model.
- [Nextflow](https://github.com/K-Dense-AI/scientific-agent-skills/blob/main/skills/nextflow/SKILL.md) (K-Dense) - Build or troubleshoot a Nextflow DSL2 pipeline for RNA analysis, validate sample sheets and resume failed runs on a cluster.

## Cell type annotation

Keep candidate labels alongside their supporting and conflicting markers. [LLM annotation tools](#llm-tools-and-benchmarks) can provide additional hypotheses.

- [Cluster annotation](https://github.com/omicverse/omicverse-skills/blob/main/src/omicverse_skills/skills/single-cell-annotation/SKILL.md) (OmicVerse) - Choose between CellTypist, SCSA and GPT-based labeling for clustered data.
- [Reference mapping](https://github.com/omicverse/omicverse-skills/blob/main/src/omicverse_skills/skills/reference-label-transfer/SKILL.md) (OmicVerse) - Transfer labels from a reference AnnData object to a query dataset.
- [CellVote](https://github.com/omicverse/omicverse-skills/blob/main/src/omicverse_skills/skills/single-cell-cellvote-consensus/SKILL.md) (OmicVerse) - Reconcile cluster labels from multiple annotators and inspect disagreements.
- [CellMatch](https://github.com/omicverse/omicverse-skills/blob/main/src/omicverse_skills/skills/single-cell-cellmatch-ontology/SKILL.md) (OmicVerse) - Map author labels to candidate Cell Ontology terms and IDs across cohorts. Review ambiguous matches alongside the original labels.
- [MetaTiME](https://github.com/omicverse/omicverse-skills/blob/main/src/omicverse_skills/skills/single-cell-metatime-annotation/SKILL.md) (OmicVerse) - Score pretrained gene programs in a batch-corrected human tumor AnnData object to assign broad and fine-grained cell states.

## Condition comparisons and cell states

**Which question are you asking?** For expression changes within a cell type across replicated conditions, start with pseudobulk. For a shift in cell type proportions, start with differential abundance. For genes that distinguish clusters, see [marker ranking](#rna-analysis-and-quality-control).

- [Pseudobulk differential expression](https://github.com/BioXAGI/Biomini/blob/main/skills/pseudobulk-de/SKILL.md) (Biomini) - Aggregate counts within a cell type and compare conditions across biological replicates with PyDESeq2.
- [Differential abundance](https://github.com/omicverse/omicverse-skills/blob/main/src/omicverse_skills/skills/single-cell-differential-abundance/SKILL.md) (OmicVerse) - Compare relative cell type frequencies with scCODA or local neighborhoods with Milo.
- [Scissor](https://github.com/omicverse/omicverse-skills/blob/main/src/omicverse_skills/skills/scissor-cell-selection/SKILL.md) (OmicVerse) - Use scissor-py to identify single cells whose expression profiles are associated with a phenotype measured in a bulk RNA-seq cohort.
- [Pathway enrichment](https://github.com/K-Dense-AI/scientific-agent-skills/blob/main/skills/pathway-enrichment/SKILL.md) (K-Dense) - Choose over-representation analysis for a selected gene set or preranked GSEA for a full ranked list. Record the gene universe and database version.
- [Gene programs](https://github.com/omicverse/omicverse-skills/blob/main/src/omicverse_skills/skills/single-cell-cnmf-program-discovery/SKILL.md) (OmicVerse) - Use consensus NMF to separate overlapping expression programs and examine their usage across cells.
- [SCENIC](https://github.com/omicverse/omicverse-skills/blob/main/src/omicverse_skills/skills/single-cell-scenic/SKILL.md) (OmicVerse) - Infer candidate regulons from AnnData and score their activity with AUCell. Requires compatible cisTarget resources.
- [Trajectory inference](https://github.com/omicverse/omicverse-skills/blob/main/src/omicverse_skills/skills/single-cell-trajectory-inference/SKILL.md) (OmicVerse) - Select an origin and estimate pseudotime with Slingshot, Palantir or diffusion maps using a processed AnnData object.
- [RNA velocity](https://github.com/K-Dense-AI/scientific-agent-skills/blob/main/skills/scvelo/SKILL.md) (K-Dense) - Inspect spliced and unspliced counts, phase portraits and inferred dynamics.
- [CellRank](https://github.com/omicverse/omicverse-skills/blob/main/src/omicverse_skills/skills/single-cell-cellrank-fate/SKILL.md) (OmicVerse) - Combine velocity and connectivity to estimate fate probabilities for candidate terminal states.
- [LIANA+](https://github.com/omicverse/omicverse-skills/blob/main/src/omicverse_skills/skills/single-cell-liana-communication/SKILL.md) (OmicVerse) - Rank candidate ligand–receptor interactions between annotated populations.

## Multiomics and spatial analysis

- [scvi-tools](https://github.com/anthropics/knowledge-work-plugins/blob/main/bio-research/skills/scvi-tools/SKILL.md) (Anthropic) - Choose a model for CITE-seq (totalVI), chromatin accessibility (PeakVI) or RNA and ATAC integration (MultiVI).
- [Multiomics integration](https://github.com/omicverse/omicverse-skills/blob/main/src/omicverse_skills/skills/single-multiomics/SKILL.md) (OmicVerse) - Explore shared factors with MOFA or align unpaired RNA and ATAC profiles with GLUE.
- [Cross-modal annotation](https://github.com/omicverse/omicverse-skills/blob/main/src/omicverse_skills/skills/cross-modal-celltype-transfer/SKILL.md) (OmicVerse) - Transfer cell type labels across modalities using neighbors in a shared embedding.
- [Spatial transcriptomics](https://github.com/mims-harvard/ToolUniverse/blob/main/skills/tooluniverse-spatial-transcriptomics/SKILL.md) (ToolUniverse) - Explore spatially variable genes and tissue domains in Visium or imaging-based assays.
- [Single2Spatial](https://github.com/omicverse/omicverse-skills/blob/main/src/omicverse_skills/skills/single-to-spatial-mapping/SKILL.md) (OmicVerse) - Map a single-cell reference onto spots and inspect the mapping with marker expression.

## Figures and visual checks

[Try a figure audit](https://github.com/Khreat0205/awesome-single-cell-skills/blob/HEAD/examples.md#figure) · Check that every plotted point can be traced to a source row at the stated unit of analysis.

- [Single-cell plots](https://github.com/omicverse/omicverse-skills/blob/main/src/omicverse_skills/skills/plotting-visualization/SKILL.md) (OmicVerse) - Draw expression dot plots, embeddings and stacked bars from analysis objects.
- [Scientific schematics](https://github.com/K-Dense-AI/scientific-agent-skills/blob/main/skills/scientific-schematics/SKILL.md) (K-Dense) - Draft a workflow diagram or model architecture for a methods figure. Image generation uses an external API via OpenRouter.
- [Nature Figure](https://github.com/lex8777/nature-skill/blob/main/skills/nature-figure/SKILL.md) (lex8777) - Plan the evidence for each panel and assemble a multi-panel figure in R or Python.
- [Publication Chart](https://github.com/Galaxy-Dawn/publication-chart-skill/blob/main/SKILL.md) (Galaxy-Dawn) - Produce a plot and companion results table with pubfig and pubtab.
- [Scientific visualization](https://github.com/K-Dense-AI/scientific-agent-skills/blob/main/skills/scientific-visualization/SKILL.md) (K-Dense) - Check how a Python figure encodes uncertainty, missing values and color contrast.
- [Scientific Figure Suite](https://github.com/enesgul23/scientific-figure-skills/blob/main/codex/skills/scientific-figure-suite/SKILL.md) (enesgul23) - Review existing panels, repair layout problems and prepare exports and alt text.
- [Figure and table audit](https://github.com/scdenney/open-science-skills/blob/main/codex/figure-table-audit/SKILL.md) (Open Science Skills) - Cross-check figure numbers, captions and claims against the manuscript and source tables.

## Manuscripts and peer review

- [Scientific writing](https://github.com/K-Dense-AI/scientific-agent-skills/blob/main/skills/scientific-writing/SKILL.md) (K-Dense) - Draft methods and results while tracking the evidence behind each claim.
- [Citation audit](https://github.com/scdenney/open-science-skills/blob/main/codex/citation-check/SKILL.md) (Open Science Skills) - Compare in-text citations with the bibliography, check DOI matches and flag claims that need stronger source support.
- [Peer review](https://github.com/K-Dense-AI/scientific-agent-skills/blob/main/skills/peer-review/SKILL.md) (K-Dense) - Review a draft for unsupported conclusions and missing methodological detail.
- [Response to reviewers](https://github.com/scdenney/open-science-skills/blob/main/codex/referee-response/SKILL.md) (Open Science Skills) - Break reports into individual requests, order dependent analyses and check response coverage.
- [Replication package](https://github.com/scdenney/open-science-skills/blob/main/codex/replication-package/SKILL.md) (Open Science Skills) - Adapt a social science checklist to connect figures and tables to scripts and data availability statements.

## LLM tools and benchmarks

These projects use or evaluate language models directly. Check provider requirements and costs before submitting data.

- [GPTCelltype](https://github.com/Winnie09/GPTCelltype) - Suggest cluster labels from a marker list or a Seurat marker table using an OpenAI model in R.
- [CASSIA](https://github.com/ElliotXie/CASSIA) - Inspect multi-agent annotation reports for individual clusters in R or Python.
- [mLLMCelltype](https://github.com/cafferychen777/mLLMCelltype) - Compare cell type predictions across language models and identify low-consensus clusters.
- [scChat](https://github.com/li-group/scChat) - Explore a single-cell dataset through a conversation that includes the study context.
- [CellVoyager](https://github.com/zou-group/CellVoyager) - Explore hypotheses in an H5AD dataset and inspect the analysis as a Jupyter notebook. Requires model credentials.
- [TissueAgent](https://github.com/ma-compbio/TissueAgent) - Plan a spatial transcriptomics analysis and trace each step to its output files. Requires a model provider.
- [PaperQA2](https://github.com/Future-House/paper-qa) - Query a collection of papers and follow citations back to the evidence. Default settings use external embedding and language models.
- [scBench](https://github.com/latchbio/scbench) - Evaluate agent answers on single-cell tasks using AnnData snapshots and deterministic graders.

## MCP servers

A Model Context Protocol (MCP) server gives a compatible agent access to tools or data sources. Review its permissions before connecting it.

- [Zotero MCP](https://github.com/54yyyu/zotero-mcp) - Search a reference library and read annotations while checking a manuscript.
- [biodatafinder](https://github.com/fmdelgado/biodatafinder) - Search GEO, ENA and CELLxGENE together and compare accessions and metadata before downloading data.
- [BioContextAI Knowledgebase](https://github.com/biocontext-ai/knowledgebase-mcp) - Resolve gene identifiers and retrieve biological annotations from multiple databases.
- [Scanpy MCP](https://github.com/scmcphub/scanpy-mcp) - Give an agent tools to read single-cell objects, run Scanpy operations and draw plots.
- [Jupyter MCP Server](https://github.com/datalayer/jupyter-mcp-server) - Inspect and edit a live analysis notebook. This server can execute code in the attached kernel.
- [PIASO for Agents](https://github.com/genecell/PIASO-for-agents) - Look up PIASO and COSG documentation and tutorials through a local server.

## Contributing

[Suggest a resource or report a broken link](https://github.com/Khreat0205/awesome-single-cell-skills/blob/HEAD/CONTRIBUTING.md). For broader genomics coverage, see [Awesome Genomic Skills](https://github.com/GoekeLab/awesome-genomic-skills). Each linked resource retains its own license and access terms.
