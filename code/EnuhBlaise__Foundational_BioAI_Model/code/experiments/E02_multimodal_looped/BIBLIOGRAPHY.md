# Bibliography — E02 multimodal budget and looped transformers

Sources for the ideas used here. E01's bibliography
(`../E01_pretext_identity_budget/BIBLIOGRAPHY.md`) covers the pretext-budget
method, count noise, Shapley attribution and shortcut learning; those entries
are not repeated. New entries were checked against publisher, arXiv or
proceedings records on 2026-12-01.

## Multimodal single-cell data

**Stoeckius, M., Hafemeister, C., Stephenson, W., et al. (2017).
Simultaneous epitope and transcriptome measurement in single cells.**
*Nature Methods*, 14, 865–868. doi:10.1038/nmeth.4380

> CITE-seq: antibody-derived tags (ADT) read out surface protein with the
> transcriptome. CLR normalization of ADT (`mmlib/mm_data.py::clr`).

**Mimitou, E. P., Cheng, A., Montalbano, A., et al. (2019). Multiplexed
detection of proteins, transcriptomes, clonotypes and CRISPR perturbations in
single cells.** *Nature Methods*, 16(5), 409–412.
doi:10.1038/s41592-019-0392-0

> ECCITE-seq; source of the real data (PBMC control sample, hashtagged).

**Kim, H. J., Lin, Y., Geddes, T. A., Yang, J. Y. H., & Yang, P. (2020).
CiteFuse enables multi-modal analysis of CITE-seq data.** *Bioinformatics*,
36(14), 4137–4143. doi:10.1093/bioinformatics/btaa282

> Distributes the 500-cell ECCITE-seq subset (`CITEseq_example`) used here.

**Stoeckius, M., Zheng, S., Houck-Loomis, B., et al. (2018). Cell Hashing
with barcoded antibodies enables multiplexing and doublet detection for
single cell genomics.** *Genome Biology*, 19, 224.
doi:10.1186/s13059-018-1603-1

> Hashtag demultiplexing and doublet removal (`scripts/prepare_eccite.py`).

**Mulè, M. P., Martins, A. J., & Tsang, J. S. (2022). Normalizing and
denoising protein expression data from droplet-based single cell
profiling.** *Nature Communications*, 13, 2099.
doi:10.1038/s41467-022-29356-8

> dsb: ADT background = ambient antibody + cell-specific non-specific
> binding measured by isotype controls. Basis of the simulator's background
> model (`mmlib/citeseq_sim.py`).

**Hao, Y., Hao, S., Andersen-Nissen, E., et al. (2021). Integrated analysis
of multimodal single-cell data.** *Cell*, 184(13), 3573–3587.
doi:10.1016/j.cell.2021.04.048

> Weighted-nearest-neighbour integration; the joint labels and the joint PCA
> baseline here are a simple equal-weight version of the same idea.

**Gayoso, A., Steier, Z., Lopez, R., et al. (2021). Joint probabilistic
modeling of single-cell multi-omic data with totalVI.** *Nature Methods*,
18, 272–282. doi:10.1038/s41592-020-01050-x

> Protein background/foreground mixture model; context for the on/off
> protein link and for future count-likelihood objectives.

## Looped (weight-tied, depth-recurrent) transformers

**Dehghani, M., Gouws, S., Vinyals, O., Uszkoreit, J., & Kaiser, Ł. (2019).
Universal Transformers.** *ICLR 2019*. arXiv:1807.03819

> Weight sharing across depth; the origin of the looped design.

**Lan, Z., Chen, M., Goodman, S., Gimpel, K., Sharma, P., & Soricut, R.
(2020). ALBERT: A lite BERT for self-supervised learning of language
representations.** *ICLR 2020*. arXiv:1909.11942

> Cross-layer parameter sharing for parameter efficiency in masked-token
> pretraining (the closest prior use to this study's setting).

**Giannou, A., Rajput, S., Sohn, J., Lee, K., Lee, J. D., & Papailiopoulos,
D. (2023). Looped transformers as programmable computers.** *ICML 2023*.
arXiv:2301.13196

**Yang, L., Lee, K., Nowak, R., & Papailiopoulos, D. (2024). Looped
transformers are better at learning learning algorithms.** *ICLR 2024*.
arXiv:2311.12424

> Input injection `Y_{t+1} = M(Y_t + P)` (`mmlib/models.py`). Reports parity
> with standard transformers on data-fitting tasks at <10 % of the
> parameters.

**Saunshi, N., Dikkala, N., Li, Z., Kumar, S., & Reddi, S. J. (2025).
Reasoning with latent thoughts: on the power of looped transformers.**
*ICLR 2025*. arXiv:2502.17416

> k layers looped L times ≈ kL layers on reasoning tasks; worse perplexity
> than the iso-FLOP model in language modelling. Source of the iso-parameter
> vs iso-compute design and of hypotheses H3a/H3b.

**Geiping, J., McLeish, S., Jain, N., et al. (2025). Scaling up test-time
compute with latent reasoning: a recurrent depth approach.** arXiv:2502.05171

> Recurrent depth at scale; trains with a random number of loops so that more
> loops at test time help. Basis of H3c (no extrapolation without such
> training) and of a future-study item.
