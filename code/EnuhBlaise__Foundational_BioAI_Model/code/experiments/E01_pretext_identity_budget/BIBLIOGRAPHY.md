# Bibliography — E01 pretext budget

Sources for the ideas used in this experiment. Each entry states what was
taken and where it lands. Entries also present in `docs/BIBLIOGRAPHY.md`
are copied from there. New entries were checked against publisher or
indexing records on 2026-12-01.

## The problem this experiment addresses

**Kedzierska, K. Z., Crawford, L., Amini, A. P., & Lu, A. X. (2025).
Zero-shot evaluation reveals limitations of single-cell foundation models.**
*Genome Biology*, 26, 101. doi:10.1186/s13059-025-03574-x

**Boiarsky, R., Singh, N. M., Buendia, A., Getz, G., & Sontag, D. Deeper
evaluation of a single-cell foundation model.** *Nature Machine
Intelligence*. (preprint: bioRxiv 2023.10.19.563100)

> Both report that pretrained single-cell models often do not beat simple
> baselines, and Boiarsky et al. report that removing pretraining changes
> little. E01 asks *why* from the side of the training signal.

## Designs whose pretext task is measured here

**Cui, H., et al. (2024). scGPT: toward building a foundation model for
single-cell multi-omics using generative AI.** *Nature Methods*, 21,
1470–1480. doi:10.1038/s41592-024-02201-0

> Per-cell value binning. E01 finds that per-cell equal-frequency bins make
> the masked target partly predictable from the cell's own visible-bin
> histogram (notebook 02). → repo `binned` tokenizer; `lib/global_tokenizer.py`.

**Theodoris, C. V., et al. (2023). Transfer learning enables predictions in
network biology.** *Nature*, 618, 616–624. doi:10.1038/s41586-023-06139-9

> Geneformer; rank encoding and the 15 % masking ratio used here.

**Hao, M., et al. (2024). Large-scale foundation model on single-cell
transcriptomics.** *Nature Methods*, 21, 1481–1491.
doi:10.1038/s41592-024-02305-7

> scFoundation; read-depth-aware pretraining (depth given to the model).
> Proposed in "Future studies" as the conditioning alternative to thinning.

**Devlin, J., Chang, M.-W., Lee, K., & Toutanova, K. (2019). BERT:
pre-training of deep bidirectional transformers for language understanding.**
*Proc. NAACL-HLT 2019*, 4171–4186. doi:10.18653/v1/N19-1423

> Masked-token objective; the language analogy in notebook 01.

## Count noise and depth

**Svensson, V. (2020). Droplet scRNA-seq is not zero-inflated.** *Nature
Biotechnology*, 38(2), 147–150. doi:10.1038/s41587-019-0379-5

> Zeros and low counts in UMI data are consistent with count sampling. This
> is why most of the per-gene target is irreducible noise (notebook 01).

**Heimberg, G., Bhatnagar, R., El-Samad, H., & Thomson, M. (2016). Low
dimensionality in gene expression data enables the accurate extraction of
transcriptional programs from shallow sequencing.** *Cell Systems*, 2(4),
239–250. doi:10.1016/j.cels.2016.04.001

> Programs (modules) can be recovered from shallow data because they pool
> many genes. Basis of the module-token intervention (`lib/module_tokenizer.py`)
> and of the explanation for PCA's strength.

**Zhang, M. J., Ntranos, V., & Tse, D. (2020). Determining sequencing depth
in a single-cell RNA-seq experiment.** *Nature Communications*, 11, 774.
doi:10.1038/s41467-020-14482-y

> Information content as a function of depth per cell. Context for the
> `shallow` / `deep` regimes.

**Gerard, D. (2020). Data-based RNA-seq simulations by binomial thinning.**
*BMC Bioinformatics*, 21, 206. doi:10.1186/s12859-020-3450-9

> Binomial thinning preserves the count noise model. → `lib/thinning.py`.

**Brunet, J.-P., Tamayo, P., Golub, T. R., & Mesirov, J. P. (2004).
Metagenes and molecular pattern discovery using matrix factorization.**
*PNAS*, 101(12), 4164–4169. doi:10.1073/pnas.0308531101

> The metagene idea: features as weighted gene groups. → module tokens.

## Measurement tools

**Xu, Y., Zhao, S., Song, J., Stewart, R., & Ermon, S. (2020). A theory of
usable information under computational constraints.** *ICLR 2020*.
arXiv:2002.10689

> Predictive V-information: information that a given predictor family can
> extract. The MLP oracle in `lib/budget.py` estimates exactly this
> (usable information for a fixed MLP family), which is why it is a lower
> bound and why its value grows with data (notebook 01).

**Shapley, L. S. (1953). A value for n-person games.** In *Contributions to
the Theory of Games II* (Annals of Mathematics Studies 28), 307–317.
Princeton University Press.

**Lundberg, S. M., & Lee, S.-I. (2017). A unified approach to interpreting
model predictions.** *Advances in Neural Information Processing Systems 30*.

> Shapley attribution of the loss reduction to depth, batch and type
> (`lib/budget.py::_decompose`).

**Geirhos, R., Jacobsen, J.-H., Michaelis, C., Zemel, R., Brendel, W.,
Bethge, M., & Wichmann, F. A. (2020). Shortcut learning in deep neural
networks.** *Nature Machine Intelligence*, 2, 665–673.
doi:10.1038/s42256-020-00257-z

> Framework for the histogram finding: a decision rule that lowers the
> training loss without the intended competence.

## Data

**10x Genomics. 3k PBMCs from a Healthy Donor (Chromium v1).** Distributed
as the processed object of the Scanpy PBMC3k tutorial in the cellxgene
repository (`example-dataset/pbmc3k.h5ad`).

**Wolf, F. A., Angerer, P., & Theis, F. J. (2018). SCANPY: large-scale
single-cell gene expression data analysis.** *Genome Biology*, 19, 15.
doi:10.1186/s13059-017-1382-0

> Source of the processed PBMC3k object and its Louvain cell-type labels.
