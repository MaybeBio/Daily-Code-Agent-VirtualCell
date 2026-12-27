

This page explains Stage 1's single-cell foundation layer: how NullPerturbBench isolates pure epithelial populations from two independent breast scRNA-seq atlases, compresses them into patient-level pseudobulk profiles, and establishes the **tumor-intrinsic MHC-I antigen presentation pathway (APP) suppression in ER+ disease** — the biological phenotype that every downstream virtual perturbation engine is ultimately benchmarked against. The logic lives in `code/01_epithelial_app_multiomics.py`, a dependency-light script (numpy/pandas/scipy/statsmodels only, per `requirements.txt`) executed as `python code/01_epithelial_app_multiomics.py`. The third analysis function in this script, `analyze_tcga_scanb_multiomics()`, belongs to bulk-tissue territory and is covered in [TCGA-SCAN-B Multi-Omics Validation](6-tcga-scan-b-multi-omics-validation).

Sources: [requirements.txt](requirements.txt#L1-L10), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L1-L27), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L460-L465)

## Where Stage 1 Sits in the Benchmark

Stage 1 is the only stage that touches raw scRNA-seq counts, and everything downstream consumes its compressed view of the epithelial compartment. Its output contract is deliberately narrow: four artifact files (two pseudobulk CSVs, two stats JSONs) that define *which cells constitute the ER+ tumor epithelium* and *what the APP phenotype looks like at patient resolution*. Stage 2 (Geneformer) and Stage 3 (scTenifoldKnk) re-gate the same cohorts for their perturbation inputs, while Stage 5's consistency diagnostics compare model predictions back to the q-values computed here. Understanding the gating decisions in this stage is therefore prerequisite to interpreting every benchmark number that follows.

```mermaid
flowchart TD
    subgraph IN["Public scRNA-seq Inputs"]
        WU["Wu et al. GSE176078<br/>sparse mtx + curator metadata"]
        PAL["Pal et al. GSE161529<br/>per-sample mtx.gz archives"]
    end
    WU --> LG["Label gate<br/>celltype_major ∈<br/>{Cancer, Normal Epithelial}"]
    PAL --> MG["Molecular dual gate<br/>EPCAM/KRT18/KRT19 &gt; 0<br/>AND PTPRC/CD3D/CD68 = 0"]
    LG --> NORM["Library-size normalize<br/>CP10K + log1p"]
    MG --> NORM
    NORM --> SC["Cell-level APP4 / APP8 scores"]
    SC --> PB["Pseudobulk means<br/>Wu: patient × subtype × celltype<br/>Pal: per-sample"]
    PB --> QC["Cell-count floor filters"]
    QC --> ST["Mann-Whitney U + BH-FDR<br/>Normal vs ER+, ER+ vs TNBC"]
    ST --> OUT["results/stage1/<br/>pseudobulk CSVs + stats JSONs"]
```

Sources: [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L38-L149), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L153-L286)

## The Quantified Phenotype: Gene Panel and APP Composite Scores

The entire biological argument of the manuscript rests on a 21-gene panel (`TARGET_GENES`) that spans the antigen presentation machinery, its master regulators, and the ER/luminal lineage identity genes used as correlation anchors. Two composite scores collapse this panel into interpretable scalars: **APP4** is the mean of the four-gene MHC-I core (`HLA-A`, `B2M`, `TAP1`, `PSMB8`) and **APP8** extends it with `HLA-B/C`, `TAP2`, and `PSMB9`. Both are computed identically at cell level (before pseudobulking) and at pseudobulk level, so the phenotype is measurable at every granularity the pipeline touches.

| Tier | Genes | Functional role |
|---|---|---|
| MHC-I heavy chains | HLA-A, HLA-B, HLA-C | Peptide-presenting surface complexes |
| Light chain | B2M | Obligatory MHC-I assembly partner |
| Peptide processing/export | TAP1, TAP2, PSMB8, PSMB9 | Immunoproteasome + ER transport |
| Master regulators | NLRC5, CIITA | MHC-I / MHC-II transcriptional control |
| IFN-γ signaling | STAT1, IRF1 | Upstream APP inducers |
| ER / luminal identity | ESR1, FOXA1, GATA3 | Lineage anchors for correlation analyses |
| Chromatin regulators | HDAC1/2/3/6 | Candidate pharmacological levers |
| Cytokine signaling | JAK1, JAK2 | IFN pathway signal transduction |
| **Composite** | **APP4** = mean(HLA-A, B2M, TAP1, PSMB8); **APP8** = mean(APP4 ∪ HLA-B, HLA-C, TAP2, PSMB9) | Scalar phenotype per cell / pseudobulk |

Sources: [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L29-L35), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L64-L65)

## Two Cohorts, Two Gating Philosophies

The stage's methodological core is a deliberate redundancy: the same epithelial question is asked twice through orthogonal isolation strategies. The **Wu cohort (GSE176078)** trusts curator-assigned `celltype_major` labels — a label-based gate that inherits the original authors' annotation authority. The **Pal cohort (GSE161529)** ignores precomputed labels entirely and rebuilds epithelial identity from marker arithmetic — a molecular gate that is fully reproducible from raw counts but depends on marker sensitivity. Running both means the headline claim (Normal ≥ ER+ > TNBC ordering of APP4) must survive two different cell-isolation biases, which is what makes it usable as benchmark ground truth later.

```mermaid
flowchart LR
    subgraph G1["Wu: Label Gate"]
        A1["Curator annotation<br/>(pathologist-validated)"] --> A2["Risk: inherits<br/>upstream errors"]
    end
    subgraph G2["Pal: Marker Gate"]
        B1["Positive: EPCAM ∨<br/>KRT18 ∨ KRT19"] --> B2["Negative: PTPRC =<br/>CD3D = CD68 = 0"]
    end
    G1 --> C["Convergent phenotype:<br/>APP4 Normal ≥ ER+ &gt; TNBC"]
    G2 --> C
    C --> D["Credible ground truth<br/>for Stages 2–5"]
```

| Dimension | Wu GSE176078 | Pal GSE161529 |
|---|---|---|
| Gate type | Curator labels (`celltype_major` isin) | Marker boolean: (EPCAM ∨ KRT18 ∨ KRT19) > 0 ∧ zero PTPRC/CD3D/CD68 |
| Sample exclusions | None (metadata already curated) | `-LN` lymph-node metastases, `mER` male samples, `B1` BRCA1 preneoplastic |
| QC layer | Post-hoc ≥20 cells per pseudobulk | Library ≥500 counts; ≥20 cells to process; ≥50 epithelial cells to retain |
| Pseudobulk unit | patient × subtype × celltype | Whole sample (single pseudobulk per sample) |
| Sensitivity analysis | Normal-epithelial minor lineages (Mature Luminal / Luminal Progenitors / Myoepithelial) | Strict luminal gate (KRT18/19 > 0 ∧ zero KRT5/14/ACTA2) |
| Strength | Authoritative, high-confidence annotation | Label-free reproducibility directly from raw counts |
| Weakness | Non-reproducible without trusting original annotations | Marker dropout can admit borderline cells |

Sources: [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L50-L52), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L163-L203)

## Wu Cohort (GSE176078): Label-Gated Pseudobulk Mechanics

The Wu analysis loads the atlas once — metadata CSV, gene/barcode lists, and the sparse count matrix read via `mmread` and transposed to cells × genes CSR form — then applies three operations in sequence. First, the boolean epithelial mask selects barcodes whose `celltype_major` is either `Cancer Epithelial` or `Normal Epithelial`, keeping only the 21 panel columns for the expression matrix. Second, each retained cell is normalized by its own library size to counts-per-10k and log1p-transformed — importantly, normalization happens *before* pseudobulking, so the aggregate is a mean of log-normalized cells rather than a bulk-style sum. Third, cell-level `APP4`/`APP8` means are attached, and the frame is collapsed with `groupby(["patient", "subtype", "celltype"])`, simultaneously recording `n_cells` per compartment.

> [!TIP]
> The pseudobulk minimum of 20 cells (`pb["n_cells"] >= 20`) is applied per (patient, subtype, celltype) key and silently reshapes the test arms: a patient with 15 HER2+ cancer cells disappears from the HER2+ arm entirely. The Mann-Whitney U comparisons at lines 83–84 are therefore run on the *filtered* patient sets — the JSON's `n_patients_*_ge20` counters are the honest group sizes behind every reported p-value.

The statistical block then runs two-sided Mann-Whitney U tests per gene (plus both APP composites) for the two headline contrasts — **Normal vs ER+** and **ER+ vs TNBC** — applying Benjamini-Hochberg FDR across the 23-element test vector within each contrast. HER2+ pseudobulk means are recorded for context but enter no primary test. Beyond the primary comparisons, the function embeds three robustness probes: a normal-lineage stratification (pseudobulking within `Mature Luminal`, `Luminal Progenitors`, and `Myoepithelial` separately to confirm the APP gap is not a luminal-mixture artifact), single-cell Spearman correlations of `ESR1` and `HDAC2` against APP genes within the ER+ cancer cells, and patient-level pseudobulk Spearman correlations across all 20 cancer patients. This triple — between-subtype contrast, within-normal stratification, within-ER+ correlation — is the evidence template the rest of the repository reuses.

Sources: [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L40-L70), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L72-L99), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L101-L135), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L137-L149)

## Pal Cohort (GSE161529): Marker-Gated Molecular Isolation

The Pal analysis reconstructs the cohort sample-by-sample from `*-matrix.mtx.gz` archives, which forces every filtering decision to be explicit in code. Sample identity is parsed from the filename via the regex `^(N|B1|TN|HER2|ER)-(.+)$` and mapped to `Normal` / `TNBC` / `HER2+` / `ER+` labels; lymph-node metastases (`-LN`), male ER samples (`mER*`), and BRCA1 preneoplastic (`B1`) are dropped before any counting occurs, keeping the primary female cohort clean. Per sample, cells below 500 total counts are removed, and the sample is skipped outright if fewer than 20 cells survive — a cheap guard against failed droplet runs.

The molecular gate itself is a two-sided constraint applied on the *raw count* sub-matrix: a cell is epithelial if `EPCAM + KRT18 + KRT19 > 0` **and** its leukocyte markers `PTPRC + CD3D + CD68` sum to exactly zero. This is stricter than a pan-cytokeratin filter because the zero-immune clause actively rejects epithelial-immune doublets rather than diluting them. Samples yielding fewer than 50 gated epithelial cells are discarded; survivors are log-normalized per cell, receive APP4/APP8 scores, and contribute exactly one pseudobulk row (the sample mean) tagged with `n_total_qc` and `n_epithelial`.

> [!TIP]
> Because the immune clause zeroes out doublets asymmetrically, the retained population over-represents "clean" epithelial cells — which is precisely why the script adds a second, stricter **luminal-only branch** (`KRT18/19 > 0` ∧ zero `KRT5/KRT14/ACTA2`) on the same cells. If the APP4 gradient holds in both branches, the result is robust to basal/myoepithelial contamination; if it held only in the loose gate, the difference would be a compartment-composition artifact, not a tumor-intrinsic phenotype.

The Pal statistical block mirrors Wu's structure — Mann-Whitney U for Normal vs ER+ and ER+ vs TNBC per gene, BH-FDR within each contrast — but at the sample level rather than the patient level, and without the ≥20-cell re-filter (the ≥50-cell admission threshold already guarantees stable per-sample means). The strict-luminal sensitivity results are stored under a separate `strict_luminal_sensitivity` key in `pal_epithelial_stats.json`, keeping the primary and sensitivity channels auditable side-by-side.

Sources: [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L171-L211), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L213-L253), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L255-L286)

## QC Thresholds Reference

| Threshold | Value | Applies to | Enforced at |
|---|---|---|---|
| Pseudobulk cell floor (Wu) | ≥ 20 cells per patient × subtype × celltype | Pseudobulk statistics | `pb["n_cells"] >= 20` |
| Library size (Pal) | ≥ 500 total counts per cell | Cell-level QC | `keep_lib = lib >= 500` |
| Sample viability (Pal) | ≥ 20 cells after library filter | Sample admission | `if keep_lib.sum() < 20: continue` |
| Epithelial yield (Pal) | ≥ 50 gated epithelial cells | Sample retention | `if n_epi < 50: continue` |
| Luminal yield (Pal) | ≥ 50 strict-luminal cells | Sensitivity branch only | `if n_lum >= 50` |

Sources: [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L72-L73), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L186-L203), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L215-L216)

## Statistical Framework Summary

| Method | Unit of analysis | Comparisons | Multiple-testing |
|---|---|---|---|
| Mann-Whitney U (two-sided) | Wu pseudobulk profiles | Normal vs ER+; ER+ vs TNBC | BH-FDR within each contrast |
| Mann-Whitney U (two-sided) | Pal sample pseudobulks | Normal vs ER+; ER+ vs TNBC | BH-FDR within each contrast |
| Mann-Whitney U | Wu normal minor lineages vs ER+ cancer pseudobulk | Per lineage stratum | Nominal (sensitivity channel) |
| Spearman ρ | ER+ single cells | ESR1, HDAC2 vs APP genes/STAT1 | Nominal |
| Spearman ρ | Cancer pseudobulks (n = 20) | ESR1 vs APP genes, NLRC5, HDAC2 | Nominal |

The choice of nonparametric rank tests at pseudobulk level is consequential: with single-digit patient counts per arm, normality is unverifiable, so the pipeline never fits parametric distributions in Stage 1. Correlation p-values are reported unadjusted because they serve a different epistemic role — direction and magnitude of the ESR1–APP coupling — rather than hypothesis rejection. The bulk-tissue counterpart that adds immune-purity covariate adjustment (PTPRC, quanTIseq CD8) via OLS lives in `analyze_tcga_scanb_multiomics()` and is dissected in [Immune-Purity Adjusted Regressions](7-immune-purity-adjusted-regressions).

Sources: [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L79-L99), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L119-L135), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L388-L400)

## Output Artifacts and the Downstream Contract

Stage 1 writes everything to `results/stage1/` as declared in its module docstring, and the artifact names are stable identifiers consumed by later stages and the figure generator.

| Artifact | Producing function | Contents |
|---|---|---|
| `wu_epithelial_pseudobulk.csv` | `analyze_wu_epithelial` | Per patient × subtype × celltype: mean panel expression, APP4/APP8, `n_cells` |
| `wu_epithelial_stats.json` | `analyze_wu_epithelial` | Comparisons with BH q-values, lineage sensitivity, cell- and patient-level correlations |
| `pal_epithelial_pseudobulk.csv` | `analyze_pal_epithelial` | Per sample: gene means, group label, `n_total_qc`, `n_epithelial` (luminal branch in stats JSON) |
| `pal_epithelial_stats.json` | `analyze_pal_epithelial` | Comparisons, group counts, `strict_luminal_sensitivity` block |
| `tcga_app_multiomics.csv`, `tcga_app_methylation.csv`, `tcga_scanb_app_stats.json` | `analyze_tcga_scanb_multiomics` | Bulk-tissue multi-omics (see [TCGA-SCAN-B Multi-Omics Validation](6-tcga-scan-b-multi-omics-validation)) |

The contract downstream engines rely on is threefold: (1) the cohort definition — ER+ cancer epithelium as the perturbation substrate; (2) the phenotype direction — APP4 suppressed in ER+ relative to normal, with the ESR1–APP positive coupling as the correlation to reproduce in silico; and (3) the statistical idiom — rank-based tests with BH correction, echoed by the empirical p-value calibration machinery in [Rank-Matched Null Design](12-rank-matched-null-design) and [Empirical P-Value Calibration](13-empirical-p-value-calibration). Full artifact schemas, including Stage 1 columns used by figures, are cataloged in [Output Artifact Reference](21-output-artifact-reference).

Sources: [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L1-L13), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L225-L226), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L385-L386)

## Running Stage 1

The script is a plain sequential entry point: `_require_path()` fail-fasts with a data-accession hint if `data/processed/scrna_wu/.../metadata.csv` is absent, then `__main__` runs `analyze_wu_epithelial()` → `analyze_pal_epithelial()` → `analyze_tcga_scanb_multiomics()` in fixed order, printing one summary line per cohort (cell/sample counts and the headline APP4 p-values) before the `=== Stage 1 Complete ===` sentinel. There is no stochastic component anywhere in this stage — no resampling, no random seeds — so identical inputs produce bit-identical outputs; the determinism policy that governs the stochastic stages is documented separately in [Seeded Determinism & Environment](19-seeded-determinism-and-environment). Required inputs (Wu GSE176078 processed atlas, Pal GSE161529 raw matrices, TCGA/SCAN-B tables) are enumerated under "Public Data & Checkpoint Inputs" in the repository README and in [Public Dataset Acquisition](3-public-dataset-acquisition).

```bash
python code/01_epithelial_app_multiomics.py
```

Sources: [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L452-L465), [README.md](README.md#L32-L56)

## Where to Go Next

Three continuations follow naturally from this page. To see how the same cohorts' bulk-tissue counterpart (methylation, copy number, immune-adjusted regressions) corroborates the APP4 phenotype, continue to [TCGA-SCAN-B Multi-Omics Validation](6-tcga-scan-b-multi-omics-validation) and [Immune-Purity Adjusted Regressions](7-immune-purity-adjusted-regressions). To see how the ER+ epithelial compartment defined here becomes the input to virtual perturbation, proceed to [Geneformer Rank-Value Tokenization](8-geneformer-rank-value-tokenization) and [pcNet Construction & Tensor Denoising](10-pcnet-construction-and-tensor-denoising). For how Stage 1's q-values are later cross-checked against model outputs and empirical screens, see [Inductive-Bias Diagnostics](17-inductive-bias-diagnostics), [LINCS L1000 Signature Parsing](14-lincs-l1000-signature-parsing), and the rendering layer in [Publication Figure Generation](20-publication-figure-generation).
