

This page explains how Stage 4 of NullPerturbBench transforms the public LINCS L1000 Phase II Level 5 MODZ release (GSE70138) into machine-readable empirical ground truth for the benchmark. The parsing logic lives entirely in a single module, `code/04_lincs_crispr_drug_groundtruth.py`, which reads three raw artifacts, extracts an antigen-presentation gene panel from the GCTx matrix, gates signatures into four analytic cohorts (CRISPR knockouts, all-timepoint compounds, 24 h-matched compounds, multi-cell-line panels), and exports both flat CSV rank tables and a consolidated JSON summary that later stages consume. By the end of this page you will understand the exact data contracts, the h5py access patterns, and how parsed signatures feed the virtual-perturbation comparison documented in [Cross-Modal Benchmark Alignment](16-cross-modal-benchmark-alignment).

Sources: [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L2-L18), [README.md](README.md#L19)

## Role in the Benchmark Pipeline

Stage 4 is the bridge between the *virtual* perturbation engines (Stages 2–3: Geneformer and scTenifoldKnk) and *empirical* reality. Stages 2 and 3 produce gene-level shift/displacement vectors from in-silico deletion; Stage 4 produces the real-world counterpart — perturbational expression signatures measured in MCF-7 and related breast cell lines — against which those vectors are scored. The module's docstring enumerates its mandate: 24 h-matched compound enrichment, 6 h vs 24 h kinetic breakdown for nine MCF-7 HDAC inhibitors, direct-landmark (`pr_is_lm=1`) vs inferred gene annotations, formal Mann-Whitney tests for HDAC1/2/3 knockouts against the other 50 CRISPR targets, paralog-expression percentile diagnostics, and cross-modal alignment against both foundation-model and tensor-denoising engines.

Sources: [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L2-L18), [README.md](README.md#L19)

## Input Artifacts & Fail-Fast Guard

The parser depends on exactly three public files placed under `data/raw/mr/`, per the README's accession instructions: the Level 5 GCTx matrix `GSE70138_level5.gctx` (inferred, replicate-collapsed z-score profiles), `gene_info.txt.gz` (probe-to-gene metadata), and `sig_info.txt.gz` (per-signature experimental metadata). Before any parsing occurs, the module executes a guard that raises `SystemExit` with a dataset hint if the GCTx file is absent — a deliberate fail-fast design so the pipeline never produces partially-parsed ground truth from missing data.

| Artifact | Format | Role in parsing |
|---|---|---|
| `GSE70138_level5.gctx` | HDF5 (GCTx) | Expression matrix; rows read from `/0/META/ROW/id`, signature columns from `/0/META/COL/id`, values from `/0/DATA/0/matrix` |
| `gene_info.txt.gz` | TSV | Provides `pr_gene_id` ↔ `pr_gene_symbol` maps plus `pr_is_lm` / `pr_is_bing` landmark flags |
| `sig_info.txt.gz` | TSV | Provides `sig_id`, `cell_id`, `pert_type` (`trt_xpr` / `trt_cp`), `pert_iname`, `pert_itime` for cohort gating |

Sources: [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L26-L33), [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L293-L303), [README.md](README.md#L54)

## Landmark-Aware GCTX Parsing Architecture

The core parsing sequence builds three structures before any cohort logic runs. First, the gene-info TSV is converted into bidirectional `id2sym` / `sym2id` dictionaries and a `lm_status` registry recording `pr_is_lm` and `pr_is_bing` for each of the 15 **key genes** (the 8-gene and 4-gene antigen-presentation panels plus NLRC5, CIITA, STAT1, IRF1, ESR1, HDAC1, HDAC2, HDAC3). Second, the GCTx file is opened with h5py; row IDs (integer gene IDs) are mapped to symbols, column IDs (signature IDs) to positional indices, and an `avail_keys` list filters the requested genes down to those actually present in the matrix. Third, a dense `sig_id × gene` sub-matrix is sliced out of the HDF5 dataset in one vectorized operation, and two composite scores are appended: **APP4** (mean of HLA-A, B2M, TAP1, PSMB8) and **APP8** (mean of the full 8-gene HLA class-I panel). All downstream aggregations operate on this in-memory sub-matrix rather than re-touching the HDF5 store.

```mermaid
flowchart TD
    subgraph RAW["Raw artifacts — data/raw/mr/"]
        GCTX["GSE70138_level5.gctx<br/>(h5py GCTx store)"]
        GI["gene_info.txt.gz<br/>id↔symbol, pr_is_lm/bing"]
        SIG["sig_info.txt.gz<br/>sig/cell/pert metadata"]
    end
    subgraph CORE["Parsing core"]
        MAPS["Bidirectional ID↔symbol maps<br/>+ lm_status registry"]
        KEYSEL["avail_keys row selection<br/>(15 key genes ∩ matrix rows)"]
        DENSE["Dense sub-matrix<br/>mat[:, r_idx_sorted]"]
        APP["APP4 / APP8 composites"]
        GATE["Cohort gating on<br/>cell_id · pert_type · pert_itime"]
    end
    subgraph OUT["results/stage4_lincs/"]
        B1["CRISPR 53-KO rank CSV"]
        B2["1,760-drug + 24 h CSVs"]
        B3["7-cell-line CSV"]
        B4["Genome-wide profiles<br/>→ cross-modal JSON"]
    end
    GI --> MAPS --> KEYSEL
    GCTX --> KEYSEL --> DENSE --> APP --> GATE
    SIG --> GATE
    GATE --> B1 & B2 & B3 & B4
```

To read the diagram: solid arrows are data dependencies; the parsing core runs once per execution and the four output nodes correspond to the four analytic branches described below. Note that `avail_keys` (not the hard-coded gene lists) is what feeds every downstream `groupby`, so a missing probe degrades gracefully instead of raising a `KeyError`.

> [!TIP]
> In this module's h5py access convention, axis 0 of `/0/DATA/0/matrix` enumerates *signatures* and axis 1 enumerates *genes*: the key-panel extraction slices axis 1 (`mat[:, r_idx_sorted]`, line 74), while genome-wide profile extraction fancy-indexes axis 0 (`mat[c_idx, :].mean(axis=0)`, lines 95 and 106). Recognizing this orientation is essential if you extend the parser to additional genes or drugs.

Sources: [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L35-L47), [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L51-L77)

## Cohort Gating: Four Parsing Branches

Once the key sub-matrix exists, `sig_info` metadata drives signature selection into four mutually documented branches. The gating predicates are deliberately simple string/equality filters on LINCS metadata fields, which keeps the parse auditable against the original GEO descriptor.

| Branch | `cell_id` filter | `pert_type` | Time handling | Primary output |
|---|---|---|---|---|
| 1 — CRISPR KOs | `str.startswith("MCF7")` (captures Cas9 sublines MCF7.101/MCF7.311, 96 h) | `trt_xpr` | fixed 96 h | `mcf7_crispr_53_app.csv` |
| 2A — compounds (all) | `== "MCF7"` | `trt_cp` | all `pert_itime` | `mcf7_compounds_1760_app.csv` |
| 2B — compounds (matched) | inherited from 2A | `trt_cp` | `pert_itime == "24 h"` | `mcf7_compounds_24h_app.csv` |
| 3 — breast cell-line panel | ∈ {MCF7, HME1, MCF10A, BT20, HS578T, MDAMB231, SKBR3} | `trt_cp` | all | `breast_celllines_hdaci_jaki_app.csv` |

A fifth, implicit branch extracts *genome-wide* profiles (not just the 15-key panel) for a subset of CRISPR targets and twelve focal drugs; these are held in memory for cross-modal scoring rather than exported as standalone CSVs.

Sources: [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L79-L87), [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L98), [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L156-L157), [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L184-L185)

## Branch 1 — CRISPR KO Rank Table and Formal Statistics

The CRISPR branch aggregates per-knockout signatures by `pert_iname` (the knocked-out gene), computes the panel mean per KO, and ranks all 53 targets by descending APP4 (`rank_APP4`) plus a secondary PSMB8-only rank (`rank_PSMB8`). Statistical rigor is added on top of the table: a one-sided-greater and two-sided Mann-Whitney U test compares the HDAC1/2/3 KO triplet against the remaining 50 KOs across nine columns (APP4, HLA-A, B2M, TAP1, PSMB8, STAT1, HDAC1/2/3), storing means/median/SD of the reference group and both p-values per column. A separate **paralog diagnostics** block then evaluates each HDAC KO row gene-by-gene against the other-50 background distribution, recording the raw value (`z`), its percentile (`pct_vs_other50`), and a relative z-score (`sd_vs_other50`) — this is what substantiates claims about compensatory paralog expression in [CRISPR & Compound Screen Matching](15-crispr-and-compound-screen-matching).

Sources: [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L79-L87), [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L108-L135)

## Branch 2 — Dual-Resolution Compound Parsing

Compound parsing deliberately produces *two* resolutions of the same screen. The **all-timepoint** resolution groups every MCF-7 `trt_cp` signature by compound, aggregating each gene with paired `mean`/`count` (the count survives as `n_sigs`, an implicit replicate-confidence signal), annotates each compound with a therapeutic class from the `DRUG_CLASSES` map (HDACi, JAKi, DNMTi, SERM/SERD; everything else falls to `"Other"`), ranks by APP4, and computes a percentile rank. Mann-Whitney tests contrast HDACi vs Other classes at this resolution. The **24 h-matched** resolution re-filters the same in-memory frame on `pert_itime == "24 h"` and repeats the aggregation — this exists because the wet-lab RT-qPCR benchmark was measured at 24 h, so the matched subset removes timepoint confounding. Finally, a **kinetics** block walks every HDACi and JAKi compound, grouping its signatures by timepoint and recording `n_sigs`, `APP4_mean`, and `STAT1_mean` per time bucket — yielding the 6 h vs 24 h trajectory for all nine MCF-7 HDAC inhibitors including trichostatin-a.

```mermaid
flowchart TD
    CPK["cp_k: MCF-7 trt_cp signatures<br/>(sig_id × key genes + APP4/APP8 + pert_itime)"]
    CPK --> ALL["Group by pert_iname (ALL timepoints)<br/>mean + count per gene"]
    CPK --> T24["Filter pert_itime == '24 h'<br/>then group by pert_iname"]
    ALL --> CLS["drug_class annotation<br/>rank_APP4 · pct_APP4"]
    T24 --> CLS24["drug_class annotation<br/>rank_APP4_24h · n_sigs_24h"]
    CLS --> MW1["Mann-Whitney:<br/>HDACi vs Other (1-sided + 2-sided)"]
    CLS24 --> MW2["Mann-Whitney:<br/>HDACi vs Other @ 24 h"]
    ALL --> KIN["Kinetics: per HDACi/JAKi drug × timepoint<br/>n_sigs · APP4_mean · STAT1_mean"]
    CLS --> O1["mcf7_compounds_1760_app.csv"]
    CLS24 --> O2["mcf7_compounds_24h_app.csv"]
    KIN --> O3["summary JSON: hdaci_jaki_timepoint_kinetics"]
```

Prerequisite for reading the diagram: `cp_k` is the dense key sub-matrix restricted to MCF-7 compound signatures and enriched with `pert_iname`/`pert_itime` columns from `sig_info`; every node downstream is a pure pandas transformation on that frame, so the two resolutions provably share identical input — differences in their rankings are attributable purely to the timepoint filter.

Sources: [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L39-L47), [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L137-L148), [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L150-L181)

## Branch 3 — Multi-Cell-Line HDACi / JAKi / DNMTi Matrix

The third branch widens the cell-line aperture from MCF-7 alone to seven breast-lineage lines (MCF7, HME1, MCF10A, BT20, HS578T, MDAMB231, SKBR3). Signatures are tagged with `drug_class`; rows mapping to `"Other"` are discarded, and the remainder is triple-grouped by `drug_class × pert_iname × cell_id`, averaging the four APP4 constituent genes plus the APP4, APP8, and STAT1 columns. The result is a compact class-level pharmacology matrix showing whether antigen-presentation activation by HDAC inhibitors (vs JAK or DNMT inhibitors) generalizes beyond the ER-positive MCF-7 context.

Sources: [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L183-L193)

## Genome-Wide Profile Extraction for Cross-Modal Alignment

The 15-key panel is sufficient for ranking, but cross-modal benchmarking needs *whole-transcriptome* vectors. For eight CRISPR targets (HDAC1/2/3 plus AKT1, PIK3CA, TP53, MYC, EGFR) and twelve focal drugs, the parser collects the matching `sig_id`s, gathers their full matrix rows from the HDF5 store, and averages them into a `gene-symbol → mean z-score` Series (`crispr_full`, `drug_full`). These in-memory vectors are then scored against Stage 2 and Stage 3 artifacts loaded from `results/stage2_geneformer/` and `results/stage3_sctenifold/` (`gf_del_*_gene_shifts.csv`, `st_del_*_gene_shifts.csv`). Scoring is asymmetric by design: for CRISPR ground truth vs engine output, both an **absolute-value Spearman ρ** (magnitude concordance), a **signed ρ** (directional concordance), and a **top-100 recall** (overlap of the 100 largest-magnitude genes) are computed; drug profiles are additionally correlated against each HDAC paralogue KO and against the combined HDAC1+HDAC2+HDAC3 ("combo3") engine shifts. All metrics accumulate into a nested `alignment` dict that lands in the final JSON.

```mermaid
flowchart LR
    subgraph LINCS["Stage 4 genome-wide vectors"]
        CR["crispr_full[tg]<br/>mean over KO sig_ids"]
        DR["drug_full[dg]<br/>mean over drug sig_ids"]
    end
    subgraph ENG["Engine artifacts (Stages 2–3)"]
        GF["gf_del_tg_gene_shifts.csv<br/>→ mean_shift"]
        ST["st_del_tg_gene_shifts.csv<br/>→ displacement"]
        COMBO["combo3: HDAC1+2+3<br/>combined shifts"]
    end
    CR -- "Spearman ρ_abs · ρ_signed<br/>top-100 recall" --> GF
    CR -- "Spearman ρ_abs · ρ_signed<br/>top-100 recall" --> ST
    DR -- "ρ vs each HDAC KO" --> CR
    DR -- "ρ_abs vs combo3" --> GF
    DR -- "ρ_abs vs combo3" --> ST
```

Reading the diagram: heavy-edge labels name the metric computed on the intersection of shared genes between the two vectors; `alignment[f"CRISPR_{tg}"]` and `alignment[f"Drug_{dg}"]` keys in the JSON mirror the two left-hand nodes. If a Stage 2 or Stage 3 artifact file is absent (`os.path.exists` guard), its metrics are silently omitted rather than crashing the parse — Stage 4 tolerates partial upstream runs.

> [!TIP]
> The absolute-vs-signed ρ split is the module's core diagnostic pattern: engines whose shift vectors track perturbation *magnitude* but not *direction* score high on `*_abs_rho` and near zero on `*_signed_rho`. This asymmetry is exactly what Stage 5's inductive-bias diagnostics analyze, so preserve both metrics if you modify the alignment code.

Sources: [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L89-L106), [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L195-L253)

## Output Artifacts & Summary Schema

Stage 4 writes five artifacts under `results/stage4_lincs/`. Four are flat CSVs (one per branch) and one is the consolidated JSON that later stages treat as the canonical ground-truth record. The JSON's top-level keys directly mirror the parsing branches, plus a `landmark_status` block that preserves the `pr_is_lm`/`pr_is_bing` flags for every key gene — making the direct-landmark vs inferred-probe distinction auditable after the fact.

| Artifact | Producer | Content highlights |
|---|---|---|
| `mcf7_crispr_53_app.csv` | Branch 1 | Per-KO gene means, APP4/APP8, `rank_APP4`, `rank_PSMB8` |
| `mcf7_compounds_1760_app.csv` | Branch 2A | Per-compound means, `n_sigs`, `drug_class`, `rank_APP4`, `pct_APP4` |
| `mcf7_compounds_24h_app.csv` | Branch 2B | 24 h-matched means, `n_sigs_24h`, `rank_APP4_24h` |
| `breast_celllines_hdaci_jaki_app.csv` | Branch 3 | Class × drug × cell-line mean matrix (7 lines) |
| `cross_modal_benchmark_summary.json` | All + alignment | Cohort sizes, HDACi/JAKi statistics, kinetics, landmark flags, CRISPR vs other-50 tests, paralog diagnostics, `cross_modal_alignment` |

Console output at the end of `main()` prints a three-line digest (all-timepoint, 24 h-matched, CRISPR vs other-50 p-values) for quick verification after a run. The downstream interpretation of the `cross_modal_alignment` block — how these ρ and recall values are adjudicated against the null-calibrated engine scores — is covered in [Cross-Modal Benchmark Alignment](16-cross-modal-benchmark-alignment), and figure/table rendering of these artifacts in [Publication Figure Generation](20-publication-figure-generation).

Sources: [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L12-L18), [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L255-L289)

## Position in the Catalog & Reading Path

This page sits inside the *Empirical Ground Truth* subgroup of the Deep Dive. A coherent reading path is: understand how engine scores are calibrated against matched nulls in [Empirical P-Value Calibration](13-empirical-p-value-calibration) and [Rank-Matched Null Design](12-rank-matched-null-design) → this page, to see how the *real* perturbation signatures are parsed from GSE70138 → [CRISPR & Compound Screen Matching](15-crispr-and-compound-screen-matching), which covers how KO targets and compounds are matched to benchmark questions → [Cross-Modal Benchmark Alignment](16-cross-modal-benchmark-alignment), which formalizes the alignment statistics introduced above → [Inductive-Bias Diagnostics](17-inductive-bias-diagnostics) and [Output Artifact Reference](21-output-artifact-reference) for downstream consumption.
