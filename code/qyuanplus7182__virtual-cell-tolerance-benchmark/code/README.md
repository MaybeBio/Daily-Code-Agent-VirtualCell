# Virtual-Cell Benchmarking & Transplant-Tolerance Intervention Screening

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25472512.svg)](https://doi.org/10.5281/zenodo.25472512)

**A two-day systematic stress test of virtual-cell AI models — with a ground-truth answer key, blind validation, and a complete correction history.**

[中文说明](https://github.com/qyuanplus7182/virtual-cell-tolerance-benchmark/blob/HEAD/README_zh.md) · [Full research report (EN PDF)](https://github.com/qyuanplus7182/virtual-cell-tolerance-benchmark/blob/HEAD/reports/Virtual_Cell_Tolerance_Benchmark_Research_Report_v2_EN.pdf) · [研究报告·中文 (PDF)](https://github.com/qyuanplus7182/virtual-cell-tolerance-benchmark/blob/HEAD/reports/%E8%99%9A%E6%8B%9F%E7%BB%86%E8%83%9E%E8%80%90%E5%8F%97%E7%AD%9B%E9%80%89%E7%A0%94%E7%A9%B6%E6%8A%A5%E5%91%8A_v2.pdf) · [Plain-language explainer (EN PDF)](https://github.com/qyuanplus7182/virtual-cell-tolerance-benchmark/blob/HEAD/reports/Virtual_Cell_Project_Explained_EN.pdf) · [科普版 (中文 PDF)](https://github.com/qyuanplus7182/virtual-cell-tolerance-benchmark/blob/HEAD/reports/%E8%99%9A%E6%8B%9F%E7%BB%86%E8%83%9E%E7%A0%94%E7%A9%B6%E7%A7%91%E6%99%AE%E7%89%88_%E4%B8%AD%E6%96%87.pdf)

---

## What this is

We asked two "virtual cell" AI models (OrbitCell cloud API vs. local CellGemma)
to predict how immune cells respond to cytokines and drugs, then checked every
prediction against real single-cell ground truth (~9.7M PBMC, 90 cytokine
perturbations). What makes this project unusual is that we treat the **model
evaluation itself** as the experiment:

- **Ground-truth scoring** (the answer key): Spearman rank correlation of
  predictions against the Parse HumanCytokineDict across 24 cell types.
- **Blind validation**: the direction-of-tolerance signature built from a US
  cohort was tested against a Korean cohort the model pipelines never saw.
- **A complete correction history**: six of our own conclusions were falsified
  or revised by stricter checks — each correction is documented below.

> **Standing caveat (unresolved — vendor did not respond)**: the primary
> predictor (OrbitCell) is a closed-source cloud model; whether its training
> data include the ground-truth datasets scored against here (e.g., the Parse
> HumanCytokineDict) could not be confirmed — query sent 2026-12-12, no
> response as of 2026-12-16, so it is treated as **unresolved**. Until proven
> otherwise, ground-truth-based scores (e.g., the T1 scorecard) may be
> *in-sample memorization checks* rather than independent generalization
> tests — read them as upper bounds on alignment, not validation. Our own
> mitigation is the cross-cohort blind test (headline #2): the Korean cohort
> was never seen by the model pipelines.

## Headline findings

| # | Finding | Key numbers |
|---|---------|-------------|
| 1 | **One model failed a basic sanity check** | CellGemma predicted IL-10 *inverted* vs. ground truth (−0.21); OrbitCell passed (+0.49). CellGemma retired. |
| 2 | **Tolerance has a cellular recipe** | Tolerant blood = more B/plasma cells + more cytotoxic NK/T cells + fewer alarm-raising monocytes. A "myeloid scavenger program" (core: F13A1/CD163/MERTK/MARCO/EDNRB; 11-gene scoring arm adds HMOX1/IL1R2/CR1/AOAH/CD5L/MRC1) converges across ground truth, clinical literature, and model predictions. |
| 3 | **Rejection is half a numbers game** | In an 88,940-cell labeled cohort, 49% of the rejection-vs-non-rejection difference is *cell-composition* shift, not within-cell expression (earlier 96%-expression pilot was an artifact of failed monocyte staining). |
| 4 | **Senolytic prediction fails — and not for the reason we first thought** | Predictions vs. navitoclax truth: mildly anti-correlated (v2 mapping: −0.066 / −0.112 / −0.087 across the three pairs, n≈2,500). A composition-aware re-scoring (within-compartment deltas + vehicle re-weighting) leaves rho unchanged (Δ ≈ −0.004): composition is **not** the sufficient explanation — the model fails to capture the drugs' *within-cell* transcriptional response itself. The BCL2L1 anchor inversion stands. |
| 5 | **Closed-source cloud backends drift silently** | Same-request repeat is bit-identical (max_diff=0.0), but an unannounced backend update changed main-effect gene amplitudes by ~50% (IFIT3 0.588→0.315) across days. Strong signals survived (IL-10 +0.494→+0.502); weak signals flipped. Version discipline and pre-run positive controls are mandatory. (The next backend stayed bit-identical for six consecutive days, 12-11→12-16.) |
| 6 | **Combination space is non-linear** | Silent singles can be loud in pairs: TGFB1 alone is null but *amplifies* the IFNG attack 2.4×; IL10 alone suppresses the interferon axis and *wins* the IL10+IFNG co-perturbation; IL37 is a blind spot at 24h *and* 72h; the unseen NMN+rapamycin drug-drug combo (SMILES channel) emerges a strong anti-interferonomic phenotype (max \|Δ\| 1.16 at 72h) with no single-drug counterpart. Triple combos exceed the API (vendor: 1–2 actions per query). See [docs/COMBINATION_EXPERIMENTS.md](https://github.com/qyuanplus7182/virtual-cell-tolerance-benchmark/blob/HEAD/docs/COMBINATION_EXPERIMENTS.md). |

## Six self-corrections (all triggered by stricter checks)

| Was | Became | Trigger |
|-----|--------|---------|
| "IL-10 lights up a B-cell tolerance program" | Myeloid scavenger program | ground-truth check across 24 cell types |
| Cross-cohort replication +0.733 (n=27) | +0.307 (n=332) | honest full-gene recomputation |
| "Contrast-type heterogeneity, axes anti-correlate (−0.421)" | All tolerance axes agree (+0.421) — direction-label bug | platform-mapping acceptance audit |
| "IL-27 has a ≥120h tolerance window" | Endpoint attractor artifact, retracted | IFNγ positive control |
| "96% of variance is expression" | 49% composition / 51% expression | clean labeled cohort |
| "Senolytic truth is dominated by post-clearance composition shift" | Composition shift is mild in these cohorts and removing it does not rescue prediction — the within-cell drug response itself is uncaptured | composition-aware re-scoring (within-compartment deltas + vehicle re-weighting) |

## Repository layout

```
├── README.md / README_zh.md      # this file / 中文说明
├── requirements.txt              # dependencies (pip install -r requirements.txt)
├── docs/
│   ├── METHODS.md                # full pipeline + caliber definitions + audit checklist
│   ├── results_master.csv        # single source of truth: every number → product file
│   ├── SENOLYTIC_LESSONS.md      # transferable evaluation-design lessons (senolytic negative result)
│   ├── PLATFORM_LIMITS.md       # hard platform boundaries (actions cap / panel scope / custom-baseline route)
│   ├── DATA_AVAILABILITY.md      # all source data, direct links + MD5s
│   ├── COMPLIANCE.md             # usage statement + per-dataset licensing
│   ├── 数据许可合规调研.md        # dataset licensing survey (CN, full source hunt)
│   ├── W5_reannotation_brief.md  # 8-axis × 88-factor re-annotation brief
│   └── W5_SELFTEST_BLOCK.md      # backend-drift diagnosis (the story)
├── scripts/                      # main pipeline (categorized)
│   ├── 01_真值与打分/            # ground-truth construction & scoring
│   ├── 02_盲测管线/              # blind-screen pipeline (87+1 cytokines)
│   ├── 03_逆推与靶态/            # reverse-engineering / target states
│   ├── 04_模型接口/              # OrbitCell API: client wrapper, trajectory
│   └── 05_验收与杂项/            # QC + PDF/report generators
├── deputy_pipeline/              # batch-execution scripts (collection, scoring, decomposition)
├── results/                      # curated product JSONs/CSVs (incl. 91 factor vectors + combination round A1/A2/B1/B2/D72/E1/E2)
└── reports/                      # full research report + bilingual plain-language explainers
```

> **Counting frames**: the original Parse study describes **90** perturbations; the public dictionary release screened here covers **87**; the **88** re-collected vectors = 87 + TGFβ1; the OrbitCell cytokine catalog carries **91** entries (single cytokines plus a few dual-cytokine combinations). Different counting frames, not inconsistencies.

## Quickstart

```bash
# Python 3.14 required (uses stdlib compression.zstd)
pip install -r requirements.txt   # numpy / scipy / pandas / anndata / h5py / reportlab / pypdf
export ORBITCELL_KEYS="your-key"   # never commit real keys
python deputy_pipeline/download_data.py  # fetch all public source data (see docs/DATA_AVAILABILITY.md)
```

`docs/results_master.csv` records each number with its in-repo artifact path; the original authoring-workstation path of each artifact is preserved per row in the `original_local_path` column (provenance only). Pipeline scripts take their local input/output roots from `VCTB_LOCAL_*` environment variables (see each script's header block).
Key result files to start with: `docs/results_master.csv` (every number, with
its product file), `results/cross_cohort_matrix_v4.json` (cross-cohort matrix,
direction-corrected), `results/senolytic/` (the explained negative result),
`results/il27_trajectory/` (trajectory + positive control).

## Reproducibility discipline (learned the hard way)

1. **Positive control first**: before interpreting any new endpoint/mode, run it
   on a known-answer perturbation (an IFNγ control caught a late-horizon
   attractor artifact that we initially misread as biology).
2. **Determinism has a scope**: same-moment repeats are bit-identical;
   cross-day backend updates are not. Label every number with the backend date.
3. **Never mix vector versions**: re-collect and re-checkpoint before
   re-scoring; determinism is asserted via self-repeat only.
4. **Key hygiene**: keys live in environment variables (`ORBITCELL_KEYS`) or a
   local file; no repository file contains them.

## Data availability

All source data are public (GEO / Zenodo / GitHub). See
[docs/DATA_AVAILABILITY.md](https://github.com/qyuanplus7182/virtual-cell-tolerance-benchmark/blob/HEAD/docs/DATA_AVAILABILITY.md) for direct links,
sizes, and MD5 checksums. `download_data.py` re-fetches everything.

## Data sources and licensing

MITNC-1.0 covers the *code*; datasets carry their own terms. Key points (full
table and usage statement in [docs/COMPLIANCE.md](https://github.com/qyuanplus7182/virtual-cell-tolerance-benchmark/blob/HEAD/docs/COMPLIANCE.md)):
the Parse single-cell dictionary is **CC BY-NC 4.0** (non-commercial use,
cite Oesinghaus et al. 2025, doi:10.64898/2025.12.12.693897); companion
papers for GSE173879 and GSE47755 carry **CC BY-NC-ND** terms (no derivative
redistribution of the articles); all other GEO series are open under NCBI
policy. This project is non-commercial academic research, does not
redistribute raw data, and cites accession + publication for every dataset.

## Disclaimer

This work is a **computational hypothesis generator**. Nothing here is medical
advice; drugs and doses appear only in the context of model predictions. Any
candidate requires wet-lab validation and ethics review.

## Contact & infringement

If you believe any content in this repository infringes your rights —
including intellectual property, licensing, or data-use concerns — please
contact the author **promptly**: open an issue in this repository or reach
**@qyuanplus7182** on GitHub. Verified concerns will be addressed and, where
necessary, content removed or replaced without delay.

**Please contact the author before taking any action.** If you believe your
rights are affected, raise it with the author (**@qyuanplus7182**) first. Taking
action against the author without prior notice would be neither appropriate nor
reasonable, and the author asks to be given the chance to respond and correct.

**Earlier versions are superseded.** Some wording in the release notes and
archived copies of earlier versions (v1.0.0 – v1.2.0) has since been revised.
Those archives were not republished; they are superseded, and the current
`main` branch is the sole authoritative version. Statements, wording and
material found only in superseded versions are the author's past editorial
choices made in the course of research — they do not represent the author's
current intent, are not intended to guide anyone's conduct, and carry no intent
to infringe anyone's rights. Should anything in them nevertheless be of concern,
please notify the author as described above and it will be handled promptly.

## Declaration of generative AI and AI-assisted technologies

Following journal-policy norms — ICMJE ("Chatbots…should not be listed as
authors because they cannot be responsible for the accuracy, integrity, and
originality of the work"; nondisclosure "may be construed as misconduct"),
Springer Nature ("human accountability is non-transferable"), Science, and
the COPE position on AI — **AI systems are not authors**. The sole human
author of this work is **qyuan**, who designed the study, adjudicated every
result, and takes full responsibility for all content.

Tools and roles (names, platforms, timeframe; disclosed per Science's
requirement to name the tool and version):

- **GLM 5.3 Flash** (used 2026-12-10~16):
  *reasoning and analysis assistance* — experiment-design drafts, metric-
  caliber drafting, report-authoring assistance. All work orders, calibers,
  and adjudications were issued and verified by the human author.
- **Hy4-Flash** (used 2026-12-10~16): *code and data-
  processing assistance* — data collection, API batch execution, document
  drafting. Executed from written work orders; outputs were returned verbatim
  for verification (registration ledger: `deputy_pipeline/CHANGES.md`; work
  orders and verbatim outputs are archived in the project logs).

Due to cost constraints and the author's circumstances, this project used a
deliberately minimal model configuration: GLM 5.3 Flash reasoned and issued
work orders; Hy4-Flash executed and reported back verbatim for verification.

**Disclosure statement**: both models were used as *tools* under human
direction and verification; their outputs were checked against public
ground truth wherever the work is scientific. No AI system is listed as an
author or contributor, and no AI-generated material is cited as a primary
source (ICMJE §II.A.4; COPE position 2023-02-13; CRediT taxonomy has no AI
role — AI use is disclosed here, in free text).

Policy sources: [ICMJE — AI use by authors](https://icmje.org/recommendations/browse/artificial-intelligence/ai-use-by-authors.html) ·
[Springer Nature AI policies](https://www.nature.com/nature-portfolio/editorial-policies/ai) ·
[Science policy update on generative AI](https://www.science.org/content/blog-post/change-policy-use-generative-ai-and-large-language-models) ·
[COPE position statement: Authorship and AI tools](https://publicationethics.org/guidance/cope-position/authorship-and-ai-tools)

## Built on OrbitCell

All virtual-cell predictions in this study were produced by **OrbitCell**
(Zhang Cheng et al., 2026), a proprietary closed-weight model accessed via
its public academic API (Lightweight Edition, `api.orbitcell.cn`,
backend-20261210/1211). We comply with the vendor's usage terms: no model was
trained, distilled, or benchmark-aligned using OrbitCell outputs — every
prediction was scored against public ground truth; custom baselines are submitted
through the service's own baseline-upload option
(`scripts/04_模型接口/oc_wire_upload.py`; third parties can use the official SDK).

If you use OrbitCell, cite the vendor's technical report:

```bibtex
@techreport{zhang2026orbitcell,
  title       = {OrbitCell: A Unified Multi-Omics Cellular World Model},
  author      = {Zhang, Cheng and Wen, Shuai and Li, Shihong and Chen, Xiaowei and Chen, Runsheng},
  institution = {Zenodo},
  year        = {2026},
  doi         = {10.5281/zenodo.24947912},
  url         = {https://doi.org/10.5281/zenodo.24947912}
}
```

Note on backend drift (Section "Reproducibility discipline"): the
cross-day drift we quantified was subsequently confirmed by the vendor's own
public announcement of a major Lightweight-Edition optimization (+20–30%
zero-shot gains), deployed during our study window (announcement in the vendor repository: https://github.com/lanbai212/OrbitCell).

## How to cite

A `CITATION.cff` is included — GitHub renders a "Cite this repository"
button from it, and Zenodo reuses it when minting the release DOI. Cite the
sole human author as **qyuan**, and the evaluated model via the OrbitCell
BibTeX above.

**DOI (v1.2.2, latest): [10.5281/zenodo.25472512](https://doi.org/10.5281/zenodo.25472512)** ·
DOI (v1.2.1): [10.5281/zenodo.25394431](https://doi.org/10.5281/zenodo.25394431) ·
DOI (v1.2.0): [10.5281/zenodo.25296641](https://doi.org/10.5281/zenodo.25296641) ·
DOI (v1.1.0): [10.5281/zenodo.25246731](https://doi.org/10.5281/zenodo.25246731) ·
DOI (v1.0.1): [10.5281/zenodo.25101717](https://doi.org/10.5281/zenodo.25101717) ·
DOI (v1.0.0, frozen archive): [10.5281/zenodo.25099178](https://doi.org/10.5281/zenodo.25099178)

## License


MITNC-1.0 (MIT-style permissive terms, excluding Anthropic) — see [LICENSE](https://github.com/qyuanplus7182/virtual-cell-tolerance-benchmark/blob/HEAD/LICENSE).
License of record before 2026-12-21 was MIT; Zenodo archives through v1.2.1 remain MIT as frozen.

Oppose Anthropic — I am willing to do my part, even if it is only the light of a firefly.
