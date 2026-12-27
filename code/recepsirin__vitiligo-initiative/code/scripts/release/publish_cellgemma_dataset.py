#!/usr/bin/env python3
"""Build and publish the Vitiligo CellGemma Benchmark dataset to Hugging Face.

Produces clean, Dataset-Viewer-compatible JSONL splits — led by a unified `default`
(`all_benchmark_runs`, 220+ rows spanning 8 of 13 pretrained CellGemma decoders)
followed by per-stage splits — and a comprehensive Dataset Card.

Usage:
    python scripts/release/publish_cellgemma_dataset.py              # build local folder only
    python scripts/release/publish_cellgemma_dataset.py --upload     # build and push to HF Hub
"""

from __future__ import annotations

import argparse
import json
import shutil
from pathlib import Path
from typing import Any

from vitiligo.cellgemma.decoder import classify_sign_collapse

ROOT = Path(__file__).resolve().parent.parent.parent
CACHE_DIR = ROOT / "data" / "cache" / "cellgemma" / "predictions"
GATE1_JSON = ROOT / "exports" / "cellgemma_gate1_benchmark.json"
GATE2_JSON = ROOT / "exports" / "cellgemma_immune_benchmark.json"
CURE_JSON = ROOT / "exports" / "cellgemma_cure_pathway_screen.json"
ROBUST_JSON = ROOT / "exports" / "cellgemma_robustness_validation.json"
MULTI_JSON = ROOT / "exports" / "cellgemma_multidecoder_benchmark.json"
IMMUNOME_JSON = ROOT / "exports" / "cellgemma_immunome_atlas.json"
NOISE_CEILING_JSON = ROOT / "docs" / "cellgemma-noise-ceiling-audit.json"
OUT_DIR = ROOT / "exports" / "hf_cellgemma_benchmark"
DEFAULT_REPO_ID = "vitiligo-initiative/vitiligo-cellgemma-benchmark"


def _write_jsonl(path: Path, rows: list[dict[str, Any]]) -> None:
    lines = [json.dumps(row, ensure_ascii=False) for row in rows]
    path.write_text("\n".join(lines) + ("\n" if lines else ""), encoding="utf-8")


def _norm_pert_key(name: str) -> str:
    s = name.strip()
    for prefix in ("CYTOKINE:", "KD:", "CLINICAL:"):
        if s.upper().startswith(prefix):
            s = s[len(prefix) :]
    return s.strip().lower()


def _load_sign_collapse_index() -> tuple[
    dict[str, dict[str, Any]], dict[tuple[str, str, str, int], dict[str, Any]]
]:
    """Index Stage-1 sign-collapse QC verdicts from local cached predictions."""
    by_key: dict[str, dict[str, Any]] = {}
    by_tuple: dict[tuple[str, str, str, int], dict[str, Any]] = {}
    if not CACHE_DIR.is_dir():
        return by_key, by_tuple
    for path in sorted(CACHE_DIR.glob("*.json")):
        rec = json.loads(path.read_text(encoding="utf-8"))
        qc = classify_sign_collapse(str(rec.get("raw_text", "")))
        ck = str(rec.get("cache_key", ""))
        if ck:
            by_key[ck] = qc
        tup = (
            str(rec.get("dataset", "")).lower(),
            str(rec.get("baseline_id", "")).lower(),
            _norm_pert_key(str(rec.get("perturbation_name", ""))),
            int(rec.get("seed", 42)),
        )
        by_tuple[tup] = qc
    return by_key, by_tuple


def _build_dataset_card(counts: dict[str, int]) -> str:
    n_all = counts["all_benchmark_runs"]
    return f"""---
license: apache-2.0
language:
  - en
pretty_name: Vitiligo CellGemma 8-Decoder Perturbation Benchmark & Atlas
tags:
  - biology
  - single-cell
  - transcriptomics
  - perturbation-prediction
  - gene-expression
  - cellgemma
  - gemma4
  - vitiligo
  - autoimmune
  - immunology
  - dermatology
  - cytokines
  - crispr
  - drug-repurposing
  - benchmark
  - open-science
  - medical
task_categories:
  - tabular-classification
  - other
size_categories:
  - n<1K
configs:
  - config_name: default
    data_files:
      - split: test
        path: data/all_benchmark_runs.jsonl
  - config_name: gate1_gse272551_ground_truth
    data_files:
      - split: test
        path: data/gate1_gse272551.jsonl
  - config_name: gate1_small_molecules
    data_files:
      - split: test
        path: data/gate1_small_molecules.jsonl
  - config_name: gate2_pbmc_cytokines
    data_files:
      - split: test
        path: data/gate2_pbmc_cytokines.jsonl
  - config_name: gate2_jurkat_crispri
    data_files:
      - split: test
        path: data/gate2_jurkat_crispri.jsonl
  - config_name: cure_escape_drivers
    data_files:
      - split: test
        path: data/cure_escape_drivers.jsonl
  - config_name: cure_combinatorial_rescues
    data_files:
      - split: test
        path: data/cure_combinatorial_rescues.jsonl
  - config_name: cure_pv_reprogramming
    data_files:
      - split: test
        path: data/cure_pv_reprogramming.jsonl
  - config_name: robustness_multiseed_arms
    data_files:
      - split: test
        path: data/robustness_multiseed_arms.jsonl
  - config_name: robustness_multiseed_runs
    data_files:
      - split: test
        path: data/robustness_multiseed_runs.jsonl
  - config_name: multidecoder_small_molecules
    data_files:
      - split: test
        path: data/multidecoder_small_molecules.jsonl
  - config_name: multidecoder_dong_calibration
    data_files:
      - split: test
        path: data/multidecoder_dong_calibration.jsonl
  - config_name: multidecoder_dong_multiseed_runs
    data_files:
      - split: test
        path: data/multidecoder_dong_multiseed_runs.jsonl
  - config_name: multidecoder_tisch_clinical
    data_files:
      - split: test
        path: data/multidecoder_tisch_clinical.jsonl
  - config_name: immunome_lineage_atlas
    data_files:
      - split: test
        path: data/immunome_lineage_atlas.jsonl
  - config_name: immunome_donor_priming
    data_files:
      - split: test
        path: data/immunome_donor_priming.jsonl
  - config_name: noise_ceiling_cohorts
    data_files:
      - split: test
        path: data/noise_ceiling_cohorts.jsonl
  - config_name: noise_ceiling_gate3a
    data_files:
      - split: test
        path: data/noise_ceiling_gate3a.jsonl
---

# Vitiligo CellGemma 8-Decoder Benchmark & Dual-Decoder Immunome Atlas

Pre-registered empirical benchmark and immune-lineage perturbation atlas of Google DeepMind's [`google/cellgemma-e4b`](https://huggingface.co/google/cellgemma-e4b). It spans **8 of 13 pretrained ExpressionDecoders** (`parse`, `dong`, `tahoe`, `l1000`, `emeraldbay`, `sciplex`, `jurkat`, `tisch`), **three primary human vitiligo cohorts** (`GSE272551`, `GSE231794` [135,256 single PBMCs across 6 lineages and 8 donors], `GSE203262`), and **{n_all} unified scored perturbation runs** (plus the official `Panobinostat` A549 sanity check and a 5-cohort biological split-half noise-ceiling audit).

Built by **[The Vitiligo Initiative](https://github.com/recepsirin/vitiligo-initiative)** to map **where CellGemma generalizes cleanly, where lineage or assay mismatch breaks zero-shot transfer, and where multi-cytokine prompts show stochastic mode-switching** in primary human skin and blood cells.

- **Interactive Space:** [vitiligo-initiative/vitiligo-discovery-suite](https://huggingface.co/spaces/vitiligo-initiative/vitiligo-discovery-suite#combinations-cytokines)
- **Vitiligo Knowledge Graph:** [vitiligo-initiative/vitiligo-knowledge-graph](https://huggingface.co/datasets/vitiligo-initiative/vitiligo-knowledge-graph)
- **Evaluated Model:** [google/cellgemma-e4b](https://huggingface.co/google/cellgemma-e4b)
- **Reproducible Code:** [`src/vitiligo/cellgemma/`](https://github.com/recepsirin/vitiligo-initiative/tree/master/src/vitiligo/cellgemma)

---

## Summary Across All 8 Benchmarked Decoders

| Decoder | Modality | Primary Vitiligo Target | Pre-Registered Verdict | Key Metric |
|---|---|---|---|---|
| **`parse`** | Single PBMC cytokines | `GSE231794` healthy PBMCs | **PASS** | **AUROC `1.000`** ($p = 0.0286$) on `IFN_JAK_MODULE` & sealed $\\Delta S_{{\\text{{TRM}}}}$; failed targets (`IL17A`, `TNF`) ranked at bottom |
| **`dong`** | Single & combinatorial PBMC cytokines | `GSE231794` healthy PBMCs | **PASS (2.7x lower variance)** | **AUROC `1.000`** ($p = 0.0286$); triple-storm rescue SD `0.139` vs. `parse` `0.376`; Stage-1 `IL1RN` rescue remains non-significant ($p = 0.242$) |
| **`tahoe`** | Small molecules (cancer scRNA) | `GSE272551` 3D human skin | **FAIL** | Crisaborole $r = +0.051$ ($p = 0.42$); `PF-07038124` $r = -0.096$; JAKi AUROC `0.35-0.56` |
| **`l1000`** | Small molecules (bulk cancer lines) | `GSE272551` 3D human skin | **FAIL** | Crisaborole $r = +0.027$ ($p = 0.73$); `PF-07038124` $r = +0.034$; negative control Haloperidol $r = +0.037$ |
| **`emeraldbay`** | Small molecules (cancer scRNA) | `GSE272551` 3D human skin | **FAIL** | Crisaborole $r = +0.081$ ($p = 0.20$); `PF-07038124` $r = -0.011$; negative control Haloperidol $r = +0.035$ |
| **`sciplex`** | Small molecules (cancer scRNA) | `GSE272551` 3D human skin | **FAIL** | Crisaborole $r = +0.085$ ($p = 0.18$); `PF-07038124` $r = -0.045$; negative control Haloperidol $r = +0.095$ |
| **`jurkat`** | T-cell CRISPRi (CD4+ leukemia) | `GSE231794` PV CD8+ T cells | **FAIL** | Positive vs. skin-only negative AUROC `0.479`; unexpressed `KRT14`/`EDNRB` caused baseline regression |
| **`tisch`** | Clinical TME therapies | `GSE231794` HC CD8+ T cells | **FAIL (no transfer)** | `0/16` IFN/JAK hits across `Anti-PD-1`, `Anti-PD-1 + Anti-CTLA-4`, `Chemotherapy`, `Cisplatin`; PV CD8+ $r = +0.021$ to $-0.096$ |

The official pipeline sanity check (`tahoe` Panobinostat `0.5 uM` on `controls_sample.json` A549 cell 0) **PASSED** (`249 up / 256 down`, reproducing 7/8 canonical HDACi markers: `+H3-3B`, `+H1-0`, `+HSPA5`, `+CALR`, `+H1-2`, `+H1-4`, `-MDM2`), confirming that negative transfer verdicts reflect biological and assay domain shift rather than implementation bugs.

---

## Dataset Splits

| Config | File | Rows | Description |
|---|---|---:|---|
| **`default`** | `data/all_benchmark_runs.jsonl` | **{counts["all_benchmark_runs"]}** | **Unified master table** spanning all 8 benchmarked decoders, evaluation stages, 6 immune lineages, 8 human donors, perturbations, seeds, sign-collapse QC, and module LFCs |
| `gate1_gse272551_ground_truth` | `data/gate1_gse272551.jsonl` | {counts["gate1_gse272551"]} | Small-molecule ground-truth check (`tahoe` vs. `GSE272551` `MEL-300-B` DESeq2 DEGs) |
| `gate1_small_molecules` | `data/gate1_small_molecules.jsonl` | {counts["gate1_small_molecules"]} | Locked small-molecule panel (14 drugs x 3 vitiligo scRNA-seq baselines) |
| `gate2_pbmc_cytokines` | `data/gate2_pbmc_cytokines.jsonl` | {counts["gate2_pbmc_cytokines"]} | In-distribution PBMC cytokine calibration (8 cytokines x 2 `GSE231794` baselines under `parse`) |
| `gate2_jurkat_crispri` | `data/gate2_jurkat_crispri.jsonl` | {counts["gate2_jurkat_crispri"]} | CRISPRi knockdowns on `GSE231794` PV CD8+ T cells under `jurkat` (30 perturbations) |
| `cure_escape_drivers` | `data/cure_escape_drivers.jsonl` | {counts["cure_escape_drivers"]} | Single-cytokine escape-driver map (16 cytokines triangulated with `GSE311770`, `GSE298871`, GWAS, and KG) |
| `cure_combinatorial_rescues` | `data/cure_combinatorial_rescues.jsonl` | {counts["cure_combinatorial_rescues"]} | Archived single-seed (`seed=42`) `IFNG+IL15+X` rescues (superseded by 5-seed robustness splits) |
| `cure_pv_reprogramming` | `data/cure_pv_reprogramming.jsonl` | {counts["cure_pv_reprogramming"]} | Direct single-cytokine perturbations on progressive-vitiligo patient PBMCs (`PV1-PV5`) |
| `robustness_multiseed_arms` | `data/robustness_multiseed_arms.jsonl` | {counts["robustness_multiseed_arms"]} | Five-seed arm-level summaries under `parse` (Mean, SD, 95% CI, Welch p) |
| `robustness_multiseed_runs` | `data/robustness_multiseed_runs.jsonl` | {counts["robustness_multiseed_runs"]} | Individual per-seed runs under `parse` (8 arms x 5 seeds) |
| `multidecoder_small_molecules` | `data/multidecoder_small_molecules.jsonl` | {counts["multidecoder_small_molecules"]} | All 4 small-molecule decoders (`tahoe`, `l1000`, `emeraldbay`, `sciplex`) on `GSE272551` 3D human skin |
| `multidecoder_dong_calibration` | `data/multidecoder_dong_calibration.jsonl` | {counts["multidecoder_dong_calibration"]} | Independent 8-cytokine PBMC calibration under `dong` (`GSE231794`, AUROC `1.000`) |
| `multidecoder_dong_multiseed_runs` | `data/multidecoder_dong_multiseed_runs.jsonl` | {counts["multidecoder_dong_multiseed_runs"]} | Combinatorial 5-seed robustness runs under `dong` (7 arms x 5 seeds = 35 runs) |
| `multidecoder_tisch_clinical` | `data/multidecoder_tisch_clinical.jsonl` | {counts["multidecoder_tisch_clinical"]} | Clinical checkpoint and chemotherapy mirror (`tisch`) on healthy CD8+ T cells |
| `immunome_lineage_atlas` | `data/immunome_lineage_atlas.jsonl` | {counts["immunome_lineage_atlas"]} | Dual-decoder lineage atlas (6 PBMC lineages x 2 disease states x 7 cytokines x `parse`+`dong`; `r = +0.751`, `p = 1.92e-16`) |
| `immunome_donor_priming` | `data/immunome_donor_priming.jsonl` | {counts["immunome_donor_priming"]} | Individual donor priming (`PV1-PV5` vs. `HC1-HC3` across PBMCs & CD8+ T cells in `parse`+`dong`; CD8+ IL15 S_TRM ceiling blunting `g = -4.26`, `p = 0.026`) |
| `noise_ceiling_cohorts` | `data/noise_ceiling_cohorts.jsonl` | {counts["noise_ceiling_cohorts"]} | Model-free biological split-half reproducibility ceilings (`r_tot`, Spearman-Brown `r_SB`, `0.15` floor) across 5 primary human cohorts (`GSE129921`, `GSE234070`, `GSE272551`, `GSE203262`, `GSE231794`) |
| `noise_ceiling_gate3a` | `data/noise_ceiling_gate3a.jsonl` | {counts["noise_ceiling_gate3a"]} | Gene-for-gene decoder-universe biological ceilings vs. CellGemma scores on `GSE272551` (`tahoe`/`l1000`/`emeraldbay`/`sciplex` x Crisaborole & `PF-07038124`: `-10.2%` to `+8.8%` of ceiling) |

Full nested audit JSON payloads are archived under `raw/`.

---

## Pre-Registrations & Post-Mortems

- Gate 1: [`docs/cellgemma-gate1-preregistration.md`](https://github.com/recepsirin/vitiligo-initiative/blob/master/docs/cellgemma-gate1-preregistration.md) · [`docs/cellgemma-gate1-result.md`](https://github.com/recepsirin/vitiligo-initiative/blob/master/docs/cellgemma-gate1-result.md)
- Gate 2: [`docs/cellgemma-immune-preregistration.md`](https://github.com/recepsirin/vitiligo-initiative/blob/master/docs/cellgemma-immune-preregistration.md) · [`docs/cellgemma-immune-result.md`](https://github.com/recepsirin/vitiligo-initiative/blob/master/docs/cellgemma-immune-result.md)
- Screen V3: [`docs/cellgemma-cure-screen-preregistration.md`](https://github.com/recepsirin/vitiligo-initiative/blob/master/docs/cellgemma-cure-screen-preregistration.md) · [`docs/vitiligo-cure-pathway-synthesis.md`](https://github.com/recepsirin/vitiligo-initiative/blob/master/docs/vitiligo-cure-pathway-synthesis.md)
- Audit V4 (Parse 5-Seed): [`docs/cellgemma-robustness-preregistration.md`](https://github.com/recepsirin/vitiligo-initiative/blob/master/docs/cellgemma-robustness-preregistration.md) · [`docs/cellgemma-robustness-result.md`](https://github.com/recepsirin/vitiligo-initiative/blob/master/docs/cellgemma-robustness-result.md)
- Gate 3 / V5 (8-Decoder & Dong): [`docs/cellgemma-multidecoder-preregistration.md`](https://github.com/recepsirin/vitiligo-initiative/blob/master/docs/cellgemma-multidecoder-preregistration.md) · [`docs/cellgemma-multidecoder-result.md`](https://github.com/recepsirin/vitiligo-initiative/blob/master/docs/cellgemma-multidecoder-result.md)
- Phase B / V6 (6-Lineage & 8-Donor Immunome Atlas): [`docs/cellgemma-immunome-atlas-preregistration.md`](https://github.com/recepsirin/vitiligo-initiative/blob/master/docs/cellgemma-immunome-atlas-preregistration.md) · [`docs/cellgemma-immunome-atlas-result.md`](https://github.com/recepsirin/vitiligo-initiative/blob/master/docs/cellgemma-immunome-atlas-result.md)

---

## Stage-1 Sign-Collapse Quality Control

Following a community audit on [`google/cellgemma-e4b#23`](https://huggingface.co/google/cellgemma-e4b/discussions/23), every row in `default` (`all_benchmark_runs.jsonl`) and the Phase B splits carries token-level Stage-1 sign-collapse QC columns (`sign_collapse_kind`: `"none"`, `"pure_plus"`, `"midway_plus_tail"`, `"midway_minus_tail"`, `"pure_minus"`, `"empty"`; and boolean `has_sign_collapse`). Across 508 cached runs at `temperature=0.7` (`max_new_tokens=512`), `31/508` (`6.1%`) emitted pure `+`-only lists (`n_down = 0`) and `89/508` (`17.5%`) broke into terminal `+ +` tails (vs. `7/508` `- -` tails). Filtering out collapsed runs lifts `parse` vs. `dong` cross-lineage concordance in Phase B from `r = +0.751` (`N = 84` pairs) to **`r = +0.819`** (`p = 6.38e-13`, `N = 49` fully balanced pairs).

## Biological Split-Half Noise-Ceiling Audit (`google/cellgemma-e4b#19`)

Following the split-half reproducibility methodology raised on [`google/cellgemma-e4b#19`](https://huggingface.co/google/cellgemma-e4b/discussions/19), configs `noise_ceiling_cohorts` and `noise_ceiling_gate3a` (and `raw/cellgemma_noise_ceiling_audit.json`, generated by [`scripts/cellgemma/audit_noise_ceiling.py`](https://github.com/recepsirin/vitiligo-initiative/blob/master/scripts/cellgemma/audit_noise_ceiling.py)) verify that the `0/4` small-molecule failure on `GSE272551` is a genuine cross-lineage transfer failure rather than an assay noise floor:
- **Crisaborole (`GSE272551`, Low-GF vs. High-GF plates):** whole-transcriptome `r_tot = +0.454` (`r_SB = +0.624`), gene-for-gene decoder-universe DEG ceiling `r_tot = +0.930` to `+0.940` (`r_SB = +0.964` to `+0.969`) vs. CellGemma `+0.027` to `+0.085` (**`+2.8%` to `+8.8%`** of ceiling).
- **`PF-07038124` (`GSE272551`):** whole-transcriptome `r_tot = +0.442` (`r_SB = +0.613`), decoder-universe DEG ceiling `+0.868` to `+0.885` (`r_SB = +0.929` to `+0.939`) vs. CellGemma `-0.096` to `+0.034` (**`-10.2%` to `+3.7%`** of ceiling). Cross-drug PDE4i agreement is `r = +0.772` transcriptome-wide (`+0.966` across 584 union DEGs) while within-class `(Crisaborole - PF-07038124)` is at noise (`r_esp = +0.052` / `-0.045`).
- **Companion human contrasts:** `GSE129921` melanocyte IFN-g (`r_tot = +0.885`, DEGs `+0.955`), `GSE234070` skin explants (IFN-g `+0.840`/`+0.817`, `JAK1` siRNA `+0.237`/DEGs `+0.601`, vehicle null `+0.019`), `GSE203262` suction-blister skin (`+0.256`, `10/10 > 0`), and unstimulated `GSE231794` PBMCs (`-0.121` PBMC / `-0.123` CD8+, below the `0.15` floor).

---

## Usage

```python
from datasets import load_dataset

# Load the unified 8-decoder master benchmark table (default split)
ds = load_dataset("vitiligo-initiative/vitiligo-cellgemma-benchmark", split="test")
print(len(ds), sorted(set(ds["decoder"])))

# Filter to the two validated PBMC cytokine decoders without Stage-1 sign collapse
clean = [r for r in ds if r["decoder"] in ("parse", "dong") and not r["has_sign_collapse"]]
```

**Research use only.** All CellGemma outputs sit below `perturbation_in_vitro` on the causal ladder and are not clinical advice or experimental validation. Licensed Apache-2.0.
"""


def build_bundle(out_dir: Path = OUT_DIR) -> Path:
    if not GATE1_JSON.is_file() or not GATE2_JSON.is_file():
        raise FileNotFoundError("Run Gate 1 and Gate 2 benchmarks before building dataset bundle.")

    g1 = json.loads(GATE1_JSON.read_text(encoding="utf-8"))
    g2 = json.loads(GATE2_JSON.read_text(encoding="utf-8"))

    data_dir = out_dir / "data"
    raw_dir = out_dir / "raw"
    data_dir.mkdir(parents=True, exist_ok=True)
    raw_dir.mkdir(parents=True, exist_ok=True)

    unified_rows: list[dict[str, Any]] = []
    counts: dict[str, int] = {}
    qc_by_key, qc_by_tuple = _load_sign_collapse_index()

    def _u(
        *,
        stage: str,
        decoder: str,
        modality: str,
        baseline_id: str,
        perturbation: str,
        control_group: str,
        seed: int,
        stage_verdict: str,
        cache_key: str | None = None,
        sign_collapse_kind: str | None = None,
        has_sign_collapse: bool | None = None,
        ifn_jak_lfc: float | None = None,
        ifn_up_hits: int | None = None,
        delta_trm_score: float | None = None,
        trm_cytotoxic_lfc: float | None = None,
        gse272551_pearson_r: float | None = None,
        top_up: list[str] | None = None,
        top_down: list[str] | None = None,
    ) -> dict[str, Any]:
        if sign_collapse_kind is None or has_sign_collapse is None:
            qc = (qc_by_key.get(cache_key) if cache_key else None) or qc_by_tuple.get(
                (decoder.lower(), baseline_id.lower(), _norm_pert_key(perturbation), int(seed))
            )
            if qc is not None:
                sign_collapse_kind = str(qc["sign_collapse_kind"])
                has_sign_collapse = bool(qc["has_sign_collapse"])
            else:
                sign_collapse_kind = "unknown"
                has_sign_collapse = False
        return {
            "stage": stage,
            "decoder": decoder,
            "modality": modality,
            "baseline_id": baseline_id,
            "perturbation": perturbation,
            "control_group": control_group,
            "seed": seed,
            "stage_verdict": stage_verdict,
            "sign_collapse_kind": sign_collapse_kind,
            "has_sign_collapse": has_sign_collapse,
            "ifn_jak_lfc": ifn_jak_lfc,
            "ifn_up_hits": ifn_up_hits,
            "delta_trm_score": delta_trm_score,
            "trm_cytotoxic_lfc": trm_cytotoxic_lfc,
            "gse272551_pearson_r": gse272551_pearson_r,
            "top_up_genes": top_up or [],
            "top_down_genes": top_down or [],
        }

    # 1. Gate 1 Track 1A (GSE272551)
    t1a_rows = [
        {
            "drug_name": e["drug_name"],
            "ground_truth_arm": e["ground_truth_arm"],
            "concentration_um": e["concentration_um"],
            "n_overlap_degs": e["n_overlap_degs"],
            "pearson_cellgemma": e["pearson_cellgemma"],
            "pearson_pvalue": e["pearson_pvalue"],
            "pearson_mean_shift": e["pearson_mean_shift"],
            "spearman_cellgemma": e["spearman_cellgemma"],
            "n_residual_overlap": e["n_residual_overlap"],
            "n_residual_concordant": e["n_residual_concordant"],
            "residual_sign_accuracy": e["residual_sign_accuracy"],
            "residual_sign_pvalue": e["residual_sign_pvalue"],
            "beats_mean_shift": e["beats_mean_shift"],
            "n_up": e["prediction"]["n_up"],
            "n_down": e["prediction"]["n_down"],
            "top_up_genes": [x["gene"] for x in e["prediction"]["top_up"]],
            "top_down_genes": [x["gene"] for x in e["prediction"]["top_down"]],
        }
        for e in g1["track1a_gse272551"]
    ]
    _write_jsonl(data_dir / "gate1_gse272551.jsonl", t1a_rows)
    counts["gate1_gse272551"] = len(t1a_rows)

    # 2. Gate 1 Track 1B (Small molecules across 3 vitiligo baselines)
    t1b_rows = [
        {
            "baseline_id": r["baseline_id"],
            "decoder": r["dataset"],
            "drug_name": r["perturbation_name"],
            "control_group": r["control_group"],
            "smiles": r["smiles"],
            "concentration_um": r["concentration_um"],
            "n_up": r["n_up"],
            "n_down": r["n_down"],
            "ifn_jak_mean_lfc": r["ifn_jak_module"]["mean_lfc"],
            "ifn_jak_rank_score": r["ifn_jak_module"]["rank_score"],
            "ifn_hits": r["ifn_jak_module"]["hit_genes"],
            "trm_core_mean_lfc": r["trm_core_module"]["mean_lfc"],
            "trm_hits": r["trm_core_module"]["hit_genes"],
            "delta_trm_score": r["trm_index"]["delta_trm_score"],
            "regen_mean_lfc": r["regen_module"]["mean_lfc"],
            "barrier_reversal_lfc": r["barrier_reversal_lfc"],
            "immune_suppression_lfc": r["immune_suppression_lfc"],
            "top_up_genes": [x["gene"] for x in r["top_up"]],
            "top_down_genes": [x["gene"] for x in r["top_down"]],
        }
        for r in g1["track1b_predictions"]
    ]
    _write_jsonl(data_dir / "gate1_small_molecules.jsonl", t1b_rows)
    counts["gate1_small_molecules"] = len(t1b_rows)
    for r in t1b_rows:
        unified_rows.append(
            _u(
                stage="gate1_track1b",
                decoder=r["decoder"],
                modality="small_molecule",
                baseline_id=r["baseline_id"],
                perturbation=r["drug_name"],
                control_group=r["control_group"],
                seed=42,
                stage_verdict="FAIL",
                ifn_jak_lfc=r["ifn_jak_mean_lfc"],
                delta_trm_score=r["delta_trm_score"],
                top_up=r["top_up_genes"][:6],
                top_down=r["top_down_genes"][:6],
            )
        )

    # 3. Gate 2 Track 2A (PBMC cytokines under decoders/parse/)
    t2a_rows = [
        {
            "baseline_id": r["baseline_id"],
            "decoder": r["dataset"],
            "cytokine_label": r["cytokine_label"],
            "cytokine_genes": r["cytokine_genes"],
            "control_group": r["control_group"],
            "n_up": r["n_up"],
            "n_down": r["n_down"],
            "ifn_jak_mean_lfc": r["ifn_jak_module"]["mean_lfc"],
            "ifn_jak_up_hits": r["ifn_jak_module"]["n_up_hits"],
            "ifn_hits": r["ifn_jak_module"]["hit_genes"],
            "trm_cytotoxic_mean_lfc": r["trm_cytotoxic_module"]["mean_lfc"],
            "trm_cytotoxic_hits": r["trm_cytotoxic_module"]["hit_genes"],
            "delta_trm_score": r["trm_index"]["delta_trm_score"],
            "pv_vs_hc_pearson": r["pv_vs_hc_concordance"]["pearson_cellgemma"],
            "pv_vs_hc_sign_accuracy": r["pv_vs_hc_concordance"]["residual_sign_accuracy"],
            "top_up_genes": [x["gene"] for x in r["top_up"]],
            "top_down_genes": [x["gene"] for x in r["top_down"]],
        }
        for r in g2["track2a_cytokines"]
    ]
    _write_jsonl(data_dir / "gate2_pbmc_cytokines.jsonl", t2a_rows)
    counts["gate2_pbmc_cytokines"] = len(t2a_rows)
    for r in t2a_rows:
        unified_rows.append(
            _u(
                stage="gate2_track2a",
                decoder=r["decoder"],
                modality="cytokine",
                baseline_id=r["baseline_id"],
                perturbation=r["cytokine_label"],
                control_group=r["control_group"],
                seed=42,
                stage_verdict="PASS",
                ifn_jak_lfc=r["ifn_jak_mean_lfc"],
                ifn_up_hits=r["ifn_jak_up_hits"],
                delta_trm_score=r["delta_trm_score"],
                trm_cytotoxic_lfc=r["trm_cytotoxic_mean_lfc"],
                top_up=r["top_up_genes"][:6],
                top_down=r["top_down_genes"][:6],
            )
        )

    # 4. Gate 2 Track 2B (T-cell CRISPRi under decoders/jurkat/)
    t2b_rows = [
        {
            "baseline_id": r["baseline_id"],
            "decoder": r["dataset"],
            "target_gene": r["target_gene"],
            "control_group": r["control_group"],
            "baseline_pv_cd8_counts": r["baseline_pv_cd8_counts"],
            "n_up": r["n_up"],
            "n_down": r["n_down"],
            "trm_cytotoxic_mean_lfc": r["trm_cytotoxic_module"]["mean_lfc"],
            "trm_cytotoxic_hits": r["trm_cytotoxic_module"]["hit_genes"],
            "delta_trm_score": r["trm_index"]["delta_trm_score"],
            "ifn_jak_mean_lfc": r["ifn_jak_module"]["mean_lfc"],
            "ifn_hits": r["ifn_jak_module"]["hit_genes"],
            "top_up_genes": [x["gene"] for x in r["top_up"]],
            "top_down_genes": [x["gene"] for x in r["top_down"]],
        }
        for r in g2["track2b_knockdowns"]
    ]
    _write_jsonl(data_dir / "gate2_jurkat_crispri.jsonl", t2b_rows)
    counts["gate2_jurkat_crispri"] = len(t2b_rows)
    for r in t2b_rows:
        unified_rows.append(
            _u(
                stage="gate2_track2b",
                decoder=r["decoder"],
                modality="crispri",
                baseline_id=r["baseline_id"],
                perturbation=f"KD:{r['target_gene']}",
                control_group=r["control_group"],
                seed=42,
                stage_verdict="FAIL",
                ifn_jak_lfc=r["ifn_jak_mean_lfc"],
                delta_trm_score=r["delta_trm_score"],
                trm_cytotoxic_lfc=r["trm_cytotoxic_mean_lfc"],
                top_up=r["top_up_genes"][:6],
                top_down=r["top_down_genes"][:6],
            )
        )

    shutil.copyfile(GATE1_JSON, raw_dir / "cellgemma_gate1_benchmark.json")
    shutil.copyfile(GATE2_JSON, raw_dir / "cellgemma_immune_benchmark.json")

    # 5. Screen V3 (Escape drivers, archived seed-42 rescues, PV reprogramming)
    counts["cure_escape_drivers"] = 0
    counts["cure_combinatorial_rescues"] = 0
    counts["cure_pv_reprogramming"] = 0
    if CURE_JSON.is_file():
        cure = json.loads(CURE_JSON.read_text(encoding="utf-8"))
        esc_rows = [
            {
                "escape_rank": r["escape_rank"],
                "cytokine": r["cytokine"],
                "family": r["family"],
                "escape_tier": r["escape_tier"],
                "ifn_jak_lfc": r["ifn_jak_lfc"],
                "ifn_up_hits": r["ifn_up_hits"],
                "delta_trm_score": r["delta_trm_score"],
                "max_skin_log2fc": r["triangulation"]["max_skin_log2fc"],
                "gwas_genes": [g["gene"] for g in r["triangulation"]["gwas_hits"]],
                "kg_drugs": [d["drug"] for d in r["triangulation"]["kg_drugs"]],
                "ifn_hits": r["ifn_hits"],
            }
            for r in cure["axis3a_escape_drivers"]
        ]
        _write_jsonl(data_dir / "cure_escape_drivers.jsonl", esc_rows)
        counts["cure_escape_drivers"] = len(esc_rows)
        for r in cure["axis3a_escape_drivers"]:
            unified_rows.append(
                _u(
                    stage="screen_v3_escape",
                    decoder="parse",
                    modality="cytokine",
                    baseline_id="gse231794_hc_pbmc_all",
                    perturbation=r["cytokine"],
                    control_group=r["family"],
                    seed=42,
                    stage_verdict="PASS",
                    ifn_jak_lfc=r["ifn_jak_lfc"],
                    ifn_up_hits=r["ifn_up_hits"],
                    delta_trm_score=r["delta_trm_score"],
                    trm_cytotoxic_lfc=r["trm_cytotoxic_lfc"],
                    top_up=r["top_up"][:6],
                    top_down=r["top_down"][:6],
                )
            )

        res_rows = [
            {
                "rescue_rank": r["rescue_rank"],
                "combo_label": r["combo_label"],
                "counter_cytokine": r["counter_cytokine"],
                "family": r["family"],
                "rescue_tier": r["rescue_tier"],
                "meets_rescue_bar": r["meets_rescue_bar"],
                "combo_ifn_jak_lfc": r["combo_ifn_jak_lfc"],
                "rescue_delta_ifn_lfc": r["rescue_delta_ifn_lfc"],
                "rescue_pct_ifn_reduction": r["rescue_pct_ifn_reduction"],
                "combo_delta_trm_score": r["combo_delta_trm_score"],
                "rescue_delta_trm": r["rescue_delta_trm"],
                "max_skin_log2fc": r["triangulation"]["max_skin_log2fc"],
                "gwas_genes": [g["gene"] for g in r["triangulation"]["gwas_hits"]],
            }
            for r in cure["axis3b_combinatorial_rescues"]
        ]
        _write_jsonl(data_dir / "cure_combinatorial_rescues.jsonl", res_rows)
        counts["cure_combinatorial_rescues"] = len(res_rows)
        for r in cure["axis3b_combinatorial_rescues"]:
            unified_rows.append(
                _u(
                    stage="screen_v3_combo_seed42",
                    decoder="parse",
                    modality="cytokine_combo",
                    baseline_id="gse231794_hc_pbmc_all",
                    perturbation=r["combo_label"],
                    control_group=r["family"],
                    seed=42,
                    stage_verdict="SUPERSEDED_BY_V4",
                    ifn_jak_lfc=r["combo_ifn_jak_lfc"],
                    ifn_up_hits=r["combo_ifn_up_hits"],
                    delta_trm_score=r["combo_delta_trm_score"],
                    trm_cytotoxic_lfc=r["combo_trm_cyto_lfc"],
                    top_up=r["top_up"][:6],
                    top_down=r["top_down"][:6],
                )
            )

        pv_rows = cure["axis3b_pv_reprogramming"]
        _write_jsonl(data_dir / "cure_pv_reprogramming.jsonl", pv_rows)
        counts["cure_pv_reprogramming"] = len(pv_rows)
        for r in pv_rows:
            unified_rows.append(
                _u(
                    stage="screen_v3_pv_reprog",
                    decoder="parse",
                    modality="cytokine",
                    baseline_id=r["baseline_id"],
                    perturbation=r["cytokine"],
                    control_group="pv_pbmc_reprogramming",
                    seed=42,
                    stage_verdict="PASS",
                    ifn_jak_lfc=r["ifn_jak_lfc"],
                    ifn_up_hits=r["ifn_up_hits"],
                    delta_trm_score=r["delta_trm_score"],
                    trm_cytotoxic_lfc=r["trm_cytotoxic_lfc"],
                    top_up=r["top_up"][:6],
                    top_down=r["top_down"][:6],
                )
            )
        shutil.copyfile(CURE_JSON, raw_dir / "cellgemma_cure_pathway_screen.json")

    # 6. Audit V4 (Parse 5-seed robustness)
    counts["robustness_multiseed_arms"] = 0
    counts["robustness_multiseed_runs"] = 0
    if ROBUST_JSON.is_file():
        rob = json.loads(ROBUST_JSON.read_text(encoding="utf-8"))
        contrasts = rob.get("contrasts_vs_storm", {})
        arm_rows = [
            {
                "arm": a["arm"],
                "cytokines": a["cytokines"],
                "role": a["role"],
                "n_seeds": a["n_seeds"],
                "ifn_jak_mean": a["ifn_jak_lfc"]["mean"],
                "ifn_jak_sd": a["ifn_jak_lfc"]["sd"],
                "ifn_jak_ci95_low": a["ifn_jak_lfc"]["ci95_low"],
                "ifn_jak_ci95_high": a["ifn_jak_lfc"]["ci95_high"],
                "delta_trm_mean": a["delta_trm_score"]["mean"],
                "delta_trm_sd": a["delta_trm_score"]["sd"],
                "delta_ifn_vs_storm": (
                    contrasts[a["arm"]]["ifn_jak_lfc"]["delta_mean"]
                    if a["arm"] in contrasts
                    else 0.0
                ),
                "welch_p_ifn_vs_storm": (
                    contrasts[a["arm"]]["ifn_jak_lfc"]["welch_p"] if a["arm"] in contrasts else 1.0
                ),
                "cxcl9_up_seeds": a["gene_reproducibility"]["CXCL9"]["up_seeds"],
                "ido1_up_seeds": a["gene_reproducibility"]["IDO1"]["up_seeds"],
                "cytotoxic_induction_seeds": a["cytotoxic_induction_seeds"],
            }
            for a in rob["arms"]
        ]
        _write_jsonl(data_dir / "robustness_multiseed_arms.jsonl", arm_rows)
        counts["robustness_multiseed_arms"] = len(arm_rows)

        run_rows = [
            {
                "arm": a["arm"],
                "role": a["role"],
                "seed": r["seed"],
                "cache_key": r["cache_key"],
                "sign_collapse_kind": str(
                    (qc_by_key.get(r["cache_key"]) or {}).get(
                        "sign_collapse_kind", r.get("sign_collapse_kind", "unknown")
                    )
                ),
                "has_sign_collapse": bool(
                    (qc_by_key.get(r["cache_key"]) or {}).get(
                        "has_sign_collapse", r.get("has_sign_collapse", False)
                    )
                ),
                "ifn_jak_lfc": r["ifn_jak_lfc"],
                "ifn_up_hits": r["ifn_up_hits"],
                "delta_trm_score": r["delta_trm_score"],
                "trm_cytotoxic_lfc": r["trm_cytotoxic_lfc"],
                "induces_cytotoxins": r["induces_cytotoxins"],
                "ifn_hits": r["ifn_hits"],
                "top_up": r["top_up"],
                "top_down": r["top_down"],
            }
            for a in rob["arms"]
            for r in a["per_seed"]
        ]
        _write_jsonl(data_dir / "robustness_multiseed_runs.jsonl", run_rows)
        counts["robustness_multiseed_runs"] = len(run_rows)
        for r in run_rows:
            unified_rows.append(
                _u(
                    stage="audit_v4_parse_5seed",
                    decoder="parse",
                    modality="cytokine_combo",
                    baseline_id="gse231794_hc_pbmc_all",
                    perturbation=r["arm"],
                    control_group=r["role"],
                    seed=r["seed"],
                    stage_verdict="H1_H3_FAIL_H4_SPECIFIC",
                    ifn_jak_lfc=r["ifn_jak_lfc"],
                    ifn_up_hits=r["ifn_up_hits"],
                    delta_trm_score=r["delta_trm_score"],
                    trm_cytotoxic_lfc=r["trm_cytotoxic_lfc"],
                    top_up=r["top_up"][:6],
                    top_down=r["top_down"][:6],
                )
            )
        shutil.copyfile(ROBUST_JSON, raw_dir / "cellgemma_robustness_validation.json")

    # 7. Gate 3 / V5 (All-4 small-mol decoders, Dong calibration + 5-seed, TISCH clinical)
    counts["multidecoder_small_molecules"] = 0
    counts["multidecoder_dong_calibration"] = 0
    counts["multidecoder_dong_multiseed_runs"] = 0
    counts["multidecoder_tisch_clinical"] = 0
    if MULTI_JSON.is_file():
        multi = json.loads(MULTI_JSON.read_text(encoding="utf-8"))
        t3a_rows = multi["track3a_small_molecules"]["rows"]
        _write_jsonl(data_dir / "multidecoder_small_molecules.jsonl", t3a_rows)
        counts["multidecoder_small_molecules"] = len(t3a_rows)
        for r in t3a_rows:
            unified_rows.append(
                _u(
                    stage="gate3_track3a_skin",
                    decoder=r["decoder"],
                    modality="small_molecule",
                    baseline_id="gse272551_mel300b_dmso",
                    perturbation=r["drug_name"],
                    control_group=r["ground_truth_arm"],
                    seed=42,
                    stage_verdict="FAIL",
                    gse272551_pearson_r=r["pearson_cellgemma"],
                )
            )

        dong_cal = [
            {
                "decoder": "dong",
                "baseline_id": r["baseline_id"],
                "cytokine_label": r["cytokine_label"],
                "control_group": r["control_group"],
                "ifn_jak_mean_lfc": r["ifn_jak_module"]["mean_lfc"],
                "ifn_jak_up_hits": r["ifn_jak_module"]["n_up_hits"],
                "ifn_hits": r["ifn_jak_module"]["hit_genes"],
                "trm_cytotoxic_mean_lfc": r["trm_cytotoxic_module"]["mean_lfc"],
                "delta_trm_score": r["trm_index"]["delta_trm_score"],
                "top_up_genes": [x["gene"] for x in r["top_up"]],
                "top_down_genes": [x["gene"] for x in r["top_down"]],
            }
            for r in multi["track3b_dong_cytokines"]["calibration_rows"]
        ]
        _write_jsonl(data_dir / "multidecoder_dong_calibration.jsonl", dong_cal)
        counts["multidecoder_dong_calibration"] = len(dong_cal)
        for r in dong_cal:
            unified_rows.append(
                _u(
                    stage="gate3_track3b_dong_cal",
                    decoder="dong",
                    modality="cytokine",
                    baseline_id=r["baseline_id"],
                    perturbation=r["cytokine_label"],
                    control_group=r["control_group"],
                    seed=42,
                    stage_verdict="PASS",
                    ifn_jak_lfc=r["ifn_jak_mean_lfc"],
                    ifn_up_hits=r["ifn_jak_up_hits"],
                    delta_trm_score=r["delta_trm_score"],
                    trm_cytotoxic_lfc=r["trm_cytotoxic_mean_lfc"],
                    top_up=r["top_up_genes"][:6],
                    top_down=r["top_down_genes"][:6],
                )
            )

        dong_runs = [
            {
                "decoder": "dong",
                "arm": a["arm"],
                "role": a["role"],
                "seed": r["seed"],
                "cache_key": r["cache_key"],
                "sign_collapse_kind": str(
                    (qc_by_key.get(r["cache_key"]) or {}).get(
                        "sign_collapse_kind", r.get("sign_collapse_kind", "unknown")
                    )
                ),
                "has_sign_collapse": bool(
                    (qc_by_key.get(r["cache_key"]) or {}).get(
                        "has_sign_collapse", r.get("has_sign_collapse", False)
                    )
                ),
                "ifn_jak_lfc": r["ifn_jak_lfc"],
                "ifn_up_hits": r["ifn_up_hits"],
                "delta_trm_score": r["delta_trm_score"],
                "trm_cytotoxic_lfc": r["trm_cytotoxic_lfc"],
                "induces_cytotoxins": r["induces_cytotoxins"],
                "ifn_hits": r["ifn_hits"],
                "top_up": r["top_up"],
                "top_down": r["top_down"],
            }
            for a in multi["track3b_dong_cytokines"]["arms"]
            for r in a["per_seed"]
        ]
        _write_jsonl(data_dir / "multidecoder_dong_multiseed_runs.jsonl", dong_runs)
        counts["multidecoder_dong_multiseed_runs"] = len(dong_runs)
        for r in dong_runs:
            unified_rows.append(
                _u(
                    stage="gate3_track3b_dong_5seed",
                    decoder="dong",
                    modality="cytokine_combo",
                    baseline_id="gse231794_hc_pbmc_all",
                    perturbation=r["arm"],
                    control_group=r["role"],
                    seed=r["seed"],
                    stage_verdict="LOWER_VAR_D2_D3_FAIL_D4_SPECIFIC",
                    ifn_jak_lfc=r["ifn_jak_lfc"],
                    ifn_up_hits=r["ifn_up_hits"],
                    delta_trm_score=r["delta_trm_score"],
                    trm_cytotoxic_lfc=r["trm_cytotoxic_lfc"],
                    top_up=r["top_up"][:6],
                    top_down=r["top_down"][:6],
                )
            )

        tisch_rows = multi["track3c_tisch_clinical"]["rows"]
        _write_jsonl(data_dir / "multidecoder_tisch_clinical.jsonl", tisch_rows)
        counts["multidecoder_tisch_clinical"] = len(tisch_rows)
        for r in tisch_rows:
            unified_rows.append(
                _u(
                    stage="gate3_track3c_tisch",
                    decoder="tisch",
                    modality="clinical_therapy",
                    baseline_id=r["baseline_id"],
                    perturbation=r["treatment"],
                    control_group=r["control_group"],
                    seed=42,
                    stage_verdict="FAIL",
                    ifn_jak_lfc=r["ifn_jak_lfc"],
                    ifn_up_hits=r["ifn_up_hits"],
                    delta_trm_score=r["delta_trm_score"],
                    trm_cytotoxic_lfc=r["trm_cytotoxic_lfc"],
                    top_up=r["top_up"][:6],
                    top_down=r["top_down"][:6],
                )
            )
        shutil.copyfile(MULTI_JSON, raw_dir / "cellgemma_multidecoder_benchmark.json")

    # 8. Phase B / V6 (Cell-Type & Donor-Resolved Dual-Decoder Immunome Atlas)
    counts["immunome_lineage_atlas"] = 0
    counts["immunome_donor_priming"] = 0
    if IMMUNOME_JSON.is_file():
        imm = json.loads(IMMUNOME_JSON.read_text(encoding="utf-8"))

        def _flat_imm(r: dict[str, Any]) -> dict[str, Any]:
            return {
                "track": r["track"],
                "decoder": r["decoder"],
                "baseline_id": r["baseline_id"],
                "lineage": r["lineage"],
                "disease_group": r["disease_group"],
                "donor_id": r["donor_id"],
                "cytokine": r["cytokine"],
                "mechanism_axis": r["mechanism_axis"],
                "seed": r["seed"],
                "cache_key": r["cache_key"],
                "sign_collapse_kind": str(
                    (qc_by_key.get(r["cache_key"]) or {}).get(
                        "sign_collapse_kind", r.get("sign_collapse_kind", "unknown")
                    )
                ),
                "has_sign_collapse": bool(
                    (qc_by_key.get(r["cache_key"]) or {}).get(
                        "has_sign_collapse", r.get("has_sign_collapse", False)
                    )
                ),
                "ifn_jak_lfc": r["ifn_jak_lfc"],
                "ifn_jak_hits": r["ifn_jak_hits"],
                "trm_score_ctrl": r["trm_score_ctrl"],
                "trm_score_pred": r["trm_score_pred"],
                "trm_score_delta": r["trm_score_delta"],
                "treg_identity_lfc": r["treg_identity_lfc"],
                "cd8_cytotoxic_lfc": r["cd8_cytotoxic_lfc"],
                "trm_residency_lfc": r["trm_residency_lfc"],
                "myeloid_inflammasome_lfc": r["myeloid_inflammasome_lfc"],
                "bcell_activation_lfc": r["bcell_activation_lfc"],
                "foxp3_lfc": r["foxp3_lfc"],
                "il2ra_lfc": r["il2ra_lfc"],
                "itgae_lfc": r["itgae_lfc"],
                "gzmb_lfc": r["gzmb_lfc"],
                "il1b_lfc": r["il1b_lfc"],
                "il1rn_lfc": r["il1rn_lfc"],
                "top_up_genes": [x["gene"] for x in r.get("top_up", [])[:6]],
                "top_down_genes": [x["gene"] for x in r.get("top_down", [])[:6]],
            }

        t4a_flat = [_flat_imm(r) for r in imm.get("track4a_runs", [])]
        t4b_flat = [_flat_imm(r) for r in imm.get("track4b_runs", [])]
        _write_jsonl(data_dir / "immunome_lineage_atlas.jsonl", t4a_flat)
        _write_jsonl(data_dir / "immunome_donor_priming.jsonl", t4b_flat)
        counts["immunome_lineage_atlas"] = len(t4a_flat)
        counts["immunome_donor_priming"] = len(t4b_flat)

        for r in t4a_flat:
            unified_rows.append(
                _u(
                    stage="phase_b_v6_lineage_atlas",
                    decoder=r["decoder"],
                    modality="cytokine_lineage",
                    baseline_id=r["baseline_id"],
                    perturbation=r["cytokine"],
                    control_group=f"{r['disease_group']}_{r['lineage']}",
                    seed=r["seed"],
                    stage_verdict="HI1_CONCORDANT_PASS",
                    cache_key=r["cache_key"],
                    sign_collapse_kind=r["sign_collapse_kind"],
                    has_sign_collapse=r["has_sign_collapse"],
                    ifn_jak_lfc=r["ifn_jak_lfc"],
                    ifn_up_hits=r["ifn_jak_hits"],
                    delta_trm_score=r["trm_score_delta"],
                    trm_cytotoxic_lfc=r["cd8_cytotoxic_lfc"],
                    top_up=r["top_up_genes"],
                    top_down=r["top_down_genes"],
                )
            )
        for r in t4b_flat:
            unified_rows.append(
                _u(
                    stage="phase_b_v6_donor_priming",
                    decoder=r["decoder"],
                    modality="cytokine_donor",
                    baseline_id=r["baseline_id"],
                    perturbation=r["cytokine"],
                    control_group=f"{r['donor_id']}_{r['lineage']}",
                    seed=r["seed"],
                    stage_verdict="DONOR_REPLICATE_ATLAS",
                    cache_key=r["cache_key"],
                    sign_collapse_kind=r["sign_collapse_kind"],
                    has_sign_collapse=r["has_sign_collapse"],
                    ifn_jak_lfc=r["ifn_jak_lfc"],
                    ifn_up_hits=r["ifn_jak_hits"],
                    delta_trm_score=r["trm_score_delta"],
                    trm_cytotoxic_lfc=r["cd8_cytotoxic_lfc"],
                    top_up=r["top_up_genes"],
                    top_down=r["top_down_genes"],
                )
            )
        shutil.copyfile(IMMUNOME_JSON, raw_dir / "cellgemma_immunome_atlas.json")

    counts["noise_ceiling_cohorts"] = 0
    counts["noise_ceiling_gate3a"] = 0
    if NOISE_CEILING_JSON.is_file():
        nc = json.loads(NOISE_CEILING_JSON.read_text(encoding="utf-8"))
        c = nc["cohorts"]
        g27 = c["GSE272551"]
        g12 = c["GSE129921"]
        g234 = c["GSE234070"]
        g20 = c["GSE203262"]
        g231 = c["GSE231794"]
        nc_cohort_rows = [
            {
                "accession": "GSE129921",
                "contrast": "Primary human melanocytes: IFN-gamma vs PBS (4 paired donors)",
                "split_design": "2v2 paired donors (3 splits)",
                "expr_n_genes": g12["ifng_vs_pbs_2v2_expr"]["n_genes"],
                "expr_r_tot": g12["ifng_vs_pbs_2v2_expr"]["median_pearson_r"],
                "expr_r_sb": g12["ifng_vs_pbs_2v2_expr"]["spearman_brown_ceiling"],
                "deg_n_genes": g12["ifng_vs_pbs_2v2_degs"]["n_genes"],
                "deg_r_tot": g12["ifng_vs_pbs_2v2_degs"]["median_pearson_r"],
                "deg_r_sb": g12["ifng_vs_pbs_2v2_degs"]["spearman_brown_ceiling"],
                "passes_015_gate": g12["ifng_vs_pbs_2v2_expr"]["passes_015_gate"],
            },
            {
                "accession": "GSE234070",
                "contrast": "Ex vivo human skin explants: IFN-gamma (siNTC Stim vs Unstim)",
                "split_design": "2v2 replicates (9 splits)",
                "expr_n_genes": g234["contrasts"]["ifng_sintc"]["expr_ge1"]["n_genes"],
                "expr_r_tot": g234["contrasts"]["ifng_sintc"]["expr_ge1"]["median_pearson_r"],
                "expr_r_sb": g234["contrasts"]["ifng_sintc"]["expr_ge1"]["spearman_brown_ceiling"],
                "deg_n_genes": g234["contrasts"]["ifng_sintc"]["active_degs_lfc1"]["n_genes"],
                "deg_r_tot": g234["contrasts"]["ifng_sintc"]["active_degs_lfc1"][
                    "median_pearson_r"
                ],
                "deg_r_sb": g234["contrasts"]["ifng_sintc"]["active_degs_lfc1"][
                    "spearman_brown_ceiling"
                ],
                "passes_015_gate": g234["contrasts"]["ifng_sintc"]["expr_ge1"]["passes_015_gate"],
            },
            {
                "accession": "GSE234070",
                "contrast": "Ex vivo human skin explants: IFN-gamma (PBS Stim vs Unstim)",
                "split_design": "2v2 replicates (9 splits)",
                "expr_n_genes": g234["contrasts"]["ifng_pbs"]["expr_ge1"]["n_genes"],
                "expr_r_tot": g234["contrasts"]["ifng_pbs"]["expr_ge1"]["median_pearson_r"],
                "expr_r_sb": g234["contrasts"]["ifng_pbs"]["expr_ge1"]["spearman_brown_ceiling"],
                "deg_n_genes": g234["contrasts"]["ifng_pbs"]["active_degs_lfc1"]["n_genes"],
                "deg_r_tot": g234["contrasts"]["ifng_pbs"]["active_degs_lfc1"]["median_pearson_r"],
                "deg_r_sb": g234["contrasts"]["ifng_pbs"]["active_degs_lfc1"][
                    "spearman_brown_ceiling"
                ],
                "passes_015_gate": g234["contrasts"]["ifng_pbs"]["expr_ge1"]["passes_015_gate"],
            },
            {
                "accession": "GSE272551",
                "contrast": "3D pigmented human skin: Crisaborole vs DMSO (72h)",
                "split_design": "Low-GF vs High-GF plate (3v3)",
                "expr_n_genes": g27["arms"]["crisaborole"]["cross_plate_expr"]["n_genes"],
                "expr_r_tot": g27["arms"]["crisaborole"]["cross_plate_expr"]["median_pearson_r"],
                "expr_r_sb": g27["arms"]["crisaborole"]["cross_plate_expr"][
                    "spearman_brown_ceiling"
                ],
                "deg_n_genes": g27["arms"]["crisaborole"]["cross_plate_degs"]["n_genes"],
                "deg_r_tot": g27["arms"]["crisaborole"]["cross_plate_degs"]["median_pearson_r"],
                "deg_r_sb": g27["arms"]["crisaborole"]["cross_plate_degs"][
                    "spearman_brown_ceiling"
                ],
                "passes_015_gate": g27["arms"]["crisaborole"]["cross_plate_expr"][
                    "passes_015_gate"
                ],
            },
            {
                "accession": "GSE272551",
                "contrast": "3D pigmented human skin: PF-07038124 vs DMSO (72h)",
                "split_design": "Low-GF vs High-GF plate (3v3)",
                "expr_n_genes": g27["arms"]["PF-07038124"]["cross_plate_expr"]["n_genes"],
                "expr_r_tot": g27["arms"]["PF-07038124"]["cross_plate_expr"]["median_pearson_r"],
                "expr_r_sb": g27["arms"]["PF-07038124"]["cross_plate_expr"][
                    "spearman_brown_ceiling"
                ],
                "deg_n_genes": g27["arms"]["PF-07038124"]["cross_plate_degs"]["n_genes"],
                "deg_r_tot": g27["arms"]["PF-07038124"]["cross_plate_degs"]["median_pearson_r"],
                "deg_r_sb": g27["arms"]["PF-07038124"]["cross_plate_degs"][
                    "spearman_brown_ceiling"
                ],
                "passes_015_gate": g27["arms"]["PF-07038124"]["cross_plate_expr"][
                    "passes_015_gate"
                ],
            },
            {
                "accession": "GSE203262",
                "contrast": "Human vitiligo suction-blister skin: Lesional vs Non-Lesional (6 pts)",
                "split_design": "3v3 paired patients (10 splits)",
                "expr_n_genes": g20["ls_vs_nl_3v3_expr"]["n_genes"],
                "expr_r_tot": g20["ls_vs_nl_3v3_expr"]["median_pearson_r"],
                "expr_r_sb": g20["ls_vs_nl_3v3_expr"]["spearman_brown_ceiling"],
                "deg_n_genes": g20["ls_vs_nl_3v3_degs"]["n_genes"],
                "deg_r_tot": g20["ls_vs_nl_3v3_degs"]["median_pearson_r"],
                "deg_r_sb": g20["ls_vs_nl_3v3_degs"]["spearman_brown_ceiling"],
                "passes_015_gate": g20["ls_vs_nl_3v3_expr"]["passes_015_gate"],
            },
            {
                "accession": "GSE234070",
                "contrast": "Ex vivo human skin explants: JAK1 siRNA (si3033 vs siNTC Stim)",
                "split_design": "2v2 replicates (9 splits)",
                "expr_n_genes": g234["contrasts"]["jak1_sirna_stim"]["expr_ge1"]["n_genes"],
                "expr_r_tot": g234["contrasts"]["jak1_sirna_stim"]["expr_ge1"]["median_pearson_r"],
                "expr_r_sb": g234["contrasts"]["jak1_sirna_stim"]["expr_ge1"][
                    "spearman_brown_ceiling"
                ],
                "deg_n_genes": g234["contrasts"]["jak1_sirna_stim"]["active_degs_lfc1"]["n_genes"],
                "deg_r_tot": g234["contrasts"]["jak1_sirna_stim"]["active_degs_lfc1"][
                    "median_pearson_r"
                ],
                "deg_r_sb": g234["contrasts"]["jak1_sirna_stim"]["active_degs_lfc1"][
                    "spearman_brown_ceiling"
                ],
                "passes_015_gate": g234["contrasts"]["jak1_sirna_stim"]["expr_ge1"][
                    "passes_015_gate"
                ],
            },
            {
                "accession": "GSE234070",
                "contrast": "Vehicle null control (siNTC vs PBS Unstimulated)",
                "split_design": "2v2 replicates (9 splits)",
                "expr_n_genes": g234["contrasts"]["vehicle_null"]["expr_ge1"]["n_genes"],
                "expr_r_tot": g234["contrasts"]["vehicle_null"]["expr_ge1"]["median_pearson_r"],
                "expr_r_sb": g234["contrasts"]["vehicle_null"]["expr_ge1"][
                    "spearman_brown_ceiling"
                ],
                "deg_n_genes": None,
                "deg_r_tot": None,
                "deg_r_sb": None,
                "passes_015_gate": g234["contrasts"]["vehicle_null"]["expr_ge1"]["passes_015_gate"],
            },
            {
                "accession": "GSE231794",
                "contrast": "Unstimulated peripheral PBMCs (5 PV vs 3 HC, 135,256 cells)",
                "split_design": "2v3 PV x 1v2 HC (30 splits)",
                "expr_n_genes": g231["subsets"]["pbmc"]["n_genes"],
                "expr_r_tot": g231["subsets"]["pbmc"]["median_pearson_r"],
                "expr_r_sb": g231["subsets"]["pbmc"]["spearman_brown_ceiling"],
                "deg_n_genes": g231["subsets"]["cd8"]["n_genes"],
                "deg_r_tot": g231["subsets"]["cd8"]["median_pearson_r"],
                "deg_r_sb": g231["subsets"]["cd8"]["spearman_brown_ceiling"],
                "passes_015_gate": g231["subsets"]["pbmc"]["passes_015_gate"],
            },
        ]
        _write_jsonl(data_dir / "noise_ceiling_cohorts.jsonl", nc_cohort_rows)
        counts["noise_ceiling_cohorts"] = len(nc_cohort_rows)

        gate3a_nc_rows = list(g27.get("gate3a_decoder_vs_ceiling", []))
        _write_jsonl(data_dir / "noise_ceiling_gate3a.jsonl", gate3a_nc_rows)
        counts["noise_ceiling_gate3a"] = len(gate3a_nc_rows)
        shutil.copyfile(NOISE_CEILING_JSON, raw_dir / "cellgemma_noise_ceiling_audit.json")

    _write_jsonl(data_dir / "all_benchmark_runs.jsonl", unified_rows)
    counts["all_benchmark_runs"] = len(unified_rows)
    (out_dir / "README.md").write_text(_build_dataset_card(counts), encoding="utf-8")
    print(
        f"Built CellGemma 8-decoder benchmark dataset bundle in {out_dir} "
        f"(default unified split: {len(unified_rows)} rows)"
    )
    return out_dir


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--repo-id", default=DEFAULT_REPO_ID, help="Target HF Dataset repo ID.")
    parser.add_argument("--upload", action="store_true", help="Create repo (if needed) and upload.")
    parser.add_argument(
        "--message",
        default="feat(dataset): Phase B 6-lineage + 8-donor dual-decoder immunome atlas (515 unified rows)",
        help="HF commit message.",
    )
    args = parser.parse_args()

    out_dir = build_bundle()
    if not args.upload:
        return

    from huggingface_hub import HfApi

    api = HfApi()
    user = api.whoami()
    print(f"Authenticated as: {user.get('name')}")
    api.create_repo(repo_id=args.repo_id, repo_type="dataset", exist_ok=True)
    info = api.upload_folder(
        folder_path=str(out_dir),
        repo_id=args.repo_id,
        repo_type="dataset",
        commit_message=args.message,
    )
    print("Dataset published:", info)


if __name__ == "__main__":
    main()
