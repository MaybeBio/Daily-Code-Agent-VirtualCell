#!/usr/bin/env python3
"""Render a 2-column OUP Bioinformatics-style PDF preview of the ISMB/ECCB 2027 Proceedings draft
and programmatically verify that it fits strictly within ISMB's hard 9-page limit.
"""

from __future__ import annotations

import re
import subprocess
from pathlib import Path

from pypdf import PdfReader

ROOT = Path(__file__).resolve().parents[2]
TEX_PATH = ROOT / "docs" / "ismb2027" / "cellgemma_ismb2027_proceedings.tex"
BIB_PATH = ROOT / "docs" / "ismb2027" / "references.bib"
OUT_HTML = ROOT / "exports" / "preprints" / "vitiligo-cellgemma-ismb2027-draft.html"
OUT_PDF = ROOT / "exports" / "preprints" / "vitiligo-cellgemma-ismb2027-draft.pdf"
CHROME = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"

FIG_SVGS = {
    "fig1_cellgemma_transfer_map": ROOT
    / "docs"
    / "figures"
    / "cellgemma"
    / "fig1_cellgemma_transfer_map.svg",
    "fig2_cellgemma_cytokine_hardened_stats": ROOT
    / "docs"
    / "figures"
    / "cellgemma"
    / "fig2_cellgemma_cytokine_hardened_stats.svg",
    "fig3_cellgemma_immunome_and_qc": ROOT
    / "docs"
    / "figures"
    / "cellgemma"
    / "fig3_cellgemma_immunome_and_qc.svg",
    "fig4_cellgemma_failure_mechanisms": ROOT
    / "docs"
    / "figures"
    / "cellgemma"
    / "fig4_cellgemma_failure_mechanisms.svg",
}


def _inline_svg(key: str) -> str:
    raw = FIG_SVGS[key].read_text(encoding="utf-8")
    raw = re.sub(r"<\?xml[^>]*\?>", "", raw).strip()
    return raw


def _parse_bib_entries(bib_text: str) -> list[tuple[str, str]]:
    entries: list[tuple[str, str]] = []
    for block in re.split(r"\n(?=@)", bib_text.strip()):
        m_key = re.match(r"@\w+\{([^,]+),", block)
        if not m_key:
            continue
        key = m_key.group(1).strip()

        def _field(name: str, b: str = block) -> str:
            m = re.search(rf"\b{name}\s*=\s*\{{(.*?)\}}(?:,|\s*\n)", b, re.S)
            if not m:
                return ""
            val = re.sub(r"\s+", " ", m.group(1)).strip()
            val = val.replace("{", "").replace("}", "").replace("\\texttt", "")
            return val

        author = _field("author").replace(" and ", ", ")
        title = _field("title")
        journal = _field("journal") or _field("publisher") or _field("howpublished")
        year = _field("year")
        vol = _field("volume")
        pages = _field("pages").replace("--", "&ndash;")
        doi = _field("doi")
        url = _field("url")
        ref = f"{author} ({year}). {title}. <em>{journal}</em>"
        if vol:
            ref += f", {vol}"
            if pages:
                ref += f":{pages}"
        if doi:
            ref += f". doi:{doi}"
        elif url:
            ref += f". {url}"
        entries.append((key, ref + "."))
    return entries


def build_html() -> str:
    bib_items = _parse_bib_entries(BIB_PATH.read_text(encoding="utf-8"))
    ref_html = "\n".join(f"<li>{text}</li>" for _k, text in bib_items)
    html = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>ISMB/ECCB 2027 Proceedings Draft &mdash; CellGemma Transfer-Boundary Audit</title>
<style>
  @page {{
    size: letter;
    margin: 0.58in 0.56in 0.60in 0.56in;
    @bottom-center {{ content: counter(page); font-family: Georgia, serif; font-size: 8pt; color: #555; }}
  }}
  body {{
    font-family: "Times New Roman", Times, Georgia, serif;
    font-size: 8.6pt;
    line-height: 1.24;
    color: #111;
    margin: 0;
  }}
  .banner {{
    font-family: -apple-system, Helvetica, Arial, sans-serif;
    font-size: 7.5pt;
    color: #1d4ed8;
    border-bottom: 1.2px solid #1d4ed8;
    padding-bottom: 3px;
    margin-bottom: 8px;
    display: flex;
    justify-content: space-between;
  }}
  h1 {{
    font-size: 13.5pt;
    line-height: 1.18;
    margin: 0 0 5px 0;
    font-weight: 700;
  }}
  .authors {{
    font-size: 9pt;
    margin: 0 0 2px 0;
  }}
  .affil {{
    font-size: 7.8pt;
    color: #444;
    margin: 0 0 8px 0;
  }}
  .abstract {{
    background: #f8fafc;
    border-top: 1px solid #cbd5e1;
    border-bottom: 1px solid #cbd5e1;
    padding: 6px 8px;
    margin-bottom: 9px;
    font-size: 8.2pt;
    line-height: 1.22;
  }}
  .abstract p {{ margin: 0 0 3px 0; }}
  .abstract p:last-child {{ margin-bottom: 0; }}
  .cols {{
    column-count: 2;
    column-gap: 0.24in;
  }}
  h2 {{
    font-family: -apple-system, Helvetica, Arial, sans-serif;
    font-size: 9.4pt;
    font-weight: 700;
    color: #0f172a;
    margin: 8px 0 3px 0;
    break-after: avoid;
  }}
  h3 {{
    font-family: -apple-system, Helvetica, Arial, sans-serif;
    font-size: 8.5pt;
    font-weight: 700;
    margin: 6px 0 2px 0;
    break-after: avoid;
  }}
  p {{ margin: 0 0 4.5px 0; text-align: justify; }}
  ul, ol {{ margin: 2px 0 5px 15px; padding: 0; }}
  li {{ margin-bottom: 2px; }}
  code {{ font-family: Menlo, Consolas, monospace; font-size: 7.7pt; }}
  figure {{
    margin: 6px 0;
    padding: 4px;
    border: 0.6px solid #e2e8f0;
    background: #fff;
    break-inside: avoid;
  }}
  figure.span-all {{
    column-span: all;
    margin: 7px 0;
  }}
  figure svg {{
    width: 100%;
    height: auto;
    display: block;
  }}
  figcaption {{
    font-size: 7.4pt;
    line-height: 1.18;
    color: #334155;
    margin-top: 3px;
    text-align: left;
  }}
  table {{
    width: 100%;
    border-collapse: collapse;
    font-size: 7.2pt;
    line-height: 1.16;
    margin: 5px 0 7px 0;
    break-inside: avoid;
  }}
  .table-span {{
    column-span: all;
    margin: 6px 0;
  }}
  th, td {{
    border-bottom: 0.5px solid #cbd5e1;
    padding: 2.5px 4px;
    text-align: left;
    vertical-align: top;
  }}
  th {{
    border-top: 1px solid #0f172a;
    border-bottom: 0.9px solid #0f172a;
    font-weight: 700;
    background: #f8fafc;
  }}
  .tcap {{
    font-size: 7.6pt;
    font-weight: 700;
    margin-bottom: 2px;
    color: #0f172a;
  }}
  .refs {{
    font-size: 7.2pt;
    line-height: 1.15;
    padding-left: 16px;
  }}
  .refs li {{ margin-bottom: 2px; }}
</style>
</head>
<body>
<div class="banner">
  <span><strong>ISMB/ECCB 2027 PROCEEDINGS DRAFT</strong> · Target COSI: MLCSB (OUP <em>Bioinformatics</em> Format Preview)</span>
  <span>Deadline: Jan 14, 2027 · Hard Limit: &le; 9 Pages</span>
</div>

<h1>Where CellGemma Transfers and Where It Does Not: A Pre-Registered Empirical Audit Across Eight Pretrained Decoders and Three Primary Human Vitiligo Cohorts</h1>
<p class="authors"><strong>Recep Sirin</strong><sup>1,*</sup></p>
<p class="affil"><sup>1</sup>Independent Researcher, The Vitiligo Initiative · Zenodo v1.7.0 Archive: <code>doi:10.5281/zenodo.25637393</code></p>

<div class="abstract">
  <p><strong>Motivation:</strong> Single-cell perturbation foundation models are increasingly proposed for zero-shot therapeutic screening, yet external evaluations rarely test where domain transfer holds versus fails in primary human disease tissue under pre-registered pass/fail gates and explicit biological noise ceilings.</p>
  <p><strong>Results:</strong> We conducted a six-stage, SHA-256 pre-registered audit (<code>PREREG-CELLGEMMA</code> V1&ndash;V6, 515 deterministic <code>bfloat16</code> scored runs) of Google DeepMind's <code>google/cellgemma-e4b</code> across 8 of its 13 pretrained Stage-2 <code>ExpressionDecoder</code> modules (<code>parse</code>, <code>dong</code>, <code>tahoe</code>, <code>l1000</code>, <code>emeraldbay</code>, <code>sciplex</code>, <code>jurkat</code>, <code>tisch</code>) grounded in three primary human vitiligo cohorts: 3D pigmented skin equivalents treated with PDE4 inhibitors (<code>GSE272551</code>), matched suction-blister skin (<code>GSE203262</code>), and 135,256 PBMCs across 8 donors (<code>GSE231794</code>). Only the two in-distribution human PBMC cytokine decoders (<code>parse</code>, <code>dong</code>) passed calibration (AUROC = 1.000, Hedges' <em>g</em> = +5.49 and +7.00; pooled exact permutation <em>p</em> = 3.33&times;10<sup>&minus;4</sup> [1/3,003, <em>g</em> = +7.44]; expanded 16-cytokine <em>p</em> = 1.25&times;10<sup>&minus;4</sup>). Across 84 matched 6-lineage contrasts, <code>parse</code> and <code>dong</code> correlated at <em>r</em> = 0.751 (<em>p</em> = 1.92&times;10<sup>&minus;16</sup>), rising to <em>r</em> = 0.809 after filtering Stage-1 single-sign token collapse (87/296 runs, 29.4%). Conversely, 0/4 cancer-line small-molecule decoders transferred to primary 3D skin (<em>r</em> = &minus;0.096 to +0.085; &minus;10.4% to +8.9% of empirical split-half DEG ceilings <em>r</em><sub>SB</sub> = 0.925&ndash;0.959), <code>jurkat</code> CRISPRi failed unexpressed skin-control specificity (AUROC = 0.479, <em>g</em> = 0.00), <code>tisch</code> registered 0/16 IFN/JAK hits (0.14%&ndash;3.76% non-fallback across 1,464 DEGs with static-prior sign flips), and 5-seed combinatorial rescues failed replication (<em>p</em> &ge; 0.24).</p>
  <p><strong>Availability and Implementation:</strong> Apache-2.0 code, pre-registration seals, Vitiligo-Bench v1.0 harness, and 515-run benchmark are archived on Zenodo (<code>https://doi.org/10.5281/zenodo.25637393</code>), GitHub (<code>https://github.com/recepsirin/vitiligo-initiative</code>), and Hugging Face (<code>vitiligo-initiative/vitiligo-cellgemma-benchmark</code>). Strictly &lt; <code>perturbation_in_vitro</code>; research use only.</p>
</div>

<div class="cols">
<h2>1 Introduction</h2>
<p>Virtual-cell foundation models promise to predict transcriptional responses to unseen drugs, cytokines, and genetic perturbations directly from baseline single-cell profiles. Google DeepMind's <code>google/cellgemma-e4b</code> (Apache-2.0) [16] pairs a Gemma 4 language-model backbone with a gene-native vocabulary (Stage 1, emitting ranked <code>+GENE</code>/<code>-GENE</code> residual tokens) and lightweight dataset-specific MLP decoders (Stage 2, <code>ExpressionDecoder</code>, trained across 13 chemical, CRISPR, cytokine, and clinical TME cohorts) that add predicted residuals onto a static dataset-wide <code>mean_delta_global</code> prior.</p>
<p>When downstream groups deploy such a model in an autoimmune disease like non-segmental vitiligo&mdash;where IFN-&gamma;/CXCL10-driven CD8<sup>+</sup> tissue-resident memory T cells (<em>T</em><sub>RM</sub>) destroy epidermal melanocytes [1&ndash;3]&mdash;the central practical question is not held-out correlation on cancer cell lines, but <em>where zero-shot transfer holds versus silently breaks on primary human tissue</em>. Three evaluation hazards routinely obscure that boundary: (i) evaluating against an unknown experimental noise floor; (ii) omitting unexpressed negative controls and static <code>mean_delta_global</code> baselines; and (iii) relying on single-seed stochastic generations or small-<em>n</em> AUROCs without reporting discrete permutation floors, effect sizes, or Stage-1 decoding artifacts.</p>
<p>We executed six sequential, SHA-256 pre-registered benchmarks (<code>PREREG-CELLGEMMA</code> V1&ndash;V6; 515 scored runs) spanning 8 decoders across three primary human vitiligo cohorts (<code>GSE272551</code>, <code>GSE203262</code>, <code>GSE231794</code>) [4&ndash;6], accompanied by a model-free 5-cohort biological split-half noise-ceiling audit and hardened small-sample statistics. Every failed modality was halted under its locked stop rule, excluded from downstream drug rankings, and published verbatim [17].</p>

<h2>2 Methods</h2>
<h3>2.1 Primary Human Vitiligo Cohorts and Baselines</h3>
<p>Prompts were constructed from real primary human profiles normalized strictly to each decoder's native library-size target (1,543 for <code>tahoe</code>; 10,000 for <code>parse</code>, <code>dong</code>, <code>jurkat</code>, <code>l1000</code>, <code>emeraldbay</code>, <code>sciplex</code>, <code>tisch</code>) and log1p-transformed:</p>
<ol>
  <li><strong>3D pigmented human skin (<code>GSE272551</code> [4]):</strong> 24 RNA-seq profiles across Low-GF and High-GF plates treated 72 h with PDE4 inhibitors (crisaborole, PF-07038124, 5 &mu;M) vs. DMSO, yielding DESeq2 ground truth (168&ndash;365 DEGs/arm) and direct cross-plate biological split-half ceilings.</li>
  <li><strong>Suction-blister skin (<code>GSE203262</code> [5]):</strong> 19,550 single cells from 6 vitiligo patients supplying lesional keratinocyte and T-cell baselines plus the derivation cohort for the locked 17-gene <em>S</em><sub>TRM</sub> relapse index.</li>
  <li><strong>Vitiligo PBMCs (<code>GSE231794</code> [6]):</strong> 135,256 QC PBMCs across 5 progressive vitiligo donors (PV1&ndash;PV5) and 3 healthy controls (HC1&ndash;HC3), partitioned into pooled PBMC, CD8<sup>+</sup>, 6 mutually exclusive immune lineages, and 8 individual donors.</li>
</ol>

<h3>2.2 Inference Contract and Hardened Statistics</h3>
<p>Every run used the verbatim <code>google/cellgemma-e4b</code> preamble, Gemma 4 turn wrapper (<code>add_special_tokens=False</code>), top-1,000 ranked baseline genes, RDKit canonical desalted SMILES, and official <code>kg_sentences.json</code> strings in deterministic <code>bfloat16</code> (<em>T</em> = 0.7, <code>max_new_tokens=512</code>, seeds [42, 101, 202, 303, 404] for multi-seed tracks, seed 42 for atlas tracks) with SHA-256 request caching. Truncated Stage-1 outputs applied an <code>eff_up</code>/<code>eff_dn</code> floor of 550; Stage-1 single-sign token collapse (<code>pure_plus</code>, <code>pure_minus</code>, <code>midway_plus_tail</code>, <code>midway_minus_tail</code>) was audited deterministically.</p>
<p>Six pre-registered stages tested: V1 (<code>tahoe</code> A549 Panobinostat sanity check + <code>GSE272551</code> + 6 JAKi vs. 4 hub suspects); V2 (<code>parse</code> 4 Th1 vs. 3 Th2/reg cytokines + <code>jurkat</code> 30 CRISPRi KDs incl. 6 unexpressed skin negatives); V3 (16-cytokine screen + exploratory rescues); V4 (5-seed robustness on 8 combinatorial arms); V5 (<code>l1000</code>, <code>emeraldbay</code>, <code>sciplex</code>, <code>dong</code>, <code>tisch</code>); and V6 (296-run dual-decoder 6-lineage &amp; 8-donor atlas). Hardened statistics compute exact exhaustive permutation <em>p</em>-values with discrete floors 1/C(<em>n</em><sub>1</sub>+<em>n</em><sub>2</sub>, <em>n</em><sub>1</sub>), bias-corrected Hedges' <em>g</em>, 10k stratified bootstrap or Fisher-<em>z</em> 95% CIs, median-centered Brown-Forsythe variance tests, and model-free split-half ceilings <em>r</em><sub>SB</sub> = 2<em>r</em><sub>tot</sub>/(1+<em>r</em><sub>tot</sub>).</p>

<h2>3 Results</h2>
<h3>3.1 Eight-Decoder Transfer-Boundary Map</h3>
<p>After passing the official in-distribution <code>tahoe</code> Panobinostat A549 sanity check (249 up / 256 down; 7/8 canonical HDACi markers recovered), zero-shot vitiligo transfer divided cleanly along lineage and perturbation-modality alignment (Table 1; Fig. 1). Only the two in-distribution human PBMC cytokine decoders (<code>parse</code>, <code>dong</code>) passed pre-registered gates, while all 4 cancer-line small-molecule decoders [7&ndash;9], immortalized T-cell CRISPRi (<code>jurkat</code> [10]), and clinical TME decoding (<code>tisch</code> [11]) failed.</p>

<div class="table-span">
<div class="tcap">Table 1. Pre-registered transfer-boundary verdicts across 8 pretrained <code>google/cellgemma-e4b</code> decoders (515 deterministic <code>bfloat16</code> runs).</div>
<table>
  <thead><tr><th>Decoder</th><th>Training Modality</th><th>Primary Vitiligo Target</th><th>Verdict</th><th>Headline Hardened Result</th></tr></thead>
  <tbody>
    <tr><td><code>parse</code></td><td>Human PBMC cytokines</td><td><code>GSE231794</code> PBMCs</td><td><strong>PASS</strong></td><td>AUROC 1.000, <em>g</em>=+5.49 (floor 1/35); pooled <em>p</em>=3.33&times;10<sup>&minus;4</sup>; 10v6 <em>p</em>=1.25&times;10<sup>&minus;4</sup></td></tr>
    <tr><td><code>dong</code></td><td>Combinatorial PBMC cytokines</td><td><code>GSE231794</code> PBMCs</td><td><strong>PASS</strong></td><td>AUROC 1.000, <em>g</em>=+7.00 (floor 1/35); triple-storm SD 2.70&times; lower (CI [1.16, 7.41])</td></tr>
    <tr><td><code>tahoe</code></td><td>Cancer scRNA small molecules</td><td><code>GSE272551</code> + 2 cohorts</td><td><strong>FAIL</strong></td><td>Crisaborole <em>r</em>=+0.051 (5.3% of <em>r</em><sub>SB</sub>=0.959); PF-07038124 <em>r</em>=&minus;0.096; JAKi AUROC 0.375&ndash;0.500</td></tr>
    <tr><td><code>l1000</code></td><td>Bulk cancer small molecules</td><td><code>GSE272551</code> 3D skin</td><td><strong>FAIL</strong></td><td>Crisaborole <em>r</em>=+0.027 (2.8% ceiling); neg. ctrl Haloperidol <em>r</em>=+0.037</td></tr>
    <tr><td><code>emeraldbay</code></td><td>Cancer scRNA small molecules</td><td><code>GSE272551</code> 3D skin</td><td><strong>FAIL</strong></td><td>Crisaborole <em>r</em>=+0.081 (8.5% ceiling, <em>p</em>=0.20); PF-07038124 <em>r</em>=&minus;0.011</td></tr>
    <tr><td><code>sciplex</code>*</td><td>Cancer scRNA small molecules</td><td><code>GSE272551</code> 3D skin</td><td><strong>FAIL*</strong></td><td>Crisaborole <em>r</em>=+0.085 (<em>p</em>=0.18); Haloperidol <em>r</em>=+0.095 (unadjusted 1-index offset)</td></tr>
    <tr><td><code>jurkat</code></td><td>Immortalized T-cell CRISPRi</td><td><code>GSE231794</code> PV CD8<sup>+</sup></td><td><strong>FAIL</strong></td><td>AUROC 0.479 (CI [0.167, 0.792], <em>g</em>=0.00) vs. unexpressed skin controls (KRT14/MITF/EDNRB)</td></tr>
    <tr><td><code>tisch</code></td><td>Clinical TME (<code>TISCH2</code>)</td><td><code>GSE231794</code> CD8<sup>+</sup></td><td><strong>FAIL</strong></td><td>0/16 IFN/JAK hits; 0.14%&ndash;3.76% non-fallback across 1,464 DEGs; prior sign flips</td></tr>
  </tbody>
</table>
</div>

<figure class="span-all">
  {_inline_svg("fig1_cellgemma_transfer_map")}
  <figcaption><strong>Figure 1.</strong> Eight-decoder transfer-boundary map and small-molecule noise-ceiling deficit across 12 Track 3A runs on <code>GSE272551</code> DEGs compared against static <code>mean_delta_global</code> baselines and empirical cross-plate split-half ceilings (<em>r</em><sub>SB</sub> = 0.959 Crisaborole, 0.925 PF-07038124).</figcaption>
</figure>

<h3>3.2 Small-Molecule Domain Shift vs. Biological Noise Ceilings</h3>
<p>Across all 12 small-molecule runs on <code>GSE272551</code>, zero drug &times; decoder pairs beat the static <code>mean_delta_global</code> prior at <em>p</em> &lt; 0.05 (Fig. 1B). Model-free cross-plate split-half analysis ruled out an experimental noise floor: whole-transcriptome reproducibility reached <em>r</em><sub>tot</sub> = +0.454 (<em>r</em><sub>SB</sub> = 0.624) for crisaborole and +0.442 (<em>r</em><sub>SB</sub> = 0.613) for PF-07038124, while DESeq2 DEG ceilings reached <em>r</em><sub>tot</sub> = +0.921 (<em>r</em><sub>SB</sub> = 0.959) and +0.860 (<em>r</em><sub>SB</sub> = 0.925), with cross-PDE4i DEG agreement <em>r</em> = +0.966 (584 union DEGs). All four decoders therefore captured only &minus;10.4% to +8.9% of the biological ceiling, and the off-target negative control haloperidol matched or outperformed PDE4 inhibitors in 3/4 decoders. In Gate 1B, <code>tahoe</code> failed to separate 6 JAK inhibitors from 4 off-target hub drugs across PV CD8<sup>+</sup> T cells (AUROC 0.500, <em>g</em> = +0.04), lesional T cells (0.375), and lesional keratinocytes (0.396, hallucinating <code>+CD8A</code>/<code>+GZMB</code> inside epithelial cells).</p>

<h3>3.3 Hardened PBMC Cytokine Calibration &amp; Multi-Seed Variance</h3>
<p>Because an individual 4-vs-3 test has discrete permutation floor 1/C(7,4) = 0.0286, we hardened calibration across effect sizes, pooled independent decoders, and the expanded 16-cytokine Axis 3A panel (Table 2; Fig. 2). Pooling standardized within-decoder scores tightened exact permutation significance to <em>p</em> = 3.33&times;10<sup>&minus;4</sup> (1/3,003, <em>g</em> = +7.44; <em>p</em> = 7.77&times;10<sup>&minus;5</sup> including clinically failed TNF), and the 16-cytokine screen hit <em>p</em> = 1.25&times;10<sup>&minus;4</sup> (1/8,008, <em>g</em> = +3.55). Conversely, 5-seed multi-cytokine rescues (<code>IL22</code> <em>p</em> = 0.891, <code>IL4</code> <em>p</em> = 0.939, <code>IL1RN</code> <code>parse</code> <em>p</em> = 0.331 / <code>dong</code> <em>p</em> = 0.242) failed replication due to Stage-1 backbone bimodality; <code>dong</code> compressed triple-storm SD 2.70&times; (0.139 vs. 0.376, bootstrap CI [1.16, 7.41], Brown-Forsythe <em>p</em> = 0.148).</p>

<div class="tcap">Table 2. Hardened small-sample PBMC cytokine calibration (<code>GSE231794</code>).</div>
<table>
  <thead><tr><th>Test (<code>IFN_JAK</code> LFC)</th><th><em>n</em></th><th><em>g</em></th><th>Gap</th><th>Exact <em>p</em> (Floor)</th></tr></thead>
  <tbody>
    <tr><td><code>parse</code> (Th1 vs Th2/reg)</td><td>4v3</td><td>+5.49</td><td>+0.613</td><td>0.0286 (1/35)</td></tr>
    <tr><td><code>dong</code> (Th1 vs Th2/reg)</td><td>4v3</td><td>+7.00</td><td>+0.346</td><td>0.0286 (1/35)</td></tr>
    <tr><td><strong>Pooled <code>parse+dong</code> (<em>z</em>)</strong></td><td>8v6</td><td><strong>+7.44</strong></td><td>+1.257<em>z</em></td><td><strong>3.33&times;10<sup>&minus;4</sup></strong> (1/3,003)</td></tr>
    <tr><td><strong>Pooled incl. TNF (<em>z</em>)</strong></td><td>8v8</td><td><strong>+6.96</strong></td><td>+1.178<em>z</em></td><td><strong>7.77&times;10<sup>&minus;5</sup></strong> (1/12,870)</td></tr>
    <tr><td><strong>Expanded Axis 3A</strong></td><td>10v6</td><td><strong>+3.55</strong></td><td>+0.088</td><td><strong>1.25&times;10<sup>&minus;4</sup></strong> (1/8,008)</td></tr>
  </tbody>
</table>

<figure class="span-all">
  {_inline_svg("fig2_cellgemma_cytokine_hardened_stats")}
  <figcaption><strong>Figure 2.</strong> Hardened PBMC cytokine calibration (<strong>A</strong>) and 5-seed multi-cytokine stability (<strong>B</strong>) on <code>GSE231794</code>, illustrating non-overlapping gaps, pooled exact <em>p</em> = 3.33&times;10<sup>&minus;4</sup>, null combinatorial rescues, and <code>dong</code>'s 2.70&times; SD compression.</figcaption>
</figure>

<h3>3.4 Immunome Atlas, Sign-Collapse QC, &amp; 8-Donor Blunting</h3>
<p>Across 84 matched 6-lineage contrasts (168 runs, Track 4A), <code>parse</code> and <code>dong</code> agreed at <em>r</em> = 0.751 (95% CI [0.640, 0.832], <em>p</em> = 1.92&times;10<sup>&minus;16</sup>, 95.2% sign concordance; Fig. 3A). Stage-1 sign-collapse QC flagged 87/296 atlas runs (29.4%: 52/168 Track 4A, 35/128 Track 4B; Fig. 3B). Filtering to balanced pairs (<em>n</em> = 47) lifted concordance to <em>r</em> = 0.809 ([0.679, 0.889], <em>p</em> = 6.14&times;10<sup>&minus;12</sup>). Across 8 individual donors (Track 4B), <code>parse</code> showed CD8<sup>+</sup> IL15 &Delta;<em>S</em><sub>TRM</sub> ceiling blunting in vitiligo donors (<em>g</em> = &minus;4.26, exact perm <em>p</em> = 1/56 = 0.0179; Fig. 3C), while <code>dong</code> moved concordantly (&minus;0.031, <em>g</em> = &minus;0.36, <em>p</em> = 0.51) without reaching significance.</p>

<figure class="span-all">
  {_inline_svg("fig3_cellgemma_immunome_and_qc")}
  <figcaption><strong>Figure 3.</strong> Dual-decoder 6-lineage Immunome Atlas and Stage-1 sign-collapse QC (296 runs): cross-decoder correlation lifting 0.751 &rarr; 0.809 after QC (<strong>A</strong>), collapse modes (<strong>B</strong>), and 8-donor CD8<sup>+</sup> IL15 &Delta;<em>S</em><sub>TRM</sub> blunting (<strong>C</strong>).</figcaption>
</figure>

<h3>3.5 Silent Failure Modes Caught Only by Controls</h3>
<p>Two out-of-distribution failure mechanisms demonstrate why naive scoring without negative controls or prior decomposition misleads (Fig. 4):</p>
<ol>
  <li><strong>Lineage-regression false positives (<code>jurkat</code> CRISPRi):</strong> <code>KD:JAK1</code> (&minus;0.291) and <code>KD:STAT1</code> (&minus;0.191) appeared plausible alone, yet unexpressed skin-only controls with 0&ndash;40 baseline counts in CD8<sup>+</sup> T cells (<code>KRT14</code> &minus;0.190, <code>MITF</code> &minus;0.163, <code>EDNRB</code> &minus;0.114) produced identical cytotoxic drops (8 positive vs. 6 skin negatives: AUROC 0.479, CI [0.167, 0.792], <em>g</em> = 0.00, <em>p</em> = 0.575).</li>
  <li><strong>Non-fallback sparsity and prior sign flips (<code>tisch</code>):</strong> Across 1,464 PV CD8<sup>+</sup> DEGs, per-sample non-fallback rates spanned 0.14%&ndash;3.76% with 0/16 IFN/JAK hits. On Anti-PD-1 + Anti-CTLA-4 (38 emitted DEGs), Stage-1 sign concordance was 11/38 (28.9%, <em>p</em> = 0.0139), Stage-2 <code>res_vec</code> was 15/38 (39.5%), and total <code>pred-ctrl</code> was 16/38 (42.1%) vs. 17/38 (44.7%) for static <code>mean_shift</code> alone. On <code>NKG7</code>, Stage 1 emitted <code>-NKG7</code> and Stage 2 predicted <code>res_vec</code> = &minus;0.321, yet adding <code>mean_shift</code> = +0.434 flipped total <code>pred-ctrl</code> to +0.113.</li>
</ol>

<figure class="span-all">
  {_inline_svg("fig4_cellgemma_failure_mechanisms")}
  <figcaption><strong>Figure 4.</strong> Pre-registered control mechanisms catching silent errors: <code>jurkat</code> CRISPRi unexpressed skin negatives (<strong>A</strong>) and <code>tisch</code> three-way sign decomposition, <code>NKG7</code> prior-flip waterfall, and non-fallback sparsity (<strong>B</strong>).</figcaption>
</figure>

<h2>4 Discussion and Limitations</h2>
<p>Zero-shot <code>google/cellgemma-e4b</code> transfer held cleanly only when both cell lineage and perturbation modality matched training (<code>parse</code>, <code>dong</code>), motivating four mandatory guardrails for primary-tissue foundation-model audits: (i) model-free split-half noise ceilings [12, 13]; (ii) unexpressed negative controls alongside static <code>mean_delta_global</code> baselines; (iii) Stage-1 sign-collapse QC and &ge;5-seed combinatorial testing; and (iv) separate reporting of Stage-1 sign, Stage-2 <code>res_vec</code>, total <code>pred-ctrl</code>, and non-fallback fraction. Grounded in vitiligo clinical benchmarks [14, 15], we release the model-agnostic <code>Vitiligo-Bench v1.0</code> submission harness so external virtual-cell models can be scored against identical noise ceilings [17].</p>
<p><strong>Limitations:</strong> (1) Stage-1 <code>max_new_tokens=512</code> truncated 12/12 small-molecule runs (applying an <code>eff_up</code>/<code>eff_dn</code> floor of 550); (2) <code>sciplex</code> carries an unadjusted 1-index gene offset (<code>FAIL*</code>; excluding it still leaves 0/3 un-caveated decoders passing); (3) Track 3C <code>tisch</code> used <em>n</em> = 1 (seed 42) and multi-seed variance used <em>N</em> = 5; (4) all predictions remain strictly below <code>perturbation_in_vitro</code>.</p>

<h2>Funding &amp; Competing Interests</h2>
<p>No external funding; no competing interests. Exclusively public, de-identified NCBI GEO cohorts were analyzed; IRB approval was not required.</p>

<h2>References</h2>
<ol class="refs">
{ref_html}
</ol>
</div>
</body>
</html>
"""
    return html


def main() -> None:
    assert TEX_PATH.is_file(), f"Missing {TEX_PATH}"
    OUT_HTML.parent.mkdir(parents=True, exist_ok=True)
    OUT_HTML.write_text(build_html(), encoding="utf-8")
    subprocess.run(
        [
            CHROME,
            "--headless=new",
            "--disable-gpu",
            "--no-pdf-header-footer",
            f"--print-to-pdf={OUT_PDF}",
            f"file://{OUT_HTML.resolve()}",
        ],
        check=True,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    reader = PdfReader(str(OUT_PDF))
    n_pages = len(reader.pages)
    print(f"Wrote {OUT_PDF} ({OUT_PDF.stat().st_size:,} bytes, {n_pages} pages)")
    if n_pages > 9:
        raise SystemExit(f"ISMB 2027 hard limit exceeded: {n_pages} > 9 pages!")
    print(f"PASS: strictly within ISMB/ECCB 2027 9-page limit ({n_pages}/9 pages)")


if __name__ == "__main__":
    main()
