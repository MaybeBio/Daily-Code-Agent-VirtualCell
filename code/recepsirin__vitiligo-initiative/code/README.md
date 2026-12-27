# Vitiligo Initiative

<p>
  <a href="https://github.com/recepsirin/vitiligo-initiative/actions/workflows/ci.yml"><img src="https://github.com/recepsirin/vitiligo-initiative/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <a href="https://doi.org/10.5281/zenodo.25637393"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.25637393.svg" alt="DOI"></a>
  <a href="https://huggingface.co/spaces/vitiligo-initiative/vitiligo-discovery-suite"><img src="https://img.shields.io/badge/🤗%20Space-Live%20Discovery%20Suite-yellow.svg" alt="Hugging Face Space"></a>
  <a href="https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/LICENSE"><img src="https://img.shields.io/badge/License-Apache_2.0-blue.svg" alt="License: Apache 2.0"></a>
  <a href="https://www.python.org/downloads/"><img src="https://img.shields.io/badge/python-3.11%2B-blue.svg" alt="Python 3.11+"></a>
</p>

> **Open, verifiable evidence for vitiligo research.** Every source is public, every number traces deterministically to a stored record, and every forecast and omics audit is SHA-256 pre-registered before evaluation—honest negative results published verbatim.

*Research and educational software only—not a medical device, clinical protocol, or medical advice.*

---

## Start here by role

| If you are a… | Start here |
|---|---|
| **Clinician or wet-lab dermatologist** | Search **`216` actively recruiting trials** across 51 countries via the standalone [**Recruiting Trial Finder**](https://vitiligo-initiative-vitiligo-discovery-suite.static.hf.space/trial-finder.html) ([`Global Access Audit`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/safety-access/trial-access-geography-audit.md)), explore harmonized JAK trial tables & topical `KIT` safety on the [**Live Discovery Space**](https://huggingface.co/spaces/vitiligo-initiative/vitiligo-discovery-suite), or review the powered Apache-2.0 ex-vivo assay protocol & Lab/CRO SOW ([`VAL-NICHE-2026-V1 Protocol`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/durability/val-niche-wetlab-protocol.md) · [`Lab/CRO SOW & BOM`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/durability/val-niche-sow-and-bom.md) · [`Seal #33 Receptor Rescue`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/repigmentation/trophic-receptor-rescue-result.md) · [`Seal #34 Co-Formulation & FAERS`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/durability/topical-coformulation-exposure-safety-result.md)). |
| **Open Targets, Monarch, or spatial/single-cell scientist** | Inspect the [`6-Layer 33-Target Matrix`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/target-convergence-matrix.md), the [`57-GEO Cross-Seal Synthesis`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/cross-seal-evidence-synthesis.md), the [`Biolink 4.2 / KGX Federation Pack`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/federation/README.md) (`MONDO:0008661`, `6,737` direct CC BY 4.0 edges), and Seals #29–#34: [`105-biopsy NNLS deconvolution`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/durability/biopsy-compartment-deconv-result.md), [`8 µm Visium HD L–R niche`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/durability/spatial-lr-niche-result.md), [`9,575-patient CT.gov KIT safety proof`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/durability/human-genetics-druggability-result.md), [`ChEMBL 37 potency & topical permeation`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/durability/topical-potency-selectivity-result.md), [`TROPHIC_5g receptor-blindness rescue`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/repigmentation/trophic-receptor-rescue-result.md), and [`cutaneous ADME & openFDA FAERS`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/durability/topical-coformulation-exposure-safety-result.md). |
| **Bio-FM or ML researcher** | Submit to [**Vitiligo-Bench v1.0**](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/benchmark/README.md) (noise-ceiling virtual-cell benchmark), inspect our pre-registered audits of [`google/cellgemma-e4b`](https://huggingface.co/datasets/vitiligo-initiative/vitiligo-cellgemma-benchmark) ([`Standalone Preprint`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/cellgemma-preprint-draft.md) · [`ISMB/ECCB 2027 LaTeX`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/ismb2027/cellgemma_ismb2027_proceedings.tex)), [`google/embeddinggemma-biomed`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/embeddinggemma/README.md) (`HAI-DEF`), segregated [`AlphaFold Kinome × ChEMBL 37`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/kinome/README.md) (`CC BY-NC 4.0`), and our open [`Knowledge Graph`](https://huggingface.co/datasets/vitiligo-initiative/vitiligo-knowledge-graph) (`95,238` edges, [`KGX TSVs`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/federation/README.md), [`Zero-Leakage Temporal GNN Backtest`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/gnn-temporal-backtest.md)). |

---

## Headline Verified Findings (`34/34` SHA-256 Pre-Registered Seals)

- **Biomarker assay design (Seals #12–#16, #20, #29):** Across 1 mm punches, scRNA-seq (`24,634` cells), `8 µm` Visium HD (`117,559` bins), and non-circular 105-biopsy NNLS deconvolution (`r = 0.979`), **`90.7%`** of skin `S1PR1` resides in dermal endothelium (`115 µm` deep) and statistical residualization cannot rescue shallow 1 mm punch $S_{\text{TRM}}$ (`AUROC 0.573 -> 0.566`). Prospective durability substudies require suction blisters or epidermal separation; meanwhile, the 12-gene follicular reservoir score ($S_{\text{McSC}}$) replicated across **`6/6`** cohorts ($p = 3.5 \times 10^{-10}$).
- **Cross-modal `KIT` depigmentation, `JAK1`-escape repurposing, `TROPHIC_5g` rescue & topical co-formulation safety (Seals #30–#34):** `IFN-γ` directly strips `5` melanocyte trophic receptors (`KIT`, `MET`, `EDNRB`, `FZD1`, `CDH1`) in `4/4` human donors (`N6`), and NB-UVB non-responders (`GSE256271`) collapse by `−2.76 log2` across the same panel (`AUROC 0.938`, `KIT −5.55`, `FZD1 −5.66`; Seal #33). While `JAK1` knockdown (`GSE234070`) rescues `KIT` (`+0.735`) without lifting `EDNRB` (`−0.289`), topical PDE4 inhibition (`GSE272551`) lifts `EDNRB` (`+0.490`) + pigment enzymes (`+0.510`). Across `9,575` ClinicalTrials.gov v2 active patients (`G4`), clean `Zero-Onc` escape leads produced **`0/6,350` (`0.00%`)** pigment AEs vs. **`94/3,225` (`2.91%`, $p = 1.5 \times 10^{-45}$)** on `KIT`-colliding `CSF1R` TKIs; full-proteome `ChEMBL 37` caught both previously unflagged `CSF1R` TKIs (`LINIFANIB` `KIT 8.77`, `EDICOTINIB` `KIT 7.70`; `6/6` assayed TKIs hit `KIT` vs. `0/12` non-kinase leads, $p = 2.6 \times 10^{-4}$). In Seal #34 (`5/5` gates pass), cutaneous `CES1`/`CES2` esterase vs. trace `CYP3A4` ($p = 2.92 \times 10^{-19}$), pH-5 ionization/flux modeling, and `21,053,772` openFDA FAERS reports qualified **`RUXOLITINIB + ROFLUMILAST`** as the sole `SINGLE_VEHICLE_COMPATIBLE_LEAD` alongside `MAVORIXAFOR`, `NETARSUDIL`, `VILAZODONE`, `MARAVIROC`, and selective biologics (`AXATILIMAB`, `EMAPALUMAB`, `BASILIXIMAB`) for the [`VAL-NICHE-2026-V1` SOW](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/durability/val-niche-sow-and-bom.md) (`< perturbation_in_vitro`).
- **Prospective clinical trial forecasting (Seals #1–#10, #23b):** `60` sealed forecast records (`59` responder-rate forecasts + `1` Tranquillo LTE durability withdrawal forecast). Challenger `v0.5` won the resolved prospective STOP-V1/V2 week-52 T-VASI50 test by `+4.19` nats (Bayes factor $\approx 66\text{:}1$).
- **Foundation-model stress tests (`CellGemma`, `EmbeddingGemma`, `AlphaFold Kinome`):** On `google/cellgemma-e4b`, both PBMC cytokine decoders passed (`AUROC 1.000`) while `0/4` cancer-line drug decoders transferred to 3D human skin (`r = -0.096..+0.085` vs. split-half DEG ceiling `r_SB = 0.93..0.97`). On `google/embeddinggemma-biomed` (`HAI-DEF`), bidirectional whole-skin ↔ blister transfer reached `AUROC 0.8695` (`+0.261` over PCA-50) with `0.8236` centroid-centered zero-shot `Text -> Single-Cell` (`1.000` `S1PR1+` vascular vs. T-cell).

![Seal #32: Topical Permeation, ChEMBL 37 Potency, Hidden KIT Collisions & Skin Target Safety](https://github.com/recepsirin/vitiligo-initiative/raw/HEAD/docs/figures/methods/fig16_topical_potency_kit_selectivity.svg)

<details>
<summary><b>View Seal #31 Figure 15 — Human Causal Genetics, gnomAD LOEUF & 9,575-Patient CT.gov KIT Safety Proof</b></summary>

![Seal #31: Human Genetics, gnomAD Constraint, Zero-Onc Repurposing & ClinicalTrials.gov Safety](https://github.com/recepsirin/vitiligo-initiative/raw/HEAD/docs/figures/methods/fig15_human_genetics_druggability_safety.svg)

</details>

---

## What is here

| Component | Summary | Entry point |
|---|---|---|
| **Evidence Engine** | Local-first SQLite corpus (`14,914` docs, `2,239` trials across 19 registries) with hybrid `BM25 + BGE-small-en-v1.5` RRF search (`90%` Hit@1 on exact IDs) and live `/api/validations`, `/api/synthesis`, `/api/targets/matrix`, and `/api/kinome` dashboards checking all `34/34` seals. | `vitiligo serve` · `vitiligo search --mode hybrid` |
| **JAK-Inhibitor Atlas** | Harmonized arm × endpoint × week trial table with strict analysis-population rules and assumption-free Manski attrition bounds ([`curation/`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/curation)). | `vitiligo report jak` · `vitiligo report jak-arms` |
| **Scenario Forecasting** | Bayesian ordered-probit MBMA (`v0.2` default) forecasting responder rates by drug, dose, and week across `60` sealed prospective forecasts and `34/34` verified pre-registrations (`29` Apache-2.0/CC-BY + `4` `CC BY-NC` + `1` `HAI-DEF`). | [`docs/jak-scenario-model.md`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/jak-scenario-model.md) · [`forecasts/`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/forecasts/README.md) |
| **Mechanisms & Discovery Loop** | Six verified falsifiable mechanistic hypotheses (`vitiligo mechanism verify`: `6/6` pass) placed on a causal ladder, plus a sequential FDR-controlled ($\le 10\%$) discovery loop. | `vitiligo mechanism list` · [`docs/mechanisms/`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/mechanisms/README.md) |
| **Knowledge Graph, KGX & GNN** | `18,309` entities and `95,238` directed edges (`41.6%` empirical measurements) with a permissive `CC-BY-4.0` [`Biolink 4.2 / KGX Federation Export`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/federation/README.md) (`MONDO:0008661`, `17,090` deduplicated nodes / `92,816` edges, live under `kgx/` on HF), fine-tuned BiomedBERT extractor (`0.730` BioRED pair F1; [`Structural Audit & Blinded N=400 Workbench`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/relations/extractor-validation-protocol.md)), and [`Zero-Leakage Temporal GNN Backtest`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/gnn-temporal-backtest.md). | [KG + KGX Dataset](https://huggingface.co/datasets/vitiligo-initiative/vitiligo-knowledge-graph) · [`Federation Pack`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/federation/README.md) · [GNN Model](https://huggingface.co/vitiligo-initiative/vitiligo-relational-gnn) |
| **Bio-FM & Kinome Benchmarks** | Pre-registered audits of `google/cellgemma-e4b` (`515` runs), segregated `CC BY-NC 4.0` AlphaFold Kinome × `ChEMBL 37` / 3D AFDB v6 / `CT.gov` AE safety (Seals #24–#27), and segregated `HAI-DEF` `google/embeddinggemma-biomed` (Seal #28). | [CellGemma](https://huggingface.co/datasets/vitiligo-initiative/vitiligo-cellgemma-benchmark) · [`docs/kinome/`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/kinome/README.md) · [`docs/embeddinggemma/`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/embeddinggemma/README.md) |
| **Translational Discovery Suite** | Static public Hugging Face Space for exploring trials, Phase 3 toplines, maintenance economics, the 33-target matrix, verification ledger, and CSV/JSON exports with zero backend calls. | [Live Space](https://huggingface.co/spaces/vitiligo-initiative/vitiligo-discovery-suite) |

**Nothing on the served page is generated.** Every displayed figure traces deterministically to a public trial registry, curated table, or open dataset; there is no generative LLM API client anywhere in this repository.

---

## Trial-results display rules

The clinician trial table reports **week 24**—the shared primary endpoint across registered vitiligo JAK trials—under four strict anti-bias filters:
- **Largest arm per drug and dose wins** (a 7-patient arm at 85.7% never outranks a 222-patient trial at 30.9%).
- **Randomized cohort integrity:** open-label extensions appear in a separate labeled column so shrinking denominators never masquerade as controlled response rates.
- **Blinded central reading over site rating** whenever both are posted.
- **No mixing of facial (`F-VASI`) vs. whole-body (`T-VASI`)** or monotherapy vs. phototherapy arms; adverse events stay linked to full registry context rather than flattened summary cells.

---

## Quick start

Python 3.11+.

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"            # add ,model for Bayesian scenario forecasting
cp .env.example .env               # set NCBI_EMAIL; optional NCBI_API_KEY

vitiligo db init
vitiligo ingest pubmed && vitiligo ingest pmc && vitiligo ingest ctgov
vitiligo embed run && vitiligo graph seed
vitiligo serve                     # http://127.0.0.1:8765
```

The corpus (`data/vitiligo.db`) is built locally and never committed (`./scripts/ingest/sync-engine.sh` runs the full ingest). Verify all `34/34` cryptographic seals and `6/6` mechanisms offline anytime:

```bash
python scripts/model/verify_preregistrations.py
vitiligo mechanism verify --structure-only
vitiligo search "JAK inhibitor repigmentation in non-segmental vitiligo" --mode hybrid
vitiligo report jak-arms --csv exports/jak-arms.csv
```

---

## Documentation & Manuscripts

See the full index in **[`docs/README.md`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/README.md)**:

| Area | Key Documents |
|---|---|
| **Preprint Manuscripts** | [`methods-preprint-draft.md`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/methods-preprint-draft.md) (`v2.0`, 17 Apache-2.0 SVGs) · [`cellgemma-preprint-draft.md`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/cellgemma-preprint-draft.md) (`v1.0`, 4 SVGs) · [`ISMB/ECCB 2027 LaTeX`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/ismb2027/cellgemma_ismb2027_proceedings.tex) · [`forecasting-preprint-draft.md`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/forecasting-preprint-draft.md) (`v0.3`, 3 SVGs) · [`kinome-preprint-draft.md`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/kinome/kinome-preprint-draft.md) (`v1.1`, `CC BY-NC 4.0`, 3 SVGs) — offline HTML/PDF via `scripts/review/render_preprints.py` |
| **Pre-Registered Audits (`34/34`)** | [`cross-seal-evidence-synthesis.md`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/cross-seal-evidence-synthesis.md) · [`target-convergence-matrix.md`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/target-convergence-matrix.md) · [`Seal #31 Genetics & CT.gov`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/durability/human-genetics-druggability-result.md) · [`Seal #32 Topical & ChEMBL`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/durability/topical-potency-selectivity-result.md) · [`Seal #33 Receptor Rescue`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/repigmentation/trophic-receptor-rescue-result.md) · [`Seal #34 Co-Formulation & FAERS`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/durability/topical-coformulation-exposure-safety-result.md) · [`Kinome (CC BY-NC)`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/kinome/README.md) · [`EmbeddingGemma (HAI-DEF)`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/embeddinggemma/README.md) |
| **KG Federation & Validation** | [`federation/README.md`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/federation/README.md) (`Biolink 4.2` / `KGX` / `MONDO:0008661` · [`kghub-manifest.yaml`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/federation/kghub-manifest.yaml) · [`bioregistry-entry.json`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/federation/bioregistry-entry.json)) · [`relations/extractor-validation-protocol.md`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/relations/extractor-validation-protocol.md) (`N=400` offline [`annotator-workbench.html`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/relations/annotator-workbench.html)) |
| **Clinical & Health Econ** | [`spread/arrest-definition-draft.md`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/spread/arrest-definition-draft.md) · [`repigmentation/`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/repigmentation/README.md) · [`durability/`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/durability/README.md) · [`mechanisms/`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/mechanisms/README.md) · [`safety-access/`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/safety-access/README.md) |
| **Architecture & Ops** | [`architecture.md`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/architecture.md) · [`engine.md`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/engine.md) · [`deploy.md`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/deploy.md) · [`discovery-loop-plan.md`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/discovery-loop-plan.md) · [`roadmap.md`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/roadmap.md) |

[CONTRIBUTING](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/CONTRIBUTING.md) · [SECURITY](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/SECURITY.md) · [CHANGELOG](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/CHANGELOG.md)

---

## Status, licensing & citation

`v1.7.0` is the current release. Core code and analyses are licensed [Apache 2.0](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/LICENSE) ([NOTICE](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/NOTICE)); `ChEMBL 37` biochemical annotations carry `CC BY-SA 3.0` attribution; segregated non-commercial companion audits ([`docs/kinome/`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/kinome/README.md) `CC BY-NC 4.0`, [`docs/embeddinggemma/`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/embeddinggemma/README.md) `HAI-DEF`) are strictly excluded from Apache-2.0 Zenodo archives.

Questions and collaboration ideas: [GitHub Discussions](https://github.com/recepsirin/vitiligo-initiative/discussions) · Bugs: [Issues](https://github.com/recepsirin/vitiligo-initiative/issues).

If you use this software, knowledge graph, or sealed audits in research, please cite [`CITATION.cff`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/CITATION.cff) or the Zenodo archive (concept DOI for all versions: [10.5281/zenodo.25288392](https://doi.org/10.5281/zenodo.25288392); published `v1.7.0`: [10.5281/zenodo.25637393](https://doi.org/10.5281/zenodo.25637393)).
