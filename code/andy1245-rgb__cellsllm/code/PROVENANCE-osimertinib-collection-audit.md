# PROVENANCE — osimertinib-collection-audit

Companion to `docs/osimertinib-collection-audit.md`.
Format: value | source URL | date accessed. Probe scratch: `/tmp/h5range/` (`h5obs.py`, `extra.py`,
`split.py`, `greedy.py`, `onecmd.py`, `count_min.py`, `allcells.json`, `epi.json`, `histo.json`,
`extra_allcells.json`, `coll.json`).

## Endpoints touched

| What | Source URL | Date accessed | HTTP | Bytes |
|---|---|---|---|---|
| Collection JSON | `https://api.cellxgene.cziscience.com/curation/v1/collections/df8ef04c-7a87-49d4-a127-f8d653d89d91` | 2026-12-21 | 200 | 21,686 |
| H5AD "Epithelial cells" 2,778,252,472 B | `https://datasets.cellxgene.cziscience.com/e5182b2b-d426-4b2a-b35c-7d351eaca64b.h5ad` | 2026-12-21 | 206 (range) | 1,024 + 151,020 |
| H5AD "All cells" 4,942,773,153 B | `https://datasets.cellxgene.cziscience.com/0e9b7016-e1ee-48c6-b771-c472a6d54af9.h5ad` | 2026-12-21 | 206 (range) | 201,316–447,100 per probe |
| H5AD "Histotime" 2,057,201,664 B | `https://datasets.cellxgene.cziscience.com/2c30a443-bb71-4a3b-8b6c-e4a670d32641.h5ad` | 2026-12-21 | 206 (range) | 215,848 |

No H5AD body was downloaded. Total transferred across all probes: **1,075,490 B (1.08 MB)**, 0.011%
of the 9,778,226,899-byte corpus. No 403, no Cloudflare challenge, no 429, no rate-limit header.
No account, no licence accepted.

## Values

| number | value | source | date accessed |
|---|---|---|---|
| collection name | Coupled MAPK output and lineage identity define modes of osimertinib resistance in EGFR-mutant lung adenocarcinoma | collection JSON (`coll.json`) | 2026-12-21 |
| DOI | 10.1016/j.ccell.2026.11.005 | collection JSON | 2026-12-21 |
| collection_id | df8ef04c-7a87-49d4-a127-f8d653d89d91 | collection JSON | 2026-12-21 |
| n_datasets | 3 | collection JSON | 2026-12-21 |
| dataset ids | b88fb062-22b7-4a43-9ba8-193ed6fd80cf / 5a275cdb-b930-479a-b898-fe878cd1674e / 169fd200-5a06-44ca-b22f-995692203a8a | collection JSON | 2026-12-21 |
| cell counts | 219764 / 454943 / 146703 | collection JSON `datasets[].cell_count`; cross-checked `obs/cell_type` codes length = same in all three H5AD | 2026-12-21 |
| schema_version | 7.1.0 (all 3 datasets) | collection JSON | 2026-12-21 |
| assay | 10x 3' v3 + 10x 3' v4 (v3 382989 / v4 71954 in All cells) | collection JSON `assay[]`; counts from H5AD `obs/assay` | 2026-12-21 |
| organism | Homo sapiens | collection JSON | 2026-12-21 |
| **cell_type classes (All cells)** | **9** | H5AD `obs/cell_type/categories`; matches collection JSON `cell_type` list | 2026-12-21 |
| cell_type labels | B cell, T cell, endothelial cell, epithelial cell, fibroblast, mast cell, myeloid cell, neoplastic cell, plasma cell | both | 2026-12-21 |
| per-class counts (All cells) | neoplastic cell 163651, T cell 72009, myeloid cell 64504, epithelial cell 56113, fibroblast 50516, endothelial cell 19285, B cell 17208, plasma cell 6883, mast cell 4774 | H5AD `obs/cell_type` codes bincount (`allcells.json`) | 2026-12-21 |
| missing cell_type codes | 0 | same | 2026-12-21 |
| cell_type classes (Epithelial) | 2 (neoplastic cell 163651, epithelial cell 56113) | H5AD `obs/cell_type` (`epi.json`) | 2026-12-21 |
| cell_type classes (Histotime) | 1 (neoplastic cell 146703) | H5AD `obs/cell_type` (`histo.json`) | 2026-12-21 |
| manual cell type annotation column | `author_cell_type`, 9 categories, counts = same partition as cell_type | H5AD `obs/author_cell_type` (`extra_allcells.json`) | 2026-12-21 |
| epithelial subtype column | `cell_type_epi`, 14 categories (13 + NA); NA 235179 | H5AD `obs/cell_type_epi` (`extra_allcells.json`) | 2026-12-21 |
| cell_type_epi counts | PDTC^AT2 81082, AT2-like 30339, PDTC^INT 21935, PDTC^EMT 21668, PDTC^AT1 17342, AT1-like 15902, Secretory 8487, Cycling 8327, Multiciliated 5037, Basal-like 4116, Hepatocyte-like 3987, NE-like 1439, Mesothelial 103 | same | 2026-12-21 |
| **donor obs column** | `donor_id` (string categories, plain donor names, not ontology ids) | H5AD `obs` + collection JSON `donor_id` | 2026-12-21 |
| donor categories | 73 (All cells, Epithelial); 64 (Histotime) | H5AD `obs/donor_id/categories`; names match collection JSON `donor_id` list | 2026-12-21 |
| missing donor_id codes | 0 | H5AD | 2026-12-21 |
| cells per donor | min 288 (EGFR_PD5), max 24113; all 73 donors present | H5AD `obs/donor_id` bincount | 2026-12-21 |
| sample_id categories | 73 | H5AD `obs/sample_id` (`extra_allcells.json`) | 2026-12-21 |
| donor-disjoint 5-fold (greedy balanced) | fold cell counts 91136/90919/91106/90665/91117; 14–15 donors per fold; min per-class per-fold 531 (mast cell, fold2) | simulated in `greedy.py` from measured cell_type×donor crosstab | 2026-12-21 |
| donor-disjoint 5-fold (size-sorted blocks) | 206607/109504/78288/42451/18093; min per-class per-fold 62 (mast cell) | simulated in `split.py` | 2026-12-21 |
| **gene count** | **32358** | H5AD `var/_index` shape[0]; collection JSON `feature_count` = 32358 for all 3 | 2026-12-21 |
| feature biotype | gene (all) | collection JSON `feature_biotype`; per-feature column NOT read | 2026-12-21 |
| X matrix | csr_matrix, shape [454943, 32358], float32, log-normalised | H5AD `X` attrs + `X/data` dtype + 5000-value sample (0% integer, max 6.6141) | 2026-12-21 |
| **raw counts slot** | `raw/X`, csr_matrix [454943, 32358] float32, values INTEGRAL | H5AD `raw/X`; 5000-value sample 0% non-integer, max 401; collection JSON `raw_data_location` = "raw.X" | 2026-12-21 |
| layers | empty (`[]`) in all 3 datasets | H5AD `layers` | 2026-12-21 |
| uns keys | X_approximate_distribution, batch_condition, citation, default_embedding, is_pre_analysis, organism, organism_ontology_term_id, schema_reference, schema_version, title | H5AD `uns` | 2026-12-21 |
| is_primary_data | All cells True (primary_cell_count 454943); Epithelial False (0); Histotime False (0) | collection JSON `is_primary_data`/`primary_cell_count` | 2026-12-21 |
| unique primary pool | 454943 cells (the 3 datasets total 821410 with duplication) | derived from is_primary_data + cell counts | 2026-12-21 |
| disease categories | lung adenocarcinoma 413650, squamous cell lung carcinoma 24109, small cell lung carcinoma 9159, non-small cell lung carcinoma 8025 | H5AD `obs/disease` | 2026-12-21 |
| time_point | TN 266448, PD 128482, MRD 60013 | H5AD `obs/time_point` (`extra_allcells.json`) | 2026-12-21 |
| tissue categories | 13; lung 354700, liver 20626, brain 17045, dorsum 13600, neck 8745, sacral region 7772, pleural effusion 6615, lymph node 6265, inguinal lymph node 6240, pleura 5466, thoracic wall 4819, bone element 2373, ilium 677 | H5AD `obs/tissue` (`allcells.json`) | 2026-12-21 |
| procedure_type | Fresh Frozen 182247, Resection 120868, Biopsy 108668, Lobectomy 36257, Effusion Drainage 6615, Laminectomy 288 | H5AD `obs/procedure_type` (`extra_allcells.json`) | 2026-12-21 |
| sequencing_type | NucSeq (single category, 454943) | H5AD `obs/sequencing_type` | 2026-12-21 |
| obs column counts | 71 (All cells), 71 (Epithelial), 147 (Histotime) | H5AD `len(obs.keys())` | 2026-12-21 |
| **cheapest obs command cost** | 201,316 bytes, 121 range requests, 0.83 s | `count_min.py` with a byte-counting file wrapper | 2026-12-21 |
| h5py install cost | 16 MB (h5py 9.9 MB + h5py.libs 6.2 MB), version 3.16.0 | `pip install h5py` + `du -sh` | 2026-12-21 |
| total audit transfer | 1,075,490 B = 1.08 MB = 0.011% of 9,778,226,899 B | summed `CountingFile.nbytes` across probes | 2026-12-21 |
| disk on /home at audit time | 9.3 GB avail of 344 GB (98% used) | `df -h /home` | 2026-12-21 |
| h5py / anndata / cellxgene_census pre-install state | h5py anndata datasets cellxgene_census ABSENT; fsspec 2026.9.0 present | `pip list` | 2026-12-21 |
| **27-class target belongs elsewhere** | Parkinson's "Parkinson's disease v2": 2,092,520 cells, 17,266 features, `cell_type` 27 values, H5AD 30,649,220,806 B | `docs/clean-eval-protocol.md:143-169` (recorded there as MEASURED via API on an earlier date); NOT re-queried in this audit | 2026-12-21 |

## Claims by evidence class

**MEASURED in this session:** every row above sourced to collection JSON, an H5AD range read, a
simulation over measured columns, or a local command's output. Includes the HTTP status codes and
byte counts in the Evidence log of the audit doc.

**VERIFIED-BY-DOCUMENT / BY-API-CONTRACT only:**
- `raw_data_location` = "raw.X" (API field; the file's `raw/X` existence is measured, the API's
  assertion is by-document).
- `feature_biotype` = ["gene"] (API; the per-feature biotype column was not read).
- CXR schema 7.1.0 conventions for what `X` versus `raw.X` mean; the file states no normalisation.
- The 27-class Parkinson's figure and its provenance in `docs/clean-eval-protocol.md`.

**UNVERIFIED / not determined:**
- Normalisation factor behind `X`. Settling check: read `X` rows and test whether
  `expm1(X).sum(axis=1)` is constant per cell; the constant is the target-sum.
- Per-class per-fold coverage on the Epithelial and Histotime subsets (simulation ran on the
  primary All-cells dataset only). Settling check: rerun `split.py` against those two URLs.
- Whether `sample_id` is strictly 1:1 with `donor_id` (both 73 categories; not crosstabbed).
  Settling check: crosstab `obs/sample_id` codes against `obs/donor_id` codes.
- Whether the 27-class Parkinson's collection still exists / was the rejected target. Settling check:
  one `GET curation/v1/collections/<parkinson id>`.

## Corrections to the brief

- **Assay.** Brief said "10x 3' v3". Measured: **v3 and v4** in all three datasets; All cells is
  382,989 v3 + 71,954 v4. Both the API `assay[]` list and `obs/assay` agree.
- **Library availability.** Brief listed h5py as missing — correct at start; installed during the
  audit (16 MB) and used. `anndata`, `datasets`, `cellxgene_census` remain not installed and were
  not needed.
