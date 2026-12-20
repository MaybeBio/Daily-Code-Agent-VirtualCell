# VirtualCellAtHome

[Explore the live project](https://virtualcellathome.advancedsuperintelligence.workers.dev/)

**Distributed volunteer GPU compute for open-science single-cell perturbation prediction.**

VirtualCellAtHome (`@advancedsuperintelligence`) coordinates volunteer GPUs (`16+ GB bf16`) to run open-weight virtual cell foundation models (CellGemma) over unmeasured drug, CRISPR, and combinatorial perturbations — producing a **CC0-1.0 public-domain** virtual perturbation atlas with immediate single-run publishing and reproducible cohort findings.

> **Epistemic & Safety Notice:** All predictions published by VirtualCellAtHome are **In Silico Research Predictions Only — Not Medical Advice**. Never use computational perturbation predictions for clinical or personal medical decisions.

## Core Architecture

- **Cloudflare Workers + D1 + R2 Control Plane (`worker/`)**: Edge API (`cpu_ms = 50`), bounded hourly cron lease-reaper, `caches.default` caching, and dark-lab web pages (`/`, `/atlas`, `/findings`, `/coverage`, `/run`, `/guide`, `/contribute`, `/bounties`, `/feedback`) with Cross-Arena Switcher (`OpenBounds` ↔ `VirtualCellAtHome`).
- **Immediate Single-Run Publish (`worker/src/consensus.ts`)**: Verified GPU receipts publish immediately (`+25` pts for Frontier tasks, `+5` pts for Custom submissions) with lossless gzipped signed-`int16` Stage-1 token streams and explicit provenance (`runtime_precision`, `decoder_id`, `lfc_method`, `residual_delta` vs `predicted_lfc`).
- **Reproducible Cohort Findings (`/findings` & `tools/analyze_cohorts.py`)**: Deterministic CPU cross-drug overlap workbench across `K=10/20/40`, `>=50%` panel background filtering, 199-panel Strona Curveball degree-preserving null, live `8,192`-token cap confounder exclusion, 1-click `"Recompute Locally"` evidence packet download, and full contributing-runs traceability.
- **Zero-Server-Compute `< 1 ms` Browser Decoder (`worker/src/decoder.ts` & `/assets/decoder.js`)**: Pure JS/TS implementation of CellGemma's `ExpressionDecoder` MLP (`BatchNorm1d` → `Linear/ReLU` → `Linear(d,1)` → positive-preserving ELU-like activation) plus compact signed-`int16` Stage-1 unpacker.
- **10-Dataset Wet-Lab Exclusion Index**: Prevents wasting volunteer GPU hours recomputing drug/CRISPR pairs already measured in published wet-lab atlases (Tahoe-100M, Replogle K562/RPE1, Norman 2019, Adamson 2016, Dixit 2016, sci-Plex3, Joung 2023, Nadig 2025, Frangieh 2021).
- **Agent-Native Discovery**: Built-in `/llms.txt`, `/openapi.json`, `/api/health`, and Streamable HTTP MCP (`2025-03-26`) at `POST /mcp`.

## Frontier Campaigns

1. **`fda-repurposing-tahoe`** — Unmeasured FDA-approved small molecules on Tahoe cancer cell lines.
2. **`dual-crispr-k562`** — Combinatorial dual-gene CRISPRi perturbations in K562 leukemia cells.
3. **`open-biologist-bounties`** — Community-nominated perturbation panels screened against the wet-lab exclusion index.

## Local Development (`worker/`)

```bash
cd worker
npm install
npx tsc --noEmit
npm test
npx wrangler dev
```

## Dual Licensing

- **Code (`LICENSE-CODE`)**: Zero-Clause BSD (`0BSD`) — Copyright (c) 2026 VirtualCellAtHome (`@advancedsuperintelligence`).
- **Data (`LICENSE-DATA`)**: Creative Commons `CC0-1.0` Universal Public Domain Dedication. All consensus perturbation predictions, Stage-1 receipts, exclusion indices, and bounty catalogs are dedicated to the public domain.
