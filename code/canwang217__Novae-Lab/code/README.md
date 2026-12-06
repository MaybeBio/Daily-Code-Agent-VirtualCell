# Novae-Lab

Reproduction and Robustness Analysis of Spatial Foundation Models

A completed, scoped study of [Novae](https://doi.org/10.1038/s41592-025-02899-6), with source-version checks, real-tissue frozen inference, an independent small trainable model, and retained negative results. Executed on CPU on 2026-12-01.

## Start here

- [Chinese meeting notes and speaking script](https://github.com/canwang217/Novae-Lab/blob/HEAD/reports/MEETING_NOTES_zh.md)
- [Meeting report PDF](https://github.com/canwang217/Novae-Lab/blob/HEAD/reports/Novae-Lab_Meeting_Report.pdf)
- [Exact experimental scope](https://github.com/canwang217/Novae-Lab/blob/HEAD/docs/EXPERIMENT_PLAN.md)
- [Installation, provenance and rerun instructions](https://github.com/canwang217/Novae-Lab/blob/HEAD/docs/REPRODUCIBILITY.md)
- [Independent validation review](https://github.com/canwang217/Novae-Lab/blob/HEAD/docs/VALIDATION_REVIEW.md)

## What actually ran

| Study | Completed scale | What it measures |
|---|---|---|
| Official pretrained encoder | 1,024 evaluation cells + 263 halo cells; 327 known genes; 9 reduced panels + full reference and gene-order control | Same-ROI input sensitivity, not biological accuracy |
| Non-neural simulated controls | 9 biological/technical conditions × 3 seeds × 7 methods = 189 runs | Spatial information, smoothing and rare-domain evaluation |
| Mini-Novae | 3 rare fractions × 3 paired seeds × 3 training methods = 27 fits | Training mechanisms in a small synthetic transductive setting |
| Sinkhorn audit | 10 fixed-score fixtures, two slides, eight prototypes | Approximate marginals and support selection, not trained-model performance |

This project does not reproduce the paper's foundation-model pretraining or its entire benchmark. The Mini model has random gene vectors, a compact independent GATv2 implementation and no scGPT initialization. Every measured claim is tied to its own experiment scope.

## Main measured observations

1. On the one real-tissue ROI, retaining 75% / 50% / 25% of genes gave official frozen hierarchy ARI **0.488 / 0.354 / 0.172** against the complete panel. At 75%, mean embedding cosine was **0.949**. A common embedding direction does not guarantee the same domain boundaries. The fixed PCA control was more stable by the primary K-means criterion; all its rows are retained.
2. In the prespecified synthetic illustration, global PCA had neighboring-label agreement **0.977** but true-domain ARI only **0.072**. Spatial smoothness can reflect technical separation rather than correct biological-domain recovery.
3. The no-OT Mini head used only one prototype in **6/9** runs. OT prevented this strict one-prototype collapse in the observed fits, but the experiment did not establish a consistent rare-domain advantage for slide-specific support over full support. Both prototype and post-hoc K-means readouts are retained.

See the report for means, sample SDs, per-run results and limitations. Error bars are over panel draws or simulation seeds, never independent patients.

![Official gene-panel sensitivity](https://github.com/canwang217/Novae-Lab/raw/HEAD/results/official/official_panel_sensitivity.png)

![Controlled continuity versus truth](https://github.com/canwang217/Novae-Lab/raw/HEAD/results/figures/controls_continuity_vs_truth.png)

## Quick installation

Linux CPU / Python 3.12, matching the executed environment:

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-lock.txt
python -m pip install --no-deps -e .
python -m pytest -q
```

The exact versions are frozen. For another platform, see `docs/REPRODUCIBILITY.md`.

## Re-run to fresh directories

```bash
python scripts/run_controls.py --output results/controls_repeat
python scripts/run_official.py --out results/official_repeat
python scripts/run_mini_grid.py --out results/mini/repeat
python scripts/summarize_mini.py --out results/mini/repeat
python scripts/audit_sinkhorn.py --output results/sinkhorn_repeat
```

The official script downloads the pinned 10x/Hugging Face data and checkpoint with SHA256 verification. The large originals are omitted from this distribution. The selected ROI, panel lists, latent vectors, domain outputs, simulation inputs and Mini checkpoints are included. Supplemental official diagnostics use cached representations; their commands are documented in `docs/official_reproduction.md`.

## Code to discuss in a meeting

| File | What it demonstrates |
|---|---|
| `src/novae_lab/graph.py` | Per-slide truncated Delaunay graph and auditable spatial controls |
| `src/novae_lab/mini.py` | Panel embedding, explicit GATv2, attention aggregation and paired local subgraphs |
| `src/novae_lab/sinkhorn.py` | Stable detached Sinkhorn targets and source-compatible slide support |
| `src/novae_lab/synthetic.py` | Controlled count simulation with separately specified composition and technical effect |
| `src/novae_lab/metrics.py` | Independent truth-based evaluation, oracle label mapping and conditional alignment |
| `scripts/run_official.py` | Pinning, downloads, halo preservation, matched perturbations and provenance |

## Limitations

The real experiment uses one ROI and cannot demonstrate donor or technology generalization. Pretraining exclusion was not established for that public slide. Randomly removing columns from a fixed normalized matrix is not a full sequencing-platform simulation. KMeans cluster count in simulation is fixed from the known design. Three seeds provide descriptive variability, not a population significance claim. Mini results concern a deliberately smaller architecture, random gene vectors, one simulator and a fixed training budget. No biological or clinical validation is claimed.

## References and licenses

- Blampey et al. *Novae: a graph-based foundation model for spatial transcriptomics data*. Nature Methods (2025). [DOI](https://doi.org/10.1038/s41592-025-02899-6).
- Official code: [v1.0.1 / 7ec9305](https://github.com/prism-oncology/novae/tree/7ec930584b422543abd1679fc873e56db6a0c905).
- Original mouse-brain checkpoint: `prism-oncology/novae-brain-0`, revision `cf8cf595bf8edd2164c5141de419c4d58639bd70`.
- Source and derived-data attribution: [data notices](https://github.com/canwang217/Novae-Lab/blob/HEAD/docs/data_attribution.md).
- Project code: MIT, with source-derived portions retaining [Novae BSD-3-Clause notices](https://github.com/canwang217/Novae-Lab/blob/HEAD/docs/THIRD_PARTY_NOTICES.md). Upstream data, models and fonts retain their own licenses.
