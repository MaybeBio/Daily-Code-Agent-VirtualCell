<p align="center"><img src="https://github.com/sharing-123/bphbench/raw/HEAD/docs/banner.svg" width="100%" alt="Prostate Cell Atlas, bphbench"></p>

<p align="center">
  <img src="https://img.shields.io/badge/Code-MIT-5c1620?style=for-the-badge&labelColor=0d0710" alt="MIT">
  <img src="https://img.shields.io/badge/Cells-40%2C354-8f6a2a?style=for-the-badge&labelColor=0d0710" alt="40,354 cells">
  <img src="https://img.shields.io/badge/Donors-59-3a2a4e?style=for-the-badge&labelColor=0d0710" alt="59 donors">
  <img src="https://img.shields.io/badge/Use-research_only-3a2a2e?style=for-the-badge&labelColor=0d0710" alt="Research only">
</p>

<h1 align="center">Prostate Cell Atlas</h1>

<p align="center"><em>An open benchmark and three-dimensional atlas that tests single-cell representations of benign prostatic hyperplasia on unseen donors and an unseen study</em></p>

<p align="center">Muhammad Allam Rafi<br><sub>Faculty of Medicine, Universitas Indonesia, Jakarta, Indonesia</sub><br><sub><a href="https://orcid.org/0009-0000-3771-4486">ORCID 0009-0000-3771-4486</a></sub></p>

<p align="center">
  <a href="#abstract">Abstract</a> &nbsp;·&nbsp; <a href="#results">Results</a> &nbsp;·&nbsp; <a href="#inside-the-atlas">Atlas</a> &nbsp;·&nbsp; <a href="#the-workbench">Workbench</a> &nbsp;·&nbsp; <a href="#run-it">Run it</a> &nbsp;·&nbsp; <a href="#references">References</a> &nbsp;·&nbsp; <a href="#citation">Citation</a>
</p>

<p align="center"><img src="https://github.com/sharing-123/bphbench/raw/HEAD/docs/stats.svg" width="100%" alt="40,354 cells, 59 donors, 8 public GEO series, 5 studies with one held out, 5 methods compared"></p>

<p align="center"><img src="https://github.com/sharing-123/bphbench/raw/HEAD/docs/media/anatomy.gif" width="100%" alt="The prostate opened layer by layer"></p>
<p align="center"><sub><em>Figure 1. The atlas opens the reference anatomy one layer at a time, from the pelvis to the zones of the gland.</em></sub></p>
<p align="center"><img src="https://github.com/sharing-123/bphbench/raw/HEAD/docs/divider.svg" width="100%" alt=""></p>

## Abstract

`bphbench` tests whether a representation of single cells still works on donors and a study it has not seen. It uses 40,354 cells of benign prostatic hyperplasia tissue from 59 donors in eight public GEO series. The web atlas opens a reference anatomy layer by layer, goes down to cells and molecules, and ends at a workbench where you score your own embedding.

On the held-out study, Geneformer used as released scored below PCA. Fine-tuning closed part of that gap. This negative result is reported as it is.

<p align="center"><sub>Keywords. Single-cell RNA sequencing, benign prostatic hyperplasia, foundation model, batch integration, external validation</sub></p>

<p align="center"><img src="https://github.com/sharing-123/bphbench/raw/HEAD/docs/divider.svg" width="100%" alt=""></p>

## Results

<p align="center"><img src="https://github.com/sharing-123/bphbench/raw/HEAD/docs/results.svg" width="100%" alt="Macro-F1 by method"></p>
<p align="center"><sub><em>Figure 2. Macro-F1 of a logistic regression read-out on each representation.</em></sub></p>

<div align="center">

| Method | Donor CV | Held-out S5 | Study mixing |
|---|---:|---:|---:|
| PCA | 0.948 | 0.860 | 0.068 |
| Harmony | 0.939 | 0.855 | 0.234 |
| scVI | 0.945 | 0.864 | 0.140 |
| Geneformer V1 10M, zero-shot | 0.893 | 0.731 | 0.107 |
| Geneformer, fine-tuned | 0.905 | 0.751 | not measured |

</div>

Harmony and scVI are transductive: they see the held-out cells without their labels. A Geneformer of the same design trained from scratch reached 0.294 on S5.

<p align="center"><img src="https://github.com/sharing-123/bphbench/raw/HEAD/docs/figures/constellation.png" width="100%" alt="All 40,354 cells in four layouts, coloured by lineage and by study"></p>
<p align="center"><sub><em>Figure 3. All 40,354 cells in the published layouts, coloured by lineage (top) and by study (bottom). Distances in a two-dimensional layout are for looking only; no score comes from them.</em></sub></p>

<p align="center"><img src="https://github.com/sharing-123/bphbench/raw/HEAD/docs/figures/generalisation.png" width="100%" alt="Leave-one-study-out scores and held-out score against training donors"></p>
<p align="center"><sub><em>Figure 4. Left, each study left out in turn, with labels transferred by nearest neighbours; this read-out differs from Figure 2, so the S5 values differ too. Right, held-out S5 score of the logistic regression read-out against the number of training donors. Lines are means and bands span the lowest and highest of five draws; the 44-donor point is a single run.</em></sub></p>

<p align="center"><img src="https://github.com/sharing-123/bphbench/raw/HEAD/docs/divider.svg" width="100%" alt=""></p>

## Inside the atlas

<p align="center"><img src="https://github.com/sharing-123/bphbench/raw/HEAD/docs/media/hero.jpg" width="100%" alt="Opening view"></p>
<p align="center"><sub><em>Figure 5. Opening scene.</em></sub></p>

<table>
<tr><td width="50%"><img src="https://github.com/sharing-123/bphbench/raw/HEAD/docs/media/zones.jpg" alt="Zones pulled apart"></td><td width="50%"><img src="https://github.com/sharing-123/bphbench/raw/HEAD/docs/media/transition.jpg" alt="Transition zone"></td></tr>
<tr><td width="50%"><img src="https://github.com/sharing-123/bphbench/raw/HEAD/docs/media/cell.jpg" alt="One luminal cell"></td><td width="50%"><img src="https://github.com/sharing-123/bphbench/raw/HEAD/docs/media/helix.jpg" alt="Double helix"></td></tr>
</table>
<p align="center"><sub><em>Figure 6. Zones pulled apart, the transition zone, one luminal cell and the double helix.</em></sub></p>

<p align="center"><img src="https://github.com/sharing-123/bphbench/raw/HEAD/docs/media/molecule.gif" width="100%" alt="From gland unit to bead"></p>
<p align="center"><sub><em>Figure 7. From a gland unit down to the bead that captures messenger RNA.</em></sub></p>

<p align="center"><img src="https://github.com/sharing-123/bphbench/raw/HEAD/docs/media/methods.gif" width="100%" alt="The same cells redrawn by each method"></p>
<p align="center"><sub><em>Figure 8. The same cells redrawn by each method.</em></sub></p>

<p align="center"><img src="https://github.com/sharing-123/bphbench/raw/HEAD/docs/media/mobile.gif" width="300" alt="Phone layout"></p>
<p align="center"><sub><em>Figure 9. The phone layout.</em></sub></p>

The microscopic scenes are schematic and not to scale.

<p align="center"><img src="https://github.com/sharing-123/bphbench/raw/HEAD/docs/divider.svg" width="100%" alt=""></p>

## The workbench

One click on a sample, or drop your own CSV. The report gives four gauges, a written reading of the numbers, a cell viewer, confidence curves, a confusion matrix, and scores by lineage and by donor.

The viewer shows your map beside PCA on the same cells, outlines each lineage, plays through the donors one at a time, and colours cells by lineage, study, right or wrong, or confidence.

<p align="center"><img src="https://github.com/sharing-123/bphbench/raw/HEAD/docs/media/viewer.gif" width="100%" alt="The cell viewer"></p>
<p align="center"><sub><em>Figure 10. The cell viewer: your map beside PCA, then donor by donor.</em></sub></p>

<p align="center"><img src="https://github.com/sharing-123/bphbench/raw/HEAD/docs/media/workbench.gif" width="100%" alt="An example embedding being scored"></p>
<p align="center"><sub><em>Figure 11. An example embedding being scored.</em></sub></p>

<p align="center"><img src="https://github.com/sharing-123/bphbench/raw/HEAD/docs/media/report.jpg" width="100%" alt="Cell map and confusion matrix"></p>
<p align="center"><sub><em>Figure 12. Cell map and confusion matrix from the report.</em></sub></p>

When your table keeps the `cell_id` column of the public file, PCA is scored again on exactly your cells, so a subset is compared like for like. The sample embeddings use 6,000 cells, so their numbers differ from the table above.

<p align="center"><img src="https://github.com/sharing-123/bphbench/raw/HEAD/docs/divider.svg" width="100%" alt=""></p>

## From public data to a score

<p align="center"><img src="https://github.com/sharing-123/bphbench/raw/HEAD/docs/pipeline.svg" width="100%" alt="Five stages"></p>
<p align="center"><sub><em>Figure 13. The five stages of the study.</em></sub></p>

## Run it

```bash
pip install -e ".[server]"
cd web && npm ci && npm run build && cd ..
uvicorn server.app:create_app --factory --port 8000
```

Or with Docker:

```bash
docker build -t bphbench .
docker run -p 8000:8000 bphbench
```

Score your own embedding. The table needs `donor`, `study`, `label` and one column per dimension; start from `web/public/data/cells.csv.gz`.

```bash
bphbench my_embedding.csv.gz
```

The figures on this page are redrawn from the published results with `python scripts/art.py` (needs pandas and matplotlib).

The server accepts `DATABASE_URL`, `MAX_UPLOAD_MB` and `RATE_LIMIT`. Uploaded files are read in memory and discarded; only the report is stored (scores and, for the cell map, 2D coordinates and labels of up to 3,000 cells).

## Repository map

| Path | Content |
|---|---|
| `bphbench/` | evaluation protocol and command line |
| `server/` | FastAPI service |
| `web/` | atlas and workbench (TypeScript, three.js) |
| `src/` | analysis pipeline, stages `s1` to `s9` |
| `scripts/` | GIF recording, figures and artwork |
| `tests/` | protocol and API tests |

The pipeline in `src/` also needs scanpy, scvi-tools, harmony, torch and transformers, plus raw data that is not stored here.

## Limitations

Labels come from marker genes, not expert annotation. Only one study is external. Non-diseased controls are three donors at most. Nothing here informs the care of a patient.

## Data, licences and attribution

Code is under the [MIT licence](https://github.com/sharing-123/bphbench/blob/HEAD/LICENSE). Anatomy, data and model terms are in [NOTICE](https://github.com/sharing-123/bphbench/blob/HEAD/NOTICE). GEO series: GSE145928, GSE164695, GSE172357, GSE183676, GSE226237, GSE269205, GSE290213, GSE330752.

## References

1. McNeal JE. Normal histology of the prostate. *Am J Surg Pathol.* 1988;12:619-633. doi:10.1097/00000478-198808000-00003
2. Theodoris CV, et al. Transfer learning enables predictions in network biology. *Nature.* 2023;618:616-624. doi:10.1038/s41586-023-06139-9
3. Korsunsky I, et al. Fast, sensitive and accurate integration of single-cell data with Harmony. *Nat Methods.* 2019;16:1289-1296. doi:10.1038/s41592-019-0619-0
4. Lopez R, et al. Deep generative modeling for single-cell transcriptomics. *Nat Methods.* 2018;15:1053-1058. doi:10.1038/s41592-018-0229-2

## Citation

```bibtex
@software{rafi2026bphbench,
  author  = {Rafi, Muhammad Allam},
  title   = {bphbench: donor-disjoint evaluation of single-cell representations on human prostate data},
  year    = {2026},
  version = {0.1.0}
}
```

The same record is in [CITATION.cff](https://github.com/sharing-123/bphbench/blob/HEAD/CITATION.cff).

<p align="center"><img src="https://github.com/sharing-123/bphbench/raw/HEAD/docs/divider.svg" width="100%" alt=""></p>
