# Model Weights License & Upstream Data Attribution

## License for Released RELAY Weights

The released RELAY frozen model checkpoints (`relay-perturbqa-samecell-v1` and `relay-genetak-compounds-v1`) are distributed under the **Creative Commons Attribution-NonCommercial 4.0 International (CC BY-NC 4.0)** license (`https://creativecommons.org/licenses/by-nc/4.0/`).

Software code in this repository is separately licensed under the **Apache License 2.0**.

## Scope & Upstream Attribution

The released checkpoints contain frozen ridge-regression dual coefficients, PCA projections, calibration statistics, 6,434-parameter readout MLP weights, and sparse TF-IDF perturbation knowledge features derived from public scientific resources. Raw third-party datasets and knowledge-graph archives are **not** redistributed inside these packages; upstream scientific resources include:

1. **PerturbQA & Five-Source Knowledge Graph (`kg.zip`)**: Wu et al. (2025), Zenodo DOI `10.5281/zenodo.14915312`, aggregating Gene Ontology (GO, CC BY 4.0), Reactome (CC0 / CC BY 4.0), CORUM (academic/non-commercial terms), STRING (CC BY 4.0), and BioPlex.
2. **CRISPRi Perturb-seq Datasets & Effect Statistics**:
   - Replogle et al. (2022), *Cell* (K562 genome-wide Perturb-seq).
   - Nadig et al. (2025), Figshare DOI `10.6084/m9.figshare.29498366.v1` (CC BY 4.0, HepG2/Jurkat/RPE1 essential screens and LFC/lfcSE statistics).
3. **Small-Molecule Perturbation Benchmark (GeneTAK / Tahoe-100M)**:
   - Zhang et al. (2025), Tahoe-100M.
   - Wei et al. (2026), VCWorld / GeneTAK.

For commercial deployments, please review and obtain any required upstream database permissions (notably CORUM).
