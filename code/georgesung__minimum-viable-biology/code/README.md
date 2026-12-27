# Minimum Viable Biology

**Bio × AI Speedrun for Machine Learning Engineers**  
Live site: **[bioai.georgesung.com](https://bioai.georgesung.com)** · Author: **[Jou-ching (George) Sung](https://georgesung.com)** · License: **[MIT](https://github.com/georgesung/minimum-viable-biology/blob/HEAD/LICENSE)**

---

## Overview

**Minimum Viable Biology** teaches experienced AI and machine learning engineers the molecular physics, genetics, structural priors, and wet-lab measurement theory needed to read current Bio × AI papers critically, avoid biological evaluation traps, and build with open-weight biological models—without pre-med rote memorization.

## Curriculum & Google Colab Labs

### Start Here — Orientation & Glossary
- **Bio 101 in 5 Minutes:** Visual cast of characters (cells, DNA → RNA → protein chains, backbone vs. side chain vs. residue, enzymes, receptors, ligands, antibodies)
- **Bio ↔ ML Glossary:** Searchable Rosetta Stone translating 100+ core biology terms into plain English and ML mental models

### Part I — Molecular & Physical Foundations
- **Ch 0:** Numbers, Physical Scales, and the Therapeutic Modality Map
- **Ch 1:** Molecular Physics in Water ($k_B T$, Hydrophobic Effect, $pK_a$, $\Delta G$) — [`lab01_peptide_physics.ipynb`](https://github.com/georgesung/minimum-viable-biology/blob/HEAD/notebooks/lab01_peptide_physics.ipynb)
- **Ch 2:** DNA, RNA, Alternative Splicing, Translation, and Gene Regulation — [`lab02_gene_splicing_translation.ipynb`](https://github.com/georgesung/minimum-viable-biology/blob/HEAD/notebooks/lab02_gene_splicing_translation.ipynb)
- **Ch 3:** Evolution, Homology, MSA Co-evolution, and the Antibody CDR Exception — [`lab03_msa_coevolution.ipynb`](https://github.com/georgesung/minimum-viable-biology/blob/HEAD/notebooks/lab03_msa_coevolution.ipynb)

### Part II — Wet-Lab I/O & Evaluation Pitfalls
- **Ch 4:** Wet-Lab Assays, Small-Molecule Stereochemistry, and Bio Data Formats — [`lab04_bio_formats_tour.ipynb`](https://github.com/georgesung/minimum-viable-biology/blob/HEAD/notebooks/lab04_bio_formats_tour.ipynb)
- **Ch 5:** 3D Structure, Binding Thermodynamics ($K_d$), and ML Evaluation Traps — [`lab05_pdb_geometry_and_leakage.ipynb`](https://github.com/georgesung/minimum-viable-biology/blob/HEAD/notebooks/lab05_pdb_geometry_and_leakage.ipynb)

### Part III — The Bio × AI Architecture Stack
- **Ch 6:** Protein and Genomic Language Models (ESM-2, ESM3, ProGen2, Evo 2) — [`lab06_esm2_zeroshot_dms.ipynb`](https://github.com/georgesung/minimum-viable-biology/blob/HEAD/notebooks/lab06_esm2_zeroshot_dms.ipynb)
- **Ch 7:** 3D Structure Prediction and All-Atom Co-Folding (AlphaFold 2/3, Boltz-2) — [`lab07_cofolding_diagnostics.ipynb`](https://github.com/georgesung/minimum-viable-biology/blob/HEAD/notebooks/lab07_cofolding_diagnostics.ipynb)
- **Ch 8:** Generative Biodesign and Multi-Stage Virtual Screening — [`lab08_inverse_folding_filter.ipynb`](https://github.com/georgesung/minimum-viable-biology/blob/HEAD/notebooks/lab08_inverse_folding_filter.ipynb)
- **Ch 9:** Single-Cell Foundation Models, Perturb-seq, and Linear Baselines — [`lab09_perturbseq_baseline.ipynb`](https://github.com/georgesung/minimum-viable-biology/blob/HEAD/notebooks/lab09_perturbseq_baseline.ipynb)
- **Ch 10:** Post-Training Biology: RLVR, GRPO, Oracle Reward Hacking, and Bio-Agents — [`lab10_grpo_protein_steering.ipynb`](https://github.com/georgesung/minimum-viable-biology/blob/HEAD/notebooks/lab10_grpo_protein_steering.ipynb)

### Epilogue — Going Physical
- **Ch 11:** From Colab to Physical Wetware: Cloud Labs, Benchmarks, and Starter Builds

## Local Website Development

```bash
npm install
npm run dev      # Local dev server at http://localhost:4321
npm run build    # Static build into dist/
```

## License

Released under the [MIT License](https://github.com/georgesung/minimum-viable-biology/blob/HEAD/LICENSE).
