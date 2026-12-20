# Evaluating Interpretability Methods Through Activation Steering in Single-Cell Foundation Models

CS294 final project by Shervin Goudarzi, Arshia Nayebnazar, Rishi Athavale and Parshawn Gerafian (UC Berkeley).

We compare interventions that steer resting CD4 T cells toward activation in four frozen models. Difference of means is a strong additive baseline. In Geneformer, clamping ten SAE features performs best. A feature's ability to identify activated cells alone does not tell us how effectively it steers the model.

See the [paper and appendix](https://github.com/Sh1384/CS294_Final_Project_Interpretability/blob/HEAD/paper/main.pdf), [LaTeX source](https://github.com/Sh1384/CS294_Final_Project_Interpretability/blob/HEAD/paper/main.tex) and [extended project report](https://github.com/Sh1384/CS294_Final_Project_Interpretability/blob/HEAD/REPORT.md). The report includes exploratory experiments outside the paper. Run the commands below from the repository root.

## Verify Table 1 without GPUs

```bash
python -m pip install pandas numpy
python paper/scripts/check_table1.py
```

The [archived sweep](https://github.com/Sh1384/CS294_Final_Project_Interpretability/blob/HEAD/paper/data/alpha_sweep_all_layers.csv) contains 17,640 rows of evaluation scores. The check selects the layer and strength on one donor split, scores the other, swaps the splits and averages. It compares all 60 entries with the manuscript. The median uses the four displayed original scores, excluding the replication. This checks aggregation from saved scores. Repeating model inference requires the files below.

## Public data

The raw data, model weights, intermediate results and logs are excluded from Git. [download.py](https://github.com/Sh1384/CS294_Final_Project_Interpretability/blob/HEAD/scripts/data/download.py) uses only the Python standard library. Run it without arguments to print exact URLs and destinations. Choose groups explicitly. Existing files are reused. The primary ZIP alone is about 8 GB and extraction needs additional space.

```bash
python scripts/data/download.py --list
python scripts/data/download.py --check cano msigdb
python scripts/data/download.py cano msigdb
```

The check reads just the start of each remote file. Downloads go under `data/raw/` except the motif references. After installing dependencies and exporting `PYTHONPATH` as below, run each preparation script with Python from the repository root.

| Group | Public source and use | Script under `scripts/data/` |
|---|---|---|
| `cano` | [Cano-Gamez, BioStudies S-BSST2978](https://www.ebi.ac.uk/biostudies/studies/S-BSST2978), primary CD4 study | `prep_cano_gamez.py` |
| `soskic` | [Soskic, Trynka Lab](https://trynkalab.sanger.ac.uk/), phase 2 matrix and metadata for replication | `prep_soskic.py` |
| `szabo` | [GSE126030](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126030), transfer using the [CELLxGENE copy](https://cellxgene.cziscience.com/collections/24d42e5e-ce6d-45ff-a66b-a3b3b715deaf) | `prep_szabo.py` |
| `kang` | [GSE96583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583), interferon response via [Figshare](https://ndownloader.figshare.com/files/34464122) | `prep_kang.py` |
| `katko` | [GSE282266](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE282266), paired RNA and ATAC counts plus [GENCODE v44](https://www.gencodegenes.org/human/release_44.html) | `prep_katko_multiome.py` |
| `msigdb` | [MSigDB 2024.1.Hs](https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/), gene sets | `build_genesets.py` also downloads CollecTRI via decoupler unless skipped |
| `chip` | [ChIP-Atlas](https://chip-atlas.dbcls.jp/data/hg38/target/), 19 promoter binding tables and experiment metadata | Run `scripts/13_chipseq_build.py` after Cano-Gamez and the full gene-set build |
| `motifs` | [UCSC hg38](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/) and [JASPAR 2024](https://jaspar.elixir.no/downloads/) | Used by `scripts/07_multiome_motifs.py` under `results/multiome/ref/` |
| `atlas` | [Arc scBaseCount](https://storage.googleapis.com/arc-institute-virtual-cell-atlas/scbasecount/2025-02-25/metadata/GeneFull_Ex50pAS/Homo_sapiens/sample_metadata.parquet), 2025-02-25 human sample metadata only | `scbasecount_select_full.py` then [stream the selected experiments](https://github.com/Sh1384/CS294_Final_Project_Interpretability/blob/HEAD/docs/scbasecount_atlas.md) separately |

For the marker check, [model_verify.py](https://github.com/Sh1384/CS294_Final_Project_Interpretability/blob/HEAD/scripts/slurm/model_verify.py) uses Scanpy's `pbmc3k()` and `pbmc3k_processed()` loaders for the 10x Genomics PBMC 3k data. Download groups cover the manuscript. Additional exploratory analyses in REPORT.md can require other inputs.

## Rerun a scGPT experiment

Use a CUDA machine with a compatible PyTorch build. The original GPU jobs used H100s. The following is a starting environment, not a version lock.

```bash
export PYTHONPATH="$PWD/src"
python -m pip install torch numpy pandas scipy scikit-learn statsmodels anndata h5py pyarrow matplotlib seaborn scanpy decoupler transformers safetensors pytest
python scripts/data/download.py cano msigdb
python scripts/data/build_genesets.py --skip-collectri
python scripts/data/prep_cano_gamez.py
```

Download the checkpoints separately from their publishers. The [wrappers](https://github.com/Sh1384/CS294_Final_Project_Interpretability/blob/HEAD/src/scsteer/models) look under `models/` by default. Only scGPT is needed for the example.

| Model | Local files |
|---|---|
| [scGPT](https://github.com/bowang-lab/scGPT) | Whole-human checkpoint in `models/scgpt_human/` with `args.json`, `vocab.json` and `best_model.pt` |
| [Geneformer](https://huggingface.co/ctheodoris/Geneformer) | 18-layer checkpoint in `models/geneformer/` with config, model.safetensors and the gc104M token, gene median and gene name ID dictionaries |
| [TranscriptFormer](https://github.com/czi-ai/TranscriptFormer) | `models/transcriptformer/tf_sapiens/` and symbol mapping. Follow [setup_transcriptformer.py](https://github.com/Sh1384/CS294_Final_Project_Interpretability/blob/HEAD/scripts/setup_transcriptformer.py) for the human validation file, Geneformer dictionary and HGNC inputs before running it |
| [UCE](https://github.com/snap-stanford/UCE) | `models/uce/assets/` with `33l_8ep_1024t_1280.torch`, species_offsets.pkl, species_chrom.csv and human ESM2 protein embeddings under protein_embeddings/ |

```bash
python -m pytest tests -q -rs
python scripts/01_extract.py --dataset tcell --tok_per_cell 96 --n_val 8000 --n_test 8000
python scripts/02_fit_dicts.py --run tcell_scgpt --layer 9 --level token
python scripts/03_select_annotate.py --run tcell_scgpt --dataset tcell --layer 9
python scripts/04_steer.py --run tcell_scgpt --dataset tcell --layer 9 --tier 1
python scripts/05_evaluate.py --run tcell_scgpt --dataset tcell --layer 9 --tier 1
```

Model tests can skip when checkpoints are absent. The example evaluates additive directions for one layer. Tier 2 evaluates individual features, tier 3 includes SAE clamps and tier 4 clamps linear projections.

For all six scGPT layers on Slurm, wait for extraction to finish, then replace stages 2–5 above with the following chain. Set cluster-specific resources and partitions in the CPU and GPU wrappers if needed. They use the active Python or `SCSTEER_PYTHON`. Other scripts under `scripts/slurm/` contain the original cluster paths and require adaptation.

```bash
bash scripts/run_pipeline.sh tcell_scgpt tcell "1 3 5 7 9 11" token "1 2 3 4"
# After all evaluation jobs finish
python scripts/06_aggregate.py --run tcell_scgpt
```

## Rebuilding the tables and figures

The example alone cannot regenerate all figures. [layer_selected_table.py](https://github.com/Sh1384/CS294_Final_Project_Interpretability/blob/HEAD/paper/scripts/layer_selected_table.py) lists the five runs, layer grids and evaluation filenames for Table 1. Run tiers 1 and 3 for every listed layer, including the Soskic replication. TranscriptFormer uses the `_native` tag. Check for missing files before aggregation because the loader skips absent files.

The figure scripts read derived tables under `results/report/`, evaluation Parquets and additional data outside Git. Figure 1 uses the scGPT layer sweep. Figure 2 also requires tier 2 features, [ChIP-seq](https://github.com/Sh1384/CS294_Final_Project_Interpretability/blob/HEAD/docs/chipseq_annotation.md) and [multiome](https://github.com/Sh1384/CS294_Final_Project_Interpretability/blob/HEAD/docs/multiome_annotation.md) summaries across models. Figure 3 needs the Geneformer additive and clamp evaluations. The appendix requires the other models' clamps, [transfer and replication](https://github.com/Sh1384/CS294_Final_Project_Interpretability/blob/HEAD/docs/soskic_external_validation.md) and bootstrap outputs. See [REPORT.md](https://github.com/Sh1384/CS294_Final_Project_Interpretability/blob/HEAD/REPORT.md) for the individual analyses. After generating those inputs, run

```bash
mkdir -p results/report
python scripts/08_report.py
python paper/scripts/layer_selected_table.py
python paper/scripts/make_main_figures.py 1 2 3
python paper/scripts/make_appendix_figures.py sae_interventions transfer_replication
```

## Build the manuscript

The five figure PDFs are included. Run `latexmk -pdf main.tex` inside `paper/` or upload [neurips_paper.zip](https://github.com/Sh1384/CS294_Final_Project_Interpretability/blob/HEAD/paper/neurips_paper.zip) to Overleaf and compile with pdfLaTeX and BibTeX.
