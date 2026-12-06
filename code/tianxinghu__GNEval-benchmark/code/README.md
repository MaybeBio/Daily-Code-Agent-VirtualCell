# GNEval

Benchmark of gene-gene networks inferred from pretrained model gene embeddings and association scores (static, contextual, attention), against domain-specific method CS-CORE and CellOracle, scored against GO and perturb-seq DE.

<p align="center">
  <img src="https://github.com/tianxinghu/GNEval-benchmark/raw/HEAD/figures/GNEval.png" width="850">
</p>

## Layout

| Folder | Contents |
|---|---|
| `GNEval/` | Shared library: embedding loaders, network construction, GO and DE scoring, paths |
| `eval/` | `pert_val.py` (build networks and score them, one dataset per run) and `aggregate_pert_val.py` (merge runs into tables) |
| `models/` | One folder per model: README on where its embeddings come from, static embedding file, contextual extraction script |
| `sceptre_de/` | Per-dataset adapters and the sceptre DE pipeline that produces `data/<ds>/sceptre_de.csv` |
| `sceptre_nf/` | Nextflow version of the sceptre pipeline for million-cell datasets |
| `scripts/` | Data prep (`make_go_csv.py`, `subsample_cells.py`), result aggregation and figures |
| `slurm/` | Batch scripts; submit from the repo root |
| `data/` | Datasets (not in git): `data/<ds>/go.csv`, `sceptre_de.csv`, `sceptre_input/`, `subsample_1000/` |

## Setup

```bash
conda env create -f environment.yml    # env "py39"
mkdir -p logs
python scripts/make_go_csv.py <dataset>   # GO reference data/<ds>/go.csv
```

## Demos

scGPT static embedding, GO evaluation:

```bash
sbatch -J scgpt_go -c 8 --mem=64G -o logs/%x.%j.out \
  --wrap "conda run -n py39 python eval/pert_val.py adamson --coexpression --top-k=10000 --sources=scGPT"
```

GenePT, perturb-seq evaluation (needs `data/norman/sceptre_de.csv`):

```bash
sbatch -J genept_pert -c 8 --mem=64G -o logs/%x.%j.out \
  --wrap "conda run -n py39 python eval/pert_val.py norman --coexpression --top-k=10000 --sources=GenePT"
```

Each run writes its metrics to `summary_partials/<ds>*.csv` (GO: `go_*`, `go03_*`; perturb-seq: `support_rate`,
`enrich_sig_rate`, `validated_edges`) and per-run files to `<source>/results1/coexpression/<ds>/topk_10000/best_lam_*/`
(`all_edges.csv`, `go_evaluation*.png`, `sceptre/perturb_validation.csv`).
`sbatch slurm/run_aggregate_pert_val.sbatch` merges all runs into `results/`.

## Citation

If you use GNEval in your research, please cite our paper:

Hu, T., Wu, W., Qin, Z. S., & Su, C. (2026).
GNEval: A Context-Specific Benchmark for Gene Network Inference
with Single-Cell Foundation Models.
*bioRxiv*, 2026.11.25.769274.
https://doi.org/10.64898/2026.11.25.769274

```bibtex
@article{hu2026gneval,
  title   = {{GNEval}: A Context-Specific Benchmark for Gene Network Inference with Single-Cell Foundation Models},
  author  = {Hu, Tianxing and Wu, Weiwei and Qin, Zhaohui S. and Su, Chang},
  journal = {bioRxiv},
  year    = {2026},
  pages   = {2026.11.25.769274},
  doi     = {10.64898/2026.11.25.769274},
  url     = {https://doi.org/10.64898/2026.11.25.769274}
}
```
