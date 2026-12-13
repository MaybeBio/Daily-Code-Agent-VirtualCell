# Pediatric tumor cell annotation

Cell-type annotation for human pediatric tumor single-cell RNA-seq samples. This release contains six frozen-encoder classifiers and a fine-tuned scGPT classifier. Each predicts the same 18 broad cell types and can return an uncertain call. The full-volume v63 scGPT configuration fine-tunes the last two transformer blocks with a 1,200-token limit.

## Models

| Model ID | Upstream encoder | Project weights |
| --- | --- | --- |
| `geneformer` | [Geneformer V2-104M](https://huggingface.co/ctheodoris/Geneformer) | Three classifier heads |
| `scfoundation` | [scFoundation](https://github.com/biomap-research/scFoundation) | Three classifier heads |
| `scgpt` | [scGPT whole-human](https://github.com/bowang-lab/scGPT) | Three classifier heads |
| `scimilarity` | [SCimilarity v1.1](https://github.com/Genentech/scimilarity) | Three classifier heads |
| `transcriptformer` | [TranscriptFormer tf_sapiens](https://github.com/czi-ai/transcriptformer) | Three classifier heads |
| `uce` | [UCE 33-layer](https://github.com/snap-stanford/UCE) | Three classifier heads |
| `scgpt-finetuned` | scGPT whole-human | Three checkpoints containing replacement weights for the last two blocks and a classifier head |

Each folder under [models](https://github.com/Blake-Deng/pediatric-tumor-cell-annotation/blob/HEAD/models) contains weights for seeds 2026, 2027 and 2028, the ordered class names, temperature and class-specific rejection thresholds. `config.json` lists the upstream source, required assets and their SHA256 checksums. Base encoders and vocabularies can be obtained from the upstream projects under their respective terms.

## Run inference

1. Choose a model and install its upstream implementation in a separate CUDA environment. Use the Python and package versions in the model's `runtime.json` to match the tested environment. The inference entry point also uses NumPy, pandas, SciPy, AnnData, h5py and PyTorch.
2. Put the upstream source tree in `source/` and the official weights and vocabulary files in `checkpoints/` under a model asset directory. Each path in `config.json` is relative to this directory. For scGPT, the whole-human files are `checkpoints/whole-human/best_model.pt`, `args.json` and `vocab.json` in the same folder. The two scGPT variants share this asset directory. Geneformer uses its V2 tokenizer dictionaries from the upstream source tree. Its configuration pins the tokenizer, embedding extractor and four dictionary files by content hash.
3. Supply an H5AD with raw nonnegative integer counts in `X`, unique cell identifiers in `obs_names`, and human Ensembl gene IDs in `var["ensembl_id"]` or `var_names`. The runner strips Ensembl version suffixes, sums duplicate IDs and maps to the [fixed 6,000-gene panel](https://github.com/Blake-Deng/pediatric-tumor-cell-annotation/blob/HEAD/data/gene_panel.tsv). Missing panel genes receive zero counts. A cell with zero counts or no usable encoder genes gets an explicit status.

From the root of the cloned repository, run:

```bash
python inference/annotate.py \
  --model scgpt-finetuned \
  --model-root /path/to/scgpt-assets \
  --input counts.h5ad \
  --output predictions.tsv.gz
```

Use `--model scgpt` with the same assets for the frozen baseline. For larger matrices, `--start` and `--stop` select a zero-based, end-exclusive interval of cells. Use a separate output filename per interval. Geneformer, scFoundation and the other encoders use their own model asset directories.

The output includes the input cell ID, raw winning label, calibrated probability for every class, confidence, acceptance flag and final annotation. We average the three seeds' logits, apply temperature scaling, then apply the threshold for the winning class. A low-confidence prediction is reported as `Uncertain_or_out_of_scope`. A cell without usable input has missing probabilities and is marked `Unavailable_input`.

## Evaluation

[Held-out metrics by source](https://github.com/Blake-Deng/pediatric-tumor-cell-annotation/blob/HEAD/benchmark/heldout_by_source.tsv) cover 3CA, GSE155446, GSE180665 and ScPCA. The seven models share a common scoring set of 96,264 cells with known reference labels and usable predictions. The table retains the source-specific denominators, coverage and accuracy on accepted calls. Patient-level Macro-F1 is calculated within each identified patient and averaged across patients in that source. The coarse labels come from the project's computational annotation reference. They include tumor, immune, stromal and neural populations. These results describe agreement with that reference across the four datasets.

## Verify the files

```bash
sha256sum -c SHA256SUMS
```

Inference checks upstream asset and project checkpoint digests before using the weights. Dependencies for each encoder follow the corresponding upstream project. The repository distributes project-trained parameters and aggregate benchmark results.
