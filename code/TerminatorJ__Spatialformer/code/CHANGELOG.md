# Changelog

## 0.2.0 — latest revision (2026-12-17)

Repository clean-up accompanying the published paper (*Nat Comput Sci* 6, 971–987).

### Fixed
- **FlashAttention / standard attention mismatch.** The two implementations split the `qkv`
  projection differently and use different softmax scales, so checkpoints trained with
  FlashAttention gave unrelated embeddings when run without it (cosine ≈ 0.27). The attention
  parameterisation is now recorded per model (`attention_variant`) and `load_model` selects it
  from the checkpoint; both paths agree to cosine > 0.9999.
- FlashAttention path: fp32 inputs are cast to bf16 for the kernel; the un-masked branch
  referenced an undefined attribute.
- `torch.load` on PyTorch ≥ 2.6 (`weights_only` default) failed on Lightning checkpoints.
- Legacy (1,922-gene) checkpoints are adapted in memory instead of writing `_extended.ckpt`
  files next to the checkpoint.
- Pair-index pre-computation: `np.random.choice(..., replace=False)` crashed on slides with
  fewer than 10 easy negatives; `partition=None` now processes all cells.
- `filter_state_dict_by_shape` used an un-imported `OrderedDict`.
- Removed 90+ live and commented `pdb.set_trace()` calls, hard-coded HPC paths, and a
  committed Weights & Biases API key from launch scripts (the key should be revoked).

### Added
- All released checkpoints are published on the Hugging Face Hub
  ([`TerminatorJ/SpatialFormer`](https://huggingface.co/TerminatorJ/SpatialFormer)) as inference-ready
  files. `load_model`, `embed_data`, `FineTune` and the command-line tools accept a released-model
  name (e.g. `"single_input_checkpoint_5k"`) or `hf://<repo>/<file>` and download on first use
  (`spatialformer.checkpoint.resolve_checkpoint`, `RELEASED_CHECKPOINTS`). `hub/push_to_hub.py`
  reproduces the release.

### Changed
- Package metadata moved to `pyproject.toml`; optional extras `finetune`, `pretrain`,
  `graphsage`, `dev`. Dependencies no longer pin a CUDA-specific `torch`.
- New modules `spatialformer.checkpoint` (model building / loading) and
  `spatialformer.finetune` (LoRA, probe, full fine-tuning; replaces `train/fine_tune.py` and
  `model/Spaformer_ft.py`). Fine-tuning metrics are gathered with Lightning's `all_gather`
  instead of raw `torch.distributed` calls that failed on a single GPU.
- `train/pretrain.py` replaces `train/train.py`, `train2.py` and `train_config.py` with a CLI
  (`--config --data --output-dir`); CSV logging by default, W&B optional.
- `python -m spatialformer.dataloader.dataloader_paired {precompute,combine,convert}` builds the
  cell-pair index.
- Tokeniser: vectorised ranking, gene names fall back to `var_names`, informative errors for
  unknown tissue/condition/assay tokens and vocabulary mismatches.
- GitHub Actions now runs the test suite instead of a Docker build that echoed the PyPI token.

### Removed
- Duplicate top-level copies of the package (`model/`, `utils/`, `tokenizer/`,
  `spatial_embeddings/`, `config/`), build artefacts (`build/`, `dist/`, `*.egg-info`,
  `docs/build/`), `__pycache__` and `.ipynb_checkpoints` directories, dead modules
  (`processor.py`, `GraphSAGE.py` v1, `gene_gene_calculation/`, `preprocess/`,
  `flash_attention2.py`, `settings.py`) and the unused Sphinx stub.

## 0.1.8

Last release of the original code base (PyPI).
