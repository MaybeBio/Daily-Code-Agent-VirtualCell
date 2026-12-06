# scPRINT

**Model:** <https://github.com/cantinilab/scPRINT> (commit `e7c6076`), checkpoint `medium-v1.5.ckpt` from
<https://huggingface.co/jkobject/scPRINT>, expected at `models/scPRINT/medium-v1.5.ckpt`. Needs the `scprint`
env and a lamin instance (`LAMIN_SETTINGS_DIR`).

**Static embedding:** none used.

**Contextual embedding:** `data/<ds>/subsample_1000/scprint_hidden_states.npz`, made by `contextual_attention.py`.
- Input: the 1000-cell subsample, panel symbols mapped to Ensembl IDs through Geneformer's
  `ensembl_mapping_dict_gc104M.pkl`, with each cell's full-transcriptome depth as the depth token.
- Contextual gene embedding (256 dims), averaged over the cells where the gene is expressed.

**Attention:** `data/<ds>/subsample_1000/scprint_attention.npz`, same run.
- scPRINT's official `GNInfer` gene-gene attention: mean query against mean key over the cells, softmax, averaged over heads.

**In `eval/pert_val.py`:** `scPRINT_ctx` is scored by cosine similarity; `scPRINT_attn` uses the
symmetrized attention matrix directly as the edge score.
