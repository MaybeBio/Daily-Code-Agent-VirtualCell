# GeneCompass

**Model:** <https://github.com/xCompass-AI/GeneCompass> (commit `66ab82f`), checkpoint
`pretrained_models/GeneCompass_Base`, expected under `models/GeneCompass/GeneCompass/`.

**Static embedding:** `GeneCompass_static_gene_embeddings.pkl`: `dict[gene_symbol -> np.ndarray]`, 23,113 genes × 768 dims.
- The token embedding table `bert.embeddings.word_embeddings.weight` from `GeneCompass_Base/pytorch_model.bin`.
- Human (`ENSG*`) tokens only, via `prior_knowledge/human_mouse_tokens.pickle`, renamed to symbols with
  `downstream_tasks/grn_inference/GRN_INFERENCE/Gene_id_name_dict.pickle`.

**Contextual embedding:** `data/<ds>/subsample_1000/genecompass_hidden_states.npz`, made by `contextual_attention.py`.
- Input: each cell's nonzero genes, ordered by expression normalized to the gene's pretraining median, then
  log2(1+x); prior-knowledge embeddings loaded as in the repo's `load_prior_embedding()`.
- Final hidden state of each gene (768 dims), averaged over the cells where the gene is expressed.

**Attention:** `data/<ds>/subsample_1000/genecompass_attention.npz`, same forward pass.
- Last-layer (layer 12) softmax attention, averaged over heads, and per gene pair over the cells where both genes are expressed.

**In `eval/pert_val.py`:** `GeneCompass` and `GeneCompass_ctx` are scored by cosine similarity;
`GeneCompass_attn` uses the symmetrized attention matrix directly (pairs seen in < 10 cells set to 0).
