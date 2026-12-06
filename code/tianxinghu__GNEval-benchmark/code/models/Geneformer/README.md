# Geneformer

**Model:** <https://huggingface.co/ctheodoris/Geneformer> (commit `04c2b2e`), cloned to `models/Geneformer/Geneformer/`.
The dictionaries under `geneformer/` (`token_dictionary_gc104M.pkl`, `gene_name_id_dict_gc104M.pkl`) are Git LFS
files, so run `git lfs pull` after cloning.
Note: the static and contextual readouts use **different checkpoints** of this repo (see below).

**Static embedding:** `geneformer_static_gene_embeddings_symbol.pkl`: `dict[gene_symbol -> np.ndarray]`, 20,271 genes × 1,152 dims.
- Checkpoint: the repo's default root model (V2: 18 layers, hidden size 1,152, vocab 20,275).
- The input embedding table `model.get_input_embeddings().weight`. Token ids are mapped to Ensembl IDs with
  `token_dictionary_gc104M.pkl`, keeping the 20,271 `ENSG*` tokens.
- Ensembl IDs are renamed to symbols with the inverted `gene_name_id_dict_gc104M.pkl` (first name per ID).

**Contextual embedding:** `data/<ds>/subsample_1000/geneformer_hidden_states.npz`, made by `contextual_attention.py`.
- Checkpoint: `Geneformer-V2-104M` (hidden size 768).
- Input: rank-value encoding of each cell's detected genes (the model's own tokenizer).
- Final hidden state of each gene (768 dims), averaged over the cells where the gene is detected.

**Attention:** `data/<ds>/subsample_1000/geneformer_attention.npz`, same forward pass.
- Last-layer (layer 12) softmax attention, averaged over heads, and per gene pair over the cells where both genes are detected.

**In `eval/pert_val.py`:** `Geneformer` and `Geneformer_ctx` are scored by cosine similarity;
`Geneformer_attn` uses the symmetrized attention matrix directly (pairs seen in < 10 cells set to 0).
