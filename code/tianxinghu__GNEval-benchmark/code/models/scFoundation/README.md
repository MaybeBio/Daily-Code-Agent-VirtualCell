# scFoundation

**Model:** <https://github.com/biomap-research/scFoundation> (commit `397631c`), cloned to `models/scFoundation/scFoundation/`.
Checkpoint `models.ckpt`, downloaded from the link in the scFoundation README
(`https://hopebio2020.sharepoint.com/sites/PublicSharedfiles/Shared%20Documents/models.ckpt`), expected at
`scFoundation/model/models/models.ckpt`.

**Static embedding:** `scfoundation_gene_embeddings.pkl`: `dict[gene_symbol -> np.ndarray]`, 19,264 genes × 768 dims.
- The gene-identity lookup table `model.pos_emb.weight`, read directly from `ckpt['gene']['state_dict']`.
- Row *i* is gene *i* of `model/OS_scRNA_gene_index.19264.tsv`; the first 19,264 of the 19,267 rows are kept.

**Contextual embedding:** `data/<ds>/subsample_1000/scfoundation_hidden_states.npz`, made by `contextual_attention.py`.
- Input: log1p(x / total × 1e4) over the 19,264-gene axis, plus the two resolution tokens
  (T = 4, S = log10 of the cell's full-transcriptome depth).
- Decoder output of each gene (512 dims), averaged over all 1000 cells (the decoder sees every gene, zeros included).

**Attention:** `data/<ds>/subsample_1000/scfoundation_attention.npz`, same forward pass.
- Last encoder layer's softmax attention (the encoder sees only each cell's nonzero genes), averaged over heads,
  and per gene pair over the cells where both genes are expressed.

**In `eval/pert_val.py`:** `scFoundation` and `scFoundation_ctx` are scored by cosine similarity;
`scFoundation_attn` uses the symmetrized attention matrix directly (pairs seen in < 10 cells set to 0).
