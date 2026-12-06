# scGPT

**Model:** <https://github.com/bowang-lab/scGPT> (commit `cebd6fa`), whole-human checkpoint `scGPT_human`
(`best_model.pt`, `vocab.json`, `args.json`), expected at `models/scGPT/models/scGPT_human/`.

**Static embedding:** `scgpt_gene_embeddings.pkl`: `dict[gene_symbol -> np.ndarray]`, 60,697 genes × 512 dims.
- The gene-token embedding table, `model.encoder(gene_ids)` over the whole vocabulary; no cells involved.

**Contextual embedding:** `data/<ds>/subsample_1000/scgpt_hidden_states.npz`, made by `contextual_attention.py`.
- Input: the 1000-cell subsample, normalized, log1p and binned (51 bins), every panel gene in every cell.
- Final-layer hidden state of each gene (512 dims), averaged over the 1000 cells.

**Attention:** `data/<ds>/subsample_1000/scgpt_attention.npz`, same script and forward pass.
- Last-layer (layer 12) pre-softmax scores QKᵀ, rank-normalized along rows and then columns within each cell,
  averaged over heads and cells.

**In `eval/pert_val.py`:** `scGPT` and `scGPT_ctx` are scored by cosine similarity; `scGPT_attn` uses the
symmetrized attention matrix directly as the edge score.
