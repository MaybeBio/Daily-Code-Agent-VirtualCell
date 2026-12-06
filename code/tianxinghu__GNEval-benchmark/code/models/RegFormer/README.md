# RegFormer

**Model:** <https://github.com/BGIResearch/RegFormer> (commit `26de679`), checkpoint `RegFormer-10k`
(vocab and weights), with the pretraining GRN `graph/output_graph_no_cycles.dgl`. Settings are in
`extract_gene_embedding.toml`.

**Static embedding:** `regformer_static_gene_embedding.pkl`: `dict[gene_symbol -> np.ndarray]`, 60,698 genes × 512 dims.
- The token embedding table `model.encoder.embedding.weight`, loaded with the repo's
  `GrnTaskMamba(extract_gene_embedding.toml).load_data_and_model()`; no cells involved (`run_gene_embedding.sbatch`).

**Contextual embedding:** `data/<ds>/subsample_1000/regformer_hidden_states.npz`, made by `contextual_embedding.py` (GPU only).
- Input: each cell's nonzero panel genes, normalized, log1p and binned (51 bins), ordered by the topological
  layers of the pretraining GRN.
- Final encoder state of each gene (512 dims), averaged over the cells where the gene is expressed.

**Attention:** none. RegFormer's encoder is Mamba (state space), with no gene x gene attention.

**In `eval/pert_val.py`:** `RegFormer` and `RegFormer_ctx` are scored by cosine similarity.
