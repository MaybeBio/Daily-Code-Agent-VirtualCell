# GenePT

Text-derived gene embeddings (no expression model), so static only.

**Static embedding:** `GenePT_emebdding_v2/GenePT_gene_embedding_ada_text.pickle`: `dict[gene_symbol -> list[float]]`, 93,800 genes × 1,536 dims.
- Downloaded as-is from the GenePT v2 release on Zenodo, <https://doi.org/10.5281/zenodo.10833191>
  (code: <https://github.com/yiqunchen/GenePT>).
- Each vector is the OpenAI `text-embedding-ada-002` embedding of the gene's NCBI summary text.

**Contextual embedding / attention:** none.

**In `eval/pert_val.py`:** source `GenePT`, edges scored by cosine similarity between gene vectors.
