# UCE (ESM2)

Protein-language-model gene tokens used by UCE, so static only.

**Static embedding:** `UCE_ESM_human_gene_embeddings.pkl`: `dict[gene_symbol -> list[float]]`, 19,790 genes × 5,120 dims.
- Code: <https://github.com/snap-stanford/UCE>. Data: UCE's protein-embedding bundle `protein_embeddings.tar.gz`,
  from <https://figshare.com/ndownloader/files/42715213>.
- The file `protein_embeddings/Homo_sapiens.GRCh38.gene_symbol_to_embedding_ESM2.pt` (per-gene ESM2 protein
  embeddings), loaded with `torch.load` and converted to lists.
- This is the ESM2 input that UCE consumes, **not** an output of the UCE transformer.

**Contextual embedding / attention:** none.

**In `eval/pert_val.py`:** source `UCE_ESM`, edges scored by cosine similarity between gene vectors.
