# gene2vec

Gene co-expression word2vec embeddings, so static only.

**Static embedding:** `gene2vec_dim_200_iter_9.txt`: one gene per line (symbol, then 200 values), 24,447 genes × 200 dims.
- Downloaded as-is from <https://github.com/jingcheng-du/Gene2vec>, file `pre_trained_emb/gene2vec_dim_200_iter_9.txt`.

**Contextual embedding / attention:** none.

**In `eval/pert_val.py`:** source `gene2vec`, edges scored by cosine similarity between gene vectors.
