"""Convert GenePT ada-002 gene embeddings to a compact float32 file for NV-Rep.
Run in the folder that contains GenePT_gene_embedding_ada_text.pickle:
    python convert_genept.py
Writes genept_ada_float32.npy (genes x 1536) and genept_ada_genes.txt (one gene name per line)."""
import pickle, numpy as np
d = pickle.load(open("GenePT_gene_embedding_ada_text.pickle", "rb"))
genes = sorted(d)
E = np.asarray([d[g] for g in genes], dtype=np.float32)
np.save("genept_ada_float32.npy", E)
open("genept_ada_genes.txt", "w").write("\n".join(genes))
print(E.shape, "saved")
