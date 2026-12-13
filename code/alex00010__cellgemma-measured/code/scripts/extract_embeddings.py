#!/usr/bin/env python
"""Pulls the embedding of each gene from the weights on disk, for the probes. CPU, 3 seconds.

In CellGemma each gene is ONE token of the vocabulary (282,240 tokens; the genes are new, id >=
262,144), so it has its own row of 2,560 numbers in `model.embed_tokens.weight`.

The .npy takes ~200 MB, so it is NOT stored in the repo: it is regenerated with this when needed.
By default it writes wherever it is told, and otherwise in the working folder.

  python -I scripts/extract_embeddings.py output.npy output_genes.json [model_folder]
"""
import json, os, sys
import numpy as np
from safetensors import safe_open

SAL_E = sys.argv[1] if len(sys.argv) > 1 else "emb_genes.npy"
SAL_G = sys.argv[2] if len(sys.argv) > 2 else "emb_genes.json"
MODELO = sys.argv[3] if len(sys.argv) > 3 else "model"
# the embed_tokens weights are in the first file according to the model index
FICH = "model-00001-of-00003.safetensors"


def main():
    voc = json.load(open(os.path.join(MODELO, "tokenizer.json"), encoding="utf-8"))["model"]["vocab"]
    md = json.load(open(os.path.join(MODELO, "decoders", "tahoe", "mean_delta_global.json"),
                        encoding="utf-8"))
    genes = sorted({g.upper() for g in md} & set(voc))
    nuevos = sum(1 for g in genes if voc[g] >= 262144)
    print(f"{len(genes)} genes with a token of their own · {nuevos} new (id >= 262144, vocabulary of "
          f"Gemma 4 E4B) · {len(genes)-nuevos} already existed")
    with safe_open(os.path.join(MODELO, FICH), "pt") as f:
        s = f.get_slice("model.embed_tokens.weight")
        E = np.stack([s[voc[g]:voc[g] + 1].float().numpy()[0] for g in genes])
    np.save(SAL_E, E)
    json.dump(genes, open(SAL_G, "w", encoding="utf-8"))
    print(f"-> {SAL_E} {E.shape} · {SAL_G}")


if __name__ == "__main__":
    main()
