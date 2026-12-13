#!/usr/bin/env python
"""Is there biology in the embedding of each gene? Measure without a GPU, over the weights on disk.

CellGemma has a **native vocabulary of genes**: TP53, SNAP25 or MAPT are ONE token of the 282,240,
so each gene has its own row of 2,560 numbers in `model.embed_tokens.weight`. That is what
the model knows about a gene BEFORE reading any prompt, and it is the only piece where knowledge of
a tissue that the decoders lack could live (see `findings/decoder-blind-to-the-gene.md`).

The measure: mean cosine WITHIN groups of genes with a known relationship, against the cosine to random
genes. The embeddings are centered first (subtracting the mean of the universe of genes), because otherwise the
common direction dominates and everything looks similar to everything.

Positive controls: ribosomal, histones, interferon, HOX, collagens. If these do not come out, the
measure is no use and nothing can be said about the neural group.

Usage:  python -I scripts/probe_embeddings.py [model_folder]
"""
import json, os, sys, random
import numpy as np
from safetensors import safe_open

MODELO = sys.argv[1] if len(sys.argv) > 1 else "model"
SEMILLA = 20261206

GRUPOS = {
    "ribosomal grande":  ["RPL3", "RPL4", "RPL5", "RPL6", "RPL7", "RPL8", "RPL9", "RPL10", "RPL11", "RPL13"],
    "ribosomal pequeno": ["RPS2", "RPS3", "RPS4X", "RPS5", "RPS6", "RPS7", "RPS8", "RPS9", "RPS11", "RPS13"],
    "histonas":          ["H1-2", "H2AC6", "H2BC11", "H3C2", "H4C3", "H2AZ1", "H3-3A", "H3-3B"],
    "interferon":        ["IFIT1", "IFIT2", "IFIT3", "ISG15", "MX1", "MX2", "OAS1", "OAS2", "OASL", "STAT1"],
    "HOX":               ["HOXA1", "HOXA5", "HOXA9", "HOXB2", "HOXB7", "HOXC6", "HOXD8", "HOXD10"],
    "colagenos":         ["COL1A1", "COL1A2", "COL3A1", "COL4A1", "COL5A1", "COL6A1", "COL6A2", "COL11A1"],
    "globinas":          ["HBA1", "HBA2", "HBB", "HBD", "HBG1", "HBG2", "HBZ", "HBE1"],
    # SPELLING CONTROL (06/12 01:45). Almost all the families above share a prefix in the
    # name: RPL*, RPS*, HOX*, COL*, HB*, GABR*, SCN*, NEF*. If the gene tokens were initialized
    # from the pieces of the name, the "family structure" could be SPELLING and not
    # biological. Two groups to separate it:
    #   - they share a prefix and are NOT a narrow functional family -> if they cluster, it is the name;
    #   - they are a real pathway and do NOT share a prefix -> if they cluster, it is the biology.
    "ZNF (same prefix, disparate function)": ["ZNF143", "ZNF207", "ZNF24", "ZNF281", "ZNF318",
                                            "ZNF384", "ZNF410", "ZNF507"],
    "TMEM (same prefix, disparate)":        ["TMEM14C", "TMEM165", "TMEM167A", "TMEM176B",
                                            "TMEM206", "TMEM30A", "TMEM59", "TMEM87A"],
    "glycolysis (pathway, no prefix)":      ["HK1", "GPI", "PFKM", "ALDOA", "GAPDH", "PGK1",
                                            "ENO1", "PKM", "TPI1"],
    "cholesterol (pathway, no prefix)":      ["HMGCR", "HMGCS1", "SQLE", "LDLR", "INSIG1", "FDFT1",
                                            "MVD", "DHCR7", "IDI1"],
    "proteasome (no real common prefix)": ["PSMA1", "PSMB1", "PSMC1", "PSMD1", "POMP", "PSME1"],

    # NARROW families of the nervous system. The "neural" group below mixes neuron, astrocyte
    # and oligodendrocyte, so a low cosine could be the fault of the mix and not of the model.
    # These are families as tight as the globins or the ribosomal ones.
    "mielina":           ["MBP", "PLP1", "MPZ", "MAG", "MOG", "CNP", "PMP22", "MOBP"],
    "vesicula sinaptica":["SNAP25", "SYP", "SYT1", "STX1A", "VAMP2", "SYN1", "SV2A", "RAB3A"],
    "receptor glutamato":["GRIN1", "GRIN2A", "GRIN2B", "GRIA1", "GRIA2", "GRIA3", "GRM1", "GRM5"],
    "subunidad GABA-A":  ["GABRA1", "GABRA2", "GABRB1", "GABRB2", "GABRB3", "GABRG2", "GABRD"],
    "neurofilamento":    ["NEFL", "NEFM", "NEFH", "INA", "PRPH", "VIM"],
    "canal de sodio":    ["SCN1A", "SCN2A", "SCN3A", "SCN8A", "SCN9A", "SCN1B"],
    # the one we are interested in
    "neural":            ["SNAP25", "SYP", "RBFOX3", "MAPT", "NEFL", "MBP", "PLP1", "GFAP", "AQP4",
                          "OLIG2", "GRIN1", "GAD1", "SLC17A7", "SYN1", "DLG4", "TUBB3"],
    "neurodegeneracion": ["APP", "PSEN1", "APOE", "MAPT", "SNCA", "LRRK2", "PRKN", "HTT", "ATXN1",
                          "ATXN2", "SOD1", "TARDBP", "FUS", "GRN", "TREM2", "PRNP"],
}


def universo():
    """The genes that the model treats as a gene (those of the mean_delta_global of tahoe) and are 1 token."""
    md = json.load(open(os.path.join(MODELO, "decoders", "tahoe", "mean_delta_global.json"),
                        encoding="utf-8"))
    voc = json.load(open(os.path.join(MODELO, "tokenizer.json"), encoding="utf-8"))["model"]["vocab"]
    return {g.upper(): voc[g.upper()] for g in md if g.upper() in voc}


def matriz(ids):
    with safe_open(os.path.join(MODELO, "model-00001-of-00003.safetensors"), "pt") as f:
        s = f.get_slice("model.embed_tokens.weight")
        # de uno en uno: el slicing de safetensors no admite indices dispersos
        return np.stack([s[i:i + 1].float().numpy()[0] for i in ids])


def cos(A, B):
    A = A / np.linalg.norm(A, axis=1, keepdims=True)
    B = B / np.linalg.norm(B, axis=1, keepdims=True)
    return A @ B.T


def main():
    uni = universo()
    print(f"{len(uni)} genes of the model that are a token of their own in the vocabulary (of 282,240)\n")
    rnd = random.Random(SEMILLA)
    fondo_genes = rnd.sample(sorted(uni), 400)

    usados = sorted({g for gs in GRUPOS.values() for g in gs if g in uni} | set(fondo_genes))
    E = matriz([uni[g] for g in usados])
    centro = E.mean(axis=0, keepdims=True)
    E = E - centro                      # without centering, everything looks similar to everything
    pos = {g: i for i, g in enumerate(usados)}
    F = E[[pos[g] for g in fondo_genes]]

    # NULL: groups of the same size drawn at random from the universe. Comparing the cosine within
    # against a background that comes out almost 0 after centering gave absurd ratios (division by a negative).
    todos = sorted(uni)
    EU = None
    def coseno_dentro(M):
        C = cos(M, M)
        return float(C[np.triu_indices(len(M), 1)].mean())

    N_NULO = 2000
    print("group                  n  cosine within     null (mean)    percentile  verdict")
    print("-" * 82)
    filas = {}
    for nombre, gs in GRUPOS.items():
        hay = [g for g in gs if g in uni]
        if len(hay) < 3:
            print(f"{nombre:20s} {len(hay):3d}  fewer than 3 genes in the vocabulary, dropped")
            continue
        obs = coseno_dentro(E[[pos[g] for g in hay]])
        nulos = []
        for _ in range(N_NULO):
            gs2 = rnd.sample(fondo_genes, len(hay))
            nulos.append(coseno_dentro(E[[pos[g] for g in gs2]]))
        nulos = np.sort(np.array(nulos))
        pct = float(np.searchsorted(nulos, obs) / len(nulos) * 100)
        p = (np.sum(nulos >= obs) + 1) / (len(nulos) + 1)
        ver = "clear structure" if p < 0.001 else ("some" if p < 0.05 else "NOT distinguished from chance")
        filas[nombre] = {"n": len(hay), "coseno_dentro": obs, "nulo_media": float(nulos.mean()),
                         "percentil": pct, "p": float(p), "veredicto": ver}
        print(f"{nombre:20s} {len(hay):3d} {obs:14.4f} {nulos.mean():17.4f} "
              f"{pct:10.1f}%   {ver}  p={p:.4f}")
    print()
    print("Null: 2,000 groups of the same size drawn at random from the 400 background genes, with the")
    print("embeddings centered. The positive controls have to come out as 'clear structure'; if")
    print("not, the measure is no good and nothing can be said about the neural group.")
    json.dump(filas, open("results/probe_embeddings.json", "w", encoding="utf-8"), indent=1)
    print("\n-> results/probe_embeddings.json")


if __name__ == "__main__":
    main()
