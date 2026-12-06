"""Gene-embedding sources and loaders."""
import os
import pickle

import numpy as np
from scipy import stats
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA

from .paths import PROJECT_ROOT

GAUSSIANIZE_SOURCES = {"GenePT", "scGPT", "Geneformer", "UCE_ESM"}

_EMBEDDING_SPECS = [
    ("GenePT",       "models/GenePT/GenePT_emebdding_v2/GenePT_gene_embedding_ada_text.pickle", "pickle_dict",  "GenePT/results1"),
    ("scGPT",        "models/scGPT/scgpt_gene_embeddings.pkl",                                   "pickle_dict",  "scGPT/results1"),
    ("gene2vec",     "models/gene2vec/gene2vec_dim_200_iter_9.txt",                              "gene2vec_txt", "gene2vec/results1"),
    ("scFoundation", "models/scFoundation/scfoundation_gene_embeddings.pkl",                     "pickle_dict",  "scFoundation/results1"),
    ("Geneformer",   "models/Geneformer/geneformer_static_gene_embeddings_symbol.pkl","pickle_dict", "Geneformer/results1"),
    ("UCE_ESM",   "models/UCE/UCE_ESM_human_gene_embeddings.pkl","pickle_dict", "UCE/results1"),
    ("GeneCompass", "models/GeneCompass/GeneCompass_static_gene_embeddings.pkl", "pickle_dict", "GeneCompass/results1"),
    ("RegFormer", "models/RegFormer/regformer_static_gene_embedding.pkl", "pickle_dict", "RegFormer/results1"),
]

EMBEDDING_SOURCES = [
    {
        "name": name,
        "path": os.path.join(PROJECT_ROOT, rel_path),
        "format": fmt,
        "results_dir": os.path.join(PROJECT_ROOT, rel_results),
    }
    for name, rel_path, fmt, rel_results in _EMBEDDING_SPECS
]


def load_pickle_dict(path: str) -> dict:
    with open(path, "rb") as f:
        return pickle.load(f)


def load_gene2vec_txt(path: str) -> dict:
    embedding = {}
    with open(path, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split("\t", 1)
            if len(parts) != 2:
                continue
            embedding[parts[0]] = np.array(parts[1].split(), dtype=np.float32)
    return embedding


def load_embedding(source: dict) -> dict:
    """dict[gene_symbol -> np.ndarray] for one EMBEDDING_SOURCES entry."""
    fmt, path = source["format"], source["path"]
    if fmt == "pickle_dict":
        return load_pickle_dict(path)
    if fmt == "gene2vec_txt":
        return load_gene2vec_txt(path)
    raise ValueError(f"Unknown format: {fmt}")


def pc1_residualize(gene_emb_input: np.ndarray, corr_threshold: float = 0.5,
                    k: int = 1, n_components: int = 50):
    """Remove the top-k PCs from a genes x dims embedding when genes are globally correlated."""
    if np.abs(np.corrcoef(gene_emb_input)).mean() > corr_threshold:
        X_scaled = StandardScaler().fit_transform(gene_emb_input.T.copy())
        pca = PCA(n_components=min(n_components, X_scaled.shape[1]))
        X_pca = pca.fit_transform(X_scaled)
        X_res = X_scaled - X_pca[:, :k] @ pca.components_[:k, :]
        return X_res, True
    return gene_emb_input.T, False


def quantile_gaussianize(model_input: np.ndarray) -> np.ndarray:
    """Rank-based inverse-normal transform of each gene, applied column-wise."""
    n = model_input.shape[0]
    ranks = stats.rankdata(model_input, axis=0)
    return stats.norm.ppf(ranks / (n + 1.0))
