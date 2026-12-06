"""Shared utilities for zero-shot spatial evaluation with Nicheformer (theislab/Nicheformer)."""

from __future__ import annotations

import gc
import shutil
import urllib.request
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple, Union

import anndata as ad
import numba
import numpy as np
import pandas as pd
import scib
import torch
from huggingface_hub import hf_hub_download
from scipy.sparse import csr_matrix, issparse
from sklearn.utils import sparsefuncs
from tqdm import tqdm
from transformers import AutoModelForMaskedLM

# Token constants matching theislab/Nicheformer (tokenization_nicheformer.py)
PAD_TOKEN = 0
MASK_TOKEN = 1
CLS_TOKEN = 2
AUX_TOKENS = 30
CONTEXT_LENGTH = 1500
MAX_GENE_TOKENS = CONTEXT_LENGTH - 3  # 3 mandatory prefix tokens: [specie, assay, modality]

MODALITY_DICT: Dict[str, int] = {
    "dissociated": 3,
    "spatial": 4,
}

SPECIES_DICT: Dict[str, int] = {
    "human": 5,
    "Homo sapiens": 5,
    "Mus musculus": 6,
    "mouse": 6,
}

TECHNOLOGY_DICT: Dict[str, int] = {
    "merfish": 7,
    "MERFISH": 7,
    "cosmx": 8,
    "NanoString digital spatial profiling": 8,
    "Xenium": 9,
    "xenium": 9,
    "visium": 9,
    "Visium": 9,
    "10x 5' v2": 10,
    "10x 3' v3": 11,
    "10x 3' v2": 12,
    "10x 5' v1": 13,
    "10x 3' v1": 14,
    "10x 3' transcription profiling": 15,
    "10x transcription profiling": 15,
    "10x 5' transcription profiling": 16,
    "CITE-seq": 17,
    "Smart-seq v4": 18,
}

MODEL_MEANS_BASE_URL = (
    "https://raw.githubusercontent.com/theislab/nicheformer/main/data/model_means"
)
AVAILABLE_TECH_MEANS = {
    "cosmx": "cosmx_mean_script.npy",
    "dissociated": "dissociated_mean_script.npy",
    "iss": "iss_mean_script.npy",
    "merfish": "merfish_mean_script.npy",
    "xenium": "xenium_mean_script.npy",
}

_DEFAULT_HTTP_HEADERS = {
    "User-Agent": (
        "Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 "
        "(KHTML, like Gecko) Chrome/124.0.0.0 Safari/537.36"
    ),
    "Accept": "*/*",
}


def download_file(
    urls: Union[str, Sequence[str]],
    dest_path: Union[str, Path],
    timeout: int = 120,
) -> Path:
    """Download a file from one or more candidate URLs using browser headers."""
    dest = Path(dest_path)
    if dest.exists() and dest.stat().st_size > 0:
        return dest

    dest.parent.mkdir(parents=True, exist_ok=True)
    url_list = [urls] if isinstance(urls, str) else list(urls)
    tmp_path = dest.with_name(f"{dest.name}.part")
    last_err: Optional[Exception] = None

    for url in url_list:
        try:
            print(f"Downloading {dest.name} from {url} ...")
            req = urllib.request.Request(url, headers=_DEFAULT_HTTP_HEADERS)
            with urllib.request.urlopen(req, timeout=timeout) as resp, open(tmp_path, "wb") as out_f:
                shutil.copyfileobj(resp, out_f, length=1024 * 1024)
            tmp_path.replace(dest)
            return dest
        except Exception as exc:
            last_err = exc
            if tmp_path.exists():
                tmp_path.unlink(missing_ok=True)

    raise RuntimeError(f"Failed to download {dest.name}: {last_err}")


def download_technology_mean(
    tech_name: str,
    cache_dir: Union[str, Path] = "nicheformer_cache",
) -> np.ndarray:
    """Download and sanitize an official Nicheformer technology_mean vector."""
    key = tech_name.lower()
    if key == "ones":
        return np.ones(20310, dtype=np.float32)
    if key not in AVAILABLE_TECH_MEANS:
        raise ValueError(
            f"Unknown technology mean '{tech_name}'. "
            f"Choose from {list(AVAILABLE_TECH_MEANS) + ['ones']}."
        )

    cache_path = Path(cache_dir)
    cache_path.mkdir(parents=True, exist_ok=True)
    local_file = cache_path / AVAILABLE_TECH_MEANS[key]
    url = f"{MODEL_MEANS_BASE_URL}/{AVAILABLE_TECH_MEANS[key]}"
    download_file(url, local_file)

    mean_vec = np.load(local_file).astype(np.float32)
    mean_vec = np.nan_to_num(mean_vec, nan=1.0, posinf=1.0, neginf=1.0)
    mean_vec = np.where(mean_vec <= 0.0, 1.0, mean_vec)
    return mean_vec


def load_nicheformer_model_and_assets(
    repo_id: str = "theislab/Nicheformer",
    cache_dir: Union[str, Path] = "nicheformer_cache",
    device: Optional[str] = None,
) -> Tuple[torch.nn.Module, pd.Index, torch.device]:
    """Load the pretrained Nicheformer HuggingFace model and canonical 20,310 Ensembl gene list."""
    resolved_device = torch.device(
        device if device is not None else ("cuda" if torch.cuda.is_available() else "cpu")
    )
    print(f"Loading Nicheformer model from '{repo_id}' on {resolved_device}...")
    model = AutoModelForMaskedLM.from_pretrained(repo_id, trust_remote_code=True)
    model.eval()
    model.to(resolved_device)

    model_h5ad_path = hf_hub_download(
        repo_id=repo_id,
        filename="model.h5ad",
        cache_dir=str(Path(cache_dir) / "hf_cache"),
    )
    ref_adata = ad.read_h5ad(model_h5ad_path)
    ref_genes = pd.Index(ref_adata.var_names.astype(str))
    print(f"Loaded reference vocabulary: {len(ref_genes)} Ensembl gene IDs.")
    return model, ref_genes, resolved_device


def _strip_ensembl_version(ids: Iterable[str]) -> List[str]:
    """Strip Ensembl version suffixes (e.g. ENSG00000123456.2 -> ENSG00000123456)."""
    cleaned = []
    for gid in ids:
        s = str(gid).strip()
        if s.startswith(("ENSG", "ENSMUSG")) and "." in s:
            s = s.split(".", 1)[0]
        cleaned.append(s)
    return cleaned


def _map_symbols_to_ensembl(
    symbols: List[str],
    ref_gene_set: set[str],
    species: str = "human",
) -> Dict[str, str]:
    """Map gene symbols to Ensembl gene IDs via mygene, preferring IDs in Nicheformer's vocabulary."""
    import mygene

    mg = mygene.MyGeneInfo()
    unique_symbols = sorted({str(s).strip() for s in symbols if str(s).strip()})
    results = mg.querymany(
        unique_symbols,
        scopes="symbol,alias,prev_symbol",
        fields="ensembl.gene",
        species=species,
        verbose=False,
    )

    symbol_to_ensg: Dict[str, str] = {}
    for hit in results:
        query = hit.get("query")
        if not query or hit.get("notfound"):
            continue
        ens = hit.get("ensembl")
        if not ens:
            continue
        candidates = (
            [item["gene"] for item in ens if isinstance(item, dict) and "gene" in item]
            if isinstance(ens, list)
            else ([ens["gene"]] if isinstance(ens, dict) and "gene" in ens else [])
        )
        vocab_hits = [c for c in candidates if c in ref_gene_set]
        chosen = vocab_hits[0] if vocab_hits else (candidates[0] if candidates else None)
        if chosen and query not in symbol_to_ensg:
            symbol_to_ensg[query] = chosen
    return symbol_to_ensg


def _resolve_ensembl_ids(
    adata: ad.AnnData,
    ref_genes: pd.Index,
    gene_col: Optional[str] = None,
    ensembl_col: Optional[str] = None,
    species: str = "human",
    use_mygene: bool = True,
) -> Tuple[List[Optional[str]], str]:
    """Resolve each variable in adata to an Ensembl gene ID (or None if unmapped)."""
    ref_set = set(ref_genes)

    if ensembl_col and ensembl_col in adata.var.columns:
        raw_ids = _strip_ensembl_version(adata.var[ensembl_col].astype(str))
        resolved = [gid if gid.startswith(("ENSG", "ENSMUSG")) else None for gid in raw_ids]
        return resolved, f"adata.var['{ensembl_col}']"

    var_idx_clean = _strip_ensembl_version(adata.var_names.astype(str))
    n_ens_idx = sum(1 for g in var_idx_clean if g.startswith(("ENSG", "ENSMUSG")))
    if n_ens_idx > 0.5 * len(var_idx_clean):
        resolved = [gid if gid.startswith(("ENSG", "ENSMUSG")) else None for gid in var_idx_clean]
        return resolved, "adata.var_names"

    if "gene_ids" in adata.var.columns:
        raw_ids = _strip_ensembl_version(adata.var["gene_ids"].astype(str))
        if sum(1 for g in raw_ids if g.startswith(("ENSG", "ENSMUSG"))) > 0.5 * len(raw_ids):
            resolved = [gid if gid.startswith(("ENSG", "ENSMUSG")) else None for gid in raw_ids]
            return resolved, "adata.var['gene_ids']"

    symbols = (
        adata.var[gene_col].astype(str).tolist()
        if gene_col and gene_col in adata.var.columns
        else adata.var_names.astype(str).tolist()
    )
    if not use_mygene:
        raise ValueError(
            "Could not find Ensembl IDs in adata.var and use_mygene=False was set."
        )

    mapping = _map_symbols_to_ensembl(symbols, ref_set, species=species)
    resolved = [mapping.get(str(sym).strip()) for sym in symbols]
    source_desc = f"mygene({gene_col or 'var_names'})"
    return resolved, source_desc


def analyze_gene_coverage(
    adata: ad.AnnData,
    ref_genes: pd.Index,
    gene_col: Optional[str] = None,
    ensembl_col: Optional[str] = None,
    species: str = "human",
) -> Dict[str, Any]:
    """Diagnose Ensembl gene mapping and Nicheformer vocabulary/context coverage."""
    resolved, source = _resolve_ensembl_ids(
        adata, ref_genes, gene_col=gene_col, ensembl_col=ensembl_col, species=species
    )
    ref_set = set(ref_genes)
    matched_mask = np.array([gid is not None and gid in ref_set for gid in resolved])
    unmapped_mask = np.array([gid is None for gid in resolved])
    non_vocab_mask = np.array([gid is not None and gid not in ref_set for gid in resolved])

    raw_names = (
        adata.var[gene_col].astype(str).to_numpy()
        if gene_col and gene_col in adata.var.columns
        else adata.var_names.astype(str).to_numpy()
    )
    X_matched = adata.X[:, matched_mask]
    nnz_per_spot = (
        np.asarray((X_matched > 0).sum(axis=1)).ravel()
        if issparse(X_matched)
        else (X_matched > 0).sum(axis=1)
    )

    return {
        "source": source,
        "n_input_genes": int(adata.n_vars),
        "n_unique_vocab_matched": int(len({gid for gid in resolved if gid in ref_set})),
        "n_input_cols_matched": int(matched_mask.sum()),
        "n_unmapped_to_ensembl": int(unmapped_mask.sum()),
        "n_ensembl_not_in_vocab": int(non_vocab_mask.sum()),
        "unmapped_examples": raw_names[unmapped_mask][:15].tolist(),
        "non_vocab_examples": raw_names[non_vocab_mask][:15].tolist(),
        "mean_matched_genes_per_spot": float(np.mean(nnz_per_spot)),
        "median_matched_genes_per_spot": float(np.median(nnz_per_spot)),
        "pct_spots_exceeding_1497_genes": float(np.mean(nnz_per_spot > MAX_GENE_TOKENS) * 100.0),
    }


def align_adata_to_nicheformer(
    adata: ad.AnnData,
    ref_genes: pd.Index,
    gene_col: Optional[str] = None,
    ensembl_col: Optional[str] = None,
    species: str = "human",
    use_mygene: bool = True,
) -> Tuple[csr_matrix, Dict[str, Any]]:
    """Left-align adata expression matrix strictly onto Nicheformer's 20,310 Ensembl genes.

    Duplicate columns mapping to the same Ensembl ID are summed; missing genes are 0-filled.
    """
    resolved, source = _resolve_ensembl_ids(
        adata,
        ref_genes,
        gene_col=gene_col,
        ensembl_col=ensembl_col,
        species=species,
        use_mygene=use_mygene,
    )
    ref_lookup = {gid: idx for idx, gid in enumerate(ref_genes)}

    src_indices: List[int] = []
    dst_indices: List[int] = []
    for src_col, gid in enumerate(resolved):
        if gid is not None and gid in ref_lookup:
            src_indices.append(src_col)
            dst_indices.append(ref_lookup[gid])

    if not src_indices:
        raise ValueError(
            "Zero genes matched Nicheformer's Ensembl vocabulary. "
            "Check gene_col / ensembl_col and species settings."
        )

    X_sub = adata.X[:, src_indices]
    if not issparse(X_sub):
        X_sub = csr_matrix(np.asarray(X_sub, dtype=np.float32))
    else:
        X_sub = X_sub.tocsr().astype(np.float32)

    # Sparse projection matrix (n_matched_src x 20310) sums duplicate Ensembl mappings cleanly
    proj = csr_matrix(
        (
            np.ones(len(src_indices), dtype=np.float32),
            (np.arange(len(src_indices)), np.array(dst_indices, dtype=np.int32)),
        ),
        shape=(len(src_indices), len(ref_genes)),
    )
    X_aligned = (X_sub @ proj).tocsr()

    stats = {
        "source": source,
        "n_input_genes": int(adata.n_vars),
        "n_matched_columns": int(len(src_indices)),
        "n_unique_vocab_genes": int(len(set(dst_indices))),
        "n_vocab_total": int(len(ref_genes)),
    }
    return X_aligned, stats


def _sf_normalize(X: np.ndarray) -> np.ndarray:
    """Size-factor normalize each cell/spot row to 10,000 total counts."""
    X = X.copy()
    counts = np.asarray(X.sum(axis=1)).ravel()
    counts = np.where(counts == 0.0, 1.0, counts)
    scaling_factor = 10000.0 / counts
    if issparse(X):
        sparsefuncs.inplace_row_scale(X, scaling_factor)
    else:
        np.multiply(X, scaling_factor.reshape((-1, 1)), out=X)
    return X


@numba.jit(nopython=True, nogil=True)
def _sub_tokenize_data(x: np.ndarray, max_seq_len: int, aux_tokens: int = AUX_TOKENS) -> np.ndarray:
    """Rank-order nonzero normalized gene expression into Nicheformer gene token IDs."""
    scores_final = np.zeros((x.shape[0], max_seq_len), dtype=np.int32)
    for i in range(x.shape[0]):
        cell = x[i]
        nonzero_mask = np.nonzero(cell)[0]
        if nonzero_mask.size == 0:
            continue
        order = np.argsort(-cell[nonzero_mask])[:max_seq_len]
        sorted_indices = nonzero_mask[order] + aux_tokens
        scores_final[i, : len(sorted_indices)] = sorted_indices.astype(np.int32)
    return scores_final


def _resolve_context_tokens(
    adata: ad.AnnData,
    specie: str,
    modality: str,
    assay: Optional[str],
    assay_col: Optional[str],
) -> np.ndarray:
    """Build (n_obs, 3) context token array in [specie, assay, modality] order."""
    n_obs = adata.n_obs
    if specie not in SPECIES_DICT:
        raise ValueError(f"Unsupported specie '{specie}'. Valid: {list(SPECIES_DICT)}")
    if modality not in MODALITY_DICT:
        raise ValueError(f"Unsupported modality '{modality}'. Valid: {list(MODALITY_DICT)}")

    specie_id = SPECIES_DICT[specie]
    modality_id = MODALITY_DICT[modality]

    if assay_col and assay_col in adata.obs.columns:
        assay_ids = []
        for val in adata.obs[assay_col].astype(str):
            if val not in TECHNOLOGY_DICT:
                raise ValueError(f"Unsupported assay '{val}' in obs['{assay_col}'].")
            assay_ids.append(TECHNOLOGY_DICT[val])
        assay_arr = np.array(assay_ids, dtype=np.int64)
    elif assay is not None:
        if assay not in TECHNOLOGY_DICT:
            raise ValueError(f"Unsupported assay '{assay}'. Valid: {list(TECHNOLOGY_DICT)}")
        assay_arr = np.full(n_obs, TECHNOLOGY_DICT[assay], dtype=np.int64)
    else:
        raise ValueError("Provide either `assay` or `assay_col`.")

    ctx = np.empty((n_obs, 3), dtype=np.int64)
    ctx[:, 0] = specie_id
    ctx[:, 1] = assay_arr
    ctx[:, 2] = modality_id
    return ctx


def _tokenize_aligned_matrix(
    X_aligned: csr_matrix,
    ctx_tokens: np.ndarray,
    tech_mean: Union[np.ndarray, Dict[str, np.ndarray]],
    tech_labels: Optional[np.ndarray] = None,
    chunk_size: int = 1000,
) -> Tuple[np.ndarray, np.ndarray]:
    """Normalize, rank-tokenize, and prepend context tokens into (N, 1500) arrays."""
    n_obs = X_aligned.shape[0]
    input_ids = np.zeros((n_obs, CONTEXT_LENGTH), dtype=np.int64)

    for start in tqdm(range(0, n_obs, chunk_size), desc="Tokenizing spots"):
        end = min(start + chunk_size, n_obs)
        x = X_aligned[start:end].toarray().astype(np.float32)
        x = np.nan_to_num(x, nan=0.0, posinf=0.0, neginf=0.0)
        x = _sf_normalize(x)

        if isinstance(tech_mean, dict):
            if tech_labels is None:
                raise ValueError("`tech_labels` is required when `tech_mean` is a dict.")
            chunk_labels = tech_labels[start:end]
            for label, mean_vec in tech_mean.items():
                mask = chunk_labels == label
                if np.any(mask):
                    x[mask] = x[mask] / mean_vec.reshape((1, -1))
        else:
            x = x / tech_mean.reshape((1, -1))

        x = np.log1p(np.maximum(x, 0.0))
        gene_tokens = _sub_tokenize_data(x, max_seq_len=MAX_GENE_TOKENS, aux_tokens=AUX_TOKENS)
        input_ids[start:end, :3] = ctx_tokens[start:end]
        input_ids[start:end, 3:] = gene_tokens
        gc.collect()

    attention_mask = input_ids != PAD_TOKEN
    return input_ids, attention_mask


def embed_nicheformer(
    adata: ad.AnnData,
    model: torch.nn.Module,
    ref_genes: pd.Index,
    tech_mean: Union[np.ndarray, Dict[str, np.ndarray]],
    device: Optional[torch.device] = None,
    gene_col: Optional[str] = None,
    ensembl_col: Optional[str] = None,
    specie: str = "human",
    modality: str = "spatial",
    assay: Optional[str] = "visium",
    assay_col: Optional[str] = None,
    tech_col: Optional[str] = None,
    obs_to_save: Optional[List[str]] = None,
    batch_size: int = 16,
    chunk_size: int = 1000,
    layer: int = -1,
    with_context: bool = False,
    use_amp: bool = True,
) -> ad.AnnData:
    """Extract zero-shot 512-d Nicheformer embeddings and return an AnnData object."""
    if device is None:
        device = next(model.parameters()).device

    X_aligned, align_stats = align_adata_to_nicheformer(
        adata,
        ref_genes=ref_genes,
        gene_col=gene_col,
        ensembl_col=ensembl_col,
        species=specie,
    )
    print(
        f"Aligned genes: {align_stats['n_unique_vocab_genes']}/{align_stats['n_vocab_total']} "
        f"Nicheformer Ensembl genes matched (source: {align_stats['source']})."
    )

    ctx_tokens = _resolve_context_tokens(
        adata, specie=specie, modality=modality, assay=assay, assay_col=assay_col
    )
    tech_labels = adata.obs[tech_col].astype(str).to_numpy() if tech_col else None
    input_ids, attention_mask = _tokenize_aligned_matrix(
        X_aligned,
        ctx_tokens=ctx_tokens,
        tech_mean=tech_mean,
        tech_labels=tech_labels,
        chunk_size=chunk_size,
    )

    if device.type == "cuda":
        torch.cuda.empty_cache()

    emb_batches: List[np.ndarray] = []
    model.eval()
    amp_enabled = use_amp and device.type == "cuda"
    with torch.inference_mode():
        for start in tqdm(range(0, adata.n_obs, batch_size), desc="Nicheformer inference"):
            end = min(start + batch_size, adata.n_obs)
            ids_t = torch.as_tensor(input_ids[start:end], dtype=torch.long, device=device)
            mask_t = torch.as_tensor(attention_mask[start:end], dtype=torch.bool, device=device)
            with torch.amp.autocast("cuda", dtype=torch.float16, enabled=amp_enabled):
                emb = model.get_embeddings(
                    input_ids=ids_t,
                    attention_mask=mask_t,
                    layer=layer,
                    with_context=with_context,
                )
            emb_batches.append(emb.detach().float().cpu().numpy())

    embeddings = np.concatenate(emb_batches, axis=0).astype(np.float32)

    if obs_to_save is None:
        obs_df = adata.obs.copy()
    else:
        valid_cols = [c for c in obs_to_save if c in adata.obs.columns]
        obs_df = adata.obs[valid_cols].copy()

    embed_adata = ad.AnnData(X=embeddings, obs=obs_df)
    embed_adata.obs_names = adata.obs_names.copy()
    embed_adata.obsm["X"] = embeddings.copy()
    if "spatial" in adata.obsm:
        embed_adata.obsm["spatial"] = np.asarray(adata.obsm["spatial"]).copy()
    if "spatial" in adata.uns:
        embed_adata.uns["spatial"] = adata.uns["spatial"]
    embed_adata.uns["nicheformer_alignment"] = align_stats
    return embed_adata


def eval_scib_metrics(
    adata: ad.AnnData,
    batch_key: str = "batch_id",
    label_key: str = "celltype",
    embed: str = "X",
) -> Dict[str, float]:
    """Compute scIB biological conservation and batch integration metrics on embeddings."""
    # Compatibility shim for older scib releases on NumPy >= 1.24
    if not hasattr(np, "float"):
        np.float = float  # type: ignore[attr-defined]
    if not hasattr(np, "int"):
        np.int = int  # type: ignore[attr-defined]

    eval_adata = adata.copy()
    if embed not in eval_adata.obsm:
        eval_adata.obsm[embed] = np.asarray(eval_adata.X).copy()
    eval_adata.obs[batch_key] = eval_adata.obs[batch_key].astype(str).astype("category")
    eval_adata.obs[label_key] = eval_adata.obs[label_key].astype(str).astype("category")

    if eval_adata.obs[batch_key].nunique() < 2:
        sc.pp.neighbors(eval_adata, use_rep=embed)
        if "leiden" not in eval_adata.obs:
            sc.tl.leiden(eval_adata, resolution=0.7)
        nmi_score = float(scib.metrics.nmi(eval_adata, label_key, "leiden"))
        ari_score = float(scib.metrics.ari(eval_adata, label_key, "leiden"))
        asw_score = float(scib.metrics.silhouette(eval_adata, label_key, embed))
        gconn_score = float(scib.metrics.graph_connectivity(eval_adata, label_key))
        result_dict = {
            "NMI_cluster/label": nmi_score,
            "ARI_cluster/label": ari_score,
            "ASW_label": asw_score,
            "graph_conn": gconn_score,
            "avg_bio": float(np.mean([nmi_score, ari_score, asw_score])),
        }
    else:
        results = scib.metrics.metrics(
            eval_adata,
            adata_int=eval_adata,
            batch_key=batch_key,
            label_key=label_key,
            embed=embed,
            isolated_labels_asw_=False,
            silhouette_=True,
            hvg_score_=False,
            graph_conn_=True,
            pcr_=False,
            isolated_labels_f1_=False,
            trajectory_=False,
            nmi_=True,
            ari_=True,
            cell_cycle_=False,
            kBET_=False,
            ilisi_=False,
            clisi_=False,
        )

        result_dict = results[0].to_dict()
        result_dict["avg_bio"] = float(
            np.mean(
                [
                    result_dict.get("NMI_cluster/label", np.nan),
                    result_dict.get("ARI_cluster/label", np.nan),
                    result_dict.get("ASW_label", np.nan),
                ]
            )
        )
        result_dict["avg_batch"] = float(
            np.mean(
                [
                    result_dict.get("ASW_label/batch", np.nan),
                    result_dict.get("graph_conn", np.nan),
                ]
            )
        )

    return {
        k: float(v)
        for k, v in result_dict.items()
        if isinstance(v, (int, float, np.floating, np.integer)) and not np.isnan(v)
    }


def compute_umap(
    adata: ad.AnnData,
    use_rep: Optional[str] = "X",
    random_state: int = 0,
) -> None:
    """Compute neighbors + UMAP while preventing Colab TensorFlow collisions in umap-learn."""
    import sys
    import scanpy as sc

    sc.pp.neighbors(adata, use_rep=use_rep)
    sys.modules.pop("umap.parametric_umap", None)
    if "tensorflow" not in sys.modules:
        sys.modules["tensorflow"] = None  # type: ignore[assignment]
    try:
        sc.tl.umap(adata, random_state=random_state)
    except Exception:
        from umap.umap_ import UMAP

        if use_rep and use_rep in adata.obsm:
            coords_in = np.asarray(adata.obsm[use_rep])
        elif "X_pca" in adata.obsm:
            coords_in = np.asarray(adata.obsm["X_pca"])
        else:
            coords_in = np.asarray(adata.X)
        adata.obsm["X_umap"] = UMAP(random_state=random_state).fit_transform(coords_in)

