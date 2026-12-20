"""
SpatialFormer inference
=======================

* :func:`embed_data` - cell embeddings (single mode) or cell-pair
  embeddings and neighbour probabilities (pair mode) for an AnnData object.
* :func:`load_model` - load a released checkpoint for custom inference.
* :class:`GeneTokenizer` - turn expression vectors into rank-ordered gene
  tokens.

Every sequence starts with five auxiliary tokens
``[<CLS>, condition, tissue, species (Human), assay]``, followed by the
expressed genes ranked by median-normalised expression and a ``<SEP>``
token. In pair mode the second cell is appended as
``[condition, tissue, species, assay, genes..., <SEP>]``.
"""
import json
import logging
import os
import pickle
import random
from typing import Any, Dict, List, Optional, Tuple, Union

import numpy as np
import scipy.sparse as sp
import torch
from torch.utils.data import DataLoader, Dataset
from tqdm import tqdm

from spatialformer import __file__ as pkg_file
from spatialformer.checkpoint import build_model, load_model
from spatialformer.checkpoint import prepare_extended_checkpoint  # noqa: F401  (backward compatibility)
from spatialformer.model import Spaformer

logger = logging.getLogger("Spatialformer")

# Default device: GPU if available, otherwise CPU
device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')

# Number of auxiliary tokens at the start of each sequence (CLS + 4 metadata tokens)
N_PREFIX_TOKENS = 5
SPECIES_TOKEN = 3  # "Human"


# =============================================================================
# Utility functions
# =============================================================================

def get_file_path(path: str, filename: str) -> str:
    """Absolute path of a file shipped with the package (e.g. ``config``, ``tokenizer``)."""
    package_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    return os.path.join(package_root, path, filename)


def manual_train_fm(config: Dict[str, Any], use_flash_attn: bool = False) -> Spaformer:
    """Instantiate an untrained SpatialFormer model from a configuration dict.

    Kept for backward compatibility; see :func:`spatialformer.checkpoint.build_model`.
    """
    return build_model(config, use_flash_attn=use_flash_attn)


def valid_mean_embedding(attn_mask_array: np.ndarray, embeddings_array: np.ndarray) -> np.ndarray:
    """Mean of the gene-token embeddings, ignoring auxiliary and padding positions.

    Args:
        attn_mask_array: Attention mask (batch, seq_len); 0 marks padding.
        embeddings_array: Token embeddings (batch, seq_len, dim).

    Returns:
        Array of shape (batch, dim).
    """
    embedding_raw = embeddings_array[:, N_PREFIX_TOKENS:, :]
    attn_mask_raw = attn_mask_array[:, N_PREFIX_TOKENS:]
    mask = (attn_mask_raw != 0)[..., np.newaxis]
    length_num = (attn_mask_raw != 0).sum(axis=1, keepdims=True)
    embedding_val = (embedding_raw * mask).sum(axis=1)
    return embedding_val / length_num


def _to_numpy(tensor: torch.Tensor) -> np.ndarray:
    return tensor.detach().float().cpu().numpy()


# =============================================================================
# Main embedding function
# =============================================================================

def embed_data(
    adata=None,
    tissue: str = "Lung",
    condition: str = "Disease",
    assay: str = "Xenium",
    method: str = "cls",
    model_ckp_path: str = None,
    batch_size: int = 4,
    config_path: str = get_file_path("config", "_config_train_large_pair.json"),
    token_path: str = get_file_path("tokenizer", "tokenv5.json"),
    mode: str = "single",
    only_loader: bool = False,
    threshold: float = 0.8,
    left_cell: Optional[List[str]] = None,
    right_cell: Optional[List[str]] = None,
    pair_label: Optional[List[int]] = None,
    num_workers: int = 0,
    reveal_name: bool = False,
    gene_median_path: Optional[str] = None,
    max_len: int = None,
    resume_before_5k: Optional[bool] = None,
    reverse_check: bool = None,
    use_flash_attn: bool = False,
    device: Optional[str] = None,
    match_training_attention: bool = True,
):
    """Generate SpatialFormer embeddings for the cells of an AnnData object.

    Args:
        adata: AnnData with raw counts in ``adata.X`` and gene symbols in
            ``adata.var["gene_name"]`` (``adata.var_names`` is used if the
            column is missing).
        tissue: Tissue token, e.g. ``"Lung"``, ``"Breast"``, ``"Colon"``.
        condition: ``"Disease"`` or ``"Healthy"``.
        assay: ``"Xenium"``, ``"Merfish"`` or ``"CosMx"``.
        method: ``"cls"`` (CLS-token embedding) or ``"gene"`` (mean of the
            gene-token embeddings). Single mode only.
        model_ckp_path: SpatialFormer checkpoint: a local ``.ckpt`` path, the name of a
            released model (e.g. ``"single_input_checkpoint_5k"``, downloaded from the
            Hugging Face Hub on first use) or ``"hf://<repo>/<file>"``.
        batch_size: Number of cells (or pairs) per batch.
        config_path: Model configuration (defaults to the packaged one).
        token_path: Vocabulary file (defaults to the packaged one).
        mode: ``"single"`` or ``"pair"``.
        only_loader: Return the DataLoader without running the model.
        threshold: Probability threshold used when ``reveal_name=True``.
        left_cell, right_cell: Cell ids (``adata.obs_names``) of the pairs
            (pair mode). ``left_cell[i]`` is paired with ``right_cell[i]``.
        pair_label: Optional 0/1 labels of the pairs (pair mode).
        num_workers: DataLoader worker processes.
        reveal_name: Single mode: store the gene pairs predicted to
            co-occur (probability > ``threshold``) in ``adata.obs["Gene_Pairs"]``.
        gene_median_path: Pickled dict of per-gene median expression used for
            normalisation (defaults to the packaged file).
        max_len: Keep at most ``max_len`` top-ranked genes per cell.
        resume_before_5k: Adapt a checkpoint trained before the Xenium 5k
            panel was added. ``None`` detects it automatically.
        reverse_check: Pair mode: also score the swapped pair (B, A) and keep
            the more confident prediction.
        use_flash_attn: Use FlashAttention kernels (requires ``flash-attn``).
        device: Torch device; defaults to CUDA when available.
        match_training_attention: Run the attention with the parameterisation of
            the training run, so results do not depend on whether FlashAttention
            is used.

    Returns:
        * single mode: ``adata`` with embeddings in ``adata.obsm["X_SpaF"]``
          (and ``adata.obs["Gene_Pairs"]`` if ``reveal_name``);
        * pair mode: ``(embeddings, probabilities)`` where ``embeddings`` is a
          (n_pairs, dim) array of CLS embeddings and ``probabilities`` a list
          with one (batch, 2) array of [P(not neighbours), P(neighbours)]
          per batch;
        * ``only_loader=True``: the DataLoader.

    Example:
        >>> import spatialformer as sp
        >>> adata = sp.tl.embed_data(adata, tissue="Lung", condition="Disease",
        ...                          assay="Xenium", model_ckp_path="single_input_checkpoint_5k",
        ...                          mode="single")
        >>> adata.obsm["X_SpaF"].shape
        (n_cells, 512)
    """
    if mode not in ("single", "pair"):
        raise ValueError(f"Unknown mode: {mode}. Use 'single' or 'pair'.")
    if adata is None:
        raise ValueError("`adata` is required.")

    pkg_root = os.path.dirname(pkg_file)
    if gene_median_path is None:
        gene_median_path = os.path.join(pkg_root, "data", "gene_median.pkl")

    model = None
    if not only_loader:
        if model_ckp_path is None:
            raise ValueError("`model_ckp_path` is required unless only_loader=True.")
        logger.info("Loading the SpatialFormer model...")
        model = load_model(
            model_ckp_path,
            mode=mode,
            config_path=config_path,
            use_flash_attn=use_flash_attn,
            device=device,
            resume_before_5k=resume_before_5k,
            match_training_attention=match_training_attention,
        )

    logger.info("Encoding data into batches...")
    if mode == "single":
        return _process_single_mode(
            adata=adata, model=model, token_path=token_path, tissue=tissue,
            condition=condition, assay=assay, method=method, batch_size=batch_size,
            num_workers=num_workers, only_loader=only_loader, threshold=threshold,
            reveal_name_flag=reveal_name, gene_median_path=gene_median_path, max_len=max_len,
        )
    return _process_pair_mode(
        adata=adata, model=model, token_path=token_path, tissue=tissue,
        condition=condition, assay=assay, batch_size=batch_size, num_workers=num_workers,
        left_cell=left_cell, right_cell=right_cell, pair_label=pair_label,
        only_loader=only_loader, gene_median_path=gene_median_path,
        reverse_check=reverse_check, max_len=max_len,
    )


def _make_loader(dataset, batch_size, num_workers):
    kwargs = {
        "batch_size": batch_size,
        "num_workers": num_workers,
        "collate_fn": collate_fn,
        "pin_memory": torch.cuda.is_available(),
    }
    if num_workers > 0:
        kwargs["prefetch_factor"] = 3
        kwargs["persistent_workers"] = True
    return DataLoader(dataset, **kwargs)


def _process_single_mode(adata, model, token_path, tissue, condition, method, batch_size,
                         num_workers, only_loader, threshold, reveal_name_flag,
                         gene_median_path, max_len, assay="Xenium"):
    """Embed individual cells (``mode="single"``)."""
    if method not in ("cls", "gene"):
        raise ValueError(f"Unsupported method: '{method}'. Use 'cls' or 'gene'.")
    tokenizer = GeneTokenizer(token_path, mode="single", tissue=tissue, condition=condition,
                              assay=assay, gene_median_path=gene_median_path)
    dataset = GeneExpressionDataset(adata, tokenizer, max_len)
    dataloader = _make_loader(dataset, batch_size, num_workers)
    if only_loader:
        return dataloader

    all_embeddings, all_pairs = [], []
    with torch.no_grad():
        for batch_idx, batch in enumerate(tqdm(dataloader, total=len(dataloader), desc="Generating embeddings")):
            last_hidden_repr, co_adj_prob = model.get_embeddings(
                batch, layers=[-1], pair_prediction=False, co_prediction=True)
            if method == "cls":
                embeddings = _to_numpy(last_hidden_repr[0][:, 0])
            else:
                embeddings = valid_mean_embedding(batch["attention_mask"].cpu().numpy(),
                                                  _to_numpy(last_hidden_repr[0]))
            if reveal_name_flag:
                all_pairs.extend(reveal_gene_pairs(tokenizer, co_adj_prob, threshold, batch))
            all_embeddings.append(embeddings)

            if batch_idx % 100 == 0 and torch.cuda.is_available():
                logger.debug(f"Batch {batch_idx}: allocated={torch.cuda.memory_allocated() / 1e9:.2f}GB, "
                             f"reserved={torch.cuda.memory_reserved() / 1e9:.2f}GB")

    adata.obsm["X_SpaF"] = np.concatenate(all_embeddings, axis=0)
    if reveal_name_flag:
        adata.obs["Gene_Pairs"] = all_pairs
    return adata


def _process_pair_mode(adata, model, token_path, tissue, condition, batch_size, num_workers,
                       left_cell, right_cell, pair_label, only_loader, gene_median_path,
                       reverse_check, max_len, assay="Xenium"):
    """Embed cell pairs and predict whether they are spatial neighbours (``mode="pair"``)."""
    if left_cell is None or right_cell is None:
        raise ValueError("Pair mode requires both `left_cell` and `right_cell`.")
    if len(left_cell) != len(right_cell):
        raise ValueError("`left_cell` and `right_cell` must have the same length.")
    tokenizer = GeneTokenizer(token_path, mode="pair", tissue=tissue, condition=condition,
                              assay=assay, gene_median_path=gene_median_path)
    dataset = GeneExpressionPairDataset(adata, left_cell, right_cell, pair_label, tokenizer, max_len)
    dataloader = _make_loader(dataset, batch_size, num_workers)
    if only_loader:
        return dataloader

    all_embeddings, all_probabilities = [], []
    with torch.no_grad():
        for batch in tqdm(dataloader, desc="Processing pairs"):
            last_hidden_repr, probabilities = model.get_embeddings(
                batch, layers=[-1], pair_prediction=True, co_prediction=False)
            all_embeddings.append(_to_numpy(last_hidden_repr[0][:, 0]))
            if reverse_check:
                reversed_batch = rearrange_sentences(batch, sep_token=tokenizer.sep_id)
                _, reverse_probabilities = model.get_embeddings(
                    reversed_batch, layers=[-1], pair_prediction=True, co_prediction=False)
                confirmed = [process_bidirectional_predictions(fwd, rev)
                             for fwd, rev in zip(probabilities, reverse_probabilities)]
                all_probabilities.append(_to_numpy(torch.stack(confirmed)))
            else:
                all_probabilities.append(probabilities.detach().float().cpu())

    return np.concatenate(all_embeddings, axis=0), all_probabilities


# =============================================================================
# Pair prediction utilities
# =============================================================================

def process_bidirectional_predictions(forward_pred: torch.Tensor, reverse_pred: torch.Tensor) -> torch.Tensor:
    """Combine the predictions for (A, B) and (B, A).

    Both inputs are ``[P(not neighbours), P(neighbours)]``. If both agree,
    one of them is chosen at random; otherwise the prediction that says
    "not neighbours" is kept.
    """
    if not isinstance(forward_pred, torch.Tensor) or not isinstance(reverse_pred, torch.Tensor):
        raise ValueError("Both inputs must be PyTorch tensors.")
    if forward_pred.numel() != 2 or reverse_pred.numel() != 2:
        raise ValueError("Both tensors must contain exactly two elements [P(neg), P(pos)].")

    forward_aligned = forward_pred[1] > forward_pred[0]
    reverse_aligned = reverse_pred[1] > reverse_pred[0]
    if forward_aligned == reverse_aligned:
        return random.choice([forward_pred, reverse_pred])
    if forward_pred[0] > forward_pred[1]:
        return forward_pred
    return reverse_pred


def rearrange_sentences(batch: Dict[str, torch.Tensor], sep_token: int = 1949) -> Dict[str, torch.Tensor]:
    """Swap the two cells of each paired sequence.

    ``[CLS] [prefix1] genes1 [SEP] [prefix2] genes2 [SEP] [PAD...]`` becomes
    ``[CLS] [prefix2] genes2 [SEP] [prefix1] genes1 [SEP] [PAD...]``.
    """
    batch_size = len(batch['indices'])
    max_length = batch['indices'].shape[1]
    new_indices = torch.zeros((batch_size, max_length), dtype=torch.int)
    new_attention_mask = torch.zeros((batch_size, max_length), dtype=torch.int)
    new_token_types = torch.zeros((batch_size, max_length), dtype=torch.int)
    new_sequence_length = torch.zeros((batch_size, 2), dtype=torch.int)

    for i, (indice, attn_mask, sequence_length) in enumerate(
            zip(batch['indices'], batch['attention_mask'], batch['sequence_length'])):
        sep_positions = (indice == sep_token).nonzero(as_tuple=True)[0]
        if len(sep_positions) < 2:
            logger.warning(f"Expected 2 SEP tokens, found {len(sep_positions)} in sample {i}")
            continue
        mid_idx, end_idx = sep_positions[0], sep_positions[1]
        cls_token = indice[:1]
        sentence1 = indice[1:mid_idx + 1]
        sentence2 = indice[mid_idx + 1:end_idx + 1]
        combined = torch.cat((cls_token, sentence2, sentence1))

        pad_length = max_length - combined.size(0)
        new_indices[i, :] = torch.cat((combined, torch.zeros(pad_length, dtype=combined.dtype)))[:max_length]
        new_attention_mask[i, :] = attn_mask
        new_token_types[i, :] = torch.cat((
            torch.full((len(cls_token) + len(sentence2),), 1),
            torch.full((len(sentence1),), 2),
            torch.full((pad_length,), 0),
        ))[:max_length]
        new_sequence_length[i, :] = torch.tensor([sequence_length[1] + 1, sequence_length[0] - 1])

    return {
        "indices": new_indices,
        "attention_mask": new_attention_mask.bool(),
        "token_type_ids": new_token_types,
        "sequence_length": new_sequence_length,
    }


# =============================================================================
# Gene co-occurrence utilities
# =============================================================================

def reveal_gene_pairs(tokenizer: 'GeneTokenizer', co_adj_prob, threshold: float,
                      batch: Dict[str, torch.Tensor]) -> List[List[List[str]]]:
    """Gene pairs predicted to co-occur within each cell.

    ``co_adj_prob[i][0]`` holds the co-occurrence logits of cell ``i`` indexed
    by sequence position (position 0 is ``<CLS>``). Only gene positions are
    considered, and each pair is reported once.

    Returns:
        For each cell, a list of ``[gene_a, gene_b]`` with probability > ``threshold``.
    """
    id_to_token = {v: k for k, v in tokenizer.token_to_id.items()}
    special_ids = {tokenizer.sep_id, tokenizer.cls_id, tokenizer.pad_id}
    all_pairs = []
    for sample_idx, indice in enumerate(batch["indices"]):
        if not isinstance(co_adj_prob, list) or len(co_adj_prob) <= sample_idx:
            all_pairs.append([])
            continue
        prob_matrix = co_adj_prob[sample_idx][0]
        if isinstance(prob_matrix, list) and len(prob_matrix) == 0:
            all_pairs.append([])
            continue

        prob_matrix = torch.sigmoid(prob_matrix.float())
        upper = torch.triu_indices(prob_matrix.size(0), prob_matrix.size(1), offset=1, device=prob_matrix.device)
        keep = prob_matrix[upper[0], upper[1]] > threshold
        rows, cols = upper[0][keep].tolist(), upper[1][keep].tolist()

        tokens = indice.tolist()
        sample_pairs = []
        for pos_i, pos_j in zip(rows, cols):
            # Skip the auxiliary prefix and any position outside the sequence
            if pos_i < N_PREFIX_TOKENS or pos_j < N_PREFIX_TOKENS:
                continue
            if pos_i >= len(tokens) or pos_j >= len(tokens):
                continue
            token_i, token_j = tokens[pos_i], tokens[pos_j]
            if token_i in special_ids or token_j in special_ids:
                continue
            sample_pairs.append([id_to_token.get(token_i, f"UNK_{token_i}"),
                                 id_to_token.get(token_j, f"UNK_{token_j}")])
        all_pairs.append(sample_pairs)
    return all_pairs


# =============================================================================
# Tokenizer
# =============================================================================

class GeneTokenizer:
    """Convert expression vectors into rank-ordered gene-token sequences.

    Each gene is divided by its median expression across the pre-training
    corpus; expressed genes are then sorted by decreasing normalised
    expression and mapped to token ids. Genes missing from the vocabulary are
    skipped.

    Args:
        token_file: JSON vocabulary (token -> id).
        mode: ``"single"`` or ``"pair"``.
        tissue, condition, assay: Metadata tokens (must be in the vocabulary).
        gene_median_path: Pickled dict gene -> median expression.
    """

    def __init__(self, token_file: str, mode: str = "single", tissue: str = None,
                 condition: str = None, assay: str = None, gene_median_path: str = None):
        with open(token_file, 'r') as f:
            self.token_vocab = json.load(f)
        self.token_to_id = dict(self.token_vocab)
        self.mode = mode

        for kind, value in (("Tissue", tissue), ("Condition", condition), ("Assay", assay)):
            if value not in self.token_to_id:
                raise ValueError(f"{kind} '{value}' not found in vocabulary. "
                                 f"Valid options: {', '.join(self.metadata_tokens(kind.lower()))}")
        self.tissue_id = self.token_to_id[tissue]
        self.condition_id = self.token_to_id[condition]
        self.assay_id = self.token_to_id[assay]
        self.cls_id = self.token_to_id["<CLS>"]
        self.sep_id = self.token_to_id["<SEP>"]
        self.pad_id = self.token_to_id.get("<PAD>", 0)

        self.gene_median_dict = {}
        if gene_median_path:
            with open(gene_median_path, "rb") as f:
                self.gene_median_dict = pickle.load(f)

        self.genes = None
        self._cached_genes = None
        self._gene_medians = None
        self._gene_ids = None

    def metadata_tokens(self, kind: str) -> List[str]:
        """Metadata tokens of a given kind ("tissue", "condition" or "assay")."""
        groups = {
            "assay": ["Merfish", "Xenium", "CosMx"],
            "condition": ["Healthy", "Disease"],
        }
        if kind in groups:
            return [t for t in groups[kind] if t in self.token_to_id]
        # Tissue tokens sit between the assay and condition tokens in the vocabulary
        lo, hi = self.token_to_id.get("CosMx", 7), self.token_to_id.get("Healthy", 25)
        return [t for t, i in sorted(self.token_to_id.items(), key=lambda x: x[1]) if lo < i < hi]

    def set_genes(self, genes) -> None:
        """Register the gene names of the input data (columns of the matrix)."""
        self.genes = np.asarray(genes)
        self._prepare_gene_arrays()

    def _prepare_gene_arrays(self) -> None:
        if self._cached_genes is not None and self._cached_genes is self.genes:
            return
        self._gene_medians = np.array([self.gene_median_dict.get(g, 1.0) for g in self.genes])
        self._gene_ids = np.array([self.token_to_id.get(g, -1) for g in self.genes], dtype=np.int64)
        self._cached_genes = self.genes

    def single_cell(self, expression_vector: np.ndarray) -> List[int]:
        """Rank-ordered token ids of the genes expressed in one cell."""
        self._prepare_gene_arrays()
        normalized_expression = expression_vector / self._gene_medians
        sorted_indices = np.argsort(-normalized_expression)
        sorted_nonzero_indices = sorted_indices[expression_vector[sorted_indices] != 0]
        ids = self._gene_ids[sorted_nonzero_indices]
        return ids[ids >= 0].tolist()

    def encode(self, expression_vector1: np.ndarray, expression_vector2: np.ndarray = None
               ) -> Tuple[Union[List[int], Tuple[List[int], List[int]]], List[int], List[int]]:
        """Return ``(gene_tokens, prefix_tokens, end_tokens)`` for one cell or a pair."""
        prefix = [self.cls_id, self.condition_id, self.tissue_id, SPECIES_TOKEN, self.assay_id]
        end = [self.sep_id]
        if self.mode == "single":
            return self.single_cell(expression_vector1), prefix, end
        if self.mode == "pair":
            return (self.single_cell(expression_vector1), self.single_cell(expression_vector2)), prefix, end
        raise ValueError(f"Unknown mode: {self.mode}")


# =============================================================================
# Datasets
# =============================================================================

def _gene_names(adata) -> np.ndarray:
    if "gene_name" in adata.var.columns:
        return adata.var["gene_name"].astype(str).to_numpy()
    logger.info("adata.var has no 'gene_name' column; using adata.var_names as gene symbols.")
    return np.asarray(adata.var_names.astype(str))


def _row_matrix(X):
    """Expression matrix with fast row access (CSR for sparse input)."""
    if sp.issparse(X):
        return X.tocsr()
    return np.asarray(X)


def _dense_row(X, idx: int) -> np.ndarray:
    row = X[idx]
    if sp.issparse(row):
        return row.toarray().ravel()
    return np.asarray(row).ravel()


def _check_vocabulary_overlap(genes: np.ndarray, tokenizer: GeneTokenizer) -> None:
    n_known = int(sum(g in tokenizer.token_to_id for g in genes))
    if n_known == 0:
        raise ValueError("None of the genes in the data are in the SpatialFormer vocabulary. "
                         "Gene names must be HGNC symbols (e.g. 'CD3E').")
    logger.info(f"{n_known}/{len(genes)} genes are in the SpatialFormer vocabulary.")
    if n_known < 0.5 * len(genes):
        logger.warning("Less than half of the genes are in the vocabulary; "
                       "check that gene names are HGNC symbols.")


class GeneExpressionDataset(Dataset):
    """Tokenised single cells of an AnnData object.

    Args:
        adata: AnnData with raw counts in ``X``.
        tokenizer: :class:`GeneTokenizer` in ``"single"`` mode.
        max_len: Keep at most ``max_len`` top-ranked genes per cell.
    """

    def __init__(self, adata, tokenizer: GeneTokenizer, max_len: Optional[int] = None):
        self.tokenizer = tokenizer
        self.mode = tokenizer.mode
        self.max_len = max_len
        self.expression_data = _row_matrix(adata.X)
        self.genes = _gene_names(adata)
        self.tokenizer.set_genes(self.genes)
        _check_vocabulary_overlap(self.genes, tokenizer)

    def __len__(self) -> int:
        return self.expression_data.shape[0]

    def __getitem__(self, idx: int) -> Tuple[List[int], List[int], List[int]]:
        tokens, prefix, end = self.tokenizer.encode(_dense_row(self.expression_data, idx))
        if self.max_len is not None:
            tokens = tokens[:self.max_len]
        return tokens, prefix, end


class GeneExpressionPairDataset(Dataset):
    """Tokenised cell pairs of an AnnData object.

    Args:
        adata: AnnData with raw counts in ``X``.
        left_cells, right_cells: Cell ids (``adata.obs_names``) of the pairs.
        pair_label: Optional 0/1 labels (1 = neighbours).
        tokenizer: :class:`GeneTokenizer` in ``"pair"`` mode.
        max_len: Keep at most ``max_len`` top-ranked genes per cell.
    """

    def __init__(self, adata, left_cells: List[str], right_cells: List[str], pair_label: Optional[List[int]],
                 tokenizer: GeneTokenizer, max_len: Optional[int] = None):
        self.tokenizer = tokenizer
        self.mode = tokenizer.mode
        self.pair_label = pair_label
        self.left_cells = list(left_cells)
        self.right_cells = list(right_cells)
        self.max_len = max_len

        position = {}
        for i, name in enumerate(adata.obs.index):
            position.setdefault(name, i)
        missing = [c for c in self.left_cells + self.right_cells if c not in position]
        if missing:
            raise ValueError(f"{len(missing)} cell ids are not in adata.obs_names, e.g. {missing[:3]}")
        self.left_indices = [position[c] for c in self.left_cells]
        self.right_indices = [position[c] for c in self.right_cells]

        self.expression_data = _row_matrix(adata.X)
        self.genes = _gene_names(adata)
        self.tokenizer.set_genes(self.genes)
        _check_vocabulary_overlap(self.genes, tokenizer)

    def __len__(self) -> int:
        return len(self.left_indices)

    def __getitem__(self, idx: int) -> Tuple:
        left_expression = _dense_row(self.expression_data, self.left_indices[idx])
        right_expression = _dense_row(self.expression_data, self.right_indices[idx])
        tokens, prefix, end = self.tokenizer.encode(left_expression, right_expression)
        if self.max_len:
            tokens = (tokens[0][:self.max_len], tokens[1][:self.max_len])
        label = None if self.pair_label is None else self.pair_label[idx]
        return (tokens, prefix, end, self.left_indices[idx], self.right_indices[idx],
                label, self.left_cells[idx], self.right_cells[idx])


# =============================================================================
# Collate function
# =============================================================================

def collate_fn(batch: List[Tuple[Any, ...]]) -> Dict[str, Union[torch.Tensor, List]]:
    """Pad a batch of tokenised cells (or pairs) and build the model inputs.

    Single-mode items are ``(tokens, prefix, end)``; pair-mode items are
    ``((tokens1, tokens2), prefix, end, left_index, right_index, label,
    left_cell, right_cell)``.

    Returns:
        Dict with ``indices``, ``attention_mask``, ``token_type_ids``,
        ``sequence_length`` and, in pair mode, the pair metadata.
    """
    indices = [item[0] for item in batch]
    prefix_tokens = batch[0][1]
    end_tokens = batch[0][2]

    padded_indices, attention_masks, token_type_ids, sequence_lengths = [], [], [], []
    is_pair_mode = len(batch[0]) == 8

    if not is_pair_mode:
        max_seq_length = max(len(item[0]) + len(item[1]) + len(item[2]) for item in batch)
        for tokens in indices:
            seq_length = len(prefix_tokens) + len(tokens) + len(end_tokens)
            pad_size = max_seq_length - seq_length
            padded_sequence = prefix_tokens + tokens + end_tokens + [0] * pad_size
            padded_indices.append(padded_sequence)
            attention_masks.append([1] * seq_length + [0] * pad_size)
            token_type_ids.append([1] * len(padded_sequence))
            sequence_lengths.append([seq_length, 0])
        return {
            "indices": torch.tensor(padded_indices),
            "attention_mask": torch.tensor(attention_masks, dtype=torch.bool),
            "token_type_ids": torch.tensor(token_type_ids),
            "sequence_length": torch.tensor(sequence_lengths),
        }

    left_indices = [item[3] for item in batch]
    right_indices = [item[4] for item in batch]
    pair_labels = [item[5] for item in batch]
    left_cells = [item[6] for item in batch]
    right_cells = [item[7] for item in batch]

    # [CLS] prefix1 tokens1 [SEP] prefix2 tokens2 [SEP]
    max_seq_length = max(len(item[0][0]) + len(item[0][1]) + len(item[1]) * 2 + len(item[2]) * 2 - 1
                         for item in batch)
    exclude_cls = prefix_tokens[1:]
    for token1, token2 in indices:
        first_segment = prefix_tokens + token1 + end_tokens
        second_segment = exclude_cls + token2 + end_tokens
        padded_sequence = first_segment + second_segment
        pad_size = max_seq_length - len(padded_sequence)
        attention_masks.append([1] * len(padded_sequence) + [0] * pad_size)
        padded_indices.append(padded_sequence + [0] * pad_size)
        token_type_ids.append([1] * len(first_segment) + [2] * len(second_segment) + [0] * pad_size)
        sequence_lengths.append([len(first_segment), len(second_segment)])

    return {
        "indices": torch.tensor(padded_indices),
        "attention_mask": torch.tensor(attention_masks, dtype=torch.bool),
        "token_type_ids": torch.tensor(token_type_ids),
        "left_index": torch.tensor(left_indices),
        "right_index": torch.tensor(right_indices),
        "pair_label": None if pair_labels[0] is None else torch.tensor(pair_labels),
        "left_cell_ids": left_cells,
        "right_cell_ids": right_cells,
        "sequence_length": torch.tensor(sequence_lengths),
    }
