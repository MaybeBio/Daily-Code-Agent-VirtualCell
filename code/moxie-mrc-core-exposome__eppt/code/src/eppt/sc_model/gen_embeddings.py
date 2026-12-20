import torch
import torch.nn.functional as F
import scanpy as sc
import numpy as np
from torch.utils.data import DataLoader
from tdc import tdc_hf_interface
from tdc.model_server.tokenizers.scgpt import scGPTTokenizer
from dataclasses import dataclass
from typing import Literal


def _pad_collate(batch, pad_token=60694):
    """Pad variable-length token/value tensors to the max length in the batch.

    ``tokenize_cell_vectors`` strips zero-expression genes so each cell has a
    different sequence length.  This collate right-pads both tensors so they
    can be stacked.  The downstream attention mask (``batch_values != 0``)
    ensures scGPT ignores the padded positions.
    """
    tokens_list, values_list = zip(*batch)
    max_len = max(t.shape[0] for t in tokens_list)

    padded_tokens, padded_values = [], []
    for tok, val in zip(tokens_list, values_list):
        pad_len = max_len - tok.shape[0]
        if pad_len > 0:
            tok = F.pad(tok, (0, pad_len), value=pad_token)
            val = F.pad(val, (0, pad_len), value=0)
        padded_tokens.append(tok)
        padded_values.append(val)

    return torch.stack(padded_tokens), torch.stack(padded_values)


@dataclass
class PredictionBundle:
    """
    Store cell x gene embeddings and predictions
    """

    cell_ids: np.ndarray
    gene_ids: np.ndarray
    cell_embeddings: np.ndarray
    pred_lfc: np.ndarray = None


@dataclass
class ModelConfig:
    """Model configuration"""

    anndata_path: str
    cell_batch_size: int
    fm_model: Literal["scGPT"] = "scGPT"  # room for other GPTs


class scGPTmodel:
    def __init__(self, config: ModelConfig):
        """Initialize the scGPT embedding pipeline.

        Args:
            config: Runtime configuration for data loading and foundation model setup.
        """
        self.config = config
        if torch.cuda.is_available():
            self.device = torch.device("cuda")
        else:
            self.device = torch.device("cpu")

    def _build_bundle(self) -> PredictionBundle:
        """
        Build a PredictionBundle from a fitted scGPT model instance.

        This function packages the cell IDs, gene IDs, and scGPT cell embeddings
        into a PredictionBundle for downstream prediction and analysis.

        Parameters
        ----------

        Returns
        -------
        PredictionBundle
            A dataclass containing cell_ids, gene_ids, and cell_embeddings arrays.
            pred_lfc is initialised to None and populated separately after inference.

        Raises
        ------
        ValueError
            If run_model() has not been called prior to building the bundle.
        """
        if not hasattr(self, "sc_embeddings"):
            raise ValueError("You must run run_model() before building a bundle.")

        return PredictionBundle(
            cell_ids=self.adata.obs_names.to_numpy(),
            gene_ids=self.adata.var_names.to_numpy(),
            cell_embeddings=self.sc_embeddings.numpy(),
        )

    def _load_anndata(self):
        """Load AnnData and cache gene identifiers for tokenization.

        Reads the input .h5ad file from ``config.anndata_path`` and stores:
        - ``self.adata``: loaded AnnData object
        - ``self.gene_ids``: ``adata.var_names`` as a NumPy array
        """
        self.adata = sc.read_h5ad(self.config.anndata_path)
        self.gene_ids = self.adata.var_names.to_numpy()

    def _scGPT_load_tokenize_model(self):
        """Load the scGPT model and tokenize AnnData expression values.

        This method:
        - loads scGPT from TDC
        - moves it to the selected device and sets eval mode
        - converts the expression matrix to dense form when needed
        - tokenizes cell vectors into ``self.tokenized_data``
        """
        scgpt = tdc_hf_interface("scGPT")
        self.model = scgpt.load()
        self.model.to(self.device)
        self.model.eval()

        tokenizer = scGPTTokenizer()
        dense_expr = (
            self.adata.X.toarray() if hasattr(self.adata.X, "toarray") else self.adata.X
        )
        self.tokenized_data = tokenizer.tokenize_cell_vectors(dense_expr, self.gene_ids)
        del dense_expr  # free the large dense matrix from memory

    def _load_model_switch(self):
        """Select and initialize the requested foundation model backend.

        Currently supports:
        - ``scGPT``: loads the model and sets ``self.embedding_dim`` to 512
        """
        match self.config.fm_model:
            case "scGPT":
                self._scGPT_load_tokenize_model()
                self.embedding_dim = 512

    def _run_dataloader(self):
        """Create deterministic DataLoader for batched embedding inference.

        Uses ``shuffle=False`` and ``drop_last=False`` to preserve row order and
        ensure all cells are processed.
        """
        self.data_loader = DataLoader(
            self.tokenized_data,
            batch_size=self.config.cell_batch_size,
            shuffle=False,
            drop_last=False,
            collate_fn=_pad_collate,
        )

    def _get_all_cell_embeddings(self):
        """
        Generate embeddings for all cells by iterating over batches.

        Runs the loaded model in no-grad eval mode, computes per-batch
        attention masks from non-zero expression values, and concatenates
        all batch outputs into ``self.sc_embeddings``.

        Final shape:
            ``[num_cells, embedding_dim]``

        """
        self.model.eval()
        all_embeddings = []

        with torch.no_grad():
            for batch in self.data_loader:
                batch_tokens, batch_values = batch
                batch_tokens = batch_tokens.to(self.device)
                batch_values = batch_values.to(self.device)

                # Non-zero attention mask: to only present genes when counts > 0
                mask = (batch_values != 0).to(torch.bool).to(self.device)

                batch_embeddings = self.model(
                    batch_tokens, batch_values, attention_mask=mask
                )

                all_embeddings.append(batch_embeddings["cell_emb"].cpu())
                # Free GPU memory between batches
                del batch_tokens, batch_values, mask, batch_embeddings
                torch.cuda.empty_cache()

        self.sc_embeddings = torch.cat(all_embeddings, dim=0)

    def run_model(self):
        """Run the full single cell embedding pipeline end-to-end.

        Returns:

            - sc_embeddings: ``torch.Tensor`` with shape ``[n_cells, embedding_dim]``
            - embedding_dim: int
            - sc_embedding_bundle: PredictionBundle
        """
        self._load_anndata()
        self._load_model_switch()
        self._run_dataloader()
        self._get_all_cell_embeddings()
        data_bundle = self._build_bundle()

        return self.sc_embeddings, self.embedding_dim, data_bundle
