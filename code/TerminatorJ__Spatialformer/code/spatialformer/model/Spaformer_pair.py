"""SpatialFormer model definition (PyTorch Lightning module) and its losses.

The pre-training objective combines three tasks:

* masked gene-token prediction (MLM),
* gene-gene co-occurrence (adjacency) prediction inside each cell, and
* cell-pair classification (are two cells spatial neighbours?), used when
  the model is trained on paired input.

The three losses are weighted with learned homoscedastic uncertainties.
"""
import logging
import os
import pickle
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pytorch_lightning as pl
import torch
import torch.nn as nn
import torch.nn.functional as F
import torch.nn.init as init
from torch import optim

from spatialformer.utils import complete_masking

from .model import SpaEncoder

logger = logging.getLogger("Spatialformer")

MASK_TOKEN = 2
CLS_TOKEN = 1
PAD_TOKEN = 0

_PKG_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFAULT_EMBEDDING_PATH = os.path.join(
    _PKG_ROOT, "spatial_embeddings", "xenium_5k_pandavid_gene_embeddings.pkl"
)


def to_cpu(data):
    """Recursively detach tensors (also inside lists/dicts) and move them to CPU."""
    if isinstance(data, torch.Tensor):
        return data.detach().cpu()
    if isinstance(data, list):
        return [to_cpu(item) for item in data]
    if isinstance(data, dict):
        return {key: to_cpu(value) for key, value in data.items()}
    return data


# =============================================================================
# Losses
# =============================================================================

class PairLoss(nn.Module):
    """Cross-entropy loss for cell-pair classification."""

    def __init__(self):
        super().__init__()
        self.loss = nn.CrossEntropyLoss()

    def forward(self, input: torch.Tensor, target: torch.Tensor):
        return self.loss(input, target.long())


class PairLoss_with_weight(nn.Module):
    """Class-weighted cross-entropy loss for imbalanced positive/negative pairs."""

    def __init__(self, pos_weight=None):
        super().__init__()
        if pos_weight is None:
            pos_weight = [1.0, 3.0]
        self._pos_weight = pos_weight

    def forward(self, logits, labels):
        weight = torch.as_tensor(self._pos_weight, device=logits.device, dtype=logits.dtype)
        labels = labels.to(dtype=torch.int64)
        return F.cross_entropy(logits, labels, weight=weight)


class MaskedMSELoss(nn.Module):
    """Cross-entropy loss for masked gene-token prediction.

    Despite its historical name, this is a classification loss over the
    token vocabulary; ``<CLS>`` and ``<SEP>`` positions are ignored.
    """

    def __init__(self, mask_way="MT", n_token=None, cls_token=None, sep_token=None):
        super().__init__()
        self.mask_way = mask_way
        self.n_token = n_token
        self.cls_token = cls_token
        self.sep_token = sep_token
        self.loss_unreduced = nn.CrossEntropyLoss(reduction='none', ignore_index=-100)
        self.loss_reduced = nn.CrossEntropyLoss(ignore_index=-100)

    def forward(self, input: torch.Tensor, target: torch.Tensor, return_position_loss: bool = False,
                batch_size=None, sequence_length=None):
        """
        Args:
            input: (batch_size * seq_len, vocab_size) predictions.
            target: (batch_size * seq_len,) ground-truth token ids (-100 = ignore).
            return_position_loss: if True, also return the average loss per position.

        Returns:
            ``loss`` or ``(loss, position_loss, valid_position_mask)``.
        """
        target = target.clone()
        special_token_mask = (target == self.cls_token) | (target == self.sep_token)
        target[special_token_mask] = -100

        if not return_position_loss:
            return self.loss_reduced(input, target)

        per_token_loss = self.loss_unreduced(input, target).view(batch_size, sequence_length)
        valid_mask = (target.view(batch_size, sequence_length) != -100).float()
        loss = (per_token_loss * valid_mask).sum() / valid_mask.sum().clamp(min=1)

        position_loss_sum = (per_token_loss * valid_mask).sum(dim=0)
        valid_count_per_position = valid_mask.sum(dim=0).clamp(min=1)
        position_loss = position_loss_sum / valid_count_per_position
        no_valid_samples = valid_mask.sum(dim=0) == 0
        position_loss[no_valid_samples] = 0.0
        return loss, position_loss, ~no_valid_samples


class AdjacencyProjector(nn.Module):
    """Low-rank bilinear projection predicting gene-gene adjacency.

    For each sample only the two diagonal blocks (one per cell) are computed
    and returned as lists, which avoids materialising the dense matrix.
    """

    def __init__(self, embedding_dim: int, rank: int = 128):
        super().__init__()
        self.embedding_dim = embedding_dim
        self.rank = rank
        self.project_i = nn.Linear(embedding_dim, rank, bias=False)
        self.project_j = nn.Linear(embedding_dim, rank, bias=False)

    def forward(self, E: torch.Tensor, seq_lengths: torch.Tensor) -> Dict[str, Any]:
        """
        Args:
            E: Padded embeddings [batch_size, max_seq_len, embedding_dim].
            seq_lengths: [batch_size, 2] lengths of the first/second segment.

        Returns:
            dict with ``block1_list`` ([L1, L1] logits per sample),
            ``block2_list`` ([L2, L2] logits per sample), ``seq_lengths`` and
            ``batch_size``.
        """
        B = E.shape[0]
        device = E.device
        E_i = self.project_i(E)
        E_j = self.project_j(E)

        block1_list, block2_list = [], []
        for b in range(B):
            L1 = seq_lengths[b, 0].item()
            L2 = seq_lengths[b, 1].item()
            if L1 > 0:
                block1_list.append(torch.mm(E_i[b, :L1, :], E_j[b, :L1, :].T))
            else:
                block1_list.append(torch.zeros(0, 0, device=device, dtype=E.dtype))
            if L2 > 0:
                start, end = L1, L1 + L2
                block2_list.append(torch.mm(E_i[b, start:end, :], E_j[b, start:end, :].T))
            else:
                block2_list.append(torch.zeros(0, 0, device=device, dtype=E.dtype))

        return {
            'block1_list': block1_list,
            'block2_list': block2_list,
            'seq_lengths': seq_lengths,
            'batch_size': B,
        }


class MaskedMSE2DLoss(nn.Module):
    """Focal loss for the (sparse, imbalanced) gene-gene adjacency blocks."""

    def __init__(self, alpha: float = 0.25, gamma: float = 2.0, reduction: str = 'mean'):
        super().__init__()
        self.alpha = alpha
        self.gamma = gamma
        self.reduction = reduction

    def forward(self, pred_blocks: Dict[str, Any], target: torch.Tensor) -> torch.Tensor:
        """
        Args:
            pred_blocks: Output of :class:`AdjacencyProjector`.
            target: Ground-truth adjacency [batch_size, max_seq_len, max_seq_len]
                (dense or sparse).
        """
        block1_list = pred_blocks['block1_list']
        block2_list = pred_blocks['block2_list']
        seq_lengths = pred_blocks['seq_lengths']
        B = pred_blocks['batch_size']
        total_loss = 0
        total_elements = 0

        for b in range(B):
            L1 = seq_lengths[b, 0].item()
            L2 = seq_lengths[b, 1].item()
            gt_sample = target[b]
            if gt_sample.is_sparse:
                gt_sample = gt_sample.to_dense()

            if L1 > 0:
                loss1, n1 = self._compute_focal_loss(block1_list[b], gt_sample[:L1, :L1])
                total_loss += loss1
                total_elements += n1
            if L2 > 0:
                start, end = L1, L1 + L2
                loss2, n2 = self._compute_focal_loss(block2_list[b], gt_sample[start:end, start:end])
                total_loss += loss2
                total_elements += n2

        if total_elements == 0:
            return torch.tensor(0.0, device=target.device, requires_grad=True)
        if self.reduction == 'mean':
            return total_loss / total_elements
        return total_loss

    def _compute_focal_loss(self, pred: torch.Tensor, target: torch.Tensor) -> Tuple[torch.Tensor, int]:
        if pred.numel() == 0:
            return torch.tensor(0.0, device=pred.device), 0
        pred_flat = pred.reshape(-1)
        target_flat = target.reshape(-1).float()
        bce_loss = F.binary_cross_entropy_with_logits(pred_flat, target_flat, reduction='none')
        probs = torch.sigmoid(pred_flat)
        p_t = probs * target_flat + (1 - probs) * (1 - target_flat)
        focal_weight = (1 - p_t) ** self.gamma
        alpha_t = self.alpha * target_flat + (1 - self.alpha) * (1 - target_flat)
        focal_loss = alpha_t * focal_weight * bce_loss
        return focal_loss.sum(), pred_flat.numel()


# =============================================================================
# Embeddings
# =============================================================================

class GraphSAGESpatialEmbedding(nn.Module):
    """Gene embeddings initialised from the pretrained GraphSAGE spatial embeddings.

    Args:
        freeze: Freeze the embedding table.
        embedding_path: Pickled tensor of shape (n_tokens + n_atokens, dim).
            ``None`` (or a path that does not exist) falls back to the
            embeddings shipped with the package. When a checkpoint is loaded the
            table is overwritten by the checkpoint weights.
    """

    def __init__(self, freeze, embedding_path=None):
        super().__init__()
        if not embedding_path or not os.path.exists(embedding_path):
            if embedding_path:
                logger.info(f"Spatial embedding file '{embedding_path}' not found; "
                            f"using the packaged embeddings instead.")
            embedding_path = DEFAULT_EMBEDDING_PATH
        with open(embedding_path, "rb") as f:
            pretrained_weights = pickle.load(f)
        self.emb = nn.Embedding.from_pretrained(pretrained_weights, freeze=freeze)

    def forward(self, x):
        return self.emb(x)


# =============================================================================
# Model
# =============================================================================

class Spaformer(pl.LightningModule):
    """SpatialFormer: a convolution-transformer hybrid for spatial single-cell data.

    Args:
        dim_model: Hidden dimension.
        nheads: Number of attention heads.
        nlayers: Number of encoder layers.
        dropout: Dropout probability (kept for checkpoint compatibility).
        masking_p: Masking probability of the MLM task.
        n_tokens: Number of tokens in the vocabulary, excluding auxiliary tokens.
        n_atokens: Number of auxiliary tokens.
        lr: Learning rate.
        warmup: Number of warm-up steps.
        max_epochs: Number of steps over which the cosine schedule decays.
        context_length: Size of the (optional) attention-bias matrix.
        pool: Kept for backward compatibility.
        bpp: Whether a convolutional attention bias is used.
        bpp_scale: Scale of the attention bias.
        ag_loss: Kept for backward compatibility.
        mask_way: Masking strategy ("MT" masks tokens).
        outer_config: Full training configuration (see ``spatialformer/config``).
        use_flash_attn: Use FlashAttention-2 kernels.
        attention_variant: Parameterisation of the attention weights,
            ``"flash"`` or ``"standard"`` (see
            :class:`~spatialformer.model.submodules.modules.AltAttention`).
            ``None`` uses the native parameterisation of the selected
            implementation (as during pre-training).
            :func:`spatialformer.load_model` sets it from the checkpoint, so a
            model gives the same outputs with and without FlashAttention.
    """

    def __init__(self,
                 dim_model: int,
                 nheads: int,
                 nlayers: int,
                 dropout: float,
                 masking_p: float,
                 n_tokens: int,
                 n_atokens: int,
                 lr: float,
                 warmup: int,
                 max_epochs: int,
                 context_length: int = 500,
                 pool: str = None,
                 bpp: bool = False,
                 bpp_scale: int = None,
                 ag_loss: bool = False,
                 mask_way: str = None,
                 outer_config: dict = None,
                 use_flash_attn: bool = False,
                 attention_variant: Optional[str] = None,
                 **kwargs
                 ):
        super().__init__()
        self.encoder = SpaEncoder(dim=dim_model,
                                  num_layers=nlayers,
                                  groups=dim_model,
                                  num_heads=nheads,
                                  bpp_size=context_length,
                                  bpp=bpp,
                                  bpp_scale=bpp_scale,
                                  flash_attn=use_flash_attn,
                                  attention_variant=attention_variant)
        # Prediction heads
        self.classifier_head = nn.Linear(dim_model, n_tokens + n_atokens, bias=False)
        self.pair_head = nn.Linear(dim_model, 2, bias=False)
        self.adjprojector = AdjacencyProjector(dim_model)
        self.classifier_head.bias = nn.Parameter(torch.zeros(n_tokens + n_atokens))
        self.activation = nn.Tanh()

        self.embeddings = nn.Embedding(num_embeddings=n_tokens + n_atokens, embedding_dim=dim_model, padding_idx=0)
        self.token_type_embeddings = nn.Embedding(num_embeddings=3, embedding_dim=dim_model)
        self.token_type_embeddings.weight.requires_grad = False

        if outer_config["spatial_embedding"]:
            self.spatialembeds = GraphSAGESpatialEmbedding(outer_config["spatial_embedding_freeze"],
                                                           outer_config.get("embedding_path"))
            emb_shape = tuple(self.spatialembeds.emb.weight.shape)
            if emb_shape != (n_tokens + n_atokens, dim_model):
                raise ValueError(
                    f"Spatial embedding table has shape {emb_shape} but the model expects "
                    f"({n_tokens + n_atokens}, {dim_model}). Provide a matching 'embedding_path' "
                    f"or set 'spatial_embedding': false in the configuration."
                )

        # Losses
        self.MEloss = MaskedMSELoss(mask_way=mask_way, n_token=n_tokens + n_atokens,
                                    cls_token=outer_config["cls_token"], sep_token=outer_config["sep_token"])
        self.MDloss = MaskedMSE2DLoss()
        n_pos = outer_config["num_positives_per_query"]
        n_neg = outer_config["num_hard_negatives_per_query"] + outer_config["num_easy_negatives_per_query"]
        if n_pos / n_neg == 1:
            self.Pairloss = PairLoss()
        else:
            self.Pairloss = PairLoss_with_weight(torch.tensor([1, n_neg / n_pos]))

        self.save_hyperparameters()
        # Learned log-variances for uncertainty-based task weighting
        self.log_sigma_class = nn.Parameter(torch.zeros(1))
        self.log_sigma_reg1 = None
        self.log_sigma_reg2 = None
        self.log_sigma_reg3 = None

        self.total_tokens = 0
        self.adjmtx = None
        self.attentions = None
        self.nheads = nheads
        self.outer_config = outer_config
        self.ag_loss = ag_loss
        self.setup_sigma()
        self.last_train_loss = None
        self.last_val_loss = None
        self.mask_way = mask_way
        self.mask_token = outer_config["mask_token"]
        self.pad_token = outer_config["pad_token"]
        self.sep_token = outer_config["sep_token"]
        self.cls_token = outer_config["cls_token"]
        self.input_type = outer_config["input_type"]
        self.dim_model = dim_model
        self.nlayers = nlayers
        self.bpp = bpp
        self.bpp_scale = bpp_scale
        self.running_max_len = 0
        self.return_position_loss = outer_config.get("return_position_loss", False)
        # Running statistics of the per-position MLM loss (grown on demand)
        self.positional_loss_sum = torch.zeros(5000)
        self.positional_loss_count = torch.zeros(5000)

    # ------------------------------------------------------------------
    # Forward
    # ------------------------------------------------------------------
    def forward(self, x, adjmtx, attention_mask, token_type_ids, sequence_length, **kwargs):
        token_embedding = self.embeddings(x)  # batch x seq_len x dim_model
        if token_embedding.shape[1] > self.running_max_len:
            self.running_max_len = token_embedding.shape[1]
            logger.debug(f"running max sequence length: {self.running_max_len}")
        token_embedding += self.token_type_embeddings(token_type_ids)
        if self.outer_config["spatial_embedding"]:
            token_embedding += self.spatialembeds(x)

        transformer_output, attn_scores = self.encoder(token_embedding, False, attention_mask)

        prediction = self.classifier_head(transformer_output[-1])
        dis_prediction = self.adjprojector(transformer_output[-1], sequence_length)
        self.attentions = attn_scores
        if self.input_type == "pair":
            # CLS embedding predicts whether the two cells are neighbours
            pair_prediction = self.pair_head(transformer_output[-1][:, 0])
        else:
            pair_prediction = None

        return {'mlm_prediction': prediction,
                'pair_prediction': pair_prediction,
                'transformer_output': transformer_output,
                'attention_score': attn_scores,
                'spa_prediction': dis_prediction}

    # ------------------------------------------------------------------
    # Training helpers
    # ------------------------------------------------------------------
    def compute_ag_loss(self, lamda, **kwargs):
        """MSE between attention maps and the gene adjacency (attention guidance)."""
        targets = self.adjmtx
        if targets.dim() != 3:
            raise ValueError(f"Expected adjmtx to have 3 dimensions [B, L, L], but got {targets.dim()} dimensions.")
        loss_fn = nn.MSELoss()
        total_loss = 0.0
        apply_head_num = int(self.nheads * lamda)
        targets = torch.unsqueeze(targets, 1).repeat(1, apply_head_num, 1, 1).to(self.device)
        for attention in self.attentions:
            if attention.shape[1] < apply_head_num:
                raise ValueError(f"Expected at least {apply_head_num} heads, but got {attention.shape[1]} heads.")
            total_loss += loss_fn(targets, attention[:, :apply_head_num, :, :])
        return total_loss

    def dynamic_weight_average(self, losses, T):
        """Dynamic Weight Average (DWA) task weights."""
        weight = torch.stack([torch.exp(loss / T) for loss in losses])
        return weight / weight.sum()

    def get_acc(self, pred, target):
        _, pred = torch.max(pred.data, 1)
        return (pred == target).sum().item() / target.size(0)

    def _ensure_position_buffers(self, length: int):
        if self.positional_loss_sum.numel() < length:
            pad = length - self.positional_loss_sum.numel()
            self.positional_loss_sum = torch.cat([self.positional_loss_sum.cpu(), torch.zeros(pad)])
            self.positional_loss_count = torch.cat([self.positional_loss_count.cpu(), torch.zeros(pad)])
        self.positional_loss_sum = self.positional_loss_sum.to(self.device)
        self.positional_loss_count = self.positional_loss_count.to(self.device)

    def _log_position_loss(self, avg_position_loss, valid_mask, sequence_length, drop_empty=False):
        """Accumulate the per-position MLM loss and log it as a W&B line plot."""
        self._ensure_position_buffers(sequence_length)
        self.positional_loss_sum[:sequence_length][valid_mask] += avg_position_loss[valid_mask]
        self.positional_loss_count[:sequence_length][valid_mask] += 1
        acc_avg_position_loss = self.positional_loss_sum / self.positional_loss_count.clamp(min=1)
        experiment = getattr(self.logger, "experiment", None)
        if experiment is None or not hasattr(experiment, "log"):
            return
        try:
            import wandb
        except ImportError:
            return
        data = [[pos + 1, loss.item()] for pos, loss in enumerate(acc_avg_position_loss)
                if not drop_empty or loss > 0]
        table = wandb.Table(data=data, columns=["position", "loss"])
        experiment.log({
            "train/position_loss_line": wandb.plot.line(
                table, "position", "loss", title=f"Position-wise Loss (Step {self.global_step})")
        })

    def _dump_nan_state(self, batch_idx, **tensors):
        """Optionally save the offending batch when the loss becomes NaN/Inf.

        Enabled by setting ``"debug_dump_dir"`` in the training configuration.
        """
        dump_dir = self.outer_config.get("debug_dump_dir")
        if not dump_dir:
            return
        os.makedirs(dump_dir, exist_ok=True)
        torch.save({k: v.cpu() for k, v in self.encoder.state_dict().items()},
                   os.path.join(dump_dir, "encoder_state_dict.pth"))
        for name, value in tensors.items():
            with open(os.path.join(dump_dir, f"{name}.pkl"), "wb") as f:
                pickle.dump(to_cpu(value), f)
        logger.warning(f"NaN/Inf loss at batch {batch_idx}; state dumped to {dump_dir}")

    def _move_batch(self, batch):
        batch['adjmtx'] = batch['adjmtx'].to(self.device)
        batch['indices'] = batch['indices'].to(self.device)
        if self.input_type == "pair":
            batch["pair_label"] = batch["pair_label"].to(self.device)
        batch['attention_mask'] = batch['attention_mask'].to(self.device)
        batch["token_type_ids"] = batch["token_type_ids"].to(self.device)
        batch["sequence_length"] = batch["sequence_length"].to(self.device)
        return batch

    # ------------------------------------------------------------------
    # Lightning steps
    # ------------------------------------------------------------------
    def training_step(self, batch, batch_idx, *args, **kwargs):
        if batch is None:
            return None
        if torch.cuda.is_available():
            torch.cuda.synchronize()
        attention_mask = batch['attention_mask']
        batch = self._move_batch(batch)
        if self.input_type == "pair":
            pos_num = (batch["pair_label"] == 1).sum().to(torch.float32)
            neg_num = (batch["pair_label"] == 0).sum().to(torch.float32)
            self.log('train_num_positives', pos_num, sync_dist=True, prog_bar=False, reduce_fx='sum')
            self.log('train_num_negatives', neg_num, sync_dist=True, prog_bar=False, reduce_fx='sum')
        batch_size, sequence_length = batch['indices'].shape

        try:
            total_loss = torch.tensor(0, dtype=torch.float, device=self.device)
            if self.outer_config["mini_batch"]:
                mini_batch_list = self.mini_batch_setup(batch)
                # Masked-token prediction on the first mini-batch
                mlm_predictions, real_indices = self.predict_exp(mini_batch_list[0], "normalized_exp")
                if not self.return_position_loss:
                    MLM_loss = self.MEloss(mlm_predictions, real_indices)
                else:
                    MLM_loss, avg_position_loss, valid_mask = self.MEloss(
                        mlm_predictions, real_indices, True, batch_size, sequence_length)
                    self._log_position_loss(avg_position_loss, valid_mask, sequence_length)
                self.log('train_MLM_loss(normalized_exp)', MLM_loss, sync_dist=True, prog_bar=False, reduce_fx='mean')
                log_sigma_mlm = self.log_sigma_reg1[0]
                self.log('log_sigma_reg(normalized_exp)', log_sigma_mlm, sync_dist=True, prog_bar=True, reduce_fx='mean')
                total_loss += (torch.exp(-log_sigma_mlm) * MLM_loss + log_sigma_mlm)
                # Spatial tasks (gene co-occurrence + cell pairs) on the last mini-batch
                spa_predictions, adjmtx, pair_predictions, pair_label = self.predict_spa(mini_batch_list[-1])
                Spa_loss = self.MDloss(spa_predictions, adjmtx)
                Pair_loss = self.Pairloss(pair_predictions, pair_label)
                self.log('train_Pair_loss', Pair_loss, sync_dist=True, prog_bar=True, reduce_fx='mean')
                self.log('train_pair_accuracy', self.get_acc(pair_predictions, pair_label), sync_dist=True, prog_bar=True, reduce_fx='mean')
                log_sigma_pair = self.log_sigma_reg2[0]
                self.log('log_sigma_reg(pair)', log_sigma_pair, sync_dist=True, prog_bar=True, reduce_fx='mean')
                total_loss += (torch.exp(-log_sigma_pair) * Pair_loss * self.linear_schedule_for_scale() + log_sigma_pair)
            else:
                batch = complete_masking(batch, self.hparams.masking_p, self.hparams.n_tokens, self.cls_token,
                                         self.mask_token, self.sep_token, self.pad_token)
                mlm_predictions, real_indices, spa_predictions, pair_predictions, pair_label, adjmtx = \
                    self.predict_exp(batch, "normalized_exp")
                if not self.return_position_loss:
                    MLM_loss = self.MEloss(mlm_predictions, real_indices)
                else:
                    MLM_loss, avg_position_loss, valid_mask = self.MEloss(
                        mlm_predictions, real_indices, True, batch_size, sequence_length)
                    self._log_position_loss(avg_position_loss, valid_mask, sequence_length, drop_empty=True)
                self.log('train_MLM_loss(normalized_exp)', MLM_loss, sync_dist=True, prog_bar=False, reduce_fx='mean')
                log_sigma_mlm = self.log_sigma_reg1[0]
                self.log('log_sigma_reg(normalized_exp)', log_sigma_mlm, sync_dist=True, prog_bar=True, reduce_fx='mean')
                total_loss += (torch.exp(-log_sigma_mlm) * MLM_loss + log_sigma_mlm)
                Spa_loss = self.MDloss(spa_predictions, adjmtx)
                if self.input_type == "pair":
                    Pair_loss = self.Pairloss(pair_predictions, pair_label)
                    self.log('train_Pair_loss', Pair_loss, sync_dist=True, prog_bar=True, reduce_fx='mean')
                    self.log('train_pair_accuracy', self.get_acc(pair_predictions, pair_label), sync_dist=True, prog_bar=True, reduce_fx='mean')
                    log_sigma_pair = self.log_sigma_reg2[0]
                    self.log('log_sigma_reg(pair)', log_sigma_pair, sync_dist=True, prog_bar=True, reduce_fx='mean')
                    total_loss += (torch.exp(-log_sigma_pair) * Pair_loss + log_sigma_pair)

            self.log('train_Spa_loss', Spa_loss, sync_dist=True, prog_bar=False, reduce_fx='mean')
            total_loss += (torch.exp(-self.log_sigma_class[0]) * Spa_loss * self.linear_schedule_for_scale()
                           + self.log_sigma_class[0])
            self.log('log_sigma_class', self.log_sigma_class[0], sync_dist=True, prog_bar=True, reduce_fx='mean')
            self.log('train_total_loss', total_loss, sync_dist=True, prog_bar=True, reduce_fx='mean')

            self.total_tokens += attention_mask.sum()
            self.log('total_tokens', self.total_tokens, prog_bar=True, sync_dist=True, reduce_fx='sum')
            self.last_train_loss = total_loss.item()

            if torch.isnan(total_loss) or torch.isinf(total_loss):
                self._dump_nan_state(batch_idx, nanbatch=batch, mlm_predictions=mlm_predictions,
                                     real_indices=real_indices, attention_mask=attention_mask,
                                     MLM_loss=MLM_loss, spa_predictions=spa_predictions,
                                     adjmtx=adjmtx, Spa_loss=Spa_loss)
                raise ValueError(f"NaN or Inf loss detected on batch index {batch_idx}.")
            return total_loss
        except ValueError as e:
            # Returning None skips the optimisation step for this batch.
            logger.warning(f"Skipping training batch: {e}")
            return None

    def validation_step(self, batch, batch_idx, *args, **kwargs):
        if batch is None:
            return None
        batch = self._move_batch(batch)
        batch_size, sequence_length = batch['indices'].shape
        try:
            total_loss = torch.tensor(0, dtype=torch.float, device=self.device)
            if self.outer_config["mini_batch"]:
                mini_batch_list = self.mini_batch_setup(batch)
                mlm_predictions, real_indices = self.predict_exp(mini_batch_list[0], "normalized_exp")
                if not self.return_position_loss:
                    MLM_loss = self.MEloss(mlm_predictions, real_indices)
                else:
                    MLM_loss, _, _ = self.MEloss(mlm_predictions, real_indices, True, batch_size, sequence_length)
                self.log('val_MLM_loss(normalized_exp)', MLM_loss, sync_dist=True, prog_bar=False, reduce_fx='mean')
                log_sigma_mlm = self.log_sigma_reg1[0]
                total_loss += (torch.exp(-log_sigma_mlm) * MLM_loss + log_sigma_mlm)
                spa_predictions, adjmtx, pair_predictions, pair_label = self.predict_spa(mini_batch_list[-1])
                Spa_loss = self.MDloss(spa_predictions, adjmtx)
                Pair_loss = self.Pairloss(pair_predictions, pair_label)
                self.log('val_Pair_loss', Pair_loss, sync_dist=True, prog_bar=False, reduce_fx='mean')
                self.log('val_pair_accuracy', self.get_acc(pair_predictions, pair_label), sync_dist=True, prog_bar=True, reduce_fx='mean')
                log_sigma_pair = self.log_sigma_reg2[0]
                total_loss += (torch.exp(-log_sigma_pair) * Pair_loss * self.linear_schedule_for_scale() + log_sigma_pair)
            else:
                batch = complete_masking(batch, self.hparams.masking_p, self.hparams.n_tokens, self.cls_token,
                                         self.mask_token, self.sep_token, self.pad_token)
                mlm_predictions, real_indices, spa_predictions, pair_predictions, pair_label, adjmtx = \
                    self.predict_exp(batch, "normalized_exp")
                if not self.return_position_loss:
                    MLM_loss = self.MEloss(mlm_predictions, real_indices)
                else:
                    MLM_loss, _, _ = self.MEloss(mlm_predictions, real_indices, True, batch_size, sequence_length)
                self.log('val_MLM_loss(normalized_exp)', MLM_loss, sync_dist=True, prog_bar=False, reduce_fx='mean')
                log_sigma_mlm = self.log_sigma_reg1[0]
                total_loss += (torch.exp(-log_sigma_mlm) * MLM_loss + log_sigma_mlm)
                Spa_loss = self.MDloss(spa_predictions, adjmtx)
                if self.input_type == "pair":
                    Pair_loss = self.Pairloss(pair_predictions, pair_label)
                    self.log('val_Pair_loss', Pair_loss, sync_dist=True, prog_bar=False, reduce_fx='mean')
                    self.log('val_pair_accuracy', self.get_acc(pair_predictions, pair_label), sync_dist=True, prog_bar=True, reduce_fx='mean')
                    log_sigma_pair = self.log_sigma_reg2[0]
                    total_loss += (torch.exp(-log_sigma_pair) * Pair_loss + log_sigma_pair)

            self.log('val_Spa_loss', Spa_loss, sync_dist=True, prog_bar=False, reduce_fx='mean')
            total_loss += (torch.exp(-self.log_sigma_class[0]) * Spa_loss * self.linear_schedule_for_scale()
                           + self.log_sigma_class[0])
            self.log('val_total_loss', total_loss, sync_dist=True, prog_bar=True, reduce_fx='mean')

            if torch.isnan(total_loss) or torch.isinf(total_loss):
                self._dump_nan_state(batch_idx, nanbatch=batch, mlm_predictions=mlm_predictions,
                                     real_indices=real_indices, MLM_loss=MLM_loss,
                                     spa_predictions=spa_predictions, adjmtx=adjmtx, Spa_loss=Spa_loss)
                raise ValueError(f"NaN or Inf loss detected on batch index {batch_idx}.")
            return total_loss
        except ValueError as e:
            logger.warning(f"Skipping validation batch: {e}")
            return None

    def linear_schedule_for_scale(self, num_stagnant_steps=100):
        """Linearly decaying weight (1 -> 0) for the spatial losses."""
        tot = self.outer_config["total_step"]
        cur = self.global_step
        if cur < num_stagnant_steps:
            return 1.0
        return max(0.0, float(tot - cur) / float(max(1, tot - num_stagnant_steps)))

    def mini_batch_setup(self, batch):
        """Split a batch into an MLM mini-batch and a spatial-task mini-batch."""
        div = self.outer_config["n_tasks"]
        batch_size = batch["indices"].shape[0]
        mini_size = int(batch_size / div)
        exp_batch = {k: v[0:mini_size] for k, v in batch.items()}
        exp_batch = complete_masking(exp_batch, self.hparams.masking_p, self.hparams.n_tokens, self.cls_token,
                                     self.mask_token, self.sep_token, self.pad_token)
        mini_batch_list = [exp_batch]
        if div > 1:
            mini_batch_list.append({k: v[mini_size:2 * mini_size] for k, v in batch.items()})
        return mini_batch_list

    def predict_exp(self, batch, target="normalized_exp"):
        # Re-draw the mask in the (unlikely) case that no token was masked
        with torch.no_grad():
            real_indices = batch['indices']
            mask = batch['mask']
            no_mask = torch.all(torch.where(real_indices != PAD_TOKEN, mask, 1) == 1)
            while no_mask:
                batch = complete_masking(batch, self.hparams.masking_p, self.hparams.n_tokens, self.cls_token,
                                         self.mask_token, self.sep_token, self.pad_token)
                real_indices = batch['indices']
                mask = batch['mask']
                no_mask = torch.all(torch.where(real_indices != PAD_TOKEN, mask, 1) == 1)
        masked_indices = batch['masked_indices']
        attention_mask = batch['attention_mask']
        token_type_ids = batch["token_type_ids"]
        adjmtx = batch['adjmtx']
        sequence_length = batch["sequence_length"]

        predictions = self.forward(masked_indices, adjmtx, attention_mask, token_type_ids, sequence_length)
        mlm_predictions = predictions['mlm_prediction']
        real_indices = torch.where(mask == MASK_TOKEN, real_indices,
                                   torch.tensor(-100, dtype=torch.long)).type(torch.int64)
        mlm_predictions = mlm_predictions.view(-1, self.hparams.n_tokens + self.hparams.n_atokens)
        real_indices = real_indices.view(-1)

        if self.outer_config["mini_batch"]:
            return mlm_predictions, real_indices
        pair_label = batch["pair_label"] if self.input_type == "pair" else None
        pair_predictions = predictions['pair_prediction'] if self.input_type == "pair" else None
        return (mlm_predictions, real_indices, predictions['spa_prediction'],
                pair_predictions, pair_label, adjmtx)

    def predict_spa(self, batch):
        predictions = self.forward(batch['indices'], batch['adjmtx'], batch['attention_mask'],
                                   batch["token_type_ids"], batch["sequence_length"])
        return predictions['spa_prediction'], batch['adjmtx'], predictions['pair_prediction'], batch["pair_label"]

    def setup_sigma(self):
        n_tasks = 3
        for i in range(1, n_tasks):
            setattr(self, f'log_sigma_reg{i}', nn.Parameter(torch.zeros(1)))

    # ------------------------------------------------------------------
    # Inference
    # ------------------------------------------------------------------
    def get_embeddings(self, batch, layers: List[int] = [-1], pair_prediction=False, co_prediction=False):
        """Return hidden representations (and optionally task predictions).

        Args:
            batch: Dict with ``indices``, ``attention_mask``, ``token_type_ids``
                and ``sequence_length``.
            layers: Indices of the encoder layers to return.
            pair_prediction: Also return cell-pair probabilities
                ([P(not neighbours), P(neighbours)]); requires paired input.
            co_prediction: Also return the gene-gene co-occurrence logits as
                a list of ``[block_cell1, block_cell2]`` per sample.

        Returns:
            ``hidden_repr`` or ``(hidden_repr, predictions)``.
        """
        indices = batch["indices"].to(self.device)
        attention_mask = batch["attention_mask"].to(self.device)
        token_type_ids = batch["token_type_ids"].to(self.device)
        sequence_length = batch["sequence_length"].to(self.device)
        predictions = self.forward(indices, False, attention_mask, token_type_ids, sequence_length)
        hidden_repr = [predictions["transformer_output"][i] for i in layers]

        if pair_prediction:
            probabilities = torch.nn.functional.softmax(predictions["pair_prediction"], dim=1)
            return hidden_repr, probabilities
        if not co_prediction:
            return hidden_repr

        spa_prediction = predictions["spa_prediction"]
        block1_list = spa_prediction['block1_list']
        block2_list = spa_prediction['block2_list']
        seq_lengths = spa_prediction['seq_lengths']
        pred_blocks = []
        for b in range(spa_prediction['batch_size']):
            pred_block1 = block1_list[b] if seq_lengths[b, 0].item() > 0 else []
            pred_block2 = block2_list[b] if seq_lengths[b, 1].item() > 0 else []
            pred_blocks.append([pred_block1, pred_block2])
        return hidden_repr, pred_blocks

    def get_pair(self, batch):
        """Return the raw cell-pair logits for a paired batch."""
        predictions = self.forward(batch["indices"].to(self.device), False,
                                   batch["attention_mask"].to(self.device),
                                   batch["token_type_ids"].to(self.device),
                                   batch["sequence_length"].to(self.device))
        return predictions["pair_prediction"]

    def get_attention(self, batch, layers: List[int] = [-1]):
        """Return attention maps of the requested layers (standard attention only)."""
        predictions = self.forward(batch["indices"].to(self.device), False,
                                   batch["attention_mask"].to(self.device),
                                   batch["token_type_ids"].to(self.device),
                                   batch["sequence_length"].to(self.device))
        return [predictions["attention_score"][i] for i in layers]

    def configure_optimizers(self):
        optimizer = optim.AdamW(self.parameters(), lr=self.hparams.lr, weight_decay=0.1)
        lr_scheduler = CosineWarmupScheduler(optimizer,
                                             warmup=self.hparams.warmup,
                                             max_epochs=self.hparams.max_epochs)
        return [optimizer], [{'scheduler': lr_scheduler, 'interval': 'step'}]

    def initialize_weights(self):
        for m in self.modules():
            if isinstance(m, nn.Linear):
                init.xavier_normal_(m.weight)
                if m.bias is not None:
                    init.zeros_(m.bias)


class CosineWarmupScheduler(optim.lr_scheduler._LRScheduler):
    """Linear warm-up followed by cosine annealing (floored at 1e-5)."""

    def __init__(self, optimizer: optim.Optimizer, warmup: int, max_epochs: int):
        self.warmup = warmup
        self.max_num_epochs = max_epochs
        super().__init__(optimizer)

    def get_lr(self) -> List[float]:
        lr_factor = self.get_lr_factor(epoch=self.last_epoch)
        return [max(1e-5, base_lr * lr_factor) for base_lr in self.base_lrs]

    def get_lr_factor(self, epoch: int) -> float:
        lr_factor = 0.5 * (1 + np.cos(np.pi * epoch / self.max_num_epochs))
        if epoch <= self.warmup:
            lr_factor *= epoch * 1.0 / self.warmup
        return lr_factor
