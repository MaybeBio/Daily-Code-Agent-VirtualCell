"""CellPFN: a prior-data fitted network that classifies query cells from a labelled support set.

Per class, a support router forms a few (four in the released models) learned summaries
of the support rows.  A
shared same-gene relation MLP compares each query with each summary gene by gene, the
relation is reduced over genes (mean, RMS, max, log-mean-exp), and a Transformer over
program tokens turns the summary tokens of each (query, class) pair into one direct
logit.  Genes carry no identity, so the model applies to any gene panel.  Count and
log1p-CP10K inputs share the backbone through separate input stems and a learned
observation-mode token.  An optional gene-gene operator (``pooled_whiten_v2`` or
``pooled_whiten_diag_v2``) adds a whitened per-gene channel and three pair scalars.

This is a trimmed port of ``AlignedClassInducingDirectPFN``; parameter names, parameter
order, seeded initialisation and the floating-point operation order are unchanged.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field, replace
from typing import Any, Literal

import torch
import torch.nn.functional as F
from torch import nn
from torch.utils.checkpoint import checkpoint

from .operator import (
    PooledWhitenContext,
    build_extra_stem,
    build_pair_head,
    fit_pooled_whiten_diag_support,
    fit_pooled_whiten_support,
    pooled_whiten_gene_channels,
    pooled_whiten_query_context,
    validate_gene_gene_operator,
)

ObservationMode = Literal["count", "processed"]
OBSERVATION_MODES: tuple[str, ...] = ("count", "processed")
RELATION_INPUT_DIM = 28
PROCESSED_RELATION_INPUT_DIM = 22
COUNT_SUPPORT_INPUT_DIM = 10
PROCESSED_SUPPORT_INPUT_DIM = 9
MAX_CLASS_SUMMARIES = 8
_DELETED_PROTOTYPE_ROLES = 4
_GENE_GENE_PARAMETER_PREFIXES = ("relation_mlp.extra_stem.", "lcs_pair_head.")


def _validate_observation_mode(value: object) -> str:
    if value not in OBSERVATION_MODES:
        raise ValueError("observation_mode must be 'count' or 'processed'")
    return str(value)


@dataclass
class DenseEpisodeBatch:
    """One dense episode: support/query matrices ``[rows, genes]`` and local labels."""

    support_x: torch.Tensor
    support_y: torch.Tensor
    query_x: torch.Tensor
    query_y: torch.Tensor | None
    class_ids: torch.Tensor
    gene_permutation: torch.Tensor | None = None
    metadata: dict[str, Any] = field(default_factory=dict)

    def to(self, device: str | torch.device) -> DenseEpisodeBatch:
        return DenseEpisodeBatch(
            support_x=self.support_x.to(device=device, dtype=torch.float32),
            support_y=self.support_y.to(device=device, dtype=torch.long),
            query_x=self.query_x.to(device=device, dtype=torch.float32),
            query_y=None
            if self.query_y is None
            else self.query_y.to(device=device, dtype=torch.long),
            class_ids=self.class_ids.to(device=device, dtype=torch.long),
            gene_permutation=(
                None
                if self.gene_permutation is None
                else self.gene_permutation.to(device=device, dtype=torch.long)
            ),
            metadata=dict(self.metadata),
        )


@dataclass
class ForwardOutput:
    """Training output; field names follow the original ``PromptForwardOutput``."""

    z_q: torch.Tensor
    y_q: torch.Tensor
    protos: torch.Tensor
    classes: torch.Tensor
    logits: torch.Tensor | None = None
    proto_loss: torch.Tensor | None = None
    aux_losses: dict[str, torch.Tensor] = field(default_factory=dict)
    aux_metrics: dict[str, float] = field(default_factory=dict)
    debug_tensors: dict[str, torch.Tensor] = field(default_factory=dict)


@dataclass(frozen=True)
class SupportState:
    """Support statistics and learned class summaries, bound to one observation mode."""

    observation_mode: str
    class_ids: torch.Tensor
    support_y_local: torch.Tensor
    support_x: torch.Tensor
    class_member_indices: torch.Tensor
    class_member_mask: torch.Tensor
    class_support_counts: torch.Tensor
    support_depths: torch.Tensor | None  # count mode only
    support_detection: torch.Tensor
    global_log_mean: torch.Tensor
    global_log_std: torch.Tensor
    global_detection: torch.Tensor
    class_log_mean: torch.Tensor
    class_log_std: torch.Tensor
    class_detection: torch.Tensor
    support_row_embeddings: torch.Tensor | None = None
    summary_weights: torch.Tensor | None = None
    summary_active: torch.Tensor | None = None


class _ObservationStem(nn.Module):
    """Count and processed input projections followed by one shared encoder."""

    def __init__(
        self, count_stem: nn.Linear, processed_input_dim: int, shared: nn.Sequential
    ) -> None:
        super().__init__()
        self.count_stem = count_stem
        self.processed_stem = nn.Linear(int(processed_input_dim), int(count_stem.out_features))
        self.shared = shared
        # The model registers ``extra_stem`` (gene-gene channels) after this point.
        self.extra_stem: nn.Linear | None = None

    def forward(
        self,
        features: torch.Tensor,
        *,
        observation_mode: str = "count",
        extra: torch.Tensor | None = None,
    ) -> torch.Tensor:
        stem = self.count_stem if observation_mode == "count" else self.processed_stem
        if int(features.size(-1)) != int(stem.in_features):
            raise RuntimeError(
                f"{observation_mode} feature stem expected {stem.in_features} channels; "
                f"received {int(features.size(-1))}"
            )
        hidden = stem(features)
        if extra is not None:
            if self.extra_stem is None:
                raise RuntimeError("gene-gene channels supplied without an extra stem")
            # extra: [pairs, genes, channels], broadcast over the summary axis.
            hidden = hidden + self.extra_stem(extra).unsqueeze(1).to(hidden.dtype)
        return self.shared(hidden)


class _RouterBlock(nn.Module):
    def __init__(self, model_dim: int, ff_multiplier: int = 4) -> None:
        super().__init__()
        hidden = int(ff_multiplier) * int(model_dim)
        self.norm = nn.LayerNorm(int(model_dim))
        self.ff = nn.Sequential(
            nn.Linear(int(model_dim), hidden),
            nn.GELU(),
            nn.Linear(hidden, int(model_dim)),
        )

    def forward(self, values: torch.Tensor) -> torch.Tensor:
        return values + self.ff(self.norm(values))


def _masked_softmax(values: torch.Tensor, mask: torch.Tensor) -> torch.Tensor:
    masked = values.masked_fill(~mask, -torch.inf)
    result = torch.softmax(masked, dim=-1)
    return torch.where(mask, result, torch.zeros_like(result))


def _log_view(values: torch.Tensor, depths: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
    nonnegative = values.clamp_min(0.0)
    composition = nonnegative / depths.clamp_min(1.0)
    return torch.log1p(10_000.0 * composition), composition


def _localize_labels(
    labels: torch.Tensor, class_ids: torch.Tensor, *, require_all_classes: bool = True
) -> torch.Tensor:
    matches = labels.unsqueeze(1) == class_ids.unsqueeze(0)
    if not torch.all(matches.sum(dim=1) == 1):
        raise ValueError("every label must occur exactly once in class_ids")
    local = matches.to(dtype=torch.long).argmax(dim=1)
    if require_all_classes and torch.any(
        torch.bincount(local, minlength=int(class_ids.numel())) == 0
    ):
        raise ValueError("every class requires at least one support row")
    return local


def _gene_reduction(
    chunk_fn: Any,
    gene_count: int,
    chunk_size: int,
    use_checkpoint: bool,
    anchor: torch.Tensor,
    eps: float,
) -> torch.Tensor:
    """Run ``chunk_fn(start, stop)`` over gene chunks and pool mean, RMS, max and log-mean-exp."""

    total_sum = total_square = total_max = total_lse = None
    for start in range(0, gene_count, chunk_size):
        stop = min(gene_count, start + chunk_size)

        def reductions(_anchor: torch.Tensor, *, chunk_start: int = start, chunk_stop: int = stop):
            return chunk_fn(chunk_start, chunk_stop)

        if use_checkpoint:
            chunk_sum, chunk_square, chunk_max, chunk_lse = checkpoint(
                reductions, anchor, use_reentrant=False, preserve_rng_state=True
            )
        else:
            chunk_sum, chunk_square, chunk_max, chunk_lse = reductions(anchor)
        total_sum = chunk_sum if total_sum is None else total_sum + chunk_sum
        total_square = chunk_square if total_square is None else total_square + chunk_square
        total_max = chunk_max if total_max is None else torch.maximum(total_max, chunk_max)
        total_lse = chunk_lse if total_lse is None else torch.logaddexp(total_lse, chunk_lse)
    if total_sum is None or total_square is None or total_max is None or total_lse is None:
        raise RuntimeError("gene reduction received no genes")
    return torch.cat(
        (
            total_sum / float(gene_count),
            torch.sqrt(total_square / float(gene_count) + eps),
            total_max,
            total_lse - math.log(float(gene_count)),
        ),
        dim=-1,
    )


def _pool_genes(values: torch.Tensor, dim: int) -> tuple[torch.Tensor, ...]:
    with torch.autocast(device_type=values.device.type, enabled=False):
        values = values.float()
        return (
            values.sum(dim=dim),
            values.square().sum(dim=dim),
            torch.amax(values, dim=dim),
            torch.logsumexp(values, dim=dim),
        )


class CellPFN(nn.Module):
    """Direct-logit CellPFN; construct it from a checkpoint's ``model_kwargs``."""

    def __init__(
        self,
        *,
        relation_dim: int = 224,
        relation_hidden_dim: int = 448,
        model_dim: int = 448,
        num_program_tokens: int = 8,
        num_heads: int = 8,
        program_layers: int = 2,
        ff_multiplier: int = 4,
        dropout: float = 0.0,
        pair_chunk_size: int = 8,
        gene_chunk_size: int = 1024,
        member_chunk_size: int = 4,
        checkpoint_relation_chunks: bool = True,
        operator_mode: str = "aligned",
        relation_order: str = "barycenter_first",
        num_active_class_summaries: int = 4,
        support_router_layers: int = 3,
        gene_gene_operator: str = "none",
        eps: float = 1.0e-6,
    ) -> None:
        super().__init__()
        gene_gene_operator = validate_gene_gene_operator(gene_gene_operator)
        if relation_dim < 8 or relation_hidden_dim < 8:
            raise ValueError("relation dimensions must be at least eight")
        if model_dim < 8 or model_dim % num_heads != 0:
            raise ValueError("model_dim must be positive and divisible by num_heads")
        if num_program_tokens < 2:
            raise ValueError("num_program_tokens must be at least two")
        if program_layers < 1:
            raise ValueError("program_layers must be positive")
        if pair_chunk_size < 1 or gene_chunk_size < 1 or member_chunk_size < 1:
            raise ValueError("pair, gene, and member chunk sizes must be positive")
        if operator_mode != "aligned":
            raise ValueError("CellPFN supports operator_mode='aligned' only")
        if relation_order != "barycenter_first":
            raise ValueError("CellPFN supports relation_order='barycenter_first' only")
        if type(checkpoint_relation_chunks) is not bool:
            raise TypeError("checkpoint_relation_chunks must be a boolean")
        if int(num_active_class_summaries) not in {2, 4, 8}:
            raise ValueError("num_active_class_summaries must be 2, 4, or 8")
        if int(support_router_layers) < 1:
            raise ValueError("support_router_layers must be positive")
        self.model_kwargs: dict[str, Any] = {
            "relation_dim": int(relation_dim),
            "relation_hidden_dim": int(relation_hidden_dim),
            "model_dim": int(model_dim),
            "num_program_tokens": int(num_program_tokens),
            "num_heads": int(num_heads),
            "program_layers": int(program_layers),
            "ff_multiplier": int(ff_multiplier),
            "dropout": float(dropout),
            "pair_chunk_size": int(pair_chunk_size),
            "gene_chunk_size": int(gene_chunk_size),
            "member_chunk_size": int(member_chunk_size),
            "checkpoint_relation_chunks": bool(checkpoint_relation_chunks),
            "operator_mode": operator_mode,
            "relation_order": relation_order,
            "num_active_class_summaries": int(num_active_class_summaries),
            "support_router_layers": int(support_router_layers),
            "gene_gene_operator": gene_gene_operator,
            "eps": float(eps),
        }
        self.relation_dim = int(relation_dim)
        self.model_dim = int(model_dim)
        self.num_program_tokens = int(num_program_tokens)
        self.pair_chunk_size = int(pair_chunk_size)
        self.gene_chunk_size = int(gene_chunk_size)
        self.checkpoint_relation_chunks = bool(checkpoint_relation_chunks)
        self.num_active_class_summaries = int(num_active_class_summaries)
        self.gene_gene_operator = gene_gene_operator
        self.eps = float(eps)

        hidden, width, dim = int(relation_hidden_dim), int(relation_dim), int(model_dim)
        scale = math.sqrt(float(dim))
        # Modules are created in the original order and the original's later-deleted
        # modules are still drawn, so a seeded construction consumes the same random
        # numbers; registration order reproduces the original parameter order.
        relation_count_stem = nn.Linear(RELATION_INPUT_DIM, hidden)
        relation_shared = nn.Sequential(nn.GELU(), nn.Linear(hidden, width), nn.LayerNorm(width))
        self.reduction_projection = nn.Sequential(
            nn.Linear(4 * width, dim), nn.GELU(), nn.LayerNorm(dim)
        )
        torch.randn(_DELETED_PROTOTYPE_ROLES, dim)  # deleted prototype roles
        self.program_queries = nn.Parameter(torch.randn(int(num_program_tokens), dim) / scale)
        self.prototype_cross_attention = nn.MultiheadAttention(
            embed_dim=dim, num_heads=int(num_heads), dropout=float(dropout), batch_first=True
        )
        self.prototype_cross_norm = nn.LayerNorm(dim)
        layer = nn.TransformerEncoderLayer(
            d_model=dim,
            nhead=int(num_heads),
            dim_feedforward=int(ff_multiplier) * dim,
            dropout=float(dropout),
            activation="gelu",
            batch_first=True,
            norm_first=True,
        )
        self.program_transformer = nn.TransformerEncoder(
            layer, num_layers=int(program_layers), enable_nested_tensor=False
        )
        nn.Linear(2 * dim + 1, dim), nn.Linear(dim, 1)  # deleted residual scorer
        self.class_summary_roles = nn.Parameter(torch.randn(MAX_CLASS_SUMMARIES, dim) / scale)
        self.class_summary_queries = nn.Parameter(torch.randn(MAX_CLASS_SUMMARIES, dim) / scale)
        support_width = min(64, max(32, width))
        support_count_stem = nn.Linear(COUNT_SUPPORT_INPUT_DIM, support_width)
        support_shared = nn.Sequential(
            nn.GELU(), nn.Linear(support_width, support_width), nn.LayerNorm(support_width)
        )
        self.support_row_projection = nn.Sequential(
            nn.Linear(4 * support_width, dim), nn.GELU(), nn.LayerNorm(dim)
        )
        self.support_router_blocks = nn.ModuleList(
            _RouterBlock(dim) for _ in range(int(support_router_layers))
        )
        self.summary_query_projection = nn.Linear(dim, dim)
        self.summary_key_projection = nn.Linear(dim, dim)
        gate_hidden = max(32, dim // 2)
        nn.Linear(6, gate_hidden), nn.Linear(gate_hidden, 1)  # deleted confidence gate
        self.support_gene_mlp = _ObservationStem(
            support_count_stem, PROCESSED_SUPPORT_INPUT_DIM, support_shared
        )
        self.relation_mlp = _ObservationStem(
            relation_count_stem, PROCESSED_RELATION_INPUT_DIM, relation_shared
        )
        self.observation_mode_tokens = nn.Parameter(torch.randn(2, dim) / scale)
        self.direct_scorer = nn.Sequential(nn.Linear(2 * dim, dim), nn.GELU(), nn.Linear(dim, 1))
        if gene_gene_operator != "none":
            # Zero-initialised and registered last: both start as an exact no-op.
            self.relation_mlp.extra_stem = build_extra_stem(hidden)
            self.lcs_pair_head = build_pair_head(dim)

    # ------------------------------------------------------------------ parameters

    def gene_gene_parameter_names(self) -> tuple[str, ...]:
        """Names of the parameters added by the gene-gene operator (empty if off)."""

        if self.gene_gene_operator == "none":
            return ()
        return tuple(
            name
            for name, _ in self.named_parameters()
            if name.startswith(_GENE_GENE_PARAMETER_PREFIXES)
        )

    def load_pre_extension_state_dict(self, state_dict: dict[str, torch.Tensor]) -> tuple[str, ...]:
        """Load an operator-free state; only gene-gene parameters may stay at initialisation."""

        missing, unexpected = self.load_state_dict(state_dict, strict=False)
        if unexpected or set(missing) != set(self.gene_gene_parameter_names()):
            raise RuntimeError(
                "pre-extension state must match every non-gene-gene parameter: "
                f"missing={sorted(missing)} unexpected={sorted(unexpected)}"
            )
        return tuple(sorted(missing))

    def _use_checkpoint(self) -> bool:
        return self.checkpoint_relation_chunks and self.training and torch.is_grad_enabled()

    # ------------------------------------------------------------------ support

    def _support_statistics(
        self,
        support_x: torch.Tensor,
        support_y: torch.Tensor,
        class_ids: torch.Tensor | None,
        mode: str,
    ) -> SupportState:
        if support_x.ndim != 2 or support_y.ndim != 1:
            raise ValueError("support tensors must have shapes [rows, genes] and [rows]")
        if int(support_x.size(0)) != int(support_y.numel()):
            raise ValueError("support rows and labels are misaligned")
        if int(support_x.size(0)) < 2 or int(support_x.size(1)) < 1:
            raise ValueError("support requires at least two rows and one gene")
        if not torch.isfinite(support_x).all() or torch.any(support_x < 0):
            raise ValueError("support values must be finite and nonnegative")
        with torch.autocast(device_type=support_x.device.type, enabled=False):
            values = support_x.float()
            labels = support_y.to(device=values.device, dtype=torch.long)
            classes = (
                torch.unique(labels, sorted=True)
                if class_ids is None
                else class_ids.to(device=values.device, dtype=torch.long)
            )
            if int(classes.numel()) < 2:
                raise ValueError("CellPFN requires at least two classes")
            class_count = int(classes.numel())
            local = _localize_labels(labels, classes)
            class_counts = torch.bincount(local, minlength=class_count)
            maximum = int(class_counts.max().item())
            member_indices = torch.zeros(
                (class_count, maximum), device=values.device, dtype=torch.long
            )
            member_mask = torch.zeros_like(member_indices, dtype=torch.bool)
            for class_index in range(class_count):
                members = torch.nonzero(local == class_index, as_tuple=False).flatten()
                member_indices[class_index, : int(members.numel())] = members
                member_mask[class_index, : int(members.numel())] = True

            if mode == "count":
                depths = values.sum(dim=1, keepdim=True).clamp_min(1.0)
                expression, _ = _log_view(values, depths)
            else:
                # Processed values are already log1p-CP10K and are used as they are.
                depths = None
                expression = values
            detection = (values > 0).float()
            global_mean = expression.mean(dim=0)
            global_std = expression.std(dim=0, unbiased=False).clamp_min(self.eps)
            global_detection = detection.mean(dim=0)
            class_mean, class_std, class_detection = [], [], []
            for class_index in range(class_count):
                mask = local == class_index
                class_values = expression[mask]
                class_mean.append(class_values.mean(dim=0))
                class_std.append(class_values.std(dim=0, unbiased=False))
                class_detection.append(detection[mask].mean(dim=0))
            return SupportState(
                observation_mode=mode,
                class_ids=classes,
                support_y_local=local,
                support_x=values,
                class_member_indices=member_indices,
                class_member_mask=member_mask,
                class_support_counts=class_counts.to(dtype=torch.float32),
                support_depths=None if depths is None else depths[:, 0],
                support_detection=detection.mean(dim=1),
                global_log_mean=global_mean,
                global_log_std=global_std,
                global_detection=global_detection,
                class_log_mean=torch.stack(class_mean),
                class_log_std=torch.stack(class_std),
                class_detection=torch.stack(class_detection),
            )

    def _support_row_embeddings(self, state: SupportState) -> torch.Tensor:
        values = state.support_x
        gene_count = int(values.size(1))
        local = state.support_y_local
        mode = state.observation_mode

        def chunk(start: int, stop: int) -> tuple[torch.Tensor, ...]:
            row_values = values[:, start:stop]
            if mode == "count":
                row_expression, row_composition = _log_view(
                    row_values, state.support_depths[:, None]
                )
            else:
                row_expression, row_composition = row_values, None
            row_detection = (row_values > 0).float()
            global_mean = state.global_log_mean[start:stop]
            global_std = state.global_log_std[start:stop]
            global_detection = state.global_detection[start:stop]
            row_pearson = (
                (row_expression - global_mean.unsqueeze(0)) / global_std.unsqueeze(0)
            ).clamp(-8.0, 8.0)
            class_mean = state.class_log_mean.index_select(0, local)[:, start:stop]
            class_std = state.class_log_std.index_select(0, local)[:, start:stop]
            class_detection = state.class_detection.index_select(0, local)[:, start:stop]
            composition = (
                ()
                if row_composition is None
                else (torch.sqrt(row_composition * float(max(gene_count, 1)) + self.eps),)
            )
            features = torch.stack(
                (
                    row_expression / 10.0,
                    row_pearson / 4.0,
                    row_detection,
                    *composition,
                    global_mean.unsqueeze(0).expand_as(row_expression) / 10.0,
                    global_std.unsqueeze(0).expand_as(row_expression) / 10.0,
                    global_detection.unsqueeze(0).expand_as(row_expression),
                    class_mean / 10.0,
                    class_std / 10.0,
                    class_detection,
                ),
                dim=-1,
            )
            return _pool_genes(self.support_gene_mlp(features, observation_mode=mode), dim=1)

        pooled = _gene_reduction(
            chunk,
            gene_count,
            self.gene_chunk_size,
            self._use_checkpoint(),
            self.program_queries,
            self.eps,
        )
        embedded = self.support_row_projection(pooled)
        for block in self.support_router_blocks:
            embedded = block(embedded)
        return embedded

    def _learned_summary_weights(
        self, state: SupportState, row_embeddings: torch.Tensor
    ) -> tuple[torch.Tensor, torch.Tensor]:
        indices = state.class_member_indices
        member_mask = state.class_member_mask
        packed = row_embeddings.index_select(0, indices.reshape(-1)).reshape(
            int(indices.size(0)), int(indices.size(1)), self.model_dim
        )
        mask_float = member_mask.to(dtype=packed.dtype).unsqueeze(-1)
        class_mean = (packed * mask_float).sum(dim=1) / mask_float.sum(dim=1).clamp_min(1.0)
        queries = class_mean[:, None, :] + self.class_summary_queries.unsqueeze(0)
        query = self.summary_query_projection(queries)
        key = self.summary_key_projection(packed)
        logits = torch.einsum("ckd,cmd->ckm", query, key) / math.sqrt(float(self.model_dim))
        weights = _masked_softmax(
            logits, member_mask[:, None, :].expand(-1, MAX_CLASS_SUMMARIES, -1)
        )
        slot_indices = torch.arange(MAX_CLASS_SUMMARIES, device=weights.device)
        counts = state.class_support_counts.to(dtype=torch.long)
        active_counts = torch.minimum(
            counts, torch.full_like(counts, self.num_active_class_summaries)
        )
        active = slot_indices.unsqueeze(0) < active_counts.unsqueeze(1)
        weights = weights * active.unsqueeze(-1).to(dtype=weights.dtype)
        return weights, active

    def fit_support(
        self,
        support_x: torch.Tensor,
        support_y: torch.Tensor,
        class_ids: torch.Tensor | None = None,
        *,
        observation_mode: str,
    ) -> SupportState:
        """Fit support statistics and learned class summaries (queries are never used)."""

        mode = _validate_observation_mode(observation_mode)
        state = self._support_statistics(support_x, support_y, class_ids, mode)
        rows = self._support_row_embeddings(state)
        weights, active = self._learned_summary_weights(state, rows)
        return replace(
            state, support_row_embeddings=rows, summary_weights=weights, summary_active=active
        )

    # ------------------------------------------------------------------ relation

    def _operator_pearson(
        self, values: torch.Tensor, depths: torch.Tensor | None, state: SupportState
    ) -> torch.Tensor:
        with torch.autocast(device_type=values.device.type, enabled=False):
            if state.observation_mode == "count":
                expression, _ = _log_view(values.float(), depths.unsqueeze(1))
            else:
                expression = values.float()
            return (
                (expression - state.global_log_mean.unsqueeze(0))
                / state.global_log_std.unsqueeze(0)
            ).clamp(-8.0, 8.0)

    def _operator_context(
        self, state: SupportState, query: torch.Tensor, query_depths: torch.Tensor
    ) -> PooledWhitenContext:
        """Fixed (parameter-free, gradient-free) gene-gene statistics of one episode."""

        with torch.no_grad():
            support_pearson = self._operator_pearson(state.support_x, state.support_depths, state)
            query_pearson = self._operator_pearson(query, query_depths, state)
            fit_fn = (
                fit_pooled_whiten_support
                if self.gene_gene_operator == "pooled_whiten_v2"
                else fit_pooled_whiten_diag_support
            )
            fit = fit_fn(support_pearson, state.support_y_local, int(state.class_ids.numel()))
            return pooled_whiten_query_context(fit, query_pearson)

    def _count_relation_chunk(
        self,
        state: SupportState,
        query_x: torch.Tensor,
        query_depths: torch.Tensor,
        query_row_detection: torch.Tensor,
        pair_indices: torch.Tensor,
        prototype_weights: torch.Tensor,
        start: int,
        stop: int,
        extra: torch.Tensor | None,
    ) -> tuple[torch.Tensor, ...]:
        class_count = int(state.class_ids.numel())
        query_indices = torch.div(pair_indices, class_count, rounding_mode="floor")
        class_indices = torch.remainder(pair_indices, class_count)
        gene_indices = torch.arange(start, stop, device=query_x.device)
        global_log_mean = state.global_log_mean
        global_log_std = state.global_log_std
        global_detection = state.global_detection
        members = state.class_member_indices.index_select(0, class_indices)
        pair_count, maximum_members = members.shape
        summary_count = int(prototype_weights.size(1))
        member_values = state.support_x.index_select(0, members.reshape(-1))[
            :, gene_indices
        ].reshape(pair_count, maximum_members, stop - start)
        member_depths = state.support_depths.index_select(0, members.reshape(-1)).reshape(
            pair_count, maximum_members, 1
        )
        support_log, support_composition = _log_view(member_values, member_depths)
        support_detection = (member_values > 0).float()
        support_pearson = (
            (support_log - global_log_mean[gene_indices].view(1, 1, -1))
            / global_log_std[gene_indices].view(1, 1, -1)
        ).clamp(-8.0, 8.0)
        gene_count = max(int(state.support_x.size(1)), 1)
        support_views = torch.stack(
            (
                support_log / 10.0,
                support_pearson / 4.0,
                support_detection,
                torch.sqrt(support_composition * float(gene_count) + self.eps),
            ),
            dim=-1,
        )
        prototypes = torch.einsum("pmb,pbgv->pmgv", prototype_weights, support_views)

        query_values = query_x.index_select(0, query_indices)[:, gene_indices].float()
        pair_query_depths = query_depths.index_select(0, query_indices).unsqueeze(1)
        query_log, query_composition = _log_view(query_values, pair_query_depths)
        query_detection = (query_values > 0).float()
        query_pearson = (
            (query_log - global_log_mean[gene_indices].unsqueeze(0))
            / global_log_std[gene_indices].unsqueeze(0)
        ).clamp(-8.0, 8.0)
        query_views = torch.stack(
            (
                query_log / 10.0,
                query_pearson / 4.0,
                query_detection,
                torch.sqrt(query_composition * float(gene_count) + self.eps),
            ),
            dim=-1,
        )
        query_expanded = query_views[:, None, :, :].expand(-1, summary_count, -1, -1)
        relation_views = torch.cat(
            (
                query_expanded,
                prototypes,
                query_expanded * prototypes,
                torch.abs(query_expanded - prototypes),
            ),
            dim=-1,
        )
        global_features = (
            torch.stack(
                (
                    global_log_mean[gene_indices] / 10.0,
                    global_log_std[gene_indices] / 10.0,
                    global_detection[gene_indices],
                ),
                dim=-1,
            )
            .view(1, 1, stop - start, 3)
            .expand(pair_count, summary_count, -1, -1)
        )
        class_features = torch.stack(
            (
                state.class_log_mean.index_select(0, class_indices)[:, gene_indices] / 10.0,
                state.class_log_std.index_select(0, class_indices)[:, gene_indices] / 10.0,
                state.class_detection.index_select(0, class_indices)[:, gene_indices],
            ),
            dim=-1,
        )[:, None].expand(-1, summary_count, -1, -1)
        query_log_depth = torch.log1p(pair_query_depths[:, 0]) / 12.0
        pair_query_detection = query_row_detection.index_select(0, query_indices)
        query_auxiliary = torch.stack((query_log_depth, pair_query_detection), dim=-1)[
            :, None, None, :
        ].expand(-1, summary_count, stop - start, -1)
        member_log_depth = (
            torch.log1p(state.support_depths.index_select(0, members.reshape(-1))) / 12.0
        ).reshape(pair_count, maximum_members)
        member_detection = state.support_detection.index_select(0, members.reshape(-1)).reshape(
            pair_count, maximum_members
        )
        prototype_log_depth = torch.einsum("pmb,pb->pm", prototype_weights, member_log_depth)
        prototype_detection = torch.einsum("pmb,pb->pm", prototype_weights, member_detection)
        prototype_auxiliary = torch.stack((prototype_log_depth, prototype_detection), dim=-1)[
            :, :, None, :
        ].expand(-1, -1, stop - start, -1)
        support_scale = (
            torch.log1p(state.class_support_counts.index_select(0, class_indices)) / math.log(101.0)
        )[:, None, None, None].expand(-1, summary_count, stop - start, 1)
        # Per-gene contribution to the raw/Pearson alignment, on the fixed view scale.
        alignment = 0.5 * (
            query_expanded[..., 0] * prototypes[..., 0]
            + query_expanded[..., 1] * prototypes[..., 1]
        )
        features = torch.cat(
            (
                relation_views,
                global_features,
                class_features,
                query_auxiliary,
                prototype_auxiliary,
                support_scale,
                alignment.unsqueeze(-1),
            ),
            dim=-1,
        )
        relation = self.relation_mlp(features, observation_mode="count", extra=extra)
        return _pool_genes(relation, dim=2)

    def _processed_relation_chunk(
        self,
        state: SupportState,
        query_x: torch.Tensor,
        query_row_detection: torch.Tensor,
        pair_indices: torch.Tensor,
        prototype_weights: torch.Tensor,
        start: int,
        stop: int,
        extra: torch.Tensor | None,
    ) -> tuple[torch.Tensor, ...]:
        class_count = int(state.class_ids.numel())
        query_indices = torch.div(pair_indices, class_count, rounding_mode="floor")
        class_indices = torch.remainder(pair_indices, class_count)
        gene_indices = torch.arange(start, stop, device=query_x.device)
        global_mean = state.global_log_mean
        global_std = state.global_log_std
        global_detection = state.global_detection
        members = state.class_member_indices.index_select(0, class_indices)
        pair_count, maximum_members = members.shape
        summary_count = int(prototype_weights.size(1))
        member_values = state.support_x.index_select(0, members.reshape(-1))[
            :, gene_indices
        ].reshape(pair_count, maximum_members, stop - start)
        support_detection = (member_values > 0).float()
        support_pearson = (
            (member_values - global_mean[gene_indices].view(1, 1, -1))
            / global_std[gene_indices].view(1, 1, -1)
        ).clamp(-8.0, 8.0)
        support_views = torch.stack(
            (member_values / 10.0, support_pearson / 4.0, support_detection), dim=-1
        )
        prototypes = torch.einsum("pmb,pbgv->pmgv", prototype_weights, support_views)

        query_values = query_x.index_select(0, query_indices)[:, gene_indices].float()
        query_detection = (query_values > 0).float()
        query_pearson = (
            (query_values - global_mean[gene_indices].unsqueeze(0))
            / global_std[gene_indices].unsqueeze(0)
        ).clamp(-8.0, 8.0)
        query_views = torch.stack(
            (query_values / 10.0, query_pearson / 4.0, query_detection), dim=-1
        )
        query_expanded = query_views[:, None, :, :].expand(-1, summary_count, -1, -1)
        relation_views = torch.cat(
            (
                query_expanded,
                prototypes,
                query_expanded * prototypes,
                torch.abs(query_expanded - prototypes),
            ),
            dim=-1,
        )
        global_features = (
            torch.stack(
                (
                    global_mean[gene_indices] / 10.0,
                    global_std[gene_indices] / 10.0,
                    global_detection[gene_indices],
                ),
                dim=-1,
            )
            .view(1, 1, stop - start, 3)
            .expand(pair_count, summary_count, -1, -1)
        )
        class_features = torch.stack(
            (
                state.class_log_mean.index_select(0, class_indices)[:, gene_indices] / 10.0,
                state.class_log_std.index_select(0, class_indices)[:, gene_indices] / 10.0,
                state.class_detection.index_select(0, class_indices)[:, gene_indices],
            ),
            dim=-1,
        )[:, None].expand(-1, summary_count, -1, -1)
        pair_query_detection = query_row_detection.index_select(0, query_indices)
        query_auxiliary = pair_query_detection[:, None, None, None].expand(
            -1, summary_count, stop - start, 1
        )
        member_detection = state.support_detection.index_select(0, members.reshape(-1)).reshape(
            pair_count, maximum_members
        )
        prototype_detection = torch.einsum("pmb,pb->pm", prototype_weights, member_detection)
        prototype_auxiliary = prototype_detection[:, :, None, None].expand(-1, -1, stop - start, 1)
        support_scale = (
            torch.log1p(state.class_support_counts.index_select(0, class_indices)) / math.log(101.0)
        )[:, None, None, None].expand(-1, summary_count, stop - start, 1)
        alignment = 0.5 * (
            query_expanded[..., 0] * prototypes[..., 0]
            + query_expanded[..., 1] * prototypes[..., 1]
        )
        features = torch.cat(
            (
                relation_views,
                global_features,
                class_features,
                query_auxiliary,
                prototype_auxiliary,
                support_scale,
                alignment.unsqueeze(-1),
            ),
            dim=-1,
        )
        relation = self.relation_mlp(features, observation_mode="processed", extra=extra)
        return _pool_genes(relation, dim=2)

    def _reduce_pair_relations(
        self,
        state: SupportState,
        query_x: torch.Tensor,
        query_depths: torch.Tensor,
        query_row_detection: torch.Tensor,
        pair_indices: torch.Tensor,
        prototype_weights: torch.Tensor,
        context: PooledWhitenContext | None,
    ) -> torch.Tensor:
        gene_count = int(query_x.size(1))
        # Operator channels of the whole pair chunk; per-gene values do not depend on
        # gene-chunk borders, and checkpoint recomputation re-slices the same tensor.
        channels = (
            None
            if context is None
            else pooled_whiten_gene_channels(context, pair_indices, start=0, stop=gene_count)
        )

        def chunk(start: int, stop: int) -> tuple[torch.Tensor, ...]:
            extra = None if channels is None else channels[:, start:stop]
            if state.observation_mode == "count":
                return self._count_relation_chunk(
                    state,
                    query_x,
                    query_depths,
                    query_row_detection,
                    pair_indices,
                    prototype_weights,
                    start,
                    stop,
                    extra,
                )
            return self._processed_relation_chunk(
                state,
                query_x,
                query_row_detection,
                pair_indices,
                prototype_weights,
                start,
                stop,
                extra,
            )

        return _gene_reduction(
            chunk,
            gene_count,
            self.gene_chunk_size,
            self._use_checkpoint(),
            self.program_queries,
            self.eps,
        )

    # ------------------------------------------------------------------ scoring

    def score_inductive(
        self,
        state: SupportState,
        query_x: torch.Tensor,
        *,
        observation_mode: str,
        return_debug: bool = False,
    ) -> tuple[torch.Tensor, dict[str, torch.Tensor]]:
        """Direct logits ``[queries, classes]``; every query is scored independently."""

        mode = _validate_observation_mode(observation_mode)
        if not isinstance(state, SupportState) or state.summary_weights is None:
            raise TypeError("state must be a SupportState returned by fit_support")
        if state.observation_mode != mode:
            raise ValueError(
                f"observation mode mismatch: support was fitted as {state.observation_mode!r}, "
                f"query was supplied as {mode!r}"
            )
        if query_x.ndim != 2 or int(query_x.size(0)) < 1:
            raise ValueError("query_x must have shape [nonempty rows, genes]")
        if int(query_x.size(1)) != int(state.support_x.size(1)):
            raise ValueError("support and query gene counts differ")
        if not torch.isfinite(query_x).all() or torch.any(query_x < 0):
            raise ValueError("query values must be finite and nonnegative")

        with torch.autocast(device_type=query_x.device.type, enabled=False):
            query = query_x.float()
        summary_weights, summary_active = state.summary_weights, state.summary_active
        query_count = int(query.size(0))
        class_count = int(state.class_ids.numel())
        pair_count = query_count * class_count
        summary_count = int(summary_weights.size(1))
        flattened_weights = (
            summary_weights.unsqueeze(0)
            .expand(query_count, -1, -1, -1)
            .reshape(pair_count, summary_count, int(summary_weights.size(-1)))
        )
        flattened_active = (
            summary_active.unsqueeze(0)
            .expand(query_count, -1, -1)
            .reshape(pair_count, summary_count)
        )
        query_depths = (
            query.sum(dim=1).clamp_min(1.0) if mode == "count" else query.new_zeros(query_count)
        )
        query_detection = (query > 0).float().mean(dim=1)
        context = (
            None
            if self.gene_gene_operator == "none"
            else self._operator_context(state, query, query_depths)
        )
        mode_index = 0 if mode == "count" else 1
        direct_chunks: list[torch.Tensor] = []
        head_chunks: list[torch.Tensor] = []
        program_chunks: list[torch.Tensor] = []
        reduced_chunks: list[torch.Tensor] = []

        for start in range(0, pair_count, self.pair_chunk_size):
            stop = min(pair_count, start + self.pair_chunk_size)
            pair_indices = torch.arange(start, stop, device=query.device)
            reduced = self._reduce_pair_relations(
                state,
                query,
                query_depths,
                query_detection,
                pair_indices,
                flattened_weights[start:stop],
                context,
            )
            summary_tokens = self.reduction_projection(reduced)
            summary_tokens = summary_tokens + self.class_summary_roles.unsqueeze(0)
            program_seed = self.program_queries.unsqueeze(0).expand(stop - start, -1, -1)
            attended, _ = self.prototype_cross_attention(
                program_seed,
                summary_tokens,
                summary_tokens,
                key_padding_mask=~flattened_active[start:stop],
                need_weights=False,
            )
            programs = self.prototype_cross_norm(program_seed + attended)
            mode_seed = self.observation_mode_tokens[mode_index].view(1, 1, -1)
            mode_seed = mode_seed.expand(stop - start, -1, -1)
            transformed = self.program_transformer(torch.cat((mode_seed, programs), dim=1))
            transformed_programs = transformed[:, 1:]
            pooled = torch.cat(
                (transformed_programs.mean(dim=1), torch.amax(transformed_programs, dim=1)),
                dim=-1,
            )
            with torch.autocast(device_type=query.device.type, enabled=False):
                if context is None:
                    direct_chunks.append(self.direct_scorer(pooled.float()).squeeze(-1))
                else:
                    pair_gate = context.pair_gate[start:stop].unsqueeze(1)
                    head = pair_gate * self.lcs_pair_head(context.pair_scalars[start:stop])
                    head_chunks.append(head)
                    direct_chunks.append(self.direct_scorer(pooled.float() + head).squeeze(-1))
            if return_debug:
                program_chunks.append(transformed_programs)
                reduced_chunks.append(reduced)

        logits = torch.cat(direct_chunks).reshape(query_count, class_count)
        if not return_debug:
            return logits, {}
        return logits, self._debug(
            state,
            context,
            logits,
            query_count,
            class_count,
            summary_count,
            mode_index,
            program_chunks,
            reduced_chunks,
            head_chunks,
        )

    def _debug(
        self,
        state: SupportState,
        context: PooledWhitenContext | None,
        logits: torch.Tensor,
        query_count: int,
        class_count: int,
        summary_count: int,
        mode_index: int,
        program_chunks: list[torch.Tensor],
        reduced_chunks: list[torch.Tensor],
        head_chunks: list[torch.Tensor],
    ) -> dict[str, torch.Tensor]:
        """Training diagnostics (never on the logit path)."""

        programs = torch.cat(program_chunks).reshape(
            query_count, class_count, self.num_program_tokens, self.model_dim
        )
        reduced = torch.cat(reduced_chunks).reshape(
            query_count, class_count, summary_count, 4 * self.relation_dim
        )
        matrix = reduced.detach().float().reshape(-1, int(reduced.size(-1)))
        channel_std = matrix.std(dim=0, unbiased=False)
        centered = matrix - matrix.mean(dim=0, keepdim=True)
        eigenvalues = centered.square().mean(dim=0).clamp_min(0.0)
        participation = eigenvalues.sum().square() / eigenvalues.square().sum().clamp_min(1.0e-12)
        summary_weights, summary_active = state.summary_weights, state.summary_active
        active_weight = summary_weights * summary_active.unsqueeze(-1)
        active_count = summary_active.sum().clamp_min(1)
        entropy = -(active_weight * active_weight.clamp_min(self.eps).log()).sum() / active_count
        centered_slots = reduced.float() - reduced.float().mean(dim=2, keepdim=True)
        debug = {
            "direct_logits": logits,
            "query_context": programs.mean(dim=(1, 2)),
            "class_context": self.class_summary_roles.mean(dim=0, keepdim=True).expand(
                class_count, -1
            ),
            "relation_channel_std_mean": channel_std.mean(),
            "relation_channel_std_min": channel_std.min(),
            "relation_participation_ratio": participation,
            "prototype_weight_entropy": entropy,
            "prototype_effective_support": (
                active_weight.square().sum(dim=-1).clamp_min(self.eps).reciprocal() * summary_active
            ).sum()
            / active_count,
            "barycenter_relation_diversity": centered_slots.square().mean().sqrt(),
            "observation_mode_index": torch.tensor(
                mode_index, device=logits.device, dtype=torch.long
            ),
        }
        if context is not None:
            debug["lcs_head_abs_mean"] = torch.cat(head_chunks).abs().mean()
            debug["lcs_gate"] = context.fit.class_gate
            debug["lcs_pooled_rank"] = context.fit.pooled_rank
        return debug

    # ------------------------------------------------------------------ training

    def forward(self, episode: Any, *, observation_mode: str) -> ForwardOutput:
        """Training forward of one episode; ``proto_loss`` is the query cross-entropy."""

        if episode.query_y is None:
            raise ValueError("training episodes require query labels")
        mode = _validate_observation_mode(observation_mode)
        device = next(self.parameters()).device
        support_x = episode.support_x.to(device=device, dtype=torch.float32)
        support_y = episode.support_y.to(device=device, dtype=torch.long)
        query_x = episode.query_x.to(device=device, dtype=torch.float32)
        query_y_public = episode.query_y.to(device=device, dtype=torch.long)
        class_ids = episode.class_ids.to(device=device, dtype=torch.long)
        query_y = _localize_labels(query_y_public, class_ids, require_all_classes=False)
        state = self.fit_support(support_x, support_y, class_ids, observation_mode=mode)
        logits, debug = self.score_inductive(
            state, query_x, observation_mode=mode, return_debug=True
        )
        with torch.autocast(device_type=device.type, enabled=False):
            loss = F.cross_entropy(logits.float(), query_y)
        class_count = int(class_ids.numel())
        predictions = logits.argmax(dim=1)
        histogram = torch.bincount(predictions, minlength=class_count).float()
        recalls = [
            (predictions[query_y == index] == index).float().mean()
            for index in range(class_count)
            if torch.any(query_y == index)
        ]
        metrics = {
            "train_query_balanced_accuracy": (
                0.0 if not recalls else float(torch.stack(recalls).mean().item())
            ),
            "train_query_max_pred_share": float(
                (histogram.max() / histogram.sum().clamp_min(1.0)).item()
            ),
            "direct_logit_abs_mean": float(logits.abs().mean().detach()),
        }
        for key in (
            "relation_channel_std_mean",
            "relation_channel_std_min",
            "relation_participation_ratio",
            "prototype_weight_entropy",
            "prototype_effective_support",
            "barycenter_relation_diversity",
            "observation_mode_index",
        ):
            metrics[key] = float(debug[key].detach())
        if self.gene_gene_operator != "none":
            metrics["lcs_head_abs_mean"] = float(debug["lcs_head_abs_mean"].detach())
            metrics["lcs_gate_mean"] = float(debug["lcs_gate"].mean().detach())
            metrics["lcs_pooled_rank"] = float(debug["lcs_pooled_rank"].detach())
        return ForwardOutput(
            z_q=debug["query_context"],
            y_q=query_y,
            protos=debug["class_context"],
            classes=state.class_ids,
            logits=logits,
            proto_loss=loss,
            aux_losses={},
            aux_metrics=metrics,
            debug_tensors={
                "direct_logits": logits.detach(),
                "class_histogram": histogram.detach(),
                "observation_mode_index": debug["observation_mode_index"].detach(),
            },
        )


__all__ = [
    "CellPFN",
    "DenseEpisodeBatch",
    "ForwardOutput",
    "ObservationMode",
    "SupportState",
]
