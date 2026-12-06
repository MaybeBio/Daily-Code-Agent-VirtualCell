"""A small graph/SwAV mechanism model inspired by Novae v1.0.1.

There is no foundation-model pretraining and no scGPT weights. Synthetic
gene embeddings are initialized randomly and trained. The implementation is
deliberately small enough for CPU experiments and must not be presented as a
reproduction of the paper's trained foundation model.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass

import numpy as np
import torch
from scipy.sparse import csr_matrix
from torch import Tensor, nn
from torch.nn import functional as F

from .sinkhorn import SlideSupportQueue, sinkhorn_codes


@dataclass
class MiniConfig:
    embedding_dim: int = 24
    hidden_dim: int = 24
    output_dim: int = 24
    heads: int = 2
    num_layers: int = 2
    prototypes: int = 16
    local_hops: int = 2
    view_hops: int = 2
    panel_keep: float = 0.8
    noise_rate: float = 8.0
    noise_std: float = 0.05
    distance_scale: float = 20.0
    temperature: float = 0.1
    epsilon: float = 0.05
    sinkhorn_iterations: int = 3
    rho: float = 0.3
    method: str = "slide_ot"


def slide_standardize(x: np.ndarray, slides: np.ndarray) -> np.ndarray:
    """Match the per-slide gene standardization in official v1.0.1."""
    x = np.asarray(x, dtype=np.float32)
    out = np.empty_like(x)
    for slide in np.unique(slides):
        idx = slides == slide
        xs = x[idx]
        out[idx] = (xs - xs.mean(0)) / (xs.std(0) + 1e-8)
    return out


def segment_softmax(values: Tensor, index: Tensor, n_segments: int) -> Tensor:
    """Stable softmax separately over edges or nodes of each segment."""
    if values.ndim == 1:
        return segment_softmax(values[:, None], index, n_segments).squeeze(1)
    expanded = index[:, None].expand_as(values)
    maxima = values.new_full((n_segments, values.shape[1]), -torch.inf)
    maxima.scatter_reduce_(0, expanded, values, reduce="amax", include_self=True)
    numerator = torch.exp(values - maxima[index])
    denominator = values.new_zeros((n_segments, values.shape[1]))
    denominator.scatter_add_(0, expanded, numerator)
    return numerator / denominator[index].clamp_min(1e-20)


class PanelEmbedding(nn.Module):
    """Normalize gene weights over the observed panel, one norm per feature."""

    def __init__(self, n_genes: int, dim: int):
        super().__init__()
        self.embedding = nn.Embedding(n_genes, dim)
        self.linear = nn.Linear(dim, dim)
        nn.init.eye_(self.linear.weight)
        nn.init.zeros_(self.linear.bias)

    def forward(self, x: Tensor, gene_indices: Tensor) -> Tensor:
        weights = self.linear(self.embedding(gene_indices))
        weights = F.normalize(weights, p=2, dim=0, eps=1e-8)
        return x @ weights


class SparseGATv2(nn.Module):
    """Explicit GATv2 message passing with scalar edge-distance features.

edge_index[0] is source and edge_index[1] target. Self loops and their
mean incoming distance attributes are supplied by the patch cache.
"""

    def __init__(self, in_dim: int, out_dim: int, heads: int):
        super().__init__()
        if out_dim % heads:
            raise ValueError("out_dim must be divisible by heads")
        self.heads, self.channels = heads, out_dim // heads
        self.source = nn.Linear(in_dim, out_dim, bias=False)
        self.target = nn.Linear(in_dim, out_dim, bias=False)
        self.edge = nn.Linear(1, out_dim, bias=False)
        self.attention = nn.Parameter(torch.empty(heads, self.channels))
        self.bias = nn.Parameter(torch.zeros(out_dim))
        nn.init.xavier_uniform_(self.attention)

    def forward(self, x: Tensor, edge_index: Tensor, edge_attr: Tensor) -> Tensor:
        src, dst = edge_index
        source = self.source(x).reshape(-1, self.heads, self.channels)
        target = self.target(x).reshape(-1, self.heads, self.channels)
        edge = self.edge(edge_attr).reshape(-1, self.heads, self.channels)
        joint = F.leaky_relu(source[src] + target[dst] + edge, negative_slope=0.2)
        logits = (joint * self.attention).sum(-1)
        alpha = segment_softmax(logits, dst, len(x))
        messages = source[src] * alpha[:, :, None]
        out = x.new_zeros((len(x), self.heads, self.channels))
        out.index_add_(0, dst, messages)
        return out.flatten(1) + self.bias


class AttentionPool(nn.Module):
    def __init__(self, dim: int):
        super().__init__()
        self.gate = nn.Linear(dim, 1)
        self.value = nn.Linear(dim, dim)

    def forward(self, x: Tensor, graph_index: Tensor, n_graphs: int) -> Tensor:
        attention = segment_softmax(self.gate(x), graph_index, n_graphs)
        out = x.new_zeros((n_graphs, x.shape[1]))
        out.index_add_(0, graph_index, attention * self.value(x))
        return out


class PatchCache:
    """Precompute complete local induced graphs; never mix slide boundaries."""

    def __init__(
        self,
        x: np.ndarray,
        xy: np.ndarray,
        slides: np.ndarray,
        edge_index: np.ndarray,
        config: MiniConfig,
    ):
        self.config = config
        self.x = torch.as_tensor(np.asarray(x), dtype=torch.float32)
        self.n_genes = self.x.shape[1]
        self.slides = np.asarray(slides)
        self.xy = np.asarray(xy)
        edges = np.asarray(edge_index, dtype=np.int64)
        if edges.shape[0] != 2:
            raise ValueError("edge_index must have shape [2, E]")
        if np.any(slides[edges[0]] != slides[edges[1]]):
            raise ValueError("spatial edges cross slide boundaries")
        adj = csr_matrix((np.ones(edges.shape[1]), edges), shape=(len(x), len(x)))
        adj = adj.maximum(adj.T)
        adj.setdiag(0)
        adj.eliminate_zeros()
        self.neighbors = [adj.indices[adj.indptr[i]:adj.indptr[i+1]] for i in range(len(x))]
        self.nodes, self.edges, self.attrs, self.views = [], [], [], []
        for center in range(len(x)):
            visited, frontier = {center}, {center}
            view = np.empty(0, dtype=np.int64)
            local = None
            for hop in range(1, max(config.local_hops, config.view_hops) + 1):
                frontier = {int(v) for u in frontier for v in self.neighbors[u]} - visited
                visited |= frontier
                if hop == config.view_hops:
                    view = np.array(sorted(frontier), dtype=np.int64)
                if hop == config.local_hops:
                    local = np.array(sorted(visited), dtype=np.int64)
            self.views.append(view)
            lookup = {int(v): i for i, v in enumerate(local)}
            src, dst, attr = [], [], []
            for target in local:
                incoming_distances = []
                for source in self.neighbors[target]:
                    if int(source) in lookup:
                        distance = float(np.linalg.norm(xy[source] - xy[target]) / config.distance_scale)
                        src.append(lookup[int(source)])
                        dst.append(lookup[int(target)])
                        attr.append(distance)
                        incoming_distances.append(distance)
                src.append(lookup[int(target)])
                dst.append(lookup[int(target)])
                attr.append(float(np.mean(incoming_distances)) if incoming_distances else 0.0)
            self.nodes.append(torch.as_tensor(local, dtype=torch.long))
            self.edges.append(torch.tensor([src, dst], dtype=torch.long))
            self.attrs.append(torch.tensor(attr, dtype=torch.float32)[:, None])
        self.valid = np.array([i for i, v in enumerate(self.views) if len(v)], dtype=np.int64)

    def pair_centers(self, centers: np.ndarray, rng: np.random.Generator) -> np.ndarray:
        return np.array([rng.choice(self.views[int(c)]) for c in centers], dtype=np.int64)

    def batch(self, centers: np.ndarray, augment: bool = False) -> dict[str, Tensor | int]:
        node_parts = [self.nodes[int(c)] for c in centers]
        sizes = [len(p) for p in node_parts]
        offsets = np.cumsum([0] + sizes[:-1])
        node_ids = torch.cat(node_parts)
        graph_index = torch.repeat_interleave(torch.arange(len(centers)), torch.tensor(sizes))
        x = self.x[node_ids]
        genes = torch.arange(self.n_genes)
        if augment:
            n_keep = max(1, int(self.n_genes * self.config.panel_keep))
            genes = torch.randperm(self.n_genes)[:n_keep]
            x = x[:, genes]
            shape = (len(centers), n_keep)
            additions = torch.empty(shape).exponential_(self.config.noise_rate)
            factors = (1 + torch.randn(shape) * self.config.noise_std).clamp(0, 2)
            x = x * factors[graph_index] + additions[graph_index]
        return {
            "x": x,
            "genes": genes,
            "edge_index": torch.cat([self.edges[int(c)] + off for c, off in zip(centers, offsets)], dim=1),
            "edge_attr": torch.cat([self.attrs[int(c)] for c in centers]),
            "graph_index": graph_index,
            "n_graphs": len(centers),
        }


class MiniNovae(nn.Module):
    def __init__(self, n_genes: int, n_slides: int, config: MiniConfig):
        super().__init__()
        if config.method not in {"slide_ot", "full_ot", "no_ot"}:
            raise ValueError("unknown assignment method")
        self.config = config
        self.embedder = PanelEmbedding(n_genes, config.embedding_dim)
        dims = [config.embedding_dim] + [config.hidden_dim] * (config.num_layers - 1) + [config.output_dim]
        self.layers = nn.ModuleList([
            SparseGATv2(dims[i], dims[i+1], config.heads) for i in range(config.num_layers)
        ])
        self.pool = AttentionPool(config.output_dim)
        self.prototypes = nn.Parameter(torch.empty(config.prototypes, config.output_dim))
        nn.init.kaiming_uniform_(self.prototypes, a=5 ** 0.5, mode="fan_out")
        self.support = SlideSupportQueue(n_slides, config.prototypes, rho=config.rho)

    def encode(self, batch: dict) -> Tensor:
        x = self.embedder(batch["x"], batch["genes"])
        for i, layer in enumerate(self.layers):
            x = layer(x, batch["edge_index"], batch["edge_attr"])
            if i < len(self.layers) - 1:
                x = F.elu(x)
        return self.pool(x, batch["graph_index"], batch["n_graphs"])

    def projections(self, z: Tensor) -> Tensor:
        # Prototypes are projected back to the unit sphere before each
        # optimization step, as in the official head. Do not insert a second
        # differentiable normalization here: that changes prototype gradients.
        return F.normalize(z, dim=1) @ self.prototypes.T

    def loss(self, view1: dict, view2: dict, slide: int) -> tuple[Tensor, dict[str, float]]:
        with torch.no_grad():
            self.prototypes.copy_(F.normalize(self.prototypes, dim=1))
        s1, s2 = self.projections(self.encode(view1)), self.projections(self.encode(view2))
        if self.config.method == "slide_ot":
            support = self.support(s1, slide)
            s1, s2 = s1[:, support], s2[:, support]
        if self.config.method == "no_ot":
            # Controlled ablation: sharp, stop-gradient predictions replace OT.
            # Same epsilon, logits and swapped loss, no marginal balancing.
            q1 = F.softmax(s1.detach() / self.config.epsilon, dim=1)
            q2 = F.softmax(s2.detach() / self.config.epsilon, dim=1)
        else:
            q1 = sinkhorn_codes(s1, self.config.epsilon, self.config.sinkhorn_iterations)
            q2 = sinkhorn_codes(s2, self.config.epsilon, self.config.sinkhorn_iterations)
        loss = -0.5 * (
            (q1 * F.log_softmax(s2 / self.config.temperature, dim=1)).sum(1).mean()
            + (q2 * F.log_softmax(s1 / self.config.temperature, dim=1)).sum(1).mean()
        )
        entropy = -(q1 * (q1 + 1e-8).log()).sum(1).mean()
        return loss, {
            "loss": float(loss.detach()),
            "support_size": float(s1.shape[1]),
            "code_entropy": float(entropy),
            "marginal_error_l1": float((q1.mean(0) - 1 / q1.shape[1]).abs().sum()),
        }

    def config_dict(self) -> dict:
        return asdict(self.config)
