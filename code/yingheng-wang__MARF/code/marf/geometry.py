"""Scale-invariant and E(2)-invariant tissue geometry utilities."""

from __future__ import annotations

from dataclasses import dataclass
import torch
import torch.nn as nn


@dataclass(frozen=True)
class SlideGraph:
    """Precomputed E(2)- and scale-invariant spatial neighborhood of a single slide."""

    neighbor_indices: torch.Tensor  # [N, k_eff] long, strictly excludes self
    normalized_dist: torch.Tensor   # [N, k_eff] float, d_ij / median_nn1
    radial_norm: torch.Tensor       # [N, 1] float, normalized distance from slide centroid


def build_slide_graph(
    coords: torch.Tensor,
    num_neighbors: int,
    chunk_size: int = 2048,
) -> SlideGraph:
    """Build a memory-bounded exact k-NN graph that is strictly invariant to E(2) and scaling.

    Args:
        coords: 2D spot coordinates of shape ``[N, 2]``.
        num_neighbors: Number of spatial neighbors ``k`` per spot (excluding self).
        chunk_size: Row block size for chunked pairwise Euclidean distance computation.

    Returns:
        A :class:`SlideGraph` containing self-excluded neighbor indices, median-spacing-normalized
        edge distances ``d_ij / d_0``, and standardized radial distance from the tissue centroid.
    """
    num_spots = coords.size(0)
    device = coords.device
    dtype = coords.dtype

    centered = coords - coords.mean(dim=0, keepdim=True)
    radii = centered.norm(dim=-1, keepdim=True)
    radial_norm = radii / (radii.std(unbiased=True) + 1e-6) if num_spots > 1 else torch.zeros_like(radii)

    if num_spots <= 1:
        idx = torch.zeros((num_spots, 1), dtype=torch.long, device=device)
        dist = torch.zeros((num_spots, 1), dtype=dtype, device=device)
        return SlideGraph(neighbor_indices=idx, normalized_dist=dist, radial_norm=radial_norm)

    k_eff = min(num_neighbors, num_spots - 1)
    idx_blocks = []
    dist_blocks = []

    for start in range(0, num_spots, chunk_size):
        stop = min(start + chunk_size, num_spots)
        block_dist = torch.cdist(coords[start:stop], coords, p=2)
        local_rows = torch.arange(stop - start, device=device)
        global_cols = torch.arange(start, stop, device=device)
        block_dist[local_rows, global_cols] = float("inf")
        vals, inds = torch.topk(block_dist, k=k_eff, dim=-1, largest=False)
        idx_blocks.append(inds)
        dist_blocks.append(vals)

    knn_idx = torch.cat(idx_blocks, dim=0)
    knn_dist = torch.cat(dist_blocks, dim=0)
    median_spacing = torch.median(knn_dist[:, 0]).clamp(min=1e-6)
    normalized_dist = knn_dist / median_spacing

    return SlideGraph(
        neighbor_indices=knn_idx,
        normalized_dist=normalized_dist,
        radial_norm=radial_norm,
    )


class GaussianRadialBasis(nn.Module):
    """Fixed Gaussian radial basis expansion over scale-normalized pairwise distances."""

    def __init__(self, num_basis: int = 16, d_min: float = 0.0, d_max: float = 6.0):
        super().__init__()
        centers = torch.linspace(d_min, d_max, num_basis)
        spacing = (d_max - d_min) / max(num_basis - 1, 1)
        self.register_buffer("centers", centers)
        self.inv_two_var = 1.0 / (2.0 * spacing * spacing)

    def forward(self, distances: torch.Tensor) -> torch.Tensor:
        delta = distances.unsqueeze(-1) - self.centers
        return torch.exp(-self.inv_two_var * delta.square())
