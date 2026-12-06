"""
Feature block: heat-kernel diffusion embedding on the combined OmniPath
graph (Stage 1). Genes absent from the graph get an all-zero row -- callers
should intersect with an expressed-gene mask (see data/proc/README.md)
rather than trust this block alone to flag coverage gaps.
"""
from pathlib import Path

import numpy as np

_NET = Path("data/proc/network")
_DEFAULT = _NET / "heat_kernel_p300_t1.npz"


def build(gene_ids: list[str], path: Path = _DEFAULT) -> tuple[np.ndarray, list[str]]:
    data = np.load(path, allow_pickle=True)
    H, nodes = data["X"], data["gene_ids"]
    p = H.shape[1]
    node_row = {g: i for i, g in enumerate(nodes)}

    out = np.zeros((len(gene_ids), p), dtype=np.float32)
    n_hit = 0
    for i, g in enumerate(gene_ids):
        row = node_row.get(g)
        if row is not None:
            out[i] = H[row]
            n_hit += 1
    print(f"network_diffusion.build: {n_hit}/{len(gene_ids)} genes matched "
          f"({n_hit / len(gene_ids):.1%}), rest zero-filled")

    colnames = [f"heat_{i:03d}" for i in range(p)]
    return out, colnames
