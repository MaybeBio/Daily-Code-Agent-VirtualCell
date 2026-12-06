"""
Stage 1 — network and features.

Pulls OmniPath's four primary layers *separately* (never merged on disk —
only unioned in-memory to build the diffusion graph), measures GATE 1
(fraction of the 300 challenge knockdown genes present as graph nodes), and
builds the heat-kernel diffusion feature block used by every Tier B/C model.

Note: the plan text says "IDs in OmniPath are UniProt; use
omnipath_client.utils.map_name" and "pip install omnipath-client" — neither
matches the actual installed package (PyPI name is `omnipath`, not
`omnipath-client`; its interaction/request `.get(genesymbols=True, ...)`
calls already return `*_genesymbol` columns directly). No UniProt mapping
step was needed.

Run: python -m src.stage1
"""
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd

RAW = Path("data/raw")
PROC = Path("data/proc")
NET = PROC / "network"
REPORTS = Path("reports")

HEAT_P = 300
HEAT_T = 1.0
GATE1_THRESHOLD = 0.60


def fetch_layers() -> dict[str, pd.DataFrame]:
    from omnipath.interactions import Dorothea, OmniPath
    from omnipath.requests import Complexes, Enzsub

    print("fetching OmniPath signalling network...")
    signalling = OmniPath.get(genesymbols=True, organisms="human")

    print("fetching Dorothea TF->target network...")
    dorothea = Dorothea.get(genesymbols=True, organisms="human", dorothea_levels=["A", "B"])

    print("fetching Enzsub (enzyme-substrate PTM) network...")
    enzsub = Enzsub.get(genesymbols=True, organisms="human")

    print("fetching Complexes (filtering to CORUM + hu.MAP)...")
    complexes_all = Complexes.get()
    sources = complexes_all["sources"].astype(str)
    mask = sources.str.contains("CORUM") | sources.str.contains("hu.MAP")
    complexes = complexes_all[mask].copy()

    return {
        "omnipath_signalling": signalling,
        "dorothea": dorothea,
        "enzsub": enzsub,
        "complexes": complexes,
    }


def persist_layers(layers: dict[str, pd.DataFrame]) -> None:
    NET.mkdir(parents=True, exist_ok=True)
    for name, df in layers.items():
        df.to_parquet(NET / f"{name}.parquet")
        print(f"  wrote {name}: {df.shape}")


def edges_from_layers(layers: dict[str, pd.DataFrame]) -> set[tuple[str, str]]:
    edges: set[tuple[str, str]] = set()

    for df, s_col, t_col in [
        (layers["omnipath_signalling"], "source_genesymbol", "target_genesymbol"),
        (layers["dorothea"], "source_genesymbol", "target_genesymbol"),
        (layers["enzsub"], "enzyme_genesymbol", "substrate_genesymbol"),
    ]:
        for s, t in zip(df[s_col], df[t_col]):
            if pd.isna(s) or pd.isna(t) or s == t:
                continue
            edges.add((s, t) if s < t else (t, s))

    for comp in layers["complexes"]["components_genesymbols"].dropna():
        members = sorted(set(comp.split("_")))
        for i in range(len(members)):
            for j in range(i + 1, len(members)):
                edges.add((members[i], members[j]))

    return edges


def fetch_string_edges() -> set[tuple[str, str]]:
    """Secondary/fallback layer, only pulled if GATE 1 falls short. Excludes
    the textmining channel (co-citation bias, per the plan's non-goals)."""
    import requests

    print("GATE 1 short of 60% -- pulling STRING human protein.links (excluding textmining)...")
    url = "https://stringdb-downloads.org/download/protein.links.full.v12.0/9606.protein.links.full.v12.0.txt.gz"
    local = RAW / "string_9606.protein.links.full.v12.0.txt.gz"
    if not local.exists():
        r = requests.get(url, timeout=600, stream=True)
        r.raise_for_status()
        with open(local, "wb") as f:
            for chunk in r.iter_content(chunk_size=1 << 20):
                f.write(chunk)

    info_url = "https://stringdb-downloads.org/download/protein.info.v12.0/9606.protein.info.v12.0.txt.gz"
    info_local = RAW / "string_9606.protein.info.v12.0.txt.gz"
    if not info_local.exists():
        r = requests.get(info_url, timeout=300, stream=True)
        r.raise_for_status()
        with open(info_local, "wb") as f:
            for chunk in r.iter_content(chunk_size=1 << 20):
                f.write(chunk)

    id_map = pd.read_csv(info_local, sep="\t")
    id_map = dict(zip(id_map["#string_protein_id"], id_map["preferred_name"]))

    non_text_score_cols = None
    edges: set[tuple[str, str]] = set()
    chunksize = 2_000_000
    for chunk in pd.read_csv(local, sep=" ", chunksize=chunksize):
        if non_text_score_cols is None:
            non_text_score_cols = [
                c for c in chunk.columns
                if c not in ("protein1", "protein2", "textmining", "combined_score")
            ]
        keep = chunk[non_text_score_cols].max(axis=1) >= 700  # high-confidence, non-textmining
        sub = chunk[keep]
        for p1, p2 in zip(sub["protein1"], sub["protein2"]):
            g1, g2 = id_map.get(p1), id_map.get(p2)
            if g1 is None or g2 is None or g1 == g2:
                continue
            edges.add((g1, g2) if g1 < g2 else (g2, g1))
    return edges


def build_graph(edges: set[tuple[str, str]]) -> nx.Graph:
    g = nx.Graph()
    g.add_edges_from(edges)
    return g


def heat_kernel_features(g: nx.Graph, p: int, t: float) -> tuple[np.ndarray, list[str]]:
    from scipy.sparse.linalg import eigsh

    nodes = list(g.nodes())
    L = nx.normalized_laplacian_matrix(g, nodelist=nodes).astype(np.float64)
    n = L.shape[0]
    k = min(p, n - 2)
    print(f"  eigendecomposition: {n} nodes, requesting {k} smallest eigenvectors of L...")
    # normalised Laplacian eigenvalues lie in [0,2] and L is singular (one
    # zero eigenvalue per connected component) -- 'SA' avoids shift-invert
    # singularity issues that 'sigma=0' would hit.
    evals, evecs = eigsh(L, k=k, which="SA", maxiter=5000)
    order = np.argsort(evals)
    evals, evecs = evals[order], evecs[:, order]
    H = evecs * np.exp(-t * evals)[None, :]
    H = H / (np.linalg.norm(H, axis=1, keepdims=True) + 1e-9)
    return H.astype(np.float32), nodes


def main():
    NET.mkdir(parents=True, exist_ok=True)
    REPORTS.mkdir(parents=True, exist_ok=True)

    layers = fetch_layers()
    persist_layers(layers)

    edges = edges_from_layers(layers)
    g = build_graph(edges)
    print(f"combined graph: {g.number_of_nodes()} nodes, {g.number_of_edges()} edges "
          f"(largest component: {len(max(nx.connected_components(g), key=len))})")

    challenge_targets = pd.read_csv(RAW / "pert_counts.csv")["target_gene"].tolist()
    present = sum(1 for t in challenge_targets if t in g)
    frac_omnipath = present / len(challenge_targets)
    print(f"GATE 1 (OmniPath only): {present}/{len(challenge_targets)} = {frac_omnipath:.3f}")

    frac_final = frac_omnipath
    layer_used = "OmniPath only (signalling + Dorothea + Enzsub + Complexes[CORUM/hu.MAP])"
    if frac_omnipath < GATE1_THRESHOLD:
        string_edges = fetch_string_edges()
        edges |= string_edges
        g = build_graph(edges)
        present2 = sum(1 for t in challenge_targets if t in g)
        frac_final = present2 / len(challenge_targets)
        layer_used += " + STRING (score>=700, textmining excluded)"
        print(f"GATE 1 (with STRING): {present2}/{len(challenge_targets)} = {frac_final:.3f}")
        present = present2

    gate1_pass = frac_final >= GATE1_THRESHOLD

    # restrict the heat-kernel computation to the largest connected component
    # -- disconnected singleton/tiny components contribute no diffusion
    # signal and only degrade eigsh conditioning.
    giant = g.subgraph(max(nx.connected_components(g), key=len)).copy()
    H, nodes = heat_kernel_features(giant, HEAT_P, HEAT_T)

    out_path = NET / f"heat_kernel_p{HEAT_P}_t{HEAT_T:g}.npz"
    np.savez_compressed(out_path, X=H, gene_ids=np.array(nodes))
    print(f"wrote {out_path}: X {H.shape}")

    gate_entry = (
        f"| Stage 1 | all | fraction of 300 challenge knockdown genes present as graph nodes "
        f">= {GATE1_THRESHOLD:.0%} | {frac_omnipath:.3f} (OmniPath only)"
        + (f" -> {frac_final:.3f} (+STRING)" if frac_omnipath < GATE1_THRESHOLD else "")
        + f" | {'PASS' if gate1_pass else 'FAIL'} | "
        + (f"used {layer_used}; proceed to Stage 2"
           if gate1_pass else
           "STOP -- coverage still short of 60% after adding STRING, needs another network source before Stage 2")
        + " |\n"
    )
    with (REPORTS / "gates.md").open("a") as f:
        f.write(gate_entry)
    print(gate_entry)


if __name__ == "__main__":
    main()
