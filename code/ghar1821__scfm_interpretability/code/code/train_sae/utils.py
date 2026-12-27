# Utility functions for SAE training.

import argparse
from pathlib import Path

import zarr


def get_num_tokens(zarr_store: str | Path, layer: int) -> int:
    """Return total token count for a layer by reading zarr array metadata (zero-cost)."""
    root = zarr.open_group(str(zarr_store), mode="r")
    n = root[f"layer_{layer}/embeddings"].shape[0]
    print(f"Total number of tokens (layer {layer}): {n:,}", flush=True)
    return n


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Count tokens in a zarr embedding store.")
    parser.add_argument("--zarr_store", type=str, required=True, help="Path to embeddings.zarr")
    parser.add_argument("--layer", type=int, required=True, help="Layer index to inspect.")
    args = parser.parse_args()

    total = get_num_tokens(args.zarr_store, args.layer)
    print(f"Total tokens: {total:,}", flush=True)
