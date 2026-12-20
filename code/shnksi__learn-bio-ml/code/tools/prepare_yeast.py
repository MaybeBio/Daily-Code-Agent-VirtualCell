"""Convert the yeast SNF2-deletion RNA-seq count table into a compact NumPy archive."""
from pathlib import Path
import sys
import numpy as np


def main():
    src = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2] / "learn-genomics" / "labs" / "data"
    dest = Path(__file__).resolve().parents[1] / "data" / "yeast_counts.npz"
    lines = (src / "yeast_counts.tsv").read_text().splitlines()
    samples = lines[0].split("\t")[1:]
    genes, rows = [], []
    for line in lines[1:]:
        parts = line.split("\t")
        genes.append(parts[0])
        rows.append([int(v) for v in parts[1:]])
    counts = np.array(rows, dtype=np.int32)
    condition = np.array([0 if s.startswith("wt") else 1 for s in samples], dtype=np.int64)
    np.savez_compressed(dest, counts=counts, genes=np.array(genes), samples=np.array(samples), condition=condition)
    print(f"Wrote {dest}: counts={counts.shape}, total_reads={counts.sum()}, bytes={dest.stat().st_size}")


if __name__ == "__main__":
    main()
