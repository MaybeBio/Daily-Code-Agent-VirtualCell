"""Convert the official PBMC3k filtered matrix to the course's compact panel."""
from pathlib import Path
import sys
import tarfile

import numpy as np

dest = Path(__file__).resolve().parents[1] / "data" / "pbmc_panel.npz"
prefix = "filtered_gene_bc_matrices/hg19/"
with tarfile.open(sys.argv[1], "r:gz") as archive:
    genes = [line.decode().split()[0] for line in archive.extractfile(prefix+"genes.tsv")]
    stream = archive.extractfile(prefix+"matrix.mtx")
    dims = next(line for line in stream if not line.startswith(b"%"))
    ngenes, ncells, nentries = map(int, dims.split())
    gene, cell, count = np.loadtxt(stream, dtype=np.int32).T
    assert (len(genes), len(count)) == (ngenes, nentries)
gene -= 1
cell -= 1
rng = np.random.default_rng(610)
order = rng.permutation(ncells)
train = np.zeros(ncells, dtype=bool)
train[order[:int(.8*ncells)]] = True
freq = np.bincount(gene[train[cell]], weights=count[train[cell]], minlength=ngenes)
selected = np.argsort(-freq, kind="stable")[:128]
lookup = np.full(ngenes, -1)
lookup[selected] = np.arange(len(selected))
keep = lookup[gene] >= 0
panel = np.zeros((ncells, len(selected)), dtype=np.int32)
np.add.at(panel, (cell[keep], lookup[gene[keep]]), count[keep])
np.savez_compressed(dest, counts=panel, genes=np.array(genes)[selected], train=train)
print(dest, panel.shape, panel.sum())
