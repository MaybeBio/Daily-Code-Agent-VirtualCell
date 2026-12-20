"""Keep only genes used in the MN and RGC datasets, so the file is small enough to transfer.
Run after convert_genept.py:  python subset_genept.py
Writes genept_ada_subset.npy and genept_ada_subset_genes.txt."""
import numpy as np
genes = open("genept_ada_genes.txt").read().split("\n")
need = set(open("needed_genes.txt").read().split("\n"))
idx = [i for i, g in enumerate(genes) if g in need]
E = np.load("genept_ada_float32.npy", mmap_mode="r")[idx]
np.save("genept_ada_subset.npy", np.ascontiguousarray(E))
open("genept_ada_subset_genes.txt", "w").write("\n".join(genes[i] for i in idx))
print(E.shape, "saved")
