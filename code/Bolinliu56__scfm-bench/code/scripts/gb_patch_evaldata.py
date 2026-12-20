#!/usr/bin/env python3
"""Patch UCE eval_data.py for pandas 2.x: index positional arrays, not labels."""
import re
import sys

TARGET = "/root/autodl-tmp/gb/models/UCE-main/eval_data.py"
MARK = "# gb-patch: positional indexing"

src = open(TARGET, encoding="utf-8").read()
if MARK in src:
    print("already patched")
    sys.exit(0)

old = """    starts = dataset_to_starts[dataset] # get the dataset specific genomic start locations for each gene"""
new = """    starts = dataset_to_starts[dataset] # get the dataset specific genomic start locations for each gene

    # gb-patch: positional indexing -- pandas 2.x treats int arrays as labels on a
    # Series whose index is gene symbols, so force numpy arrays for positional use.
    dataset_idxs = np.asarray(dataset_idxs)
    chroms = np.asarray(chroms)
    starts = np.asarray(starts)
"""
if old not in src:
    print("anchor not found")
    sys.exit(1)
src = src.replace(old, new, 1)
open(TARGET, "w", encoding="utf-8").write(src)
print("patched eval_data.py")
