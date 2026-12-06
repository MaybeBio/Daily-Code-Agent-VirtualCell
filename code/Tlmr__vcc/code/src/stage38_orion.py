"""Pseudobulk profiles from X-Atlas/Orion, streamed.

Orion is two GENOME-WIDE CRISPRi Perturb-seq screens -- HCT116 and HEK293T,
all 18,903 protein-coding genes, 8M cells at a median of ~30k UMI. That is
three things we do not have: measured profiles for the 31 challenge targets the
K562 screen never perturbed, a second and third independent measurement of the
same perturbation for a consensus profile, and genome-wide pairs for fitting
the transfer operator.

The cell-level release is 126 GB of parquet, so batches are downloaded one at a
time, accumulated into per-(target, gene) sums, and deleted. Only the
accumulator stays resident.
"""
import argparse
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import scipy.sparse as sp

BASE = "https://huggingface.co/datasets/Xaira-Therapeutics/X-Atlas-Orion/resolve/main/data"
RAW = Path("data/raw/orion")
PROC = Path("data/proc")
CONTROL = "Non-Targeting"


def batch_list(line: str) -> list[str]:
    import json
    import urllib.request
    url = "https://huggingface.co/api/datasets/Xaira-Therapeutics/X-Atlas-Orion"
    with urllib.request.urlopen(url, timeout=60) as r:
        d = json.load(r)
    return sorted(f["rfilename"].split("/")[-1] for f in d["siblings"]
                  if f["rfilename"].startswith(f"data/{line}_Batch"))


class Accumulator:
    """Dense (target x gene) sums, grown by doubling.

    One batch holds ~18.5k cells over ~10k distinct targets, so the per-target
    rows are tiny and the cost is all in how the sparse batch is folded in.
    Building one COO per chunk and adding it in row blocks keeps both the
    temporary and the Python-level looping small.
    """

    def __init__(self, n_genes: int, cap: int = 4096, nbatch: int = 256):
        self.n_genes = n_genes
        self.S = np.zeros((cap, n_genes), np.float32)
        self.ncells = np.zeros(cap, np.int64)
        self.rowof: dict[str, int] = {}
        # Orion spreads the library over ~109 batches and each batch carries its
        # own non-targeting cells. Comparing a target against the POOLED control
        # mixes batch structure into every profile -- measured: the self-knockdown
        # comes out at -0.43 instead of the screen's stated ~75%. So the control
        # has to be matched to the batches a target's own cells came from, which
        # needs per-batch control sums and a per-(target, batch) cell count.
        self.ctrl = np.zeros((nbatch, n_genes), np.float32)
        self.ctrl_n = np.zeros(nbatch, np.int64)
        self.tb = np.zeros((cap, nbatch), np.int32)
        self.batchof: dict[str, int] = {}

    def _grow(self, need: int) -> None:
        if need <= self.S.shape[0]:
            return
        cap = self.S.shape[0]
        while cap < need:
            cap *= 2
        S = np.zeros((cap, self.n_genes), np.float32)
        S[:self.S.shape[0]] = self.S
        self.S = S
        nc = np.zeros(cap, np.int64)
        nc[:len(self.ncells)] = self.ncells
        self.ncells = nc
        tb = np.zeros((cap, self.tb.shape[1]), np.int32)
        tb[:self.tb.shape[0]] = self.tb
        self.tb = tb

    def add(self, rows: np.ndarray, cols: np.ndarray, vals: np.ndarray) -> None:
        if len(rows) == 0:
            return
        lo, hi = int(rows.min()), int(rows.max()) + 1
        m = sp.coo_matrix((vals, (rows - lo, cols)), shape=(hi - lo, self.n_genes)).tocsr()
        step = 2048
        for a in range(0, hi - lo, step):
            b = min(a + step, hi - lo)
            self.S[lo + a:lo + b] += m[a:b].toarray()

    def row(self, target: str) -> int:
        r = self.rowof.get(target)
        if r is None:
            r = len(self.rowof)
            self.rowof[target] = r
            self._grow(r + 1)
        return r


def accumulate(path: Path, tok2col: np.ndarray, acc: Accumulator, chunk: int = 4000) -> None:
    bname = path.stem
    bi = acc.batchof.setdefault(bname, len(acc.batchof))
    f = pq.ParquetFile(path)
    for rg in range(f.metadata.num_row_groups):
        t = f.read_row_group(rg, columns=["gene_token_id", "gene_expression", "gene_target"])
        tgt = t.column("gene_target").to_pylist()
        toks, vals = t.column("gene_token_id"), t.column("gene_expression")
        n = len(tgt)
        for s in range(0, n, chunk):
            e = min(s + chunk, n)
            tk = toks[s:e].combine_chunks()
            vl = vals[s:e].combine_chunks()
            off = np.asarray(tk.offsets)
            flat_t = np.asarray(tk.values)
            flat_v = np.asarray(vl.values, dtype=np.float32)
            lens = np.diff(off).astype(np.int64)
            rid = np.fromiter((acc.row(tgt[s + i]) for i in range(e - s)), np.int32, e - s)
            np.add.at(acc.ncells, rid, 1)
            np.add.at(acc.tb, (rid, bi), 1)
            is_ctrl = np.array([tgt[s + i] == CONTROL for i in range(e - s)])
            if is_ctrl.any():
                acc.ctrl_n[bi] += int(is_ctrl.sum())
            rows = np.repeat(rid, lens)
            cols = tok2col[flat_t]
            keep = cols >= 0
            order = np.argsort(rows[keep], kind="stable")
            r, c, v = rows[keep][order], cols[keep][order], flat_v[keep][order]
            acc.add(r, c, v)
            cm = is_ctrl[np.searchsorted(np.arange(e - s), np.arange(e - s))]  # per-cell flag
            sel = np.repeat(cm, lens)[keep][order]
            if sel.any():
                np.add.at(acc.ctrl[bi], c[sel], v[sel])


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--line", default="HCT116")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--keep-files", action="store_true")
    a = ap.parse_args()

    meta = pd.read_parquet(RAW / "gene_metadata.parquet")
    panel = pd.read_csv("data/raw/gene_names.csv", header=None)[0].astype(str).to_numpy()
    if panel[0].lower() in ("gene", "gene_name", "gene_names", "symbol"):
        panel = panel[1:]                   # the file ships with a header row
    ppos = {g: i for i, g in enumerate(panel)}
    tok2col = np.full(int(meta.gene_token_id.max()) + 1, -1, np.int32)
    for tok, name in zip(meta.gene_token_id.to_numpy(), meta.gene_name.astype(str)):
        j = ppos.get(name, -1)
        if j >= 0:
            tok2col[tok] = j
    print(f"{(tok2col >= 0).sum()} Orion tokens map onto the {len(panel)}-gene challenge panel")

    files = batch_list(a.line)
    if a.limit:
        files = files[:a.limit]
    print(f"{a.line}: {len(files)} batches")

    acc = Accumulator(len(panel))
    ck = PROC / f"orion_{a.line}_sums.npz"
    RAW.mkdir(parents=True, exist_ok=True)
    for i, fn in enumerate(files, 1):
        p = RAW / fn
        if not p.exists():
            for attempt in range(3):
                r = subprocess.run(["curl", "-sL", "--max-time", "1800", "-o", str(p),
                                    f"{BASE}/{fn}"])
                if r.returncode == 0 and p.exists() and p.stat().st_size > 1_000_000:
                    break
            else:
                print(f"  [{i}/{len(files)}] {fn}: download failed, skipped")
                continue
        try:
            accumulate(p, tok2col, acc)
        except Exception as exc:                       # keep going, note the loss
            print(f"  [{i}/{len(files)}] {fn}: {type(exc).__name__} {exc}")
        if not a.keep_files:
            p.unlink(missing_ok=True)
        if i % 5 == 0 or i == len(files):
            k = len(acc.rowof)
            print(f"  [{i}/{len(files)}] {k} targets, {int(acc.ncells[:k].sum()):,} cells",
                  flush=True)
            nb = len(acc.batchof)
            np.savez(ck, targets=np.array(list(acc.rowof)), sums=acc.S[:k],
                     ncells=acc.ncells[:k], genes=panel,
                     batches=np.array(list(acc.batchof)), ctrl=acc.ctrl[:nb],
                     ctrl_n=acc.ctrl_n[:nb], tb=acc.tb[:k, :nb])
    print("wrote", ck)


if __name__ == "__main__":
    main()
