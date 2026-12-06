#!/usr/bin/env python
"""Draw a fixed-size, batch-balanced cell subsample from each registered dataset."""

import argparse
import hashlib
import os
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd
import scipy.sparse as sp

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(HERE, "data")

DATASETS = [
    "Schmidt2022_CRISPRa_Perturbseq", "norman", "adamson",
    "replogle_k562_essential", "SARS-CoV-2", "MOLM-13",
    "replogle_rpe1_essential", "endothelial", "TianKampmann2019_iPSC",
    "TianKampmann2019_day7neuron", "Li2025_neuron_iAssembloid", "GWCD4i",
    "Drager2021_neuron", "Leng2021_neuron", "Tian2020", "Tian2020_CRISPRa",
    "WholeBrain_ExcitatoryNeuron",
]

DEFAULT_N_CELLS = 1000
SEED = 0

ANCHOR_N = 1000

DIR_PREFIX = "subsample_"
CONTROLS_ONLY = False
NTC_LABEL = "non-targeting"


def input_dir(dataset):
    return os.path.join(DATA, dataset, "sceptre_input")


def out_dir(dataset, n_cells):
    return os.path.join(DATA, dataset, f"{DIR_PREFIX}{n_cells}")


def seeded_rng(*parts):
    """Generator reproducible across processes and across sizes."""
    key = ":".join(str(x) for x in (SEED,) + parts)
    digest = hashlib.sha256(key.encode()).digest()
    return np.random.default_rng(int.from_bytes(digest[:8], "big"))


def allocate(sizes, n, mode="proportional", floor=0):
    """Split n across batches. sizes maps batch -> available cells."""
    alloc = {b: 0 for b in sizes}
    remaining = min(n, sum(sizes.values()))

    if floor:
        for b in sorted(sizes, key=lambda b: sizes[b]):
            take = min(floor, sizes[b], remaining)
            alloc[b] += take
            remaining -= take

    active = [b for b in sizes if sizes[b] > alloc[b]]
    while remaining > 0 and active:
        if mode == "proportional":
            pool = sum(sizes[b] for b in active)
            shares = {b: remaining * sizes[b] / pool for b in active}
        else:
            shares = {b: remaining / len(active) for b in active}

        take = {b: min(int(shares[b]), sizes[b] - alloc[b]) for b in active}
        assigned = sum(take.values())
        leftover = remaining - assigned
        if leftover > 0:
            order = sorted(active, key=lambda b: (-(shares[b] - int(shares[b])),
                                                  -(sizes[b] - alloc[b] - take[b])))
            for b in order:
                if leftover == 0:
                    break
                if sizes[b] - alloc[b] - take[b] > 0:
                    take[b] += 1
                    leftover -= 1
        progressed = False
        for b, t in take.items():
            if t > 0:
                alloc[b] += t
                remaining -= t
                progressed = True
        active = [b for b in active if sizes[b] > alloc[b]]
        if not progressed:
            break
    return alloc


def read_mtx_header(path):
    """Return (n_rows, n_cols, nnz) and the byte offset of the first data line."""
    with open(path, "rb") as fh:
        while True:
            line = fh.readline()
            if not line:
                raise ValueError(f"{path}: no dimension line")
            if line.startswith(b"%"):
                continue
            rows, cols, nnz = (int(x) for x in line.split())
            return rows, cols, nnz, fh.tell()


def per_cell_grna(dataset, n_cells):
    """Map each cell column to its gRNA and target."""
    idir = input_dir(dataset)
    grna_ids = [ln.strip() for ln in open(os.path.join(idir, "grna_ids.txt"))]
    tdf = pd.read_csv(os.path.join(idir, "grna_target_data_frame.csv"))
    id2target = dict(zip(tdf["grna_id"], tdf["grna_target"]))

    best_umi = np.zeros(n_cells, dtype=np.float64)
    best_row = np.full(n_cells, -1, dtype=np.int64)
    path = os.path.join(idir, "grna_matrix.mtx")
    _, _, _, offset = read_mtx_header(path)
    with open(path) as fh:
        fh.seek(offset)
        for line in fh:
            r, c, v = line.split()
            ci = int(c) - 1
            val = float(v)
            if val > best_umi[ci]:
                best_umi[ci] = val
                best_row[ci] = int(r) - 1

    targets = np.full(n_cells, "", dtype=object)
    grnas = np.full(n_cells, "", dtype=object)
    for i in np.nonzero(best_row >= 0)[0]:
        gid = grna_ids[best_row[i]]
        grnas[i] = gid
        targets[i] = id2target.get(gid, "")
    return grnas, targets


def anchor_columns(dataset):
    """The 1-based matrix columns of the anchor subsample, or None if not drawn yet."""
    path = os.path.join(out_dir(dataset, ANCHOR_N), "cells.csv")
    if not os.path.exists(path):
        return None
    return pd.read_csv(path)["mtx_col"].to_numpy()


def build_manifest(dataset, n_cells, mode="proportional", floor=0):
    idir = input_dir(dataset)
    cov = pd.read_csv(os.path.join(idir, "cell_covariates.csv"))
    cell_ids = [ln.strip() for ln in open(os.path.join(idir, "cell_ids.txt"))]
    n = len(cell_ids)
    if len(cov) != n:
        raise ValueError(f"{dataset}: {len(cov)} covariate rows vs {n} cell ids")

    if "batch" in cov.columns:
        batch = cov["batch"].astype(str).to_numpy()
    else:
        batch = np.full(n, "all", dtype=object)

    grnas, targets = per_cell_grna(dataset, n)
    pool = np.ones(n, dtype=bool)
    if CONTROLS_ONLY:
        pool = (pd.Series(targets).astype(str).str.strip().str.lower()
                == NTC_LABEL).to_numpy()
        if not pool.any():
            raise ValueError(f"{dataset}: no {NTC_LABEL} cells, cannot sample controls only")

    sizes = pd.Series(batch[pool]).value_counts().to_dict()
    alloc = allocate(sizes, n_cells, mode=mode, floor=floor)

    anchor = anchor_columns(dataset)
    anchor_idx = set((anchor - 1).tolist()) if anchor is not None else set()

    picked = []
    for b in sorted(alloc):
        if not alloc[b]:
            continue
        in_batch = np.nonzero((batch == b) & pool)[0]
        first = np.array([i for i in in_batch if i in anchor_idx], dtype=np.int64)
        rest = np.array([i for i in in_batch if i not in anchor_idx], dtype=np.int64)
        rng = seeded_rng(dataset, "batch", b)
        order = np.concatenate([rng.permutation(first), rng.permutation(rest)])
        picked.append(order[:alloc[b]])
    picked = np.sort(np.concatenate(picked))

    if anchor is not None and n_cells == ANCHOR_N and set(picked + 1) != set(anchor):
        raise ValueError(
            f"{dataset}: rebuilding the anchor manifest would change its cells "
            f"({len(set(picked + 1) - set(anchor))} differ). The model outputs in "
            f"{out_dir(dataset, ANCHOR_N)} were computed on the cells on disk; "
            "refusing to invalidate them.")

    man = pd.DataFrame({
        "cell_id": [cell_ids[i] for i in picked],
        "mtx_col": picked + 1,          # 1-based, as it appears in the .mtx
        "batch": batch[picked],
        "grna_id": grnas[picked],
        "grna_target": targets[picked],
    })
    for c in ("response_depth_user", "detected_genes_user"):
        if c in cov.columns:
            man[c] = cov[c].to_numpy()[picked]

    odir = out_dir(dataset, n_cells)
    os.makedirs(odir, exist_ok=True)
    man.to_csv(os.path.join(odir, "cells.csv"), index=False)
    return man, sizes, alloc


AWK_EXTRACT = r'''
NR==FNR { keep[$1] = ++k; next }
/^%/    { next }
!dims   { dims = 1; next }
($2 in keep) { print $1"\t"keep[$2]"\t"$3 }
'''


def find_superset(dataset, n_cells, want_cols):
    """The smallest already-extracted size whose cells contain this manifest's."""
    root = os.path.join(DATA, dataset)
    best = None
    for name in os.listdir(root):
        if not name.startswith(DIR_PREFIX):
            continue
        try:
            other_n = int(name[len(DIR_PREFIX):])
        except ValueError:
            continue
        if other_n == n_cells:
            continue
        odir = os.path.join(root, name)
        cells = os.path.join(odir, "cells.csv")
        if not (os.path.exists(os.path.join(odir, "expression.h5ad"))
                and os.path.exists(cells)):
            continue
        have = pd.read_csv(cells)["mtx_col"].to_numpy()
        if len(have) < len(want_cols) or not set(want_cols).issubset(set(have)):
            continue
        if best is None or len(have) < best[1]:
            best = (odir, len(have))
    return best[0] if best else None


def subset_expression(dataset, n_cells, man, src_dir):
    """Write this size's expression.h5ad as a row subset of a larger size's."""
    import anndata as ad

    src = ad.read_h5ad(os.path.join(src_dir, "expression.h5ad"))
    src_man = pd.read_csv(os.path.join(src_dir, "cells.csv"))
    if len(src_man) != src.n_obs:
        raise ValueError(f"{dataset}: {src_dir} has {len(src_man)} manifest rows "
                         f"vs {src.n_obs} cells")
    row_of = {c: i for i, c in enumerate(src_man["mtx_col"])}
    rows = [row_of[c] for c in man["mtx_col"]]

    adata = src[rows].copy()
    obs = man.set_index("cell_id")
    obs.index.name = None
    if list(obs.index) != list(adata.obs_names):
        raise ValueError(f"{dataset}: subset row order does not match the manifest")
    adata.obs = obs
    adata.write_h5ad(os.path.join(out_dir(dataset, n_cells), "expression.h5ad"),
                     compression="gzip")
    return adata


def extract_expression(dataset, n_cells, allow_subset=True):
    """Pull the sampled columns out of response_matrix.mtx into an h5ad."""
    import anndata as ad

    odir = out_dir(dataset, n_cells)
    man = pd.read_csv(os.path.join(odir, "cells.csv"))
    if allow_subset:
        src_dir = find_superset(dataset, n_cells, man["mtx_col"].to_numpy())
        if src_dir is not None:
            adata = subset_expression(dataset, n_cells, man, src_dir)
            print(f"  (subset of {os.path.basename(src_dir)}, no matrix scan)",
                  flush=True)
            return adata
    idir = input_dir(dataset)
    responses = [ln.strip() for ln in open(os.path.join(idir, "response_ids.txt"))]
    mtx = os.path.join(idir, "response_matrix.mtx")
    n_rows, n_cols, _, _ = read_mtx_header(mtx)
    if n_rows != len(responses):
        raise ValueError(f"{dataset}: {n_rows} matrix rows vs {len(responses)} responses")
    if man["mtx_col"].max() > n_cols:
        raise ValueError(f"{dataset}: manifest references column "
                         f"{man['mtx_col'].max()} of {n_cols}")

    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as fh:
        keep_path = fh.name
        fh.write("".join(f"{c}\n" for c in man["mtx_col"]))
    try:
        proc = subprocess.run(["awk", AWK_EXTRACT, keep_path, mtx],
                              capture_output=True, text=True, check=True)
    finally:
        os.unlink(keep_path)

    rows, cols, vals = [], [], []
    for line in proc.stdout.splitlines():
        r, c, v = line.split("\t")
        rows.append(int(r) - 1)
        cols.append(int(c) - 1)
        vals.append(float(v))

    # awk renumbered columns into manifest order, so (col, row) indexes cells x genes.
    X = sp.coo_matrix((vals, (cols, rows)),
                      shape=(len(man), n_rows), dtype=np.float32).tocsr()
    obs = man.set_index("cell_id")
    obs.index.name = None
    var = pd.DataFrame({"gene_name": responses}, index=responses)
    adata = ad.AnnData(X=X, obs=obs, var=var)
    adata.write_h5ad(os.path.join(odir, "expression.h5ad"), compression="gzip")
    return adata


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", action="store_true", help="pick the cells")
    ap.add_argument("--expression", action="store_true",
                    help="extract the counts for an existing manifest")
    ap.add_argument("--datasets", default="", help="comma-separated subset")
    ap.add_argument("--allocation", choices=("proportional", "equal"),
                    default="proportional",
                    help="proportional keeps each batch's share of the dataset "
                         "(default); equal draws the same count from every batch")
    ap.add_argument("--min-per-batch", type=int, default=0, metavar="N",
                    help="guarantee every batch at least N cells")
    ap.add_argument("--n-cells", default=str(DEFAULT_N_CELLS), metavar="N[,N...]",
                    help="subsample size, or a comma-separated ladder to sweep "
                         f"(default {DEFAULT_N_CELLS}). Draws are nested, so "
                         "--expression is cheapest largest-first")
    ap.add_argument("--controls-only", action="store_true",
                    help="sample non-targeting cells only, into subsample_ctrl<N>/; "
                         "datasets with fewer than N controls give all they have")
    ap.add_argument("--no-subset", action="store_true",
                    help="--expression: always scan the matrix, never derive a "
                         "size from a larger one already on disk")
    args = ap.parse_args()
    if not (args.manifest or args.expression):
        ap.error("pass --manifest and/or --expression")

    if args.controls_only:
        global DIR_PREFIX, CONTROLS_ONLY
        DIR_PREFIX, CONTROLS_ONLY = "subsample_ctrl", True

    datasets = [d.strip() for d in args.datasets.split(",") if d.strip()] or DATASETS
    n_cells_list = [int(x) for x in args.n_cells.split(",") if x.strip()]
    if any(n < 1 for n in n_cells_list):
        ap.error("--n-cells must be positive")

    for n_cells in n_cells_list:
        run_one_size(args, datasets, n_cells)


def run_one_size(args, datasets, n_cells):
    if args.manifest:
        rows = []
        for ds in datasets:
            man, sizes, alloc = build_manifest(ds, n_cells, mode=args.allocation,
                                               floor=args.min_per_batch)
            drawn = {b: alloc[b] for b in sizes}
            rows.append({
                "dataset": ds,
                "n_requested": n_cells,
                "n_sampled": len(man),
                "n_batches": len(sizes),
                "allocation": args.allocation,
                "smallest_batch": min(sizes.values()),
                "min_drawn_per_batch": min(drawn.values()),
                "max_drawn_per_batch": max(drawn.values()),
                "n_targets": man["grna_target"].nunique(),
                "n_nt_cells": int((man["grna_target"] == "non-targeting").sum()),
                "per_batch": ", ".join(f"{b}:{alloc[b]}" for b in sorted(alloc) if alloc[b]),
            })
            short = "" if len(man) == n_cells else f"  (SHORT of {n_cells})"
            print(f"[manifest n={n_cells}] {ds}: {len(man)} cells over "
                  f"{len(sizes)} batch(es), "
                  f"{man['grna_target'].nunique()} distinct targets{short}", flush=True)
        # prefix keeps --controls-only from overwriting the mixed-cell summary
        out = os.path.join(HERE, "results", f"{DIR_PREFIX}{n_cells}_summary.csv")
        os.makedirs(os.path.dirname(out), exist_ok=True)
        pd.DataFrame(rows).to_csv(out, index=False)
        print(f"\nwrote {out}")

    if args.expression:
        for ds in datasets:
            adata = extract_expression(ds, n_cells,
                                       allow_subset=not args.no_subset)
            print(f"[expression n={n_cells}] {ds}: {adata.shape[0]} x {adata.shape[1]}, "
                  f"{adata.X.nnz} nonzeros", flush=True)


if __name__ == "__main__":
    sys.exit(main())
