"""Streaming builder of sceptre_input/ for datasets too large to fit in memory."""

from __future__ import annotations

import os
import sys
import json
import argparse

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.sparse import csr_matrix, issparse, vstack
from scipy.io import mmwrite

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "sceptre_de"))

import adapters as A                                    # noqa: E402  (read-only reuse)
from export import (                                    # noqa: E402
    DATA_DIR, N_TOP_HVG, MIN_CELLS, NON_TARGETING,
    DEPTH_QUANTILE_RANGE, MAX_FORCE_TARGETS, p_mito_threshold_for,
)

MIN_CELLS_PER_GENE = 3          # sc.pp.filter_genes(min_cells=3)
MIN_GENES_PER_CELL = 200        # sc.pp.filter_cells(min_genes=200)
HVG_N_BINS = 20                 # scanpy's highly_variable_genes(flavor="seurat") default


def wholebrain_shards(cell_mask_col, cell_mask_val):
    """Re-uses the whole-brain adapter's per-shard logic WITHOUT accumulating."""
    ens2humans, universe = A._wb_homolog_resolver()
    master_ens = None
    M = sym2human = human_symbols = None

    for stem in A._WB_SHARDS:
        path = os.path.join(A._WB_H5AD_DIR, stem + ".h5ad")
        adata = sc.read_h5ad(path)
        obs = adata.obs
        ens = np.asarray(adata.var["gene_ids"], dtype=str)
        if master_ens is None:
            master_ens = ens
            human_symbols, M, sym2human = A._wb_gene_map(
                master_ens, np.asarray(adata.var_names, dtype=str))
        elif not np.array_equal(ens, master_ens):
            raise ValueError(f"{stem}: var gene order differs from first shard")

        keep = ((obs[cell_mask_col].astype(str).values == cell_mask_val)
                & (obs["num_guides"].values == 1)
                & (obs["scDblFinder.class"].astype(str).values == "singlet"))
        if not keep.any():
            del adata
            continue

        sub = obs.loc[keep]
        gcall = sub["guide_call"].astype(str).values
        gtarget = sub["gene_target"].astype(str).values
        names = np.asarray(sub.index, dtype=str)
        rows_local = np.where(keep)[0]

        take, g_ids, t_ids, c_ids = [], [], [], []
        for j, gc, gt, nm in zip(rows_local, gcall, gtarget, names):
            if A._wb_is_nt(gc):
                target = NON_TARGETING
            else:
                target = sym2human.get(gt)
                if target is None:
                    continue
            take.append(j); g_ids.append(gc); t_ids.append(target)
            c_ids.append(f"{stem}:{nm}")

        if take:
            yield (adata.X[take].dot(M).tocsr(), c_ids, g_ids, t_ids, human_symbols)
        del adata


SHARD_SOURCES = {
    "WholeBrain_ExcitatoryNeuron":  lambda: wholebrain_shards("neuron_type", "Glut"),
    "WholeBrain_Astrocyte":         lambda: wholebrain_shards("predicted_class", "30 Astro-Epen"),
    "WholeBrain_Oligodendrocyte":   lambda: wholebrain_shards("predicted_class", "31 OPC-Oligo"),
}


import h5py                                              # noqa: E402

_GWCD4I_BASE = os.path.join(DATA_DIR, "GWCD4i")
_GWCD4I_DONORS = ["D1_Rest", "D2_Rest", "D3_Rest", "D4_Rest"]
_GWCD4I_HVG = os.path.join(_GWCD4I_BASE, "hvg_work", "hvg_top1000_4donor_rest.txt")
_GWCD4I_SINGLE = "targeting single sgRNA"      # guide_group value for single-sgRNA cells


def _h5_str(g):
    """Read an obs column (categorical group or string array) as a str ndarray."""
    if isinstance(g, h5py.Group):
        cats = np.array([x.decode() if isinstance(x, bytes) else x
                         for x in g["categories"][:]], dtype=object)
        codes = g["codes"][:]
        out = np.where(codes < 0, "", cats[np.where(codes < 0, 0, codes)])
        return out.astype(str)
    return np.array([x.decode() if isinstance(x, bytes) else x for x in g[:]], dtype=str)


def _gwcd4i_read_hvg_rows(f, keep, hvg_cols, block=100_000):
    """Stream a backed CSR h5ad, keeping `keep` rows and reordering to `hvg_cols`."""
    X = f["X"]
    indptr = X["indptr"][:]
    data, indices = X["data"], X["indices"]
    n_genes = int(X.attrs["shape"][1])
    n_rows = len(indptr) - 1
    blocks, kept_local = [], []
    for r0 in range(0, n_rows, block):
        r1 = min(r0 + block, n_rows)
        sel = keep[r0:r1]
        if not sel.any():
            continue
        s, e = int(indptr[r0]), int(indptr[r1])
        b = csr_matrix((data[s:e], indices[s:e], indptr[r0:r1 + 1] - s),
                       shape=(r1 - r0, n_genes))
        b = b[sel][:, hvg_cols].tocsr()           # keep rows, reorder to HVG order
        blocks.append(b)
        kept_local.append(np.where(sel)[0] + r0)
    return vstack(blocks).tocsr(), np.concatenate(kept_local)


def build_gwcd4i(outdir=None, write=True):
    outdir = outdir or os.path.join(_GWCD4I_BASE, "sceptre_input")
    hvg = [l.strip() for l in open(_GWCD4I_HVG) if l.strip()]
    hvg_pos = {g: i for i, g in enumerate(hvg)}

    resp_blocks, cell_ids, guides, targets = [], [], [], []
    depth, detected = [], []
    funnel_raw = funnel_qc = funnel_single = 0

    for donor in _GWCD4I_DONORS:
        path = os.path.join(_GWCD4I_BASE, donor, f"{donor}.assigned_guide.h5ad")
        keep_qc = np.load(os.path.join(_GWCD4I_BASE, "hvg_work", f"keep_{donor}.npy"))
        f = h5py.File(path, "r")
        gene_name = _h5_str(f["var"]["gene_name"])
        # HVG columns in the ORDER of the hvg list (response_ids order)
        first_col = {}
        for j, g in enumerate(gene_name):
            first_col.setdefault(g, j)
        missing = [g for g in hvg if g not in first_col]
        if missing:
            raise ValueError(f"{donor}: {len(missing)} HVG genes not in var (e.g. {missing[:3]})")
        hvg_cols = np.array([first_col[g] for g in hvg])

        gg = _h5_str(f["obs"]["guide_group"])
        gt = _h5_str(f["obs"]["guide_type"])
        pg = _h5_str(f["obs"]["perturbed_gene_name"])
        gid = _h5_str(f["obs"]["guide_id"])
        tot = f["obs"]["total_counts"][:].astype(np.float64)
        ngene = f["obs"]["n_genes_by_counts"][:].astype(np.float64)

        single = (gg == _GWCD4I_SINGLE)
        keep = keep_qc & single                        # QC ∩ single-sgRNA
        funnel_raw += int(keep_qc.shape[0])
        funnel_qc += int(keep_qc.sum())
        funnel_single += int(keep.sum())

        resp, loc = _gwcd4i_read_hvg_rows(f, keep, hvg_cols)
        resp_blocks.append(resp)
        for i in loc:
            cell_ids.append(f"{donor.split('_')[0]}:{gid[i]}:{i}")   # donor -> batch
            guides.append(gid[i])
            targets.append(NON_TARGETING if gt[i] == "non-targeting" else pg[i])
        depth.append(tot[loc]); detected.append(ngene[loc])
        print(f"    {donor}: QC {int(keep_qc.sum()):,} -> single-guide {int(keep.sum()):,}", flush=True)
        f.close()

    resp = vstack(resp_blocks).tocsr()
    r = dict(
        cell_keep=np.ones(resp.shape[0], dtype=bool),
        depth=np.concatenate(depth), detected=np.concatenate(detected),
        cell_ids=cell_ids, guides=guides, targets=targets,
        funnel=[("raw", funnel_raw),
                ("precomputed_qc", funnel_qc),
                ("single_sgRNA", funnel_single)],
    )
    print(f"  assembled {resp.shape[0]:,} single-guide cells x {resp.shape[1]} HVG genes", flush=True)
    if not write:
        return dict(hvg=hvg, resp=resp, **r)
    _write_inputs("GWCD4i", outdir, r, resp, hvg, p_mito_threshold_for("GWCD4i"))
    return r


def adapter_shards(dataset):
    """Fallback source for ordinary datasets: one 'shard' = the whole adapter."""
    ao = A.REGISTRY[dataset]()
    target_of = dict(zip(ao.grna_ids, ao.grna_target))
    gc = ao.grna_counts.tocsr()
    guide_idx = gc.indices[gc.indptr[:-1]]          # single-guide -> one per cell
    guides = [ao.grna_ids[i] for i in guide_idx]
    targets = [target_of[g] for g in guides]
    yield (ao.response_counts.tocsr(), list(map(str, ao.cell_ids)), guides, targets,
           list(map(str, ao.gene_symbols)))


def seurat_hvg_from_moments(mean, var, n_top_genes=N_TOP_HVG, n_bins=HVG_N_BINS):
    """Reproduce scanpy's flavor='seurat' selection from per-gene mean & variance."""
    mean = np.asarray(mean, dtype=np.float64).copy()
    var = np.asarray(var, dtype=np.float64)
    mean[mean == 0] = 1e-12
    dispersion = var / mean
    dispersion[dispersion == 0] = np.nan
    dispersion = np.log(dispersion)
    mean = np.log1p(mean)

    df = pd.DataFrame({"means": mean, "dispersions": dispersion})
    df["mean_bin"] = pd.cut(df["means"], bins=n_bins)
    grouped = df.groupby("mean_bin", observed=True)["dispersions"]
    disp_mean_bin = grouped.mean()
    disp_std_bin = grouped.std(ddof=1)
    # bins holding a single gene have undefined std -> scanpy centres them at 0
    one_gene = disp_std_bin.isnull()
    disp_std_bin[one_gene.values] = disp_mean_bin[one_gene.values].values
    disp_mean_bin[one_gene.values] = 0

    bins = df["mean_bin"].values
    norm = ((df["dispersions"].values - disp_mean_bin[bins].values)
            / disp_std_bin[bins].values)
    norm[np.isnan(norm)] = 0.0
    cut = np.sort(norm)[::-1][n_top_genes - 1]
    return norm >= cut, norm


def _pass1(shard_iter):
    """Per-gene nnz and per-cell totals over ALL genes (cheap CSR row/col sums)."""
    gene_nnz = None
    tot_all, nnz_all, mt_all = [], [], []
    cell_ids, guides, targets = [], [], []
    symbols = mt_mask = None
    offset = 0

    for X, c_ids, g_ids, t_ids, syms in shard_iter:
        if symbols is None:
            symbols = np.asarray(syms, dtype=str)
            gene_nnz = np.zeros(len(symbols), dtype=np.int64)
            mt_mask = np.asarray(pd.Index(symbols).str.match(r"(?i)^MT-"))
        X = X.tocsr()
        gene_nnz += np.asarray((X > 0).sum(axis=0)).ravel()
        tot_all.append(np.asarray(X.sum(axis=1)).ravel())
        nnz_all.append(np.asarray((X > 0).sum(axis=1)).ravel())
        mt_all.append(np.asarray(X[:, mt_mask].sum(axis=1)).ravel()
                      if mt_mask.any() else np.zeros(X.shape[0]))
        cell_ids.extend(c_ids); guides.extend(g_ids); targets.extend(t_ids)
        offset += X.shape[0]
        print(f"    [pass1] +{X.shape[0]} cells (total {offset})", flush=True)

    return dict(
        gene_nnz=gene_nnz, symbols=symbols,
        tot_all=np.concatenate(tot_all), nnz_all=np.concatenate(nnz_all),
        mt_all=np.concatenate(mt_all),
        cell_ids=cell_ids, guides=guides, targets=targets, n_cells=offset,
    )


def _pass_dropped(shard_iter, drop_cols, mt_mask):
    """Per-cell sums over the genes filter_genes removes."""
    d_tot, d_nnz, d_mt = [], [], []
    mt_drop = np.intersect1d(drop_cols, np.where(mt_mask)[0])
    for X, _, _, _, _ in shard_iter:
        X = X.tocsr()
        sub = X[:, drop_cols]
        d_tot.append(np.asarray(sub.sum(axis=1)).ravel())
        d_nnz.append(np.asarray((sub > 0).sum(axis=1)).ravel())
        d_mt.append(np.asarray(X[:, mt_drop].sum(axis=1)).ravel()
                    if len(mt_drop) else np.zeros(X.shape[0]))
    return (np.concatenate(d_tot), np.concatenate(d_nnz), np.concatenate(d_mt))


def _pass2(shard_iter, cell_keep, gene_keep, cell_totals):
    """Per-gene mean and variance of normalized values over the surviving cells and genes."""
    n_genes = int(gene_keep.sum())
    gsum = np.zeros(n_genes, dtype=np.float64)
    gsumsq = np.zeros(n_genes, dtype=np.float64)
    gcols = np.where(gene_keep)[0]
    offset = 0
    n_used = 0

    for X, c_ids, _, _, _ in shard_iter:
        X = X.tocsr()
        n = X.shape[0]
        sel = cell_keep[offset:offset + n]
        if sel.any():
            sub = X[sel][:, gcols].tocsr().astype(np.float64)
            tot = cell_totals[offset:offset + n][sel]
            scale = np.divide(1e4, tot, out=np.zeros_like(tot, dtype=np.float64),
                              where=tot > 0)
            sub = sub.multiply(scale[:, None]).tocsr()      # normalize_total(1e4)
            gsum += np.asarray(sub.sum(axis=0)).ravel()
            gsumsq += np.asarray(sub.multiply(sub).sum(axis=0)).ravel()
            n_used += int(sel.sum())
        offset += n
        print(f"    [pass2] {n_used} cells accumulated", flush=True)

    mean = gsum / n_used
    var = (gsumsq / n_used - mean ** 2) * (n_used / (n_used - 1))   # ddof=1
    return mean, var, n_used


def _pass3(shard_iter, cell_keep, resp_cols):
    """Materialise ONLY the response (HVG) columns for the surviving cells."""
    blocks = []
    offset = 0
    for X, _, _, _, _ in shard_iter:
        X = X.tocsr()
        n = X.shape[0]
        sel = cell_keep[offset:offset + n]
        if sel.any():
            blocks.append(X[sel][:, resp_cols].tocsr())
        offset += n
    return vstack(blocks).tocsr()


# ───────────────────────────────────────────────────────────────────────────
def build(dataset, shard_factory, outdir=None, write=True):
    """Run the three passes and (optionally) write sceptre_input/."""
    outdir = outdir or os.path.join(DATA_DIR, dataset, "sceptre_input")
    p_mito_thresh = p_mito_threshold_for(dataset)

    print("  [pass 1/3] gene nnz + per-cell depth/mito ...", flush=True)
    s1 = _pass1(shard_factory())
    symbols = s1["symbols"]
    n_cells = s1["n_cells"]
    funnel = [("raw", n_cells)]

    # duplicated symbols are dropped outright (mirrors hvg_adata_from_adapter)
    dup = np.asarray(pd.Index(symbols).duplicated(keep=False))
    gene_keep = (~dup) & (s1["gene_nnz"] >= MIN_CELLS_PER_GENE)

    # exact correction for every gene filter_genes/dedup removes
    tot = s1["tot_all"].astype(np.float64)
    nnz = s1["nnz_all"].astype(np.float64)
    mt = s1["mt_all"].astype(np.float64)
    mt_mask = np.asarray(pd.Index(symbols).str.match(r"(?i)^MT-"))
    drop_cols = np.where(~gene_keep)[0]
    if len(drop_cols):
        print(f"  [pass 1b] subtracting {len(drop_cols)} filtered genes ...", flush=True)
        d_tot, d_nnz, d_mt = _pass_dropped(shard_factory(), drop_cols, mt_mask)
        tot = tot - d_tot
        nnz = nnz - d_nnz
        mt = mt - d_mt

    cell_keep = nnz >= MIN_GENES_PER_CELL
    funnel.append(("filter_cells_min_genes_200", int(cell_keep.sum())))

    if mt_mask.any():
        p_mito = np.divide(mt, tot, out=np.zeros_like(mt), where=tot > 0)
        cell_keep &= (p_mito <= p_mito_thresh)
    funnel.append((f"p_mito_le_{p_mito_thresh}", int(cell_keep.sum())))

    # depth clip: build BOTH masks before applying either (sceptre-style union)
    idx = np.where(cell_keep)[0]
    clip = np.ones(len(idx), dtype=bool)
    for v in (tot[idx], nnz[idx]):
        lo, hi = np.quantile(v, DEPTH_QUANTILE_RANGE)
        clip &= (v >= lo) & (v <= hi)
    cell_keep[idx[~clip]] = False
    funnel.append((f"depth_quantile_clip_{DEPTH_QUANTILE_RANGE[0]}_{DEPTH_QUANTILE_RANGE[1]}",
                   int(cell_keep.sum())))
    print(f"    surviving cells: {int(cell_keep.sum())} / {n_cells}", flush=True)

    print("  [pass 2/3] per-gene mean/var of normalised counts ...", flush=True)
    mean, var, n_used = _pass2(shard_factory(), cell_keep, gene_keep, tot)
    hv, _ = seurat_hvg_from_moments(mean, var)
    kept_symbols = symbols[gene_keep]
    hvg = [str(g) for g in kept_symbols[hv]]

    targets_all = {t for t in s1["targets"] if t != NON_TARGETING}
    if len(targets_all) <= MAX_FORCE_TARGETS:                 # GEARS-style force-include
        forced = np.isin(kept_symbols, list(targets_all))
        hv = hv | forced
        hvg = [str(g) for g in kept_symbols[hv]]
    print(f"    HVG genes: {len(hvg)}  (targets={len(targets_all)}, "
          f"force_include={len(targets_all) <= MAX_FORCE_TARGETS})", flush=True)

    result = dict(hvg=hvg, cell_keep=cell_keep, funnel=funnel,
                  symbols=symbols, gene_keep=gene_keep,
                  cell_ids=s1["cell_ids"], guides=s1["guides"], targets=s1["targets"],
                  depth=tot, detected=nnz, n_cells=n_cells)
    if not write:
        return result

    print("  [pass 3/3] materialising HVG response matrix ...", flush=True)
    resp_cols = np.where(gene_keep)[0][hv]
    resp = _pass3(shard_factory(), cell_keep, resp_cols)
    _write_inputs(dataset, outdir, result, resp, hvg, p_mito_thresh)
    return result


def _write_inputs(dataset, outdir, r, resp, hvg, p_mito_thresh):
    """Write the same sceptre_input/ layout export.write_sceptre_input produces."""
    os.makedirs(outdir, exist_ok=True)
    keep_idx = np.where(r["cell_keep"])[0]

    # drop cells with zero counts across the response genes (log() would be -Inf)
    nz = np.asarray((resp > 0).sum(axis=1)).ravel() > 0
    if (~nz).any():
        print(f"    dropping {int((~nz).sum())} cells with zero response-gene counts")
    resp = resp[nz]
    keep_idx = keep_idx[nz]

    cell_ids = [r["cell_ids"][i] for i in keep_idx]
    guides = [r["guides"][i] for i in keep_idx]
    targets = [r["targets"][i] for i in keep_idx]

    grna_ids = sorted(set(r["guides"]))
    col = {g: i for i, g in enumerate(grna_ids)}
    target_of = {}
    for g, t in zip(r["guides"], r["targets"]):
        target_of[g] = t
    grna_mat = csr_matrix(
        (np.ones(len(guides), dtype=int),
         (np.arange(len(guides)), np.array([col[g] for g in guides]))),
        shape=(len(cell_ids), len(grna_ids)))

    hvg_set = set(hvg)
    counts = pd.Series(targets).value_counts()
    regulators = sorted(t for t, n in counts.items()
                        if t != NON_TARGETING and t in hvg_set and n >= MIN_CELLS)
    if not regulators:
        print(f"  [skip] {dataset}: no testable regulators")
        return False

    cov = pd.DataFrame({
        "response_depth_user": r["depth"][keep_idx],
        "detected_genes_user": r["detected"][keep_idx],
    })
    batches = [c.split(":")[0] if ":" in c else "b0" for c in cell_ids]
    n_batches = len(set(batches))
    if n_batches > 1:
        cov["batch"] = batches
    cov.to_csv(os.path.join(outdir, "cell_covariates.csv"), index=False)

    mmwrite(os.path.join(outdir, "response_matrix.mtx"), resp.T.tocoo(), field="integer")
    mmwrite(os.path.join(outdir, "grna_matrix.mtx"), grna_mat.T.tocoo(), field="integer")
    pd.Series(hvg).to_csv(os.path.join(outdir, "response_ids.txt"), index=False, header=False)
    pd.Series(grna_ids).to_csv(os.path.join(outdir, "grna_ids.txt"), index=False, header=False)
    pd.Series(cell_ids).to_csv(os.path.join(outdir, "cell_ids.txt"), index=False, header=False)
    pd.DataFrame({"grna_id": grna_ids,
                  "grna_target": [target_of[g] for g in grna_ids]}).to_csv(
        os.path.join(outdir, "grna_target_data_frame.csv"), index=False)
    pd.DataFrame([(x, y) for x in regulators for y in hvg],
                 columns=["grna_target", "response_id"]).to_csv(
        os.path.join(outdir, "discovery_pairs.csv"), index=False)
    pd.DataFrame(list(r["funnel"]) + [("nonzero_response_genes", len(cell_ids))],
                 columns=["stage", "n_cells"]).to_csv(
        os.path.join(outdir, "qc_funnel.csv"), index=False)
    n_nt = sum(1 for g in grna_ids if target_of[g] == NON_TARGETING)
    with open(os.path.join(outdir, "metadata.json"), "w") as f:
        json.dump({"dataset": dataset, "moi": "low", "n_cells": len(cell_ids),
                   "n_responses": len(hvg), "n_regulators": len(regulators),
                   "n_grnas": len(grna_ids), "n_nt_grnas": n_nt,
                   "has_nt": n_nt > 0, "n_batches": n_batches}, f, indent=2)
    print(f"  exported -> {outdir}")
    print(f"    cells={len(cell_ids)}  responses={len(hvg)}  regulators={len(regulators)}  "
          f"grnas={len(grna_ids)} (NT={n_nt})")
    print(f"    discovery pairs={len(regulators) * len(hvg):,}")
    return True


# ───────────────────────────────────────────────────────────────────────────
def validate(dataset):
    """Assert the streaming universe == the standard in-memory universe."""
    from export import hvg_adata_from_adapter

    print(f"=== validating streaming vs standard path on {dataset} ===")
    print("[standard] building in memory ...")
    ao = A.REGISTRY[dataset]()
    ad = hvg_adata_from_adapter(ao, dataset)
    std_hvg = [str(g) for g in ad.var_names[ad.var["highly_variable"].to_numpy()]]
    std_cells = [str(c) for c in ad.obs_names]
    std_funnel = list(ad.uns["qc_funnel"])

    print("[streaming] 2-pass ...")
    r = build(dataset, lambda: adapter_shards(dataset), write=False)
    st_cells = [r["cell_ids"][i] for i in np.where(r["cell_keep"])[0]]

    ok = True
    def check(name, a, b):
        nonlocal ok
        same = a == b
        ok &= same
        print(f"  {'OK ' if same else 'FAIL'}  {name}: {'identical' if same else 'DIFFER'}")
        if not same:
            if isinstance(a, list) and isinstance(b, list):
                sa, sb = set(a), set(b)
                print(f"        n_std={len(a)} n_stream={len(b)} "
                      f"only_std={len(sa - sb)} only_stream={len(sb - sa)}")
            else:
                print(f"        std={a}\n        stream={b}")

    check("QC funnel", [tuple(x) for x in std_funnel], [tuple(x) for x in r["funnel"]])
    check("surviving cells", sorted(std_cells), sorted(st_cells))
    check("HVG set", sorted(std_hvg), sorted(r["hvg"]))
    print("=== RESULT:", "PASS" if ok else "FAIL", "===")
    return ok


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset")
    ap.add_argument("--validate")
    ap.add_argument("--donors", help="GWCD4i only: comma list, e.g. D1_Rest (subset donors)")
    ap.add_argument("--outdir", help="override output sceptre_input dir (e.g. per-donor diagnostics)")
    a = ap.parse_args()
    if a.validate:
        sys.exit(0 if validate(a.validate) else 1)
    if not a.dataset:
        ap.error("give --dataset or --validate")
    if a.dataset == "GWCD4i":
        if a.donors:
            globals()["_GWCD4I_DONORS"] = a.donors.split(",")
        build_gwcd4i(outdir=a.outdir)
    elif a.dataset in SHARD_SOURCES:
        build(a.dataset, SHARD_SOURCES[a.dataset])
    else:
        ap.error(f"no streaming shard source for {a.dataset}; "
                 f"have {sorted(SHARD_SOURCES) + ['GWCD4i']}")
