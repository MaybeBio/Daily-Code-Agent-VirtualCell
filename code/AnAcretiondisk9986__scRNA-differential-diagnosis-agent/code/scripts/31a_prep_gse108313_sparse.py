"""
31a_prep_gse108313_sparse.py
Streams GSM2895282_Hashtag-RNA.umi.txt.gz (40,899 mixed human+mouse genes x 50,000 barcodes)
and GSM2895283_Hashtag-HTO-count.csv.gz (8 PBMC hashtags BatchA..BatchH) in low memory,
filters strictly to real human PBMC droplets (human_umi_frac >= 0.90, human_umi >= 500,
human_genes >= 200, present in HTO with HTO_total >= 10), and writes a clean sparse
MatrixMarket bundle in D:/探索/data/Real_Doublets_GEO/GSE108313_human_sparse/.
"""
import gzip
import os
import time
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

RAW = r"D:\探索\data\Real_Doublets_GEO"
OUT = os.path.join(RAW, "GSE108313_human_sparse")
os.makedirs(OUT, exist_ok=True)

t0 = time.time()
# 1) Load HTO matrix (8 real hashtag rows: BatchA..BatchH)
hto_path = os.path.join(RAW, "GSM2895283_Hashtag-HTO-count.csv.gz")
with gzip.open(hto_path, "rt") as f:
    hto_df = pd.read_csv(f, index_col=0)
hto_batches = [r for r in hto_df.index if r.startswith("Batch")]
hto_8 = hto_df.loc[hto_batches]
hto_totals = hto_8.sum(axis=0)
hto_valid_bcs = set(hto_8.columns[hto_totals >= 10])
print(f"HTO batches ({len(hto_batches)}): {hto_batches}")
print(f"HTO total barcodes: {hto_8.shape[1]:,} | HTO>=10 barcodes: {len(hto_valid_bcs):,}", flush=True)

# 2) Pass 1: Stream RNA file to compute per-barcode human vs mouse UMIs & detected human genes
rna_path = os.path.join(RAW, "GSM2895282_Hashtag-RNA.umi.txt.gz")
with gzip.open(rna_path, "rt") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    barcodes = [c.strip('"') for c in hdr[1:]]
    n_bcs = len(barcodes)
    # Index of barcodes that are in hto_valid_bcs
    in_hto = np.array([b in hto_valid_bcs for b in barcodes], dtype=bool)
    keep_cols = np.where(in_hto)[0]
    n_keep = len(keep_cols)
    print(f"RNA barcodes: {n_bcs:,} | Joint with HTO>=10: {n_keep:,}", flush=True)

    hum_umi = np.zeros(n_keep, dtype=np.int64)
    mus_umi = np.zeros(n_keep, dtype=np.int64)
    hum_genes = np.zeros(n_keep, dtype=np.int32)

    human_gene_names = []
    human_rows_i = []
    human_cols_j = []
    human_vals = []

    n_rows = 0
    for line in f:
        n_rows += 1
        parts = line.rstrip("\n").split("\t")
        g = parts[0].strip('"')
        # Identify human gene: ALL-CAPS with at least one letter (and not starting with 'mt-'/'n-R5s')
        is_human = (g == g.upper()) and any(ch.isalpha() for ch in g)
        # Fast numeric parse only on keep_cols
        arr = np.fromiter((int(parts[idx + 1]) for idx in keep_cols), dtype=np.int32, count=n_keep)
        if is_human:
            nz = np.nonzero(arr)[0]
            if len(nz) > 0:
                hum_umi[nz] += arr[nz]
                hum_genes[nz] += 1
                g_idx = len(human_gene_names)
                human_gene_names.append(g)
                human_rows_i.append(np.full(len(nz), g_idx, dtype=np.int32))
                human_cols_j.append(nz.astype(np.int32))
                human_vals.append(arr[nz])
        else:
            nz = np.nonzero(arr)[0]
            if len(nz) > 0:
                mus_umi[nz] += arr[nz]
        if n_rows % 10000 == 0:
            print(f"  Parsed {n_rows:,} genes ({time.time()-t0:.1f}s)...", flush=True)

print(f"Finished streaming {n_rows:,} rows in {time.time()-t0:.1f}s | Expressed human genes: {len(human_gene_names):,}")

tot_umi = hum_umi + mus_umi
hum_frac = np.where(tot_umi > 0, hum_umi / tot_umi, 0.0)

for u_thr in [200, 300, 500, 1000]:
    n_pass = int(((hum_umi >= u_thr) & (hum_genes >= 200) & (hum_frac >= 0.90)).sum())
    print(f"  Filter human_umi>={u_thr}, human_genes>=200, human_frac>=0.90 -> {n_pass:,} cells")

# Standard Stoeckius et al. / Seurat Cell Hashing PBMC filter:
# Keep clean human PBMC cells with >= 500 human UMIs, >= 200 human genes, >= 90% human transcripts
cell_mask = (hum_umi >= 500) & (hum_genes >= 200) & (hum_frac >= 0.90)
sel_sub_idx = np.where(cell_mask)[0]
sel_bcs = [barcodes[keep_cols[i]] for i in sel_sub_idx]
print(f"Selected clean human PBMC cells: {len(sel_bcs):,}")
print(f"  Median human UMIs: {int(np.median(hum_umi[cell_mask])):,} | Median human genes: {int(np.median(hum_genes[cell_mask])):,} | Min human frac: {hum_frac[cell_mask].min():.4f}")

# Build sparse matrix (genes x selected cells)
rows_all = np.concatenate(human_rows_i)
cols_all = np.concatenate(human_cols_j)
vals_all = np.concatenate(human_vals)
mat_full = sp.csc_matrix((vals_all, (rows_all, cols_all)), shape=(len(human_gene_names), n_keep))
mat_sel = mat_full[:, sel_sub_idx].tocsc()

# Drop genes with 0 counts in selected cells
g_keep = np.asarray(mat_sel.sum(axis=1)).ravel() > 0
mat_sel = mat_sel[g_keep, :]
genes_sel = [human_gene_names[i] for i in np.where(g_keep)[0]]
print(f"Final sparse human PBMC matrix: {mat_sel.shape[0]:,} genes x {mat_sel.shape[1]:,} cells (nnz={mat_sel.nnz:,})")

# Write sparse MatrixMarket + genes + barcodes + matched 8-batch HTO CSV
with open(os.path.join(OUT, "matrix.mtx"), "wb") as mf:
    scipy.io.mmwrite(mf, mat_sel)
with open(os.path.join(OUT, "genes.tsv"), "w", encoding="utf-8") as gf:
    for g in genes_sel:
        gf.write(g + "\n")
with open(os.path.join(OUT, "barcodes.tsv"), "w", encoding="utf-8") as bf:
    for b in sel_bcs:
        bf.write(b + "\n")
hto_sel = hto_8[sel_bcs]
hto_sel.to_csv(os.path.join(OUT, "hto_8batches.csv"))

# Also save QC summary
qc_df = pd.DataFrame({
    "barcode": sel_bcs,
    "human_umi": hum_umi[cell_mask],
    "mouse_umi": mus_umi[cell_mask],
    "human_genes": hum_genes[cell_mask],
    "human_frac": np.round(hum_frac[cell_mask], 4),
    "hto_total": hto_sel.sum(axis=0).values,
})
qc_df.to_csv(os.path.join(OUT, "cell_qc.csv"), index=False)
print(f"Saved clean GSE108313 sparse bundle to {OUT} in {time.time()-t0:.1f}s!")
