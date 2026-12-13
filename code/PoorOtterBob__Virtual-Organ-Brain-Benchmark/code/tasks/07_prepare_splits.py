"""Create locked, zero-leakage Table 5 (Unified Cell x Gene Extrapolation) splits & non-FM baselines on H20.
Covers:
  5A: Column Extrapolation (Cross-Platform BGI Panel -> Whole Transcriptome)
  5B: Column Extrapolation (MERFISH+ 5-Fold Leave-Gene-Out + Spatial Moran's I)
  5C-i: Row Extrapolation (MERFISH+ 30% Random Spatial Cell Super-Resolution)
  5C-ii: Row Extrapolation (MERFISH+ Out-to-In Center Patch Masking, R=150 um)
  5D: Joint Row x Column Extrapolation (MERFISH+ 30% Cell Dropout + 20% Gene Holdout)
"""
import json, os, time
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial import cKDTree
from sklearn.decomposition import PCA
from sklearn.metrics import f1_score
from sklearn.neighbors import NearestNeighbors

OUT = "/data2/brainwm/bench_final/new_fm/table5"
MER = "/data2/brainwm/berackey/eval_pool/merfish_with_xy"
BGI = "/data/brainwm/bgi_ood/eval/bgi_H20241213_v3"
REF = "/data2/brainwm/hm_1m_ref"
GENES_PQ = "/data/brainwm/BrainWM-Training-Benchmark/assets/human_v3_genes.parquet"
N_GENES = 65918

def load_csr_rows(root, rows, log_cp10k=True):
    rp = np.load(f"{root}/row_ptr.npy", mmap_mode="r")
    gi = np.load(f"{root}/gene_index.npy", mmap_mode="r")
    va = np.load(f"{root}/values.npy", mmap_mode="r")
    indptr = np.zeros(len(rows) + 1, dtype=np.int64)
    cols_l, vals_l = [], []
    for k, r in enumerate(rows):
        a, b = int(rp[r]), int(rp[r + 1])
        c = np.asarray(gi[a:b], dtype=np.int32)
        v = np.asarray(va[a:b], dtype=np.float32)
        if log_cp10k and len(v) > 0:
            s = float(v.sum())
            if s > 0:
                v = np.log1p(v * (10000.0 / s))
        cols_l.append(c); vals_l.append(v)
        indptr[k + 1] = indptr[k] + len(c)
    cols = np.concatenate(cols_l) if cols_l else np.empty(0, np.int32)
    vals = np.concatenate(vals_l) if vals_l else np.empty(0, np.float32)
    return sparse.csr_matrix((vals, cols, indptr), shape=(len(rows), N_GENES))

def eval_matrix_metrics(pred, true):
    """pred, true: (N, G) float32 in log1p(CP10K) space."""
    # Per-cell Pearson & Cosine
    pc = pred - pred.mean(axis=1, keepdims=True)
    tc = true - true.mean(axis=1, keepdims=True)
    num = (pc * tc).sum(axis=1)
    den = np.sqrt((pc ** 2).sum(axis=1) * (tc ** 2).sum(axis=1))
    valid_c = den > 1e-8
    cell_r = float(np.median(num[valid_c] / den[valid_c])) if valid_c.any() else 0.0

    p_norm = np.linalg.norm(pred, axis=1)
    t_norm = np.linalg.norm(true, axis=1)
    vc = (p_norm > 1e-8) & (t_norm > 1e-8)
    cell_cos = float(np.median((pred[vc] * true[vc]).sum(axis=1) / (p_norm[vc] * t_norm[vc]))) if vc.any() else 0.0

    # Per-gene Pearson (genes with std > 1e-6 and detected in >= 5% cells)
    det = (true > 0).mean(axis=0) >= 0.05
    pg = pred[:, det] - pred[:, det].mean(axis=0, keepdims=True)
    tg = true[:, det] - true[:, det].mean(axis=0, keepdims=True)
    gnum = (pg * tg).sum(axis=0)
    gden = np.sqrt((pg ** 2).sum(axis=0) * (tg ** 2).sum(axis=0))
    vg = gden > 1e-8
    gene_r = float(np.median(gnum[vg] / gden[vg])) if vg.any() else 0.0

    # Global Pearson & MSE
    pf, tf = pred.ravel(), true.ravel()
    pm, tm = pf.mean(), tf.mean()
    glob_r = float(((pf - pm) * (tf - tm)).sum() / max(np.sqrt(((pf - pm) ** 2).sum() * ((tf - tm) ** 2).sum()), 1e-8))
    mse = float(np.mean((pred - true) ** 2))
    nz = true > 0
    mse_nz = float(np.mean((pred[nz] - true[nz]) ** 2)) if nz.any() else 0.0
    return {
        "cell_pearson_med": round(cell_r, 4),
        "gene_pearson_med": round(gene_r, 4),
        "global_pearson": round(glob_r, 4),
        "cell_cosine_med": round(cell_cos, 4),
        "mse": round(mse, 4),
        "mse_nonzero": round(mse_nz, 4),
    }

def stratified_sample(labels, n_total, rng):
    uniq, cnts = np.unique(labels, return_counts=True)
    idx_all = []
    for u, c in zip(uniq, cnts):
        k = max(1, int(round(n_total * c / len(labels))))
        pool = np.flatnonzero(labels == u)
        idx_all.append(rng.choice(pool, size=min(k, len(pool)), replace=False))
    idx = np.sort(np.concatenate(idx_all))
    if len(idx) > n_total:
        idx = np.sort(rng.choice(idx, size=n_total, replace=False))
    return idx

def main():
    t0 = time.time()
    rng = np.random.default_rng(42)
    results = {}

    # 1. Identify exact MERFISH+ panel genes (673 genes)
    mer_pptr = np.load(f"{MER}/panel_gene_ptr.npy")
    mer_pidx = np.load(f"{MER}/panel_gene_index.npy")
    mer_panel_genes = np.sort(np.unique(mer_pidx[mer_pptr[0]:mer_pptr[1]]))
    print(f"[Panel] MERFISH+ panel genes: {len(mer_panel_genes)}", flush=True)

    # Load 20k whole-transcriptome reference cells from hm_1m_ref
    ref_pptr = np.load(f"{REF}/panel_gene_ptr.npy")
    ref_pid = np.load(f"{REF}/panel_id.npy")
    ref_psizes = np.diff(ref_pptr)
    wt_ref_pool = np.flatnonzero(ref_psizes[ref_pid] >= 10000)
    ref_wt_rows = np.sort(rng.choice(wt_ref_pool, size=min(20000, len(wt_ref_pool)), replace=False))
    X_ref_wt = load_csr_rows(REF, ref_wt_rows, log_cp10k=True)
    print(f"[Ref] Loaded {X_ref_wt.shape[0]} WT brain reference cells in {time.time()-t0:.1f}s", flush=True)

    # ============================================================
    # TASK 5A: Column Extrapolation — BGI Panel (673) -> Whole Transcriptome
    # ============================================================
    bgi_batch = np.load(f"{BGI}/integration_batch.npy")
    bgi_rows = stratified_sample(bgi_batch, 10000, rng)
    X_bgi_raw = load_csr_rows(BGI, bgi_rows, log_cp10k=False)
    # Full-transcriptome log1p(CP10K) target
    bgi_tot = np.asarray(X_bgi_raw.sum(axis=1)).ravel().astype(np.float32)
    # Visible genes = MERFISH+ panel genes present in BGI; target genes = non-panel BGI genes detected in >=5% cells
    bgi_det = np.asarray((X_bgi_raw > 0).mean(axis=0)).ravel()
    in_panel = np.zeros(N_GENES, dtype=bool)
    in_panel[mer_panel_genes] = True
    target_genes_5a = np.flatnonzero((~in_panel) & (bgi_det >= 0.05))
    # Cap at top 3000 most variable/expressed target genes? Keep ALL >=5% detected (~5000-8000) for zero cherry-picking!
    vis_genes_5a = mer_panel_genes[bgi_det[mer_panel_genes] > 0]
    print(f"[5A BGI Panel->WT] n_cells={len(bgi_rows)}, vis={len(vis_genes_5a)}, target(>5% det)={len(target_genes_5a)}", flush=True)

    # True full-transcriptome log1p(CP10K) on target genes
    X_bgi_log = X_bgi_raw.copy()
    scale_bgi = np.where(bgi_tot > 0, 10000.0 / np.maximum(bgi_tot, 1e-12), 0.0).astype(np.float32)
    X_bgi_log.data = np.log1p(X_bgi_log.data * np.repeat(scale_bgi, np.diff(X_bgi_log.indptr)))
    Y_true_5a = X_bgi_log[:, target_genes_5a].toarray().astype(np.float32)

    # Panel-renormalized input (exact visible view!)
    X_bgi_vis_raw = X_bgi_raw[:, vis_genes_5a].toarray().astype(np.float32)
    vis_tot = np.maximum(X_bgi_vis_raw.sum(axis=1, keepdims=True), 1e-12)
    X_bgi_vis_log = np.log1p(X_bgi_vis_raw / vis_tot * 10000.0).astype(np.float32)

    # Baseline 5A-1: Reference Gene Mean
    ref_mean_5a = np.asarray(X_ref_wt[:, target_genes_5a].mean(axis=0)).ravel().astype(np.float32)
    pred_mean_5a = np.broadcast_to(ref_mean_5a, Y_true_5a.shape)
    res_5a = {"Gene mean (brain ref)": eval_matrix_metrics(pred_mean_5a, Y_true_5a)}

    # Baseline 5A-2: kNN (panel, k=15) on brain WT reference
    R_vis_raw = np.expm1(X_ref_wt[:, vis_genes_5a].toarray().astype(np.float32))
    R_vis_log = np.log1p(R_vis_raw / np.maximum(R_vis_raw.sum(axis=1, keepdims=True), 1e-12) * 10000.0)
    pca5a = PCA(n_components=50, random_state=42).fit(R_vis_log)
    nbrs5a = NearestNeighbors(n_neighbors=15, n_jobs=-1).fit(pca5a.transform(R_vis_log)).kneighbors(pca5a.transform(X_bgi_vis_log), return_distance=False)
    R_tgt_5a = X_ref_wt[:, target_genes_5a].toarray().astype(np.float32)
    pred_knn_5a = np.empty_like(Y_true_5a)
    for i in range(len(bgi_rows)):
        pred_knn_5a[i] = R_tgt_5a[nbrs5a[i]].mean(axis=0)
    res_5a["kNN (panel, k=15)"] = eval_matrix_metrics(pred_knn_5a, Y_true_5a)
    results["5A_bgi_panel_to_wt"] = res_5a
    print("  [5A baselines]", res_5a, flush=True)

    np.savez_compressed(
        f"{OUT}/split_5a_bgi_panel.npz",
        rows=bgi_rows,
        vis_genes=vis_genes_5a,
        target_genes=target_genes_5a,
        X_vis_raw=X_bgi_vis_raw,
        Y_true_log=Y_true_5a,
    )

    # ============================================================
    # TASK 5B: Column Extrapolation — MERFISH+ 5-Fold Leave-Gene-Out
    # ============================================================
    mer_sec = np.load(f"{MER}/integration_batch.npy")
    mer_xy = np.load(f"{MER}/spatial.npy")[:, :2].astype(np.float32)
    mer_ct = np.load(f"{MER}/cell_type.npy")
    mer_rows = stratified_sample(mer_sec, 10000, rng)
    # 5 folds of the 673 MERFISH+ genes
    fold_perm = rng.permutation(len(mer_panel_genes))
    gene_folds = np.zeros(len(mer_panel_genes), dtype=np.int32)
    for f in range(5):
        gene_folds[fold_perm[f::5]] = f

    # Load ALL 240k MERFISH+ on 673 genes (compact: 240k x 673 x 4B = 640 MB!) for exact spatial neighbours
    X_mer_all_raw = load_csr_rows(MER, np.arange(len(mer_sec)), log_cp10k=False)[:, mer_panel_genes].toarray().astype(np.float32)
    mer_all_tot = np.maximum(X_mer_all_raw.sum(axis=1, keepdims=True), 1e-12)
    X_mer_all_log = np.log1p(X_mer_all_raw / mer_all_tot * 10000.0).astype(np.float32)
    Y_true_5b = X_mer_all_log[mer_rows]

    # Spatial k=16 neighbours for mer_rows within their own section (excluding self)
    mer_nb16 = np.full((len(mer_rows), 16), -1, dtype=np.int32)
    mer_nb16_d = np.zeros((len(mer_rows), 16), dtype=np.float32)
    for s in np.unique(mer_sec):
        sec_all = np.flatnonzero(mer_sec == s)
        tree = cKDTree(mer_xy[sec_all])
        q_pos = np.flatnonzero(mer_sec[mer_rows] == s)
        q_glob = mer_rows[q_pos]
        dists, inds = tree.query(mer_xy[q_glob], k=17)
        mer_nb16[q_pos] = sec_all[inds[:, 1:17]]
        mer_nb16_d[q_pos] = dists[:, 1:17]

    # Baselines for 5B
    # 1. Gene mean (scRNA brain ref, renormalized to MERFISH+ panel)
    R_mer_raw = np.expm1(X_ref_wt[:, mer_panel_genes].toarray().astype(np.float32))
    R_mer_log = np.log1p(R_mer_raw / np.maximum(R_mer_raw.sum(axis=1, keepdims=True), 1e-12) * 10000.0)
    pred_mean_5b = np.broadcast_to(R_mer_log.mean(axis=0), Y_true_5b.shape)
    # 2. Spatial neighbour mean (upper-bound oracle that sees hidden genes in neighbours)
    pred_spnb_5b = np.empty_like(Y_true_5b)
    for i in range(len(mer_rows)):
        pred_spnb_5b[i] = X_mer_all_log[mer_nb16[i]].mean(axis=0)
    # 3. kNN (scRNA brain ref, 5-fold leave-gene-out!)
    pred_knn_sc_5b = np.zeros_like(Y_true_5b)
    for f in range(5):
        vis = gene_folds != f
        hid = gene_folds == f
        Qv = np.log1p(X_mer_all_raw[mer_rows][:, vis] / np.maximum(X_mer_all_raw[mer_rows][:, vis].sum(1, keepdims=True), 1e-12) * 10000.0)
        Rv = np.log1p(R_mer_raw[:, vis] / np.maximum(R_mer_raw[:, vis].sum(1, keepdims=True), 1e-12) * 10000.0)
        pca = PCA(n_components=50, random_state=42).fit(Rv)
        nn = NearestNeighbors(n_neighbors=15, n_jobs=-1).fit(pca.transform(Rv)).kneighbors(pca.transform(Qv), return_distance=False)
        for i in range(len(mer_rows)):
            pred_knn_sc_5b[i, hid] = R_mer_log[nn[i]][:, hid].mean(axis=0)

    res_5b = {
        "Gene mean (scRNA ref)": eval_matrix_metrics(pred_mean_5b, Y_true_5b),
        "kNN (scRNA ref, k=15)": eval_matrix_metrics(pred_knn_sc_5b, Y_true_5b),
        "Spatial neighbour mean (oracle*)": eval_matrix_metrics(pred_spnb_5b, Y_true_5b),
    }
    results["5B_mer_5fold_genes"] = res_5b
    print("  [5B baselines]", res_5b, flush=True)

    np.savez_compressed(
        f"{OUT}/split_5b_mer_5fold.npz",
        rows=mer_rows,
        panel_genes=mer_panel_genes,
        gene_folds=gene_folds,
        X_raw=X_mer_all_raw[mer_rows],
        Y_true_log=Y_true_5b,
        nb16=mer_nb16,
        nb16_dist=mer_nb16_d,
    )

    # ============================================================
    # TASK 5C: Row Extrapolation — (i) 30% Random Super-Resolution & (ii) 150 um Center Patch Masking
    # ============================================================
    seen_types = np.unique(np.load(f"{REF}/cell_type.npy"))
    def eval_row_extrap(pred_expr, pred_ct, true_expr, true_ct):
        m = eval_matrix_metrics(pred_expr, true_expr)
        keep = np.isin(true_ct, seen_types)
        m["cell_type_acc"] = round(float((pred_ct[keep] == true_ct[keep]).mean()), 4)
        m["cell_type_macro_f1"] = round(float(f1_score(true_ct[keep], pred_ct[keep], average="macro")), 4)
        return m

    # 5C-i: Hold out 30% of cells per section; evaluate 10,000 held-out target cells using ONLY the 70% observed cells
    drop_mask = rng.random(len(mer_sec)) < 0.30
    obs_mask = ~drop_mask
    hid_pool = np.flatnonzero(drop_mask)
    rows_5c1 = stratified_sample(mer_sec[hid_pool], 10000, rng)
    rows_5c1 = hid_pool[rows_5c1]
    nb16_5c1 = np.full((len(rows_5c1), 16), -1, dtype=np.int32)
    dist16_5c1 = np.zeros((len(rows_5c1), 16), dtype=np.float32)
    for s in np.unique(mer_sec):
        obs_s = np.flatnonzero((mer_sec == s) & obs_mask)
        tree = cKDTree(mer_xy[obs_s])
        qp = np.flatnonzero(mer_sec[rows_5c1] == s)
        dists, inds = tree.query(mer_xy[rows_5c1[qp]], k=16)
        nb16_5c1[qp] = obs_s[inds]
        dist16_5c1[qp] = dists

    Y_true_5c1 = X_mer_all_log[rows_5c1]
    ct_true_5c1 = mer_ct[rows_5c1]
    p_log, p_lin, p_idw = np.empty_like(Y_true_5c1), np.empty_like(Y_true_5c1), np.empty_like(Y_true_5c1)
    ct_maj, ct_idw = np.empty(len(rows_5c1), np.int32), np.empty(len(rows_5c1), np.int32)
    for i in range(len(rows_5c1)):
        nb = nb16_5c1[i]
        w = 1.0 / np.maximum(dist16_5c1[i], 1.0)
        w = w / w.sum()
        prof = X_mer_all_log[nb]
        p_log[i] = prof.mean(axis=0)
        p_lin[i] = np.log1p(np.expm1(prof).mean(axis=0))
        p_idw[i] = (w[:, None] * prof).sum(axis=0)
        ct_maj[i] = np.bincount(mer_ct[nb]).argmax()
        # IDW-weighted vote
        bc = np.bincount(mer_ct[nb], weights=w)
        ct_idw[i] = int(bc.argmax())

    res_5c1 = {
        "Global tissue mean": eval_row_extrap(np.broadcast_to(X_mer_all_log[obs_mask].mean(0), Y_true_5c1.shape), np.full_like(ct_true_5c1, np.bincount(mer_ct[obs_mask]).argmax()), Y_true_5c1, ct_true_5c1),
        "Spatial kNN mean (log, k=16)": eval_row_extrap(p_log, ct_maj, Y_true_5c1, ct_true_5c1),
        "Spatial kNN mean (CP10K, k=16)": eval_row_extrap(p_lin, ct_maj, Y_true_5c1, ct_true_5c1),
        "Spatial IDW (1/d, k=16)": eval_row_extrap(p_idw, ct_idw, Y_true_5c1, ct_true_5c1),
    }
    results["5C1_mer_30pct_superres"] = res_5c1
    print("  [5C-i 30% SuperRes baselines]", res_5c1, flush=True)

    # 5C-ii: Out-to-In Center Patch Masking (R = 250 um circular holes, 8 disjoint patches per section = 48 patches)
    hole_mask = np.zeros(len(mer_sec), dtype=bool)
    patch_centers = []
    R_HOLE = 250.0  # ~6x median 1-NN distance (~40 um) -> ~30-60 cells per circular hole!
    for s in np.unique(mer_sec):
        sec_idx = np.flatnonzero(mer_sec == s)
        xy_s = mer_xy[sec_idx]
        picked = []
        cand = rng.permutation(len(sec_idx))
        for ci in cand:
            if len(picked) >= 8:
                break
            cxy = xy_s[ci]
            if any(np.hypot(cxy[0] - px, cxy[1] - py) < 3.0 * R_HOLE for px, py in picked):
                continue
            d = np.hypot(xy_s[:, 0] - cxy[0], xy_s[:, 1] - cxy[1])
            inside = d <= R_HOLE
            if 20 <= inside.sum() <= 120:
                picked.append((float(cxy[0]), float(cxy[1])))
                hole_mask[sec_idx[inside]] = True
                patch_centers.append((int(s), float(cxy[0]), float(cxy[1]), int(inside.sum())))

    rows_5c2 = np.flatnonzero(hole_mask)
    ext_mask = ~hole_mask
    nb16_5c2 = np.full((len(rows_5c2), 16), -1, dtype=np.int32)
    dist16_5c2 = np.zeros((len(rows_5c2), 16), dtype=np.float32)
    for s in np.unique(mer_sec):
        ext_s = np.flatnonzero((mer_sec == s) & ext_mask)
        tree = cKDTree(mer_xy[ext_s])
        qp = np.flatnonzero(mer_sec[rows_5c2] == s)
        if len(qp) == 0: continue
        dists, inds = tree.query(mer_xy[rows_5c2[qp]], k=16)
        nb16_5c2[qp] = ext_s[inds]
        dist16_5c2[qp] = dists

    Y_true_5c2 = X_mer_all_log[rows_5c2]
    ct_true_5c2 = mer_ct[rows_5c2]
    p2_log, p2_idw = np.empty_like(Y_true_5c2), np.empty_like(Y_true_5c2)
    ct2_maj, ct2_idw = np.empty(len(rows_5c2), np.int32), np.empty(len(rows_5c2), np.int32)
    for i in range(len(rows_5c2)):
        nb = nb16_5c2[i]
        w = 1.0 / np.maximum(dist16_5c2[i], 1.0); w /= w.sum()
        prof = X_mer_all_log[nb]
        p2_log[i] = prof.mean(axis=0)
        p2_idw[i] = (w[:, None] * prof).sum(axis=0)
        ct2_maj[i] = np.bincount(mer_ct[nb]).argmax()
        ct2_idw[i] = int(np.bincount(mer_ct[nb], weights=w).argmax())

    res_5c2 = {
        "n_holes": len(patch_centers),
        "n_interior_cells": int(len(rows_5c2)),
        "Spatial boundary kNN (log, k=16)": eval_row_extrap(p2_log, ct2_maj, Y_true_5c2, ct_true_5c2),
        "Spatial boundary IDW (1/d, k=16)": eval_row_extrap(p2_idw, ct2_idw, Y_true_5c2, ct_true_5c2),
    }
    results["5C2_mer_center_patch_250um"] = res_5c2
    print(f"  [5C-ii Center Patch 250um ({len(patch_centers)} holes, {len(rows_5c2)} cells)]", res_5c2, flush=True)

    # ============================================================
    # TASK 5D: Joint Row x Column Extrapolation (30% Cell Dropout + 20% Gene Fold 0 Holdout)
    # ============================================================
    # Evaluate on rows_5c1 (hidden 30% cells) ONLY on gene_folds == 0 (hidden 20% genes NOT visible even in neighbours!)
    hid_g = (gene_folds == 0)
    vis_g = ~hid_g
    Y_true_5d = Y_true_5c1[:, hid_g]
    # Baseline 5D-1: Spatial neighbour mean CANNOT observe hid_g -> collapses to scRNA reference mean
    pred_5d_mean = np.broadcast_to(R_mer_log[:, hid_g].mean(axis=0), Y_true_5d.shape)
    # Baseline 5D-2: Two-step (kNN scRNA gene imputation on the 16 observed neighbours using vis_g -> spatial average!)
    uniq_nbs = np.unique(nb16_5c1.ravel())
    nb_map = {int(g): i for i, g in enumerate(uniq_nbs)}
    Qnb_vis = np.log1p(X_mer_all_raw[uniq_nbs][:, vis_g] / np.maximum(X_mer_all_raw[uniq_nbs][:, vis_g].sum(1, keepdims=True), 1e-12) * 10000.0)
    Rnb_vis = np.log1p(R_mer_raw[:, vis_g] / np.maximum(R_mer_raw[:, vis_g].sum(1, keepdims=True), 1e-12) * 10000.0)
    pca5d = PCA(n_components=50, random_state=42).fit(Rnb_vis)
    nn5d = NearestNeighbors(n_neighbors=15, n_jobs=-1).fit(pca5d.transform(Rnb_vis)).kneighbors(pca5d.transform(Qnb_vis), return_distance=False)
    nb_imp_hid = np.empty((len(uniq_nbs), int(hid_g.sum())), dtype=np.float32)
    R_hid = R_mer_log[:, hid_g]
    for i in range(len(uniq_nbs)):
        nb_imp_hid[i] = R_hid[nn5d[i]].mean(axis=0)
    pred_5d_2step = np.empty_like(Y_true_5d)
    for i in range(len(rows_5c1)):
        loc_idx = [nb_map[int(g)] for g in nb16_5c1[i]]
        pred_5d_2step[i] = nb_imp_hid[loc_idx].mean(axis=0)

    res_5d = {
        "Gene mean (scRNA ref)": eval_matrix_metrics(pred_5d_mean, Y_true_5d),
        "Two-step (kNN scRNA -> spatial mean)": eval_matrix_metrics(pred_5d_2step, Y_true_5d),
    }
    results["5D_mer_joint_rowcol"] = res_5d
    print("  [5D Joint Row x Col baselines]", res_5d, flush=True)

    np.savez_compressed(
        f"{OUT}/split_5cd_mer_superres_joint.npz",
        rows_5c1=rows_5c1, nb16_5c1=nb16_5c1, dist16_5c1=dist16_5c1,
        rows_5c2=rows_5c2, nb16_5c2=nb16_5c2, dist16_5c2=dist16_5c2,
        panel_genes=mer_panel_genes, gene_folds=gene_folds,
        obs_mask=obs_mask, hole_mask=hole_mask,
    )
    json.dump(results, open(f"{OUT}/baselines_nonfm.json", "w"), indent=2)
    print(f"[TABLE 5 SPLITS & BASELINES SAVED] in {time.time()-t0:.1f}s -> {OUT}/baselines_nonfm.json", flush=True)

if __name__ == "__main__":
    main()
