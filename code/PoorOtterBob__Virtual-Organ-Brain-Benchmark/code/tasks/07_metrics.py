import numpy as np
from sklearn.metrics import f1_score, roc_auc_score

def eval_matrix_metrics_v2(pred: np.ndarray, true: np.ndarray, ref_gene_mean: np.ndarray | None = None) -> dict:
    """Comprehensive, biologically diagnostic cell x gene extrapolation metrics in log1p(CP10K) space.
    - cell_pearson_med: median per-cell Pearson r across target genes
    - r_delta_med: median per-cell Pearson r on gene-mean-centred residuals (pred - mu_g, true - mu_g);
      eliminates housekeeping abundance hierarchy so predicting mu_g yields 0.0000 by construction
    - gene_pearson_med: median per-gene Pearson r across genes detected in >=5% of target cells
    - marker_pearson_med: median per-gene Pearson r across top-100 highest-variance target genes (HVGs/SVGs)
    - auroc_expr: zero-vs-expressed binary detection AUROC (true > 0 vs continuous pred)
    - cell_cosine_med: median per-cell cosine similarity
    - mse_nonzero: MSE restricted to nonzero true entries (true > 0)
    """
    pred = np.asarray(pred, dtype=np.float32)
    true = np.asarray(true, dtype=np.float32)

    # 1. Per-cell Pearson
    pc = pred - pred.mean(axis=1, keepdims=True)
    tc = true - true.mean(axis=1, keepdims=True)
    num = (pc * tc).sum(axis=1)
    den = np.sqrt((pc ** 2).sum(axis=1) * (tc ** 2).sum(axis=1))
    vc = den > 1e-8
    cell_r = float(np.median(num[vc] / den[vc])) if vc.any() else 0.0

    # 2. Mean-centred residual Pearson r_delta
    mu_g = np.asarray(ref_gene_mean, dtype=np.float32)[None, :] if ref_gene_mean is not None else true.mean(axis=0, keepdims=True)
    dp = pred - mu_g
    dt = true - mu_g
    dp_c = dp - dp.mean(axis=1, keepdims=True)
    dt_c = dt - dt.mean(axis=1, keepdims=True)
    d_num = (dp_c * dt_c).sum(axis=1)
    d_den = np.sqrt((dp_c ** 2).sum(axis=1) * (dt_c ** 2).sum(axis=1))
    vd = d_den > 1e-8
    r_delta = float(np.median(d_num[vd] / d_den[vd])) if vd.any() else 0.0

    # 3. Per-gene Pearson (detected >= 5%) & Top-100 Marker/SVG Pearson
    det = (true > 0).mean(axis=0) >= 0.05
    g_corrs = np.full(true.shape[1], np.nan, dtype=np.float32)
    if det.any():
        pg = pred[:, det] - pred[:, det].mean(axis=0, keepdims=True)
        tg = true[:, det] - true[:, det].mean(axis=0, keepdims=True)
        gnum = (pg * tg).sum(axis=0)
        gden = np.sqrt((pg ** 2).sum(axis=0) * (tg ** 2).sum(axis=0))
        vg = gden > 1e-8
        sub_r = np.zeros(det.sum(), dtype=np.float32)
        sub_r[vg] = gnum[vg] / gden[vg]
        det_idx = np.flatnonzero(det)
        g_corrs[det_idx] = sub_r
        gene_r = float(np.median(sub_r[vg])) if vg.any() else 0.0
    else:
        gene_r = 0.0

    g_var = true.var(axis=0)
    k_top = min(100, true.shape[1])
    top_idx = np.argsort(-g_var)[:k_top]
    valid_top = np.isfinite(g_corrs[top_idx])
    if valid_top.any():
        marker_r = float(np.median(g_corrs[top_idx[valid_top]]))
    else:
        pg = pred[:, top_idx] - pred[:, top_idx].mean(axis=0, keepdims=True)
        tg = true[:, top_idx] - true[:, top_idx].mean(axis=0, keepdims=True)
        gden = np.sqrt((pg ** 2).sum(axis=0) * (tg ** 2).sum(axis=0))
        vg = gden > 1e-8
        marker_r = float(np.median(((pg * tg).sum(axis=0))[vg] / gden[vg])) if vg.any() else 0.0

    # 4. Zero-vs-Expressed Detection AUROC
    y_bin = (true > 0).ravel()
    y_score = pred.ravel()
    if y_bin.size > 4_000_000:
        rng = np.random.default_rng(0)
        sel = rng.choice(y_bin.size, size=4_000_000, replace=False)
        yb, ys = y_bin[sel], y_score[sel]
    else:
        yb, ys = y_bin, y_score
    if yb.any() and (~yb).any() and np.std(ys) > 1e-12:
        auroc = float(roc_auc_score(yb, ys))
    else:
        auroc = 0.5

    # 5. Per-cell Cosine & Nonzero MSE
    p_norm = np.linalg.norm(pred, axis=1)
    t_norm = np.linalg.norm(true, axis=1)
    vcos = (p_norm > 1e-8) & (t_norm > 1e-8)
    cell_cos = float(np.median((pred[vcos] * true[vcos]).sum(axis=1) / (p_norm[vcos] * t_norm[vcos]))) if vcos.any() else 0.0

    nz = true > 0
    mse_nz = float(np.mean((pred[nz] - true[nz]) ** 2)) if nz.any() else 0.0
    mse_all = float(np.mean((pred - true) ** 2))

    return {
        "cell_r": round(cell_r, 4),
        "r_delta": round(r_delta, 4),
        "gene_r": round(gene_r, 4),
        "marker_r": round(marker_r, 4),
        "auroc_expr": round(auroc, 4),
        "cos": round(cell_cos, 4),
        "mse": round(mse_all, 4),
        "mse_nz": round(mse_nz, 4),
    }

def eval_row_metrics_v2(pred_expr, pred_ct, true_expr, true_ct, seen_types, ref_gene_mean=None):
    m = eval_matrix_metrics_v2(pred_expr, true_expr, ref_gene_mean=ref_gene_mean)
    if pred_ct is not None:
        keep = np.isin(true_ct, seen_types)
        m["acc"] = round(float((pred_ct[keep] == true_ct[keep]).mean()), 4)
        m["macro_f1"] = round(float(f1_score(true_ct[keep], pred_ct[keep], average="macro")), 4)
    return m
