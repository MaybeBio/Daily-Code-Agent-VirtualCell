#!/usr/bin/env python3
"""Fast 14-fold leave-one-patient-out (LOPO) classical linear baselines (PCA-30, HVG-2000 PCA-30, TruncatedSVD-30, Direct Ridge) across Full, Mask-20, Mask-26, Mask-86, and 85% binomial UMI dropout."""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "8"

import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from utils.paths import CONFIG_DIR, DATA_ROOT, OUTPUT_ROOT
import numpy as np
import pandas as pd
import scipy.linalg as sla
import scipy.sparse as sp
from scipy.stats import spearmanr
from sklearn.decomposition import PCA, TruncatedSVD
from sklearn.preprocessing import StandardScaler

INP_DIR = DATA_ROOT / "scfoundation_inputs/mapped_19264"
BASE_DIR = OUTPUT_ROOT / "scfoundation_probing/classical_baselines"
BASE_DIR.mkdir(parents=True, exist_ok=True)


def cosine_sim(u: np.ndarray, v: np.ndarray) -> float:
    nu, nv = np.linalg.norm(u), np.linalg.norm(v)
    return float(np.dot(u, v) / (nu * nv)) if (nu > 1e-12 and nv > 1e-12) else np.nan


def cholesky_ridge_dual_targets(Xtr: np.ndarray, y1: np.ndarray, y2: np.ndarray, alpha: float):
    """Solve (X^T X + alpha I) [w1, w2] = X^T [y1, y2] via Cholesky factorization."""
    G = Xtr.T @ Xtr
    G.flat[:: G.shape[0] + 1] += alpha
    rhs = Xtr.T @ np.column_stack([y1, y2])
    W = sla.solve(G, rhs, assume_a="pos")
    return W[:, 0], W[:, 1]


def main():
    cells = pd.read_csv(INP_DIR / "os_7919_cells.tsv.gz", sep="\t")
    X_os = sp.load_npz(INP_DIR / "os_7919_19264_counts.npz").tocsr()
    X_drop85 = sp.load_npz(INP_DIR / "os_7919_19264_drop85_p15.npz").tocsr()
    X_drop92 = sp.load_npz(INP_DIR / "os_7919_19264_drop92_p08.npz").tocsr()
    mask_defs = json.loads((CONFIG_DIR / "mask_definitions.json").read_text())

    ab_raw = 0.5 * (cells["A15"].to_numpy(np.float64) + cells["B5"].to_numpy(np.float64))
    mh_raw = cells["MHCII6_clean"].to_numpy(np.float64)
    tot_u = cells["native_total_RNA_counts"].to_numpy(np.float64)
    pkeys = cells["patient_key"].to_numpy()
    patients = cells["patient_key"].unique().tolist()

    ab_wz = np.zeros(len(cells)); mh_wz = np.zeros(len(cells))
    for pk in patients:
        m = (pkeys == pk)
        ab_wz[m] = (ab_raw[m] - ab_raw[m].mean()) / max(ab_raw[m].std(ddof=1), 1e-8)
        mh_wz[m] = (mh_raw[m] - mh_raw[m].mean()) / max(mh_raw[m].std(ddof=1), 1e-8)

    def make_masked_logcp10k(X_cnt: sp.csr_matrix, mask_cols: list[int]) -> sp.csr_matrix:
        Xm = X_cnt.tolil(copy=True)
        if mask_cols:
            Xm[:, mask_cols] = 0
        Xm = Xm.tocsr().astype(np.float64)
        tot = np.asarray(Xm.sum(axis=1)).ravel()
        Xn = sp.diags(np.where(tot > 0, 10000.0 / tot, 0.0)) @ Xm
        Xn.data = np.log1p(Xn.data)
        return Xn

    conditions = [
        ("Full", X_os, []),
        ("Mask20_AB", X_os, mask_defs["mask20_AB"]),
        ("Mask26_Dual", X_os, mask_defs["mask26_dual"]),
        ("Mask86_Extended", X_os, mask_defs["mask86_extended"]),
        ("Mask26_Drop85", X_drop85, mask_defs["mask26_dual"]),
        ("Mask26_Drop92", X_drop92, mask_defs["mask26_dual"]),
    ]

    summary_rows, patient_rows = [], []

    def record(method_name, cond_name, pred_ab, pred_mh, w_ab_list, w_mh_list, cos_folds):
        w_ab_m, w_mh_m = np.mean(w_ab_list, axis=0), np.mean(w_mh_list, axis=0)
        cos_glob = cosine_sim(w_ab_m, w_mh_m)
        ang_glob = float(np.degrees(np.arccos(np.clip(cos_glob, -1.0, 1.0))))
        ang_folds = [float(np.degrees(np.arccos(np.clip(c, -1.0, 1.0)))) for c in cos_folds]

        ra_pts, rm_pts, ra_lo, rm_lo = [], [], [], []
        for pk in patients:
            m = (pkeys == pk)
            ra = float(spearmanr(ab_raw[m], pred_ab[m]).statistic)
            rm = float(spearmanr(mh_raw[m], pred_mh[m]).statistic)
            q33 = np.quantile(tot_u[m], 1.0 / 3.0)
            mlo = m & (tot_u <= q33)
            ral = float(spearmanr(ab_raw[mlo], pred_ab[mlo]).statistic) if mlo.sum() >= 18 else np.nan
            rml = float(spearmanr(mh_raw[mlo], pred_mh[mlo]).statistic) if mlo.sum() >= 18 else np.nan
            ra_pts.append(ra); rm_pts.append(rm); ra_lo.append(ral); rm_lo.append(rml)
            patient_rows.append({
                "method": method_name, "condition": cond_name, "patient_key": pk,
                "oof_rho_AB": ra, "oof_rho_MHCII": rm,
                "oof_rho_AB_lowUMI_tertile": ral, "oof_rho_MHCII_lowUMI_tertile": rml,
            })
        summary_rows.append({
            "method": method_name, "condition": cond_name,
            "med_rho_AB": float(np.median(ra_pts)),
            "iqr_rho_AB": float(np.quantile(ra_pts, 0.75) - np.quantile(ra_pts, 0.25)),
            "med_rho_MHCII": float(np.median(rm_pts)),
            "iqr_rho_MHCII": float(np.quantile(rm_pts, 0.75) - np.quantile(rm_pts, 0.25)),
            "harmonic_dual_rho": float(2 * np.median(ra_pts) * np.median(rm_pts) / max(np.median(ra_pts) + np.median(rm_pts), 1e-8)),
            "med_rho_AB_lowUMI": float(np.nanmedian(ra_lo)),
            "med_rho_MHCII_lowUMI": float(np.nanmedian(rm_lo)),
            "cos_global": cos_glob,
            "angle_deg_global": ang_glob,
            "angle_deg_fold_med": float(np.median(ang_folds)),
            "angle_deg_fold_iqr": float(np.quantile(ang_folds, 0.75) - np.quantile(ang_folds, 0.25)),
        })

    for cname, X_src, mcols in conditions:
        print(f"Running classical baselines for {cname} ...", flush=True)
        Xn = make_masked_logcp10k(X_src, mcols)
        Xd = Xn.toarray()
        Xd = Xd[:, Xd.var(axis=0) > 1e-10]

        p_ab_hvg, p_mh_hvg = np.zeros(len(cells)), np.zeros(len(cells))
        wa_hvg, wm_hvg, cf_hvg = [], [], []
        p_ab_svd, p_mh_svd = np.zeros(len(cells)), np.zeros(len(cells))
        wa_svd, wm_svd, cf_svd = [], [], []
        p_ab_dir, p_mh_dir = np.zeros(len(cells)), np.zeros(len(cells))
        wa_dir, wm_dir, cf_dir = [], [], []

        for pk in patients:
            te = (pkeys == pk); tr = ~te
            Xtr_raw, Xte_raw = Xd[tr], Xd[te]
            v_tr = Xtr_raw.var(axis=0)

            top2k = np.argsort(v_tr)[::-1][:2000]
            sc_h = StandardScaler().fit(Xtr_raw[:, top2k])
            pca30 = PCA(n_components=30, random_state=42).fit(sc_h.transform(Xtr_raw[:, top2k]))
            sc_z = StandardScaler().fit(pca30.transform(sc_h.transform(Xtr_raw[:, top2k])))
            Ztr_h = sc_z.transform(pca30.transform(sc_h.transform(Xtr_raw[:, top2k])))
            Zte_h = sc_z.transform(pca30.transform(sc_h.transform(Xte_raw[:, top2k])))
            wa, wm = cholesky_ridge_dual_targets(Ztr_h, ab_wz[tr], mh_wz[tr], alpha=100.0)
            p_ab_hvg[te] = Zte_h @ wa; p_mh_hvg[te] = Zte_h @ wm
            g_wa = np.zeros(Xd.shape[1]); g_wm = np.zeros(Xd.shape[1])
            g_wa[top2k] = (pca30.components_.T @ (wa / np.maximum(sc_z.scale_, 1e-8))) / np.maximum(sc_h.scale_, 1e-8)
            g_wm[top2k] = (pca30.components_.T @ (wm / np.maximum(sc_z.scale_, 1e-8))) / np.maximum(sc_h.scale_, 1e-8)
            wa_hvg.append(g_wa); wm_hvg.append(g_wm); cf_hvg.append(cosine_sim(wa, wm))

            svd30 = TruncatedSVD(n_components=30, random_state=42).fit(Xn[tr])
            sc_s = StandardScaler().fit(svd30.transform(Xn[tr]))
            Ztr_s = sc_s.transform(svd30.transform(Xn[tr]))
            Zte_s = sc_s.transform(svd30.transform(Xn[te]))
            was, wms = cholesky_ridge_dual_targets(Ztr_s, ab_wz[tr], mh_wz[tr], alpha=100.0)
            p_ab_svd[te] = Zte_s @ was; p_mh_svd[te] = Zte_s @ wms
            wa_svd.append(svd30.components_.T @ (was / np.maximum(sc_s.scale_, 1e-8)))
            wm_svd.append(svd30.components_.T @ (wms / np.maximum(sc_s.scale_, 1e-8)))
            cf_svd.append(cosine_sim(was, wms))

            top3072 = np.argsort(v_tr)[::-1][:3072]
            sc_d = StandardScaler().fit(Xtr_raw[:, top3072])
            Ztr_d = sc_d.transform(Xtr_raw[:, top3072])
            Zte_d = sc_d.transform(Xte_raw[:, top3072])
            wad, wmd = cholesky_ridge_dual_targets(Ztr_d, ab_wz[tr], mh_wz[tr], alpha=3000.0)
            p_ab_dir[te] = Zte_d @ wad; p_mh_dir[te] = Zte_d @ wmd
            g_wad = np.zeros(Xd.shape[1]); g_wmd = np.zeros(Xd.shape[1])
            g_wad[top3072] = wad; g_wmd[top3072] = wmd
            wa_dir.append(g_wad); wm_dir.append(g_wmd); cf_dir.append(cosine_sim(wad, wmd))

        record("HVG2000_PCA30_Ridge", cname, p_ab_hvg, p_mh_hvg, wa_hvg, wm_hvg, cf_hvg)
        record("TruncatedSVD30_Ridge", cname, p_ab_svd, p_mh_svd, wa_svd, wm_svd, cf_svd)
        record("Direct3072_Gene_Ridge", cname, p_ab_dir, p_mh_dir, wa_dir, wm_dir, cf_dir)

    df_sum = pd.DataFrame(summary_rows)
    df_pt = pd.DataFrame(patient_rows)
    df_sum.to_csv(BASE_DIR / "classical_baseline_summary.tsv", sep="\t", index=False)
    df_pt.to_csv(BASE_DIR / "classical_baseline_patient_metrics.tsv", sep="\t", index=False)
    print("\n=== Classical Baselines Complete ===")
    print(df_sum[["condition", "method", "med_rho_AB", "med_rho_MHCII", "med_rho_AB_lowUMI", "med_rho_MHCII_lowUMI", "angle_deg_global", "angle_deg_fold_med"]].to_string(index=False))


if __name__ == "__main__":
    main()
