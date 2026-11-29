"""
31b_run_scrublet_real_cohorts.py
Helper script invoked by 31_eval_real_experimental_doublets.R to run Scrublet v0.2.3
on exported real experimental cohort sparse count matrices (.mtx + barcodes.txt).
Outputs a per-cell CSV with scrub_score, scrub_pred_auto, scrub_pred_q94, scrub_pred_qemp.
"""
import argparse
import warnings
import numpy as np
import pandas as pd
import scipy.io
import scrublet as scr

warnings.filterwarnings("ignore")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mtx", required=True)
    ap.add_argument("--barcodes", required=True)
    ap.add_argument("--out-csv", required=True)
    ap.add_argument("--expected-dbr", type=float, default=0.06)
    ap.add_argument("--emp-dbr", type=float, default=0.10)
    ap.add_argument("--n-pcs", type=int, default=20)
    ap.add_argument("--seed", type=int, default=20261127)
    args = ap.parse_args()

    with open(args.barcodes, "r", encoding="utf-8") as f:
        barcodes = [line.strip() for line in f if line.strip()]

    # Binary file handle avoids Windows non-ASCII path bug in scipy._fast_matrix_market
    with open(args.mtx, "rb") as mf:
        X = scipy.io.mmread(mf).T.tocsr()

    assert X.shape[0] == len(barcodes), f"Shape mismatch: {X.shape[0]} vs {len(barcodes)}"
    print(f"[Scrublet] Running on real cohort {X.shape[0]} cells x {X.shape[1]} genes "
          f"(expected_dbr={args.expected_dbr}, n_pcs={args.n_pcs})...", flush=True)

    scrub = scr.Scrublet(X, expected_doublet_rate=args.expected_dbr, random_state=args.seed)
    n_comp = min(args.n_pcs, X.shape[0] - 2, X.shape[1] - 2)
    scores, preds = scrub.scrub_doublets(
        min_counts=2,
        min_cells=3,
        min_gene_variability_pctl=85,
        n_prin_comps=max(5, n_comp),
        verbose=False,
    )

    auto_thr = getattr(scrub, "threshold_", None)
    auto_ok = (preds is not None) and (auto_thr is not None) and np.isfinite(auto_thr)
    if not auto_ok:
        auto_thr = float(np.quantile(scores, 1.0 - args.expected_dbr))
        preds_auto = (scores >= auto_thr)
    else:
        auto_thr = float(auto_thr)
        preds_auto = np.asarray(preds, dtype=bool)

    q_std_thr = float(np.quantile(scores, 1.0 - args.expected_dbr))
    preds_q_std = (scores >= q_std_thr)

    q_emp_thr = float(np.quantile(scores, 1.0 - args.emp_dbr))
    preds_q_emp = (scores >= q_emp_thr)

    out_df = pd.DataFrame({
        "barcode": barcodes,
        "scrub_score": np.round(scores, 6),
        "scrub_pred_auto": preds_auto.astype(int),
        "scrub_pred_q06": preds_q_std.astype(int),
        "scrub_pred_qemp": preds_q_emp.astype(int),
        "scrub_auto_thr": round(auto_thr, 6),
        "scrub_auto_ok": int(auto_ok),
        "scrub_q06_thr": round(q_std_thr, 6),
        "scrub_qemp_thr": round(q_emp_thr, 6),
    })
    out_df.to_csv(args.out_csv, index=False)
    print(f"[Scrublet] Done -> {args.out_csv} | auto_ok={auto_ok} auto_thr={auto_thr:.4f} "
          f"(auto_rate={preds_auto.mean():.4f}, q06_thr={q_std_thr:.4f}, qemp_thr={q_emp_thr:.4f})", flush=True)


if __name__ == "__main__":
    main()
