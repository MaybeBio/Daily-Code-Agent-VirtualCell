#!/usr/bin/env python3
"""
Full-Cohort Zero-Shot Benchmark #2:
Zero-Shot Unsupervised Cell-Type Biomarker Discovery across ALL 15 Annotators
on BOTH Held-Out Human Brain Cohorts (BGI: ALL 1,118,177 cells x 16 cortical types;
MERFISH+: ALL 240,000 cells x 33 subcortical types).

Strictly zero-shot, zero-leakage:
  - Each annotator groups test cells strictly by its zero-shot predicted Cell Ontology labels
    (NO test-set ground-truth labels seen during differential expression computation).
  - Exact sufficient statistics (n_k, sum_k, sumsq_k) are streamed over 100% of test cells
    (log1p(1e4 * x / libsize)) to compute exact one-vs-rest Welch t-statistics and log2FC
    for every observed ground-truth cell type (16 BGI cortical types, 33 MERFISH+ subcortical types).
  - Evaluates BOTH:
      (1) Strict Exact-Match Ontology grouping (pred == k)
      (2) Cell Ontology DAG Rollup grouping (pred == k or k in CL_is_a_ancestors(pred),
          applied identically to all 15 annotators using only the public Cell Ontology DAG).
  - Metrics (macro-averaged over ALL observed cohort cell types):
      * Recall@20 (overlap with GT top-20 Welch-t biomarkers)
      * Jaccard@20
      * DE Log2FC Pearson r (whole-profile differential expression concordance)
      * Marker Discovery AUROC (ranking GT top-50 biomarkers by predicted Welch-t)
"""
import json, os, time
import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.metrics import roc_auc_score

os.environ["OPENBLAS_NUM_THREADS"] = "8"
os.environ["OMP_NUM_THREADS"] = "8"

BGI_ROOT = "/data/brainwm/bgi_ood/eval/bgi_H20241213_v3"
MER_ROOT = "/data2/brainwm/berackey/eval_pool/merfish"
ZS_DIR = "/data2/brainwm/bench_final/zs"
GENES_PQ = "/data/brainwm/BrainWM-Training-Benchmark/assets/human_v3_genes.parquet"
OUT_JSON = "/data2/brainwm/bench_final/case_study_cache/biomarker_benchmark_15models.json"


def build_cl_dag():
    v = json.load(open("/data2/brainwm/hm_1m_ref/cell_type_vocab.json"))["cell_type"]
    cl2idx = {x["cl_id"]: x["index"] for x in v}
    idx2name = {x["index"]: x["name"] for x in v}
    # For each class k, find all descendant classes d (including k itself) where k is in ancestors(d)
    desc = {x["index"]: {x["index"]} for x in v}
    for x in v:
        d_idx = x["index"]
        for anc_cl in x.get("cl_is_a_ancestors", []):
            if anc_cl in cl2idx:
                anc_idx = cl2idx[anc_cl]
                if anc_idx != 0: # exclude root 'cell' (CL:0000000) from rollup
                    desc[anc_idx].add(d_idx)
    return cl2idx, idx2name, desc


def load_pred_289(path, is_novabrain=False, cl2idx=None):
    d = np.load(path, allow_pickle=True)
    if is_novabrain:
        return d["cell_type_logits_1"].argmax(axis=1).astype(np.int32)
    for k in ["cell_type_logits_1", "cell_type_logits_0"]:
        if k in d.files and d[k].ndim == 2:
            return d[k].argmax(axis=1).astype(np.int32)
    if "pred_cell_type_ontology_term_id" in d.files and cl2idx is not None:
        return np.array([cl2idx.get(str(x), -1) for x in d["pred_cell_type_ontology_term_id"]], dtype=np.int32)
    raise ValueError(f"Cannot load pred from {path}: {d.files}")


def compute_de_stats(n_k, sum_k, sumsq_k, n_tot, sum_tot, sumsq_tot):
    """Exact one-vs-rest Welch t-statistic and log2FC from sufficient statistics."""
    n1 = float(n_k)
    n0 = float(n_tot - n_k)
    if n1 < 10 or n0 < 10:
        return None, None
    mu1 = sum_k / n1
    mu0 = (sum_tot - sum_k) / n0
    var1 = np.maximum(sumsq_k / n1 - mu1 * mu1, 0.0) * (n1 / max(n1 - 1.0, 1.0))
    var0 = np.maximum((sumsq_tot - sumsq_k) / n0 - mu0 * mu0, 0.0) * (n0 / max(n0 - 1.0, 1.0))
    se = np.sqrt(var1 / n1 + var0 / n0 + 1e-8)
    t_stat = (mu1 - mu0) / se
    # log2FC in linear-like log1p units (log2(expm1(mu1)+1) - log2(expm1(mu0)+1)) or mean diff / ln2
    log2fc = (mu1 - mu0) / np.log(2.0)
    return t_stat, log2fc


def eval_cohort(cohort_name, root_dir, gt_ct_289, annotators, cl2idx, idx2name, desc, max_cells_exact=None):
    t0 = time.time()
    N = len(gt_ct_289)
    print(f"\n=== BIOMARKER BENCHMARK: {cohort_name} (N={N}) ===", flush=True)

    # Load CSR mmap
    row_ptr = np.load(f"{root_dir}/row_ptr.npy", mmap_mode="r")
    gene_idx = np.load(f"{root_dir}/gene_index.npy", mmap_mode="r")
    vals = np.load(f"{root_dir}/values.npy", mmap_mode="r")

    # Determine active cohort genes (measured & expressed in >= 0.1% of cells) via fast pass or panel
    # First load all 15 annotator predictions into compact int16 matrix (N, 15) -> only 33MB for BGI!
    preds_all = {}
    for name, path, is_nb in annotators:
        preds_all[name] = load_pred_289(path, is_novabrain=is_nb, cl2idx=cl2idx).astype(np.int16)

    gt_classes = sorted([int(c) for c in np.unique(gt_ct_289) if c > 0 and (gt_ct_289 == c).sum() >= 20])
    K_gt = len(gt_classes)
    print(f"  Observed GT cell types (n>=20): {K_gt} -> {[idx2name.get(c, str(c)) for c in gt_classes[:6]]}...", flush=True)

    # Collect unique gene indices that appear in cohort (fast: on MER 673 genes; on BGI <= 26,853 genes)
    # Build mapping from 65,918 vocab to compact active genes M
    panel_genes = np.unique(np.load(f"{root_dir}/panel_gene_index.npy"))
    active_genes = np.sort(panel_genes)
    M = len(active_genes)
    g2local = np.full(65918, -1, dtype=np.int32)
    g2local[active_genes] = np.arange(M, dtype=np.int32)
    print(f"  Panel active genes: M={M}", flush=True)

    # Pre-allocate sufficient statistics for GT + all 15 models (289 classes each? No: only compute for the K_gt target classes under exact AND rollup!)
    # Even cleaner & faster: for each model, build a tiny (289, K_gt) binary membership matrix for Exact and for Rollup,
    # OR accumulate per (model, mode, k_gt) directly via sparse indicator matmul!
    # Wait: (K_gt, chunk) @ (chunk, M) is only (16, 50000) @ (50000, 26853) — super fast BLAS/CSR!
    # Better yet: accumulate per-predicted-class? No, 15 models * 2 modes * 16 GT classes = 480 rows total!
    # Let's stack ALL indicator vectors into ONE sparse matrix per chunk:
    # rows = 1 (GT) * K_gt + 15 (models) * 2 (exact, rollup) * K_gt = 31 * K_gt (only 496 rows for BGI, 1023 for MER!)
    model_names = [a[0] for a in annotators]
    n_slots = (1 + 2 * len(model_names)) * K_gt
    sum_mat = np.zeros((n_slots, M), dtype=np.float64)
    sumsq_mat = np.zeros((n_slots, M), dtype=np.float64)
    cnt_vec = np.zeros(n_slots, dtype=np.int64)
    sum_tot = np.zeros(M, dtype=np.float64)
    sumsq_tot = np.zeros(M, dtype=np.float64)
    n_tot = 0

    # Precompute lookup tables (289 -> list of k_idx in 0..K_gt-1) for exact and rollup
    gt_c2i = {c: i for i, c in enumerate(gt_classes)}
    # Exact: class c maps to slot gt_c2i[c] if c in gt_c2i
    exact_map = np.full(290, -1, dtype=np.int32)
    for c, ki in gt_c2i.items():
        exact_map[c] = ki
    # Rollup: predicted class p maps to all ki where p in desc[gt_classes[ki]]
    # Build sparse (290, K_gt) matrix R_rollup
    r_rows, r_cols = [], []
    for ki, c in enumerate(gt_classes):
        for d_cls in desc.get(c, {c}):
            if 0 <= d_cls < 290:
                r_rows.append(d_cls); r_cols.append(ki)
    R_rollup = sp.csr_matrix((np.ones(len(r_rows), dtype=np.float32), (r_rows, r_cols)), shape=(290, K_gt))
    R_exact = sp.csr_matrix((np.ones(K_gt, dtype=np.float32), (gt_classes, np.arange(K_gt))), shape=(290, K_gt))

    # Stream ALL cells in chunks of 50,000 (100% full cohort!)
    # If max_cells_exact is None -> stream 100% of N cells!
    chunk_size = 50000
    for start in range(0, N, chunk_size):
        end = min(start + chunk_size, N)
        nc = end - start
        p0, p1 = int(row_ptr[start]), int(row_ptr[end])
        sub_ptr = (row_ptr[start:end + 1] - p0).astype(np.int64)
        sub_g = g2local[gene_idx[p0:p1]]
        sub_v = vals[p0:p1].astype(np.float32)
        ok = sub_g >= 0
        # Build CSR for this chunk and normalize log1p(1e4 * x / libsize)
        if ok.all():
            X = sp.csr_matrix((sub_v, sub_g, sub_ptr), shape=(nc, M))
        else:
            # Map row ids
            row_ids = np.repeat(np.arange(nc, dtype=np.int32), np.diff(sub_ptr))
            X = sp.csr_matrix((sub_v[ok], (row_ids[ok], sub_g[ok])), shape=(nc, M))
        lib = np.asarray(X.sum(axis=1)).ravel()
        inv_lib = np.where(lib > 0, 1e4 / np.maximum(lib, 1e-8), 0.0).astype(np.float32)
        X = sp.diags(inv_lib) @ X
        X.data = np.log1p(X.data)
        X2 = X.copy()
        X2.data = X2.data * X2.data

        sum_tot += np.asarray(X.sum(axis=0)).ravel()
        sumsq_tot += np.asarray(X2.sum(axis=0)).ravel()
        n_tot += nc

        # Build indicator matrices (K_gt, nc) for GT + all 15 models (exact & rollup)
        # GT
        gt_sub = np.clip(gt_ct_289[start:end], 0, 289)
        oh_gt = sp.csr_matrix((np.ones(nc, dtype=np.float32), (np.arange(nc), gt_sub)), shape=(nc, 290))
        M_gt = (oh_gt @ R_exact).T.tocsr() # (K_gt, nc)
        cnt_vec[0:K_gt] += np.asarray(M_gt.sum(axis=1)).ravel().astype(np.int64)
        sum_mat[0:K_gt] += (M_gt @ X).toarray()
        sumsq_mat[0:K_gt] += (M_gt @ X2).toarray()

        for mi, mname in enumerate(model_names):
            pr_sub = np.clip(preds_all[mname][start:end], 0, 289)
            oh_p = sp.csr_matrix((np.ones(nc, dtype=np.float32), (np.arange(nc), pr_sub)), shape=(nc, 290))
            M_ex = (oh_p @ R_exact).T.tocsr()
            M_ro = (oh_p @ R_rollup).T.tocsr()
            off_ex = (1 + 2 * mi) * K_gt
            off_ro = (1 + 2 * mi + 1) * K_gt
            cnt_vec[off_ex:off_ex + K_gt] += np.asarray(M_ex.sum(axis=1)).ravel().astype(np.int64)
            sum_mat[off_ex:off_ex + K_gt] += (M_ex @ X).toarray()
            sumsq_mat[off_ex:off_ex + K_gt] += (M_ex @ X2).toarray()

            cnt_vec[off_ro:off_ro + K_gt] += np.asarray(M_ro.sum(axis=1)).ravel().astype(np.int64)
            sum_mat[off_ro:off_ro + K_gt] += (M_ro @ X).toarray()
            sumsq_mat[off_ro:off_ro + K_gt] += (M_ro @ X2).toarray()

        if (start // chunk_size) % 5 == 0 or end == N:
            print(f"    streamed {end}/{N} cells ({time.time()-t0:.1f}s)", flush=True)

    # Filter to expressed genes (mean > 0.01 across cohort) so DE correlations aren't dominated by all-zero genes
    gene_mean = sum_tot / n_tot
    expr_mask = gene_mean > 0.01
    n_expr = int(expr_mask.sum())
    print(f"  Expressed genes (mean log1p > 0.01): {n_expr}/{M}", flush=True)

    # Ground-truth DE profiles per class
    gt_t, gt_fc, gt_top20, gt_top50 = [], [], [], []
    for ki in range(K_gt):
        t_s, fc_s = compute_de_stats(cnt_vec[ki], sum_mat[ki, expr_mask], sumsq_mat[ki, expr_mask],
                                     n_tot, sum_tot[expr_mask], sumsq_tot[expr_mask])
        gt_t.append(t_s); gt_fc.append(fc_s)
        order = np.argsort(-t_s)
        gt_top20.append(set(order[:20].tolist()))
        gt_top50.append(order[:50])

    # Load gene symbols for saving NovaBrain vs GT top-10 marker case-study table
    pq = pd.read_parquet(GENES_PQ).sort_values("gene_index")
    g_sym = pq["gene_symbol"].astype(str).to_numpy()
    expr_gene_syms = g_sym[active_genes[expr_mask]]

    # Score all 15 models under both Exact and Ontology-Rollup
    results = {"n_cells": int(n_tot), "n_classes": int(K_gt), "n_expressed_genes": n_expr,
               "classes": [idx2name.get(c, str(c)) for c in gt_classes], "models": {}}

    top_k = 20
    auroc_k = min(50, max(20, n_expr // 10))
    for mi, mname in enumerate(model_names):
        m_res = {}
        for mode_idx, mode_name in [(0, "exact"), (1, "ontology_rollup")]:
            off = (1 + 2 * mi + mode_idx) * K_gt
            rec20s, jac20s, fcr_s, aurocs, det_cnt = [], [], [], [], 0
            per_cls_details = []
            for ki in range(K_gt):
                t_p, fc_p = compute_de_stats(cnt_vec[off + ki], sum_mat[off + ki, expr_mask], sumsq_mat[off + ki, expr_mask],
                                             n_tot, sum_tot[expr_mask], sumsq_tot[expr_mask])
                if t_p is None:
                    rec20s.append(0.0); jac20s.append(0.0); fcr_s.append(0.0); aurocs.append(0.5)
                    continue
                det_cnt += 1
                p_top20 = set(np.argsort(-t_p)[:top_k].tolist())
                inter = len(p_top20 & gt_top20[ki])
                union = len(p_top20 | gt_top20[ki])
                rec20 = inter / float(top_k)
                jac20 = inter / float(max(union, 1))
                # Pearson r of DE log2FC vector
                a, b = fc_p, gt_fc[ki]
                if np.std(a) < 1e-9 or np.std(b) < 1e-9:
                    r_fc = 0.0
                else:
                    r_fc = float(np.corrcoef(a, b)[0, 1])
                # AUROC of predicted t_stat for identifying GT top-auroc_k biomarkers
                y_bin = np.zeros(n_expr, dtype=np.int32)
                y_bin[gt_top50[ki][:auroc_k]] = 1
                auc = float(roc_auc_score(y_bin, t_p))
                rec20s.append(rec20); jac20s.append(jac20); fcr_s.append(r_fc); aurocs.append(auc)
                if mname == "NovaBrain (Ours)" and mode_name == "ontology_rollup":
                    gt_names = [expr_gene_syms[g] for g in np.argsort(-gt_t[ki])[:8]]
                    pr_names = [expr_gene_syms[g] for g in np.argsort(-t_p)[:8]]
                    per_cls_details.append({
                        "class": idx2name.get(gt_classes[ki], str(gt_classes[ki])),
                        "n_gt": int(cnt_vec[ki]), "n_pred": int(cnt_vec[off + ki]),
                        "recall20": round(rec20, 3), "logfc_r": round(r_fc, 3), "auroc": round(auc, 3),
                        "gt_top8": gt_names, "pred_top8": pr_names,
                    })
            m_res[mode_name] = {
                "recall20": round(float(np.mean(rec20s)), 4),
                "jaccard20": round(float(np.mean(jac20s)), 4),
                "logfc_r": round(float(np.mean(fcr_s)), 4),
                "auroc": round(float(np.mean(aurocs)), 4),
                "detected_classes": int(det_cnt),
            }
            if per_cls_details:
                results["novabrain_case_markers"] = per_cls_details
        results["models"][mname] = m_res
        ex, ro = m_res["exact"], m_res["ontology_rollup"]
        print(f"  {mname:28s} | Exact: R@20={ex['recall20']:.3f} J@20={ex['jaccard20']:.3f} r={ex['logfc_r']:.3f} AUC={ex['auroc']:.3f} ({ex['detected_classes']:2d}/{K_gt}) | "
              f"Onto: R@20={ro['recall20']:.3f} J@20={ro['jaccard20']:.3f} r={ro['logfc_r']:.3f} AUC={ro['auroc']:.3f} ({ro['detected_classes']:2d}/{K_gt})", flush=True)
    return results


def main():
    t0 = time.time()
    cl2idx, idx2name, desc = build_cl_dag()

    # Exact same 15 annotators as Table 4 (tab_annotation.tex)
    bgi_annotators = [
        ("CellTypist (MTG)", f"{ZS_DIR}/ct_Adult_Human_MTG_bgi.npz", False),
        ("CellTypist (PFC)", f"{ZS_DIR}/ct_Adult_Human_PrefrontalCortex_bgi.npz", False),
        ("CellTypist (Hipp., Aged)", f"{ZS_DIR}/ct_Human_AdultAged_Hippocampus_bgi.npz", False),
        ("CellTypist (Hipp., Long.)", f"{ZS_DIR}/ct_Human_Longitudinal_Hippocampus_bgi.npz", False),
        ("MapMyCells (SEA-AD)", f"{ZS_DIR}/mmc_seaad_bgi.npz", False),
        ("MapMyCells (Whole Brain)", f"{ZS_DIR}/mmc_whb_bgi.npz", False),
        ("scType", f"{ZS_DIR}/sctype_bgi.npz", False),
        ("scTab", f"{ZS_DIR}/sctab_bgi.npz", False),
        ("BMFM-RNA (LLaMA-47M)", f"{ZS_DIR}/ann_bmfm_llama_bgi.npz", False),
        ("BMFM-RNA (BERT-110M)", f"{ZS_DIR}/ann_bmfm_bert_bgi.npz", False),
        ("scPRINT-2", f"{ZS_DIR}/scprint2_bgi_predictions.npz", False),
        ("SCimilarity", f"{ZS_DIR}/scimilarity_bgi.npz", False),
        ("scCello", f"{ZS_DIR}/csccello_bgi.npz", False),
        ("CellWhisperer", f"{ZS_DIR}/cellwhisperer_bgi_ann.npz", False),
        ("NovaBrain (Ours)", "/data2/brainwm/bench_final/cajal_v4_147k_locked/bgi/pred_r.npz", True),
    ]
    mer_annotators = [
        ("CellTypist (MTG)", f"{ZS_DIR}/ct_Adult_Human_MTG_mer.npz", False),
        ("CellTypist (PFC)", f"{ZS_DIR}/ct_Adult_Human_PrefrontalCortex_mer.npz", False),
        ("CellTypist (Hipp., Aged)", f"{ZS_DIR}/ct_Human_AdultAged_Hippocampus_mer.npz", False),
        ("CellTypist (Hipp., Long.)", f"{ZS_DIR}/ct_Human_Longitudinal_Hippocampus_mer.npz", False),
        ("MapMyCells (SEA-AD)", f"{ZS_DIR}/mmc_seaad_mer.npz", False),
        ("MapMyCells (Whole Brain)", f"{ZS_DIR}/mmc_whb_mer.npz", False),
        ("scType", f"{ZS_DIR}/sctype_mer.npz", False),
        ("scTab", f"{ZS_DIR}/sctab_mer.npz", False),
        ("BMFM-RNA (LLaMA-47M)", f"{ZS_DIR}/ann_bmfm_llama_mer.npz", False),
        ("BMFM-RNA (BERT-110M)", f"{ZS_DIR}/ann_bmfm_bert_mer.npz", False),
        ("scPRINT-2", f"{ZS_DIR}/scprint2_mer_predictions.npz", False),
        ("SCimilarity", f"{ZS_DIR}/scimilarity_mer.npz", False),
        ("scCello", f"{ZS_DIR}/csccello_mer.npz", False),
        ("CellWhisperer", f"{ZS_DIR}/cellwhisperer_mer.npz", False),
        ("NovaBrain (Ours)", "/data2/brainwm/bench_final/cajal_v4_147k_locked/mer/pred_r.npz", True),
    ]

    # Ground-truth 289-indexed cell types (already remapped identically in pred_r.npz!)
    gt_mer = np.load("/data2/brainwm/bench_final/cajal_v4_147k_locked/mer/pred_r.npz")["cell_type"].astype(np.int32)
    gt_bgi = np.load("/data2/brainwm/bench_final/cajal_v4_147k_locked/bgi/pred_r.npz")["cell_type"].astype(np.int32)

    out = {}
    out["merfish"] = eval_cohort("MERFISH+", MER_ROOT, gt_mer, mer_annotators, cl2idx, idx2name, desc)
    out["bgi"] = eval_cohort("BGI", BGI_ROOT, gt_bgi, bgi_annotators, cl2idx, idx2name, desc)

    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nALL DONE in {time.time()-t0:.1f}s -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
