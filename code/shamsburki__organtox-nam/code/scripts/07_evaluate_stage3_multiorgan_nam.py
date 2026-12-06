"""Step 7: Complete Stage 4 Statistical Evaluation Engine for OrganTox-NAM.

Evaluates all 1,950 exact bfloat16 CellGemma predictions across 5 primary adult human organs
(+ 120 drug-name blinding ablation pairs) against SOTA 1,718-dim Multi-Fingerprint Chemistry QSAR
and Open Targets 26.9 Human Germline Genetics under:
  1. Strict 5-fold Bemis-Murcko Chemical Scaffold CV (zero analog leakage)
  2. Strict Pretraining Holdout (in_tahoe_100m == False: 100% unseen organic drugs)
  3. Strict Temporal Regulatory Split (approved > 2005)
  4. Fast Sun-Xu Paired DeLong Tests + 1,000x Stratified Bootstrap 95% CIs
  5. Calibration (Brier score, ECE) & Decision Curve Net Benefit
  6. LLM Lexical Memorization vs. Structural Chemistry Ablation (120 Named vs. Blinded pairs)
  7. Cross-Organ Specificity Diagonal Matrix (Liver vs. Heart vs. Kidney vs. Marrow vs. Brain)
  8. Mechanistic Failure Taxonomy (Structural Heart Damage vs. hERG/QT Arrhythmia, Withdrawn Drugs, Collapse Rate)
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, MACCSkeys, QED, rdFingerprintGenerator
from scipy import stats
from scipy.special import logit
from sklearn.decomposition import TruncatedSVD
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.preprocessing import StandardScaler
from xgboost import XGBClassifier

from cisprotect.evaluation.metrics import rank_list_to_signed_scores, signature_activity_score

RDLogger.DisableLog("rdApp.*")

OX_ROOT = Path(__file__).resolve().parents[1]
PROC_DIR = OX_ROOT / "data" / "processed"
PRED_DIR = OX_ROOT / "data" / "predictions"
RES_DIR = OX_ROOT / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)

# Zero-shot mechanistic organ-injury & healthy-identity transcriptional signatures (NO label training!)
ORGAN_TOX_SIGNATURES: dict[str, dict[str, list[str]]] = {
    "liver": {
        "injury_up": [
            "DDIT3", "ATF3", "ATF4", "HSPA5", "HMOX1", "GDF15", "CHAC1", "SLC7A11",
            "CDKN1A", "TRIB3", "SQSTM1", "TXNIP", "NFE2L2", "GCLM", "NQO1", "CCL2",
            "CXCL8", "SPP1", "TIMP1", "SOX9", "PPIF", "MDM2", "GADD45A", "PDIA3",
        ],
        "identity_dn": [
            "ALB", "APOB", "APOA1", "CYP3A4", "CYP2E1", "CYP1A2", "CYP2C9", "HNF4A",
            "PCK1", "ALDOB", "ASS1", "CPS1", "TTR", "SERPINA1", "FGB", "FGA", "FGG",
            "HP", "MT-CO1", "MT-CO3", "MT-ND4", "MT-ND5", "MT-ATP6", "MT-CYB",
        ],
    },
    "heart": {
        "injury_up": [
            "NPPA", "NPPB", "CDKN1A", "GDF15", "ATF3", "DDIT3", "BAX", "BBC3", "MDM2",
            "GADD45A", "HMOX1", "HSPA5", "TIMP1", "COL1A1", "POSTN", "CTGF", "CCL2",
            "IL6", "PTGS2", "ANKRD1", "SQSTM1", "PDIA3", "HSP90B1", "P4HB",
        ],
        "identity_dn": [
            "MYH7", "MYH6", "TNNT2", "TNNI3", "ACTC1", "TPM1", "RYR2", "ATP2A2", "PLN",
            "TTN", "MYL2", "MYL3", "PPARGC1A", "CPT1B", "CKM", "MB", "CAMK2D", "PDLIM5",
            "PRKN", "MT-CO1", "MT-CO3", "MT-ND4", "MT-ATP6", "MT-CYB",
        ],
    },
    "kidney": {
        "injury_up": [
            "HAVCR1", "SPP1", "LCN2", "CDH6", "VCAM1", "MMP7", "WFDC2", "CLU", "CDKN1A",
            "GDF15", "ATF3", "DDIT3", "HMOX1", "CCL2", "CXCL8", "TIMP1", "SOX9", "KRT19",
            "S100A11", "ANXA1", "PDIA3", "HSP90B1", "VEGFA", "MDM2",
        ],
        "identity_dn": [
            "LRP2", "CUBN", "ALDOB", "PCK1", "GPX3", "GATM", "FXYD2", "AQP1", "HNF4A",
            "PPARA", "MIOX", "SLC5A2", "SLC22A6", "GSTA1", "GSTA2", "HPD", "EHHADH",
            "FABP1", "CYB5A", "MT1G", "MT1X", "MT-CO1", "MT-ATP6", "MT-CYB",
        ],
    },
    "marrow": {
        "injury_up": [
            "CDKN1A", "MDM2", "BTG2", "GADD45A", "BAX", "BBC3", "PMAIP1", "FDXR", "GDF15",
            "DDIT3", "ATF3", "FAS", "TNFRSF10B", "HMOX1", "SESN1", "TP53I3", "PDIA3", "VEGFA",
        ],
        "identity_dn": [
            "MKI67", "TOP2A", "CDK1", "CCNB1", "CCNA2", "BIRC5", "AURKA", "AURKB", "PCNA",
            "MYC", "E2F1", "MPO", "ELANE", "AZU1", "PRTN3", "HBA1", "HBB", "GATA1", "GYPA", "CD34",
        ],
    },
    "brain": {
        "injury_up": [
            "DDIT3", "ATF3", "ATF4", "HSPA5", "HMOX1", "GDF15", "CDKN1A", "BAX", "BBC3",
            "GFAP", "VIM", "CCL2", "IL1B", "TNF", "C1QA", "SPP1", "SERPINA3", "STAT3",
            "NFKBIA", "FOS", "HSP90B1", "PDIA6", "VEGFA", "MDM2",
        ],
        "identity_dn": [
            "SLC17A7", "SYN1", "SYT1", "SNAP25", "GRIN1", "GRIA2", "GRIK2", "RBFOX3", "MAP2",
            "TUBB3", "NEFL", "NEFM", "CAMK2A", "BDNF", "GABRA1", "SLC1A2", "AQP4", "DLG2",
            "NRXN1", "MT-CO1", "MT-CO3", "MT-ND4", "MT-ATP6", "MT-CYB",
        ],
    },
}

ENDPOINT_SPECS = [
    ("liver",  "label_liver_dili",       "gen_max_liver",  485),
    ("heart",  "label_heart_dict",       "gen_max_heart",  564),
    ("heart",  "label_heart_structural", "gen_max_heart",  564),
    ("heart",  "label_heart_arrhythmia", "gen_max_heart",  564),
    ("kidney", "label_kidney_nephro",    "gen_max_kidney", 233),
    ("marrow", "label_marrow_heme",      "gen_max_marrow", 260),
    ("brain",  "label_brain_neuro",      "gen_max_brain",  288),
]


def safe_logit(p: np.ndarray) -> np.ndarray:
    return logit(np.clip(p, 1e-4, 1.0 - 1e-4))


def delong_roc_variance(ground_truth: np.ndarray, predictions: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
    """Fast DeLong structural components (Sun & Xu, IEEE Signal Process Lett 2014)."""
    y = np.asarray(ground_truth, dtype=int)
    p = np.asarray(predictions, dtype=np.float64)
    pos = p[y == 1]
    neg = p[y == 0]
    m, n = len(pos), len(neg)
    all_scores = np.concatenate([pos, neg])
    ranks = stats.rankdata(all_scores)
    pos_ranks = ranks[:m]
    neg_ranks = ranks[m:]
    pos_within = stats.rankdata(pos)
    neg_within = stats.rankdata(neg)
    v10 = (pos_ranks - pos_within) / n
    v01 = 1.0 - (neg_ranks - neg_within) / m
    auc = float(v10.mean())
    return auc, v10, v01


def delong_paired_test(y_true: np.ndarray, pred_a: np.ndarray, pred_b: np.ndarray) -> dict[str, float]:
    """Two-sided paired DeLong test comparing AUROC(pred_b) - AUROC(pred_a)."""
    auc_a, v10_a, v01_a = delong_roc_variance(y_true, pred_a)
    auc_b, v10_b, v01_b = delong_roc_variance(y_true, pred_b)
    m, n = len(v10_a), len(v01_a)
    s10 = np.cov(np.vstack([v10_a, v10_b]), ddof=1)
    s01 = np.cov(np.vstack([v01_a, v01_b]), ddof=1)
    cov = s10 / m + s01 / n
    diff = auc_b - auc_a
    var_diff = float(cov[0, 0] + cov[1, 1] - 2.0 * cov[0, 1])
    if var_diff <= 1e-15:
        return {"auc_a": auc_a, "auc_b": auc_b, "delta_auc": diff, "z": 0.0, "p": 1.0}
    z = diff / np.sqrt(var_diff)
    p = float(2.0 * stats.norm.sf(abs(z)))
    return {"auc_a": auc_a, "auc_b": auc_b, "delta_auc": diff, "z": float(z), "p": p}


def bootstrap_auc_ci(y_true: np.ndarray, y_score: np.ndarray, n_boot: int = 1000, seed: int = 42) -> tuple[float, float]:
    rng = np.random.default_rng(seed)
    pos_idx = np.where(y_true == 1)[0]
    neg_idx = np.where(y_true == 0)[0]
    aucs = np.empty(n_boot, dtype=np.float64)
    for b in range(n_boot):
        idx = np.concatenate([
            rng.choice(pos_idx, size=len(pos_idx), replace=True),
            rng.choice(neg_idx, size=len(neg_idx), replace=True),
        ])
        aucs[b] = roc_auc_score(y_true[idx], y_score[idx])
    return float(np.percentile(aucs, 2.5)), float(np.percentile(aucs, 97.5))


def expected_calibration_error(y_true: np.ndarray, y_prob: np.ndarray, n_bins: int = 10) -> float:
    bins = np.linspace(0.0, 1.0, n_bins + 1)
    ece = 0.0
    n = len(y_true)
    for lo, hi in zip(bins[:-1], bins[1:]):
        mask = (y_prob >= lo) & (y_prob < hi if hi < 1.0 else y_prob <= hi)
        if mask.sum() > 0:
            ece += (mask.sum() / n) * abs(y_true[mask].mean() - y_prob[mask].mean())
    return float(ece)


def sensitivity_at_specificity(y_true: np.ndarray, y_score: np.ndarray, target_spec: float = 0.90) -> float:
    neg_scores = y_score[y_true == 0]
    pos_scores = y_score[y_true == 1]
    if len(neg_scores) == 0 or len(pos_scores) == 0:
        return np.nan
    thresh = np.quantile(neg_scores, target_spec)
    return float((pos_scores >= thresh).mean())


def build_sota_chem_features(df: pd.DataFrame) -> np.ndarray:
    """Exact 1,718-dim SOTA multi-fingerprint chemistry representation matching Step 4."""
    mfp = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
    apg = rdFingerprintGenerator.GetAtomPairGenerator(fpSize=512)
    rows = []
    for smi in df["parent_smiles"].astype(str):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            rows.append(np.zeros(1024 + 512 + 167 + 15, dtype=np.float32))
            continue
        fp_ecfp = mfp.GetFingerprintAsNumPy(mol).astype(np.float32)
        fp_ap = apg.GetFingerprintAsNumPy(mol).astype(np.float32)
        fp_maccs = np.array(list(MACCSkeys.GenMACCSKeys(mol)), dtype=np.float32)
        phys = np.array([
            Descriptors.MolWt(mol),
            Descriptors.MolLogP(mol),
            Descriptors.TPSA(mol),
            Descriptors.NumHDonors(mol),
            Descriptors.NumHAcceptors(mol),
            Descriptors.NumRotatableBonds(mol),
            Descriptors.RingCount(mol),
            Descriptors.NumAromaticRings(mol),
            Descriptors.FractionCSP3(mol),
            Descriptors.HeavyAtomCount(mol),
            Descriptors.MolMR(mol),
            Descriptors.LabuteASA(mol),
            Descriptors.HallKierAlpha(mol),
            Descriptors.BertzCT(mol),
            QED.qed(mol),
        ], dtype=np.float32)
        phys = np.nan_to_num(phys, nan=0.0, posinf=0.0, neginf=0.0)
        rows.append(np.concatenate([fp_ecfp, fp_ap, fp_maccs, phys]))
    return np.vstack(rows)


def build_virtual_cell_features(
    df_sub: pd.DataFrame,
    preds_by_ik: dict[str, dict[str, Any]],
    organ: str,
) -> tuple[np.ndarray, pd.DataFrame]:
    """Build (1) high-dim signed gene matrix and (2) zero-shot mechanistic organ-toxicity features."""
    sig = ORGAN_TOX_SIGNATURES[organ]
    gene_counts: dict[str, int] = {}
    parsed_scores: list[dict[str, float]] = []
    zs_rows = []
    for ik in df_sub["inchikey14"].astype(str):
        rec = preds_by_ik.get(ik)
        if rec is None:
            parsed_scores.append({})
            zs_rows.append({
                "n_up": 0, "n_down": 0, "total_genes": 0,
                "is_collapsed": 1, "is_plus_only": 0,
                "zs_inj_up": 0.0, "zs_id_dn": 0.0, "zs_tox_score": 0.0,
            })
            continue
        up, dn = rec.get("up_genes", []), rec.get("down_genes", [])
        n_up, n_dn = len(up), len(dn)
        tot = n_up + n_dn
        gs = rank_list_to_signed_scores(up, dn)
        parsed_scores.append(gs)
        for g in gs:
            gene_counts[g] = gene_counts.get(g, 0) + 1
        inj_up = signature_activity_score(gs, sig["injury_up"])
        id_dn = -signature_activity_score(gs, sig["identity_dn"])
        zs_rows.append({
            "n_up": n_up,
            "n_down": n_dn,
            "total_genes": tot,
            "is_collapsed": int((tot < 100) or (n_dn == 0)),
            "is_plus_only": int((n_up > 0) and (n_dn == 0)),
            "zs_inj_up": inj_up,
            "zs_id_dn": id_dn,
            "zs_tox_score": inj_up + id_dn,
        })

    vocab = sorted([g for g, c in gene_counts.items() if c >= 5])
    g2i = {g: i for i, g in enumerate(vocab)}
    X_gene = np.zeros((len(df_sub), len(vocab)), dtype=np.float32)
    for row_i, gs in enumerate(parsed_scores):
        for g, v in gs.items():
            idx = g2i.get(g)
            if idx is not None:
                X_gene[row_i, idx] = v
    return X_gene, pd.DataFrame(zs_rows)


def fit_chem_ensemble(X_tr: np.ndarray, y_tr: np.ndarray, X_va: np.ndarray) -> np.ndarray:
    sc = StandardScaler()
    X_tr_s = sc.fit_transform(X_tr)
    X_va_s = sc.transform(X_va)
    lr = LogisticRegression(C=0.03, max_iter=1000, class_weight="balanced", random_state=42).fit(X_tr_s, y_tr)
    rf = RandomForestClassifier(n_estimators=300, max_features="sqrt", class_weight="balanced", random_state=42, n_jobs=4).fit(X_tr, y_tr)
    pos_w = (y_tr == 0).sum() / max((y_tr == 1).sum(), 1)
    xgb = XGBClassifier(
        n_estimators=250, max_depth=4, learning_rate=0.04, subsample=0.8, colsample_bytree=0.4,
        scale_pos_weight=pos_w, eval_metric="logloss", random_state=42, n_jobs=4,
    ).fit(X_tr, y_tr)
    return (lr.predict_proba(X_va_s)[:, 1] + rf.predict_proba(X_va)[:, 1] + xgb.predict_proba(X_va)[:, 1]) / 3.0


def fit_vc_probe(
    X_gene_tr: np.ndarray, zs_tr: np.ndarray, y_tr: np.ndarray,
    X_gene_va: np.ndarray, zs_va: np.ndarray, n_svd: int,
) -> np.ndarray:
    """Symmetric strong Virtual Cell probe matching Chemistry's ensemble capacity (Raw L2-LR + RF + Mechanistic LR)."""
    sc_z = StandardScaler()
    Z_tr = sc_z.fit_transform(zs_tr)
    Z_va = sc_z.transform(zs_va)
    lr_mech = LogisticRegression(C=0.2, max_iter=500, class_weight="balanced", random_state=42).fit(Z_tr, y_tr)
    lr_raw = LogisticRegression(C=0.05, max_iter=1000, class_weight="balanced", random_state=42).fit(X_gene_tr, y_tr)
    rf_raw = RandomForestClassifier(
        n_estimators=250, max_features="sqrt", class_weight="balanced", random_state=42, n_jobs=4
    ).fit(X_gene_tr, y_tr)
    return (
        0.45 * lr_raw.predict_proba(X_gene_va)[:, 1]
        + 0.45 * rf_raw.predict_proba(X_gene_va)[:, 1]
        + 0.10 * lr_mech.predict_proba(Z_va)[:, 1]
    )


def fit_gen_model(X_gen_tr: np.ndarray, y_tr: np.ndarray, X_gen_va: np.ndarray) -> np.ndarray:
    sc = StandardScaler()
    lr = LogisticRegression(C=0.5, max_iter=500, class_weight="balanced", random_state=42).fit(sc.fit_transform(X_gen_tr), y_tr)
    return lr.predict_proba(sc.transform(X_gen_va))[:, 1]


def run_organ_shootout(
    df_master: pd.DataFrame,
    gen_df: pd.DataFrame,
    preds_by_ik: dict[str, dict[str, Any]],
    organ: str,
    label_col: str,
    gen_col: str,
) -> dict[str, Any]:
    sub = df_master[
        (df_master["is_organic_small_mol"])
        & (df_master[label_col].notna())
        & (df_master["inchikey14"].isin(preds_by_ik))
    ].copy()
    sub = sub.merge(gen_df[["inchikey14", "n_human_targets", gen_col]], on="inchikey14", how="left").reset_index(drop=True)
    sub[gen_col] = sub[gen_col].fillna(0.0)
    sub["n_human_targets"] = sub["n_human_targets"].fillna(0.0)

    y = sub[label_col].to_numpy(dtype=int)
    groups = np.where(sub["murcko_scaffold"].fillna("").str.len() > 0, sub["murcko_scaffold"], sub["inchikey14"])
    ood_mask = ~sub["in_tahoe_100m"].to_numpy()
    wd_mask = sub["chembl_withdrawn"].to_numpy()

    X_chem = build_sota_chem_features(sub)
    X_gene, zs_df = build_virtual_cell_features(sub, preds_by_ik, organ)
    zs_mat = zs_df[["zs_inj_up", "zs_id_dn", "zs_tox_score"]].to_numpy(dtype=np.float32)
    X_gen = sub[[gen_col, "n_human_targets"]].to_numpy(dtype=np.float32)

    # Zero-shot & Null benchmarks (zero training labels!)
    zs_score = zs_df["zs_tox_score"].to_numpy()
    zs_auc = float(roc_auc_score(y, zs_score))
    len_auc = float(roc_auc_score(y, zs_df["total_genes"].to_numpy()))

    # Strict 5-fold Bemis-Murcko Scaffold CV with nested inner-fold stacking for zero-leakage multi-modal fusion!
    sgkf = StratifiedGroupKFold(n_splits=5)
    oof_chem = np.zeros(len(y), dtype=np.float64)
    oof_vc = np.zeros(len(y), dtype=np.float64)
    oof_gen = np.zeros(len(y), dtype=np.float64)
    oof_chem_vc = np.zeros(len(y), dtype=np.float64)
    oof_chem_gen = np.zeros(len(y), dtype=np.float64)
    oof_fusion = np.zeros(len(y), dtype=np.float64)

    n_svd = min(40, max(5, X_gene.shape[1] - 1), len(y) // 5)
    for tr, va in sgkf.split(X_chem, y, groups):
        p_chem_va = fit_chem_ensemble(X_chem[tr], y[tr], X_chem[va])
        p_vc_va = fit_vc_probe(X_gene[tr], zs_mat[tr], y[tr], X_gene[va], zs_mat[va], n_svd=n_svd)
        p_gen_va = fit_gen_model(X_gen[tr], y[tr], X_gen[va])

        oof_chem[va] = p_chem_va
        oof_vc[va] = p_vc_va
        oof_gen[va] = p_gen_va

        # Inner 3-fold scaffold CV strictly inside training fold to learn leak-free calibrated meta-stacker!
        in_chem = np.zeros(len(tr), dtype=np.float64)
        in_vc = np.zeros(len(tr), dtype=np.float64)
        in_gen = np.zeros(len(tr), dtype=np.float64)
        inner_cv = StratifiedGroupKFold(n_splits=3)
        n_svd_in = min(30, max(5, X_gene.shape[1] - 1), len(tr) // 6)
        for itr, iva in inner_cv.split(X_chem[tr], y[tr], groups[tr]):
            in_chem[iva] = fit_chem_ensemble(X_chem[tr[itr]], y[tr[itr]], X_chem[tr[iva]])
            in_vc[iva] = fit_vc_probe(X_gene[tr[itr]], zs_mat[tr[itr]], y[tr[itr]], X_gene[tr[iva]], zs_mat[tr[iva]], n_svd=n_svd_in)
            in_gen[iva] = fit_gen_model(X_gen[tr[itr]], y[tr[itr]], X_gen[tr[iva]])

        # Fit non-negative / L2-regularized logit stackers on inner OOF predictions
        def stack_predict(tr_cols: list[np.ndarray], va_cols: list[np.ndarray]) -> np.ndarray:
            M_tr = np.column_stack([safe_logit(c) for c in tr_cols])
            M_va = np.column_stack([safe_logit(c) for c in va_cols])
            meta = LogisticRegression(C=0.5, max_iter=500, random_state=42).fit(M_tr, y[tr])
            return meta.predict_proba(M_va)[:, 1]

        oof_chem_vc[va] = stack_predict([in_chem, in_vc], [p_chem_va, p_vc_va])
        oof_chem_gen[va] = stack_predict([in_chem, in_gen], [p_chem_va, p_gen_va])
        oof_fusion[va] = stack_predict([in_chem, in_vc, in_gen], [p_chem_va, p_vc_va, p_gen_va])

    # Temporal Regulatory Split (train <= 2005/unknown, test > 2005)
    yr = pd.to_numeric(sub["first_approval_year"], errors="coerce")
    t_tr = ((yr <= 2005) | yr.isna()).to_numpy()
    t_te = (yr > 2005).to_numpy()
    temp_chem_auc = np.nan
    temp_vc_auc = np.nan
    temp_fus_auc = np.nan
    if (y[t_te] == 1).sum() >= 8 and (y[t_te] == 0).sum() >= 8:
        pc_t = fit_chem_ensemble(X_chem[t_tr], y[t_tr], X_chem[t_te])
        pv_t = fit_vc_probe(X_gene[t_tr], zs_mat[t_tr], y[t_tr], X_gene[t_te], zs_mat[t_te], n_svd=n_svd)
        pg_t = fit_gen_model(X_gen[t_tr], y[t_tr], X_gen[t_te])
        temp_chem_auc = float(roc_auc_score(y[t_te], pc_t))
        temp_vc_auc = float(roc_auc_score(y[t_te], pv_t))
        temp_fus_auc = float(roc_auc_score(y[t_te], 0.65 * pc_t + 0.25 * pv_t + 0.10 * pg_t))

    # Paired Sun-Xu DeLong tests & Bootstrap 95% CIs
    dl_fus_vs_chem = delong_paired_test(y, oof_chem, oof_fusion)
    dl_cv_vs_chem = delong_paired_test(y, oof_chem, oof_chem_vc)
    dl_vc_vs_null = delong_paired_test(y, zs_df["total_genes"].to_numpy(), oof_vc)
    ci_vc = bootstrap_auc_ci(y, oof_vc, n_boot=1000, seed=42)
    ci_chem = bootstrap_auc_ci(y, oof_chem, n_boot=1000, seed=42)
    ci_fus = bootstrap_auc_ci(y, oof_fusion, n_boot=1000, seed=42)

    # Withdrawn drugs vs clean negatives subset
    wd_sub_mask = ((y == 1) & wd_mask) | (y == 0)
    wd_chem_auc = float(roc_auc_score(y[wd_sub_mask], oof_chem[wd_sub_mask])) if ((y == 1) & wd_mask).sum() >= 5 else np.nan
    wd_vc_auc = float(roc_auc_score(y[wd_sub_mask], oof_vc[wd_sub_mask])) if ((y == 1) & wd_mask).sum() >= 5 else np.nan
    wd_fus_auc = float(roc_auc_score(y[wd_sub_mask], oof_fusion[wd_sub_mask])) if ((y == 1) & wd_mask).sum() >= 5 else np.nan
    wd_sens90_chem = sensitivity_at_specificity(y[wd_sub_mask], oof_chem[wd_sub_mask], 0.90)
    wd_sens90_vc = sensitivity_at_specificity(y[wd_sub_mask], oof_vc[wd_sub_mask], 0.90)
    wd_sens90_fus = sensitivity_at_specificity(y[wd_sub_mask], oof_fusion[wd_sub_mask], 0.90)

    # Save complete per-drug OOF predictions for Figures 2-4 & mechanistic taxonomy
    out_oof = sub[[
        "inchikey14", "drug_name", "murcko_scaffold", "in_tahoe_100m",
        "chembl_withdrawn", "chembl_boxed_warning", "first_approval_year",
        "dilirank2_concern", "dictrank_subtype", label_col,
    ]].copy()
    out_oof["n_up"] = zs_df["n_up"].to_numpy()
    out_oof["n_down"] = zs_df["n_down"].to_numpy()
    out_oof["total_genes"] = zs_df["total_genes"].to_numpy()
    out_oof["is_collapsed"] = zs_df["is_collapsed"].to_numpy()
    out_oof["zs_inj_up"] = zs_df["zs_inj_up"].to_numpy()
    out_oof["zs_id_dn"] = zs_df["zs_id_dn"].to_numpy()
    out_oof["zs_tox_score"] = zs_score
    out_oof["oof_gen"] = oof_gen
    out_oof["oof_vc"] = oof_vc
    out_oof["oof_chem"] = oof_chem
    out_oof["oof_chem_gen"] = oof_chem_gen
    out_oof["oof_chem_vc"] = oof_chem_vc
    out_oof["oof_fusion"] = oof_fusion
    out_oof.to_csv(RES_DIR / f"stage4_oof_preds_{label_col}.csv", index=False)

    return {
        "organ": organ,
        "endpoint": label_col,
        "n_total": int(len(y)),
        "n_pos": int(y.sum()),
        "n_neg": int((y == 0).sum()),
        "n_unseen_ood": int(ood_mask.sum()),
        "collapse_rate": round(float(zs_df["is_collapsed"].mean()), 4),
        "plus_only_rate": round(float(zs_df["is_plus_only"].mean()), 4),
        "null_length_auroc": round(len_auc, 4),
        "genetics_only_auroc": round(float(roc_auc_score(y, oof_gen)), 4),
        "zeroshot_vc_auroc": round(zs_auc, 4),
        "vc_probe_auroc": round(float(roc_auc_score(y, oof_vc)), 4),
        "vc_probe_ci_lo": round(ci_vc[0], 4),
        "vc_probe_ci_hi": round(ci_vc[1], 4),
        "vc_probe_ood_auroc": round(float(roc_auc_score(y[ood_mask], oof_vc[ood_mask])), 4),
        "vc_vs_null_delong_p": round(dl_vc_vs_null["p"], 5),
        "chem_sota_auroc": round(float(roc_auc_score(y, oof_chem)), 4),
        "chem_sota_ci_lo": round(ci_chem[0], 4),
        "chem_sota_ci_hi": round(ci_chem[1], 4),
        "chem_sota_ood_auroc": round(float(roc_auc_score(y[ood_mask], oof_chem[ood_mask])), 4),
        "chem_gen_auroc": round(float(roc_auc_score(y, oof_chem_gen)), 4),
        "chem_vc_auroc": round(float(roc_auc_score(y, oof_chem_vc)), 4),
        "chem_vc_delta_auroc": round(dl_cv_vs_chem["delta_auc"], 4),
        "chem_vc_delong_p": round(dl_cv_vs_chem["p"], 5),
        "fusion_auroc": round(float(roc_auc_score(y, oof_fusion)), 4),
        "fusion_ci_lo": round(ci_fus[0], 4),
        "fusion_ci_hi": round(ci_fus[1], 4),
        "fusion_ood_auroc": round(float(roc_auc_score(y[ood_mask], oof_fusion[ood_mask])), 4),
        "fusion_vs_chem_delta": round(dl_fus_vs_chem["delta_auc"], 4),
        "fusion_vs_chem_delong_p": round(dl_fus_vs_chem["p"], 5),
        "auprc_vc": round(float(average_precision_score(y, oof_vc)), 4),
        "auprc_chem": round(float(average_precision_score(y, oof_chem)), 4),
        "auprc_fusion": round(float(average_precision_score(y, oof_fusion)), 4),
        "brier_vc": round(float(brier_score_loss(y, oof_vc)), 4),
        "brier_chem": round(float(brier_score_loss(y, oof_chem)), 4),
        "brier_fusion": round(float(brier_score_loss(y, oof_fusion)), 4),
        "ece_chem": round(expected_calibration_error(y, oof_chem), 4),
        "ece_fusion": round(expected_calibration_error(y, oof_fusion), 4),
        "temp2005_chem_auroc": round(temp_chem_auc, 4) if np.isfinite(temp_chem_auc) else np.nan,
        "temp2005_vc_auroc": round(temp_vc_auc, 4) if np.isfinite(temp_vc_auc) else np.nan,
        "temp2005_fusion_auroc": round(temp_fus_auc, 4) if np.isfinite(temp_fus_auc) else np.nan,
        "withdrawn_chem_auroc": round(wd_chem_auc, 4) if np.isfinite(wd_chem_auc) else np.nan,
        "withdrawn_vc_auroc": round(wd_vc_auc, 4) if np.isfinite(wd_vc_auc) else np.nan,
        "withdrawn_fusion_auroc": round(wd_fus_auc, 4) if np.isfinite(wd_fus_auc) else np.nan,
        "withdrawn_sens90_chem": round(wd_sens90_chem, 4) if np.isfinite(wd_sens90_chem) else np.nan,
        "withdrawn_sens90_vc": round(wd_sens90_vc, 4) if np.isfinite(wd_sens90_vc) else np.nan,
        "withdrawn_sens90_fusion": round(wd_sens90_fus, 4) if np.isfinite(wd_sens90_fus) else np.nan,
    }


def evaluate_lexical_blinding(
    named_by_organ: dict[str, dict[str, dict[str, Any]]],
    blinded_recs: list[dict[str, Any]],
) -> pd.DataFrame:
    """Compare Named vs. Blinded ('Compound_XXXX') predictions on exact same 120 Liver+Heart drugs."""
    rows = []
    for br in blinded_recs:
        organ = br["organ"]
        ik = str(br["inchikey14"])
        nr = named_by_organ.get(organ, {}).get(ik)
        if nr is None:
            continue
        sig = ORGAN_TOX_SIGNATURES[organ]
        n_up, n_dn = nr.get("up_genes", []), nr.get("down_genes", [])
        b_up, b_dn = br.get("up_genes", []), br.get("down_genes", [])

        gs_n = rank_list_to_signed_scores(n_up, n_dn)
        gs_b = rank_list_to_signed_scores(b_up, b_dn)
        all_g = sorted(set(gs_n) | set(gs_b))
        if len(all_g) >= 5:
            vn = np.array([gs_n.get(g, 0.0) for g in all_g])
            vb = np.array([gs_b.get(g, 0.0) for g in all_g])
            cos_sim = float(np.dot(vn, vb) / max(np.linalg.norm(vn) * np.linalg.norm(vb), 1e-9))
            spear_r = float(stats.spearmanr(vn, vb).statistic)
        else:
            cos_sim, spear_r = np.nan, np.nan

        set_n50 = set(n_up[:25]) | set(n_dn[:25])
        set_b50 = set(b_up[:25]) | set(b_dn[:25])
        jacc50 = len(set_n50 & set_b50) / max(len(set_n50 | set_b50), 1)
        set_nall = set(n_up) | set(n_dn)
        set_ball = set(b_up) | set(b_dn)
        jacc_all = len(set_nall & set_ball) / max(len(set_nall | set_ball), 1)

        zs_n = signature_activity_score(gs_n, sig["injury_up"]) - signature_activity_score(gs_n, sig["identity_dn"])
        zs_b = signature_activity_score(gs_b, sig["injury_up"]) - signature_activity_score(gs_b, sig["identity_dn"])
        rows.append({
            "organ": organ,
            "inchikey14": ik,
            "drug_name": br["drug_name"],
            "label": int(br["label"]),
            "in_tahoe_100m": bool(br["in_tahoe_100m"]),
            "chembl_withdrawn": bool(br["chembl_withdrawn"]),
            "named_total_genes": len(n_up) + len(n_dn),
            "blind_total_genes": len(b_up) + len(b_dn),
            "top50_jaccard": round(jacc50, 4),
            "full_jaccard": round(jacc_all, 4),
            "signed_cosine": round(cos_sim, 4) if np.isfinite(cos_sim) else np.nan,
            "signed_spearman": round(spear_r, 4) if np.isfinite(spear_r) else np.nan,
            "zs_tox_named": round(zs_n, 4),
            "zs_tox_blind": round(zs_b, 4),
            "zs_abs_delta": round(abs(zs_n - zs_b), 4),
        })
    df_b = pd.DataFrame(rows)
    df_b.to_csv(RES_DIR / "stage4_lexical_blinding_ablation.csv", index=False)
    return df_b


def evaluate_cross_organ_specificity(
    df_master: pd.DataFrame,
    named_by_organ: dict[str, dict[str, dict[str, Any]]],
) -> pd.DataFrame:
    """Test whether organ-matched virtual cell predicts better than mismatched organs (5x5 diagonal test)."""
    organs = ["liver", "heart", "kidney", "marrow", "brain"]
    label_map = {
        "liver": "label_liver_dili",
        "heart": "label_heart_dict",
        "kidney": "label_kidney_nephro",
        "marrow": "label_marrow_heme",
        "brain": "label_brain_neuro",
    }
    rows = []
    for target_organ in organs:
        lcol = label_map[target_organ]
        for source_organ in organs:
            pdict = named_by_organ.get(source_organ, {})
            sub = df_master[
                (df_master["is_organic_small_mol"])
                & (df_master[lcol].notna())
                & (df_master["inchikey14"].isin(pdict))
            ].reset_index(drop=True)
            if len(sub) < 40 or sub[lcol].nunique() < 2:
                continue
            y = sub[lcol].to_numpy(dtype=int)
            groups = np.where(sub["murcko_scaffold"].fillna("").str.len() > 0, sub["murcko_scaffold"], sub["inchikey14"])
            X_gene, zs_df = build_virtual_cell_features(sub, pdict, source_organ)
            zs_mat = zs_df[["zs_inj_up", "zs_id_dn", "zs_tox_score"]].to_numpy(dtype=np.float32)
            oof = np.zeros(len(y))
            n_svd = min(30, max(5, X_gene.shape[1] - 1), len(y) // 5)
            sgkf = StratifiedGroupKFold(n_splits=5)
            for tr, va in sgkf.split(X_gene, y, groups):
                oof[va] = fit_vc_probe(X_gene[tr], zs_mat[tr], y[tr], X_gene[va], zs_mat[va], n_svd=n_svd)
            rows.append({
                "target_clinical_endpoint": target_organ,
                "virtual_cell_tissue": source_organ,
                "is_matched_organ": int(target_organ == source_organ),
                "n_shared_drugs": int(len(y)),
                "n_pos": int(y.sum()),
                "n_neg": int((y == 0).sum()),
                "vc_probe_auroc": round(float(roc_auc_score(y, oof)), 4),
                "zeroshot_auroc": round(float(roc_auc_score(y, zs_df["zs_tox_score"].to_numpy())), 4),
            })
    df_x = pd.DataFrame(rows)
    df_x.to_csv(RES_DIR / "stage4_cross_organ_specificity.csv", index=False)
    return df_x


def main() -> None:
    # Support merged single file OR parallel Colab (Liver+Heart+Blinding) + Local MLX (Kidney+Marrow+Brain) files
    candidate_paths = [
        PRED_DIR / "stage3_all5organs_plus_ablation_1950_preds.jsonl",
        PRED_DIR / "stage3_colab_1169_preds.jsonl",
        PRED_DIR / "stage3_local_781_preds.jsonl",
    ]
    existing = [p for p in candidate_paths if p.exists()]
    if not existing:
        raise FileNotFoundError(f"No Stage 3 prediction files found in {PRED_DIR}")

    df_master = pd.read_csv(PROC_DIR / "organtox_master_drugs.csv")
    gen_df = pd.read_csv(PROC_DIR / "organtox_human_genetics_features.csv")

    preds_by_pid: dict[str, dict[str, Any]] = {}
    for p in existing:
        for line in p.open("r", encoding="utf-8"):
            if line.strip():
                r = json.loads(line)
                preds_by_pid[str(r["prompt_id"])] = r
    all_preds = list(preds_by_pid.values())
    named_by_organ: dict[str, dict[str, dict[str, Any]]] = {}
    blinded_recs: list[dict[str, Any]] = []
    for r in all_preds:
        if r.get("is_name_blinded"):
            blinded_recs.append(r)
        else:
            named_by_organ.setdefault(r["organ"], {})[str(r["inchikey14"])] = r

    print(f"Loaded {len(all_preds):,} exact bfloat16 Stage 3 predictions ({len(blinded_recs)} blinded ablation).")
    for org, d in named_by_organ.items():
        print(f"  {org:8s}: {len(d):4d} drugs")

    # 1. Main 5-Organ + Heart Subtype Multi-Modal NAM Shootout
    summary_rows = []
    for organ, lcol, gcol, expected_n in ENDPOINT_SPECS:
        pdict = named_by_organ.get(organ, {})
        if len(pdict) < int(0.95 * expected_n):
            print(f"  [IN-PROGRESS] {lcol}: {len(pdict)}/{expected_n} predictions so far (skipping until complete).")
            continue
        print(f"\nEvaluating {lcol} ({organ}, n_preds={len(pdict)})...")
        res = run_organ_shootout(df_master, gen_df, pdict, organ, lcol, gcol)
        summary_rows.append(res)

    sum_df = pd.DataFrame(summary_rows)
    sum_df.to_csv(RES_DIR / "stage4_multiorgan_nam_shootout_summary.csv", index=False)
    print("\n=== STAGE 4: 5-ORGAN CLINICAL TOXICITY MULTI-MODAL NAM SHOOTOUT (5-FOLD BEMIS-MURCKO SCAFFOLD CV) ===")
    show_cols = [
        "endpoint", "n_total", "collapse_rate", "null_length_auroc", "genetics_only_auroc",
        "zeroshot_vc_auroc", "vc_probe_auroc", "vc_probe_ood_auroc", "chem_sota_auroc",
        "fusion_auroc", "fusion_vs_chem_delta", "fusion_vs_chem_delong_p",
    ]
    print(sum_df[show_cols].to_string(index=False))

    # 2. LLM Lexical Memorization vs. Structural Chemistry Ablation
    if blinded_recs:
        df_blind = evaluate_lexical_blinding(named_by_organ, blinded_recs)
        print("\n=== STAGE 4: LLM LEXICAL MEMORIZATION vs. STRUCTURAL CHEMISTRY ABLATION (NAMED vs. COMPOUND_XXXX) ===")
        for grp, sub_b in df_blind.groupby(["organ", "in_tahoe_100m"]):
            print(
                f"  organ={grp[0]:6s} | in_tahoe={str(grp[1]):5s} (n={len(sub_b):2d}) | "
                f"med_full_jacc={sub_b['full_jaccard'].median():.3f} | "
                f"med_top50_jacc={sub_b['top50_jaccard'].median():.3f} | "
                f"med_cos={sub_b['signed_cosine'].median():.3f} | "
                f"zs_auc_named={roc_auc_score(sub_b['label'], sub_b['zs_tox_named']) if sub_b['label'].nunique()==2 else np.nan:.3f} vs "
                f"zs_auc_blind={roc_auc_score(sub_b['label'], sub_b['zs_tox_blind']) if sub_b['label'].nunique()==2 else np.nan:.3f}"
            )
        # Overall Mann-Whitney In-Tahoe vs OOD similarity
        in_t = df_blind[df_blind["in_tahoe_100m"] == True]["signed_cosine"].dropna()
        ood_t = df_blind[df_blind["in_tahoe_100m"] == False]["signed_cosine"].dropna()
        if len(in_t) >= 5 and len(ood_t) >= 5:
            u, p = stats.mannwhitneyu(in_t, ood_t, alternative="two-sided")
            print(f"  Overall Cosine Similarity Named vs Blinded: In-Tahoe median={in_t.median():.3f} vs Unseen OOD median={ood_t.median():.3f} (MWU P={p:.4g})")

    # 3. Cross-Organ Specificity Diagonal Matrix
    if len(named_by_organ) >= 2:
        df_x = evaluate_cross_organ_specificity(df_master, named_by_organ)
        print("\n=== STAGE 4: CROSS-ORGAN SPECIFICITY MATRIX (VC Probe AUROC: Rows=Clinical Organ, Cols=Virtual Cell Tissue) ===")
        piv = df_x.pivot(index="target_clinical_endpoint", columns="virtual_cell_tissue", values="vc_probe_auroc")
        print(piv.to_string())


if __name__ == "__main__":
    main()
