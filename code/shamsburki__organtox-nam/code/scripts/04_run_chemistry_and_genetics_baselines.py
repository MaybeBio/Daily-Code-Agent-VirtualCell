"""Step 4 (Upgraded SOTA QSAR): Multi-Fingerprint Chemistry NAM (ECFP4 + MACCS + AtomPair + 15 RDKit
Physicochemical Descriptors -> XGBoost + RandomForest + L2-Logistic Ensemble) across 5-Fold Bemis-Murcko
Scaffold CV, Unseen Non-Tahoe OOD, and Post-2005 Temporal Regulatory Split.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, MACCSkeys, QED, rdFingerprintGenerator
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.preprocessing import StandardScaler
from xgboost import XGBClassifier

RDLogger.DisableLog("rdApp.*")

OX_ROOT = Path(__file__).resolve().parents[1]
PROC_DIR = OX_ROOT / "data" / "processed"
RES_DIR = OX_ROOT / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)


def build_sota_chem_features(df: pd.DataFrame) -> np.ndarray:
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


def evaluate_endpoint(df_org: pd.DataFrame, label_col: str, X_all: np.ndarray) -> dict[str, object]:
    mask = df_org[label_col].notna().to_numpy()
    sub = df_org.loc[mask].reset_index(drop=True)
    X = X_all[mask]
    y = sub[label_col].to_numpy(dtype=int)
    groups = np.where(sub["murcko_scaffold"].fillna("").str.len() > 0, sub["murcko_scaffold"], sub["inchikey14"])

    sgkf = StratifiedGroupKFold(n_splits=5)
    oof_lr = np.zeros(len(y), dtype=np.float64)
    oof_rf = np.zeros(len(y), dtype=np.float64)
    oof_xgb = np.zeros(len(y), dtype=np.float64)

    for tr, va in sgkf.split(X, y, groups):
        scaler = StandardScaler()
        X_tr_s = scaler.fit_transform(X[tr])
        X_va_s = scaler.transform(X[va])

        lr = LogisticRegression(C=0.03, max_iter=1000, class_weight="balanced", random_state=42)
        lr.fit(X_tr_s, y[tr])
        oof_lr[va] = lr.predict_proba(X_va_s)[:, 1]

        rf = RandomForestClassifier(n_estimators=300, max_features="sqrt", class_weight="balanced", random_state=42, n_jobs=4)
        rf.fit(X[tr], y[tr])
        oof_rf[va] = rf.predict_proba(X[va])[:, 1]

        pos_w = (y[tr] == 0).sum() / max((y[tr] == 1).sum(), 1)
        xgb = XGBClassifier(
            n_estimators=250, max_depth=4, learning_rate=0.04, subsample=0.8, colsample_bytree=0.4,
            scale_pos_weight=pos_w, eval_metric="logloss", random_state=42, n_jobs=4,
        )
        xgb.fit(X[tr], y[tr])
        oof_xgb[va] = xgb.predict_proba(X[va])[:, 1]

    oof_ens = (oof_lr + oof_rf + oof_xgb) / 3.0
    ood_mask = ~sub["in_tahoe_100m"].to_numpy()

    # Temporal split (train <= 2005 / unknown, test > 2005)
    yr = pd.to_numeric(sub["first_approval_year"], errors="coerce")
    temp_tr = (yr <= 2005) | yr.isna()
    temp_te = yr > 2005
    temp_auroc = np.nan
    n_temp_pos, n_temp_neg = int((y[temp_te] == 1).sum()), int((y[temp_te] == 0).sum())
    if n_temp_pos >= 8 and n_temp_neg >= 8:
        sc_t = StandardScaler()
        lr_t = LogisticRegression(C=0.03, max_iter=1000, class_weight="balanced", random_state=42).fit(sc_t.fit_transform(X[temp_tr]), y[temp_tr])
        rf_t = RandomForestClassifier(n_estimators=300, max_features="sqrt", class_weight="balanced", random_state=42, n_jobs=4).fit(X[temp_tr], y[temp_tr])
        pos_w = (y[temp_tr] == 0).sum() / max((y[temp_tr] == 1).sum(), 1)
        xgb_t = XGBClassifier(n_estimators=250, max_depth=4, learning_rate=0.04, subsample=0.8, colsample_bytree=0.4, scale_pos_weight=pos_w, eval_metric="logloss", random_state=42, n_jobs=4).fit(X[temp_tr], y[temp_tr])
        p_t = (lr_t.predict_proba(sc_t.transform(X[temp_te]))[:, 1] + rf_t.predict_proba(X[temp_te])[:, 1] + xgb_t.predict_proba(X[temp_te])[:, 1]) / 3.0
        temp_auroc = float(roc_auc_score(y[temp_te], p_t))

    return {
        "endpoint": label_col,
        "n_total": int(len(y)),
        "n_pos": int(y.sum()),
        "n_neg": int((y == 0).sum()),
        "n_scaffolds": int(pd.Series(groups).nunique()),
        "scaffold_auroc_lr": round(float(roc_auc_score(y, oof_lr)), 4),
        "scaffold_auroc_rf": round(float(roc_auc_score(y, oof_rf)), 4),
        "scaffold_auroc_xgb": round(float(roc_auc_score(y, oof_xgb)), 4),
        "scaffold_auroc_sota_ens": round(float(roc_auc_score(y, oof_ens)), 4),
        "scaffold_auprc_sota_ens": round(float(average_precision_score(y, oof_ens)), 4),
        "scaffold_brier_sota_ens": round(float(brier_score_loss(y, oof_ens)), 4),
        "ood_non_tahoe_auroc_ens": round(float(roc_auc_score(y[ood_mask], oof_ens[ood_mask])), 4),
        "temporal_post2005_n": f"{n_temp_pos}+/{n_temp_neg}-",
        "temporal_post2005_auroc_ens": round(temp_auroc, 4) if np.isfinite(temp_auroc) else np.nan,
    }


def main() -> None:
    df = pd.read_csv(PROC_DIR / "organtox_master_drugs.csv")
    df_org = df[df["is_organic_small_mol"]].reset_index(drop=True)
    print(f"Building SOTA Multi-Fingerprint Chemistry features (1,718 dims) for {len(df_org):,} organic FDA drugs...")
    X_all = build_sota_chem_features(df_org)

    endpoints = [
        "label_liver_dili",
        "label_heart_dict",
        "label_heart_structural",
        "label_heart_arrhythmia",
        "label_kidney_nephro",
        "label_marrow_heme",
        "label_brain_neuro",
    ]
    res = pd.DataFrame([evaluate_endpoint(df_org, ep, X_all) for ep in endpoints])
    out = RES_DIR / "chemistry_only_scaffold_and_temporal_baselines.csv"
    res.to_csv(out, index=False)
    print("\n=== SOTA CHEMISTRY-ONLY NAM BASELINES (ECFP4 + MACCS + AtomPair + 15 PhysChem -> LR/RF/XGB Ensemble) ===")
    print(res.to_string(index=False))


if __name__ == "__main__":
    main()
