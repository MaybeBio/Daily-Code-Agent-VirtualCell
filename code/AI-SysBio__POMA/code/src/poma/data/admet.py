"""Curation, Bemis-Murcko scaffold splitting, SELFIES encoding, and normality auditing for TDC ADMET."""

from __future__ import annotations

from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import selfies as sf
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski, QED, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold

from poma.config import PROCESSED_DATA_DIR, RAW_DATA_DIR, load_config
from poma.data.transforms import CoordinateTransform, audit_continuous_distribution

RDLogger.DisableLog("rdApp.*")


def canonicalize_and_selfies(smiles: str) -> tuple[str | None, str | None]:
    """Convert raw SMILES -> (canonical_isomeric_smiles, SELFIES). Returns (None, None) if invalid."""
    if not isinstance(smiles, str) or not smiles.strip():
        return None, None
    mol = Chem.MolFromSmiles(smiles.strip())
    if mol is None:
        return None, None
    can_smi = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
    try:
        selfies_str = sf.encoder(can_smi)
    except Exception:
        try:
            plain_smi = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=False)
            selfies_str = sf.encoder(plain_smi)
        except Exception:
            selfies_str = None
    return can_smi, selfies_str


def murcko_scaffold_smiles(smiles: str) -> str:
    """Extract Bemis-Murcko generic framework SMILES for deterministic scaffold splitting."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return ""
    try:
        return MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)
    except Exception:
        return ""


def create_scaffold_train_val_split(
    df: pd.DataFrame,
    seed: int,
    val_frac: float = 0.125,
    smiles_col: str = "canonical_smiles",
) -> tuple[np.ndarray, np.ndarray]:
    """Reproduce TDC's seeded scaffold split partitioning `train_val` into `(train_idx, val_idx)`."""
    scaffolds: dict[str, list[int]] = defaultdict(list)
    for idx, smi in enumerate(df[smiles_col].tolist()):
        scaf = murcko_scaffold_smiles(smi)
        scaffolds[scaf].append(idx)

    # Sort scaffold buckets: large clusters (>= val_size) go deterministically to train;
    # smaller clusters are shuffled by `seed` so validation receives diverse unseen scaffolds.
    n_total = len(df)
    n_val = max(int(round(n_total * val_frac)), 1)
    n_train_target = n_total - n_val

    big_sets: list[list[int]] = []
    small_sets: list[list[int]] = []
    for scaf_key in sorted(scaffolds.keys()):
        group = scaffolds[scaf_key]
        if len(group) > n_val / 2:
            big_sets.append(group)
        else:
            small_sets.append(group)

    rng = np.random.default_rng(seed)
    perm = rng.permutation(len(small_sets))
    ordered_sets = big_sets + [small_sets[i] for i in perm]

    train_idx: list[int] = []
    val_idx: list[int] = []
    for group in ordered_sets:
        if len(train_idx) + len(group) <= n_train_target:
            train_idx.extend(group)
        else:
            val_idx.extend(group)

    return np.array(train_idx, dtype=np.int64), np.array(val_idx, dtype=np.int64)


def curate_tdc_admet(
    raw_dir: Path = RAW_DATA_DIR,
    out_dir: Path = PROCESSED_DATA_DIR / "tdc_admet",
    cfg: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Curate all 22 TDC ADMET endpoints, build 5-seed scaffold splits, and audit Gaussianity."""
    cfg = cfg or load_config()
    admet_cfg = cfg["tdc_admet"]["endpoints"]
    seeds: list[int] = cfg["seeds"]
    val_frac: float = float(cfg["tdc_admet"]["val_fraction_of_train_val"])
    group_root = raw_dir / "tdc_admet" / "admet_group"
    out_dir.mkdir(parents=True, exist_ok=True)

    summary_csv = out_dir / "admet_audit_summary.csv"
    multi_csv = out_dir / "admet_multiproperty_matrix.csv"
    if summary_csv.exists() and multi_csv.exists():
        summary_df = pd.read_csv(summary_csv)
        multi_df = pd.read_csv(multi_csv)
        return {
            "n_endpoints": len(summary_df),
            "n_unique_molecules": len(multi_df),
            "n_molecules_2plus_admet": int((multi_df["n_observed_admet_endpoints"] >= 2).sum()),
            "n_molecules_3plus_admet": int((multi_df["n_observed_admet_endpoints"] >= 3).sum()),
            "summary": summary_df.to_dict(orient="records"),
        }

    summary_rows: list[dict[str, Any]] = []
    all_compound_records: dict[str, dict[str, Any]] = {}

    for endpoint_id, meta in admet_cfg.items():
        ep_dir = group_root / endpoint_id
        tv_df = pd.read_csv(ep_dir / "train_val.csv")
        te_df = pd.read_csv(ep_dir / "test.csv")
        tv_df["official_split"] = "train_val"
        te_df["official_split"] = "test"
        full_df = pd.concat([tv_df, te_df], ignore_index=True)

        n_raw = len(full_df)
        n_missing_y = int(full_df["Y"].isna().sum())
        full_df = full_df[full_df["Y"].notna()].reset_index(drop=True)

        can_list: list[str | None] = []
        sf_list: list[str | None] = []
        for smi in full_df["Drug"].tolist():
            c_smi, s_str = canonicalize_and_selfies(smi)
            can_list.append(c_smi)
            sf_list.append(s_str)

        full_df["canonical_smiles"] = can_list
        full_df["selfies"] = sf_list
        n_invalid_mol = int(full_df["canonical_smiles"].isna().sum())
        full_df = full_df[full_df["canonical_smiles"].notna()].reset_index(drop=True)
        n_selfies_ok = int(full_df["selfies"].notna().sum())

        # Assign 5-seed train/val/test scaffold splits strictly within `train_val`
        tv_mask = full_df["official_split"] == "train_val"
        tv_sub = full_df[tv_mask].reset_index(drop=True)
        tv_positions = np.flatnonzero(tv_mask.to_numpy())

        for seed in seeds:
            col = f"split_seed{seed}"
            labels = np.full(len(full_df), "test", dtype=object)
            tr_rel, va_rel = create_scaffold_train_val_split(tv_sub, seed=seed, val_frac=val_frac)
            labels[tv_positions[tr_rel]] = "train"
            labels[tv_positions[va_rel]] = "val"
            full_df[col] = labels

        # Audit distribution on seed-1 training split only (zero test leakage)
        tr_y = full_df.loc[full_df["split_seed1"] == "train", "Y"].to_numpy(dtype=np.float64)
        row_info: dict[str, Any] = {
            "endpoint_id": endpoint_id,
            "display_name": meta["display_name"],
            "category": meta["category"],
            "task_type": meta["task_type"],
            "metric": meta["metric"],
            "units": meta["units"],
            "n_raw": n_raw,
            "n_missing_target": n_missing_y,
            "n_invalid_smiles": n_invalid_mol,
            "n_curated": len(full_df),
            "n_selfies_valid": n_selfies_ok,
            "n_train_seed1": int((full_df["split_seed1"] == "train").sum()),
            "n_val_seed1": int((full_df["split_seed1"] == "val").sum()),
            "n_test": int((full_df["official_split"] == "test").sum()),
        }

        if meta["task_type"] == "regression":
            bounds_cfg = meta.get("bounds")
            bounds_tuple = tuple(bounds_cfg) if bounds_cfg is not None else None
            audit = audit_continuous_distribution(tr_y, bounds=bounds_tuple)
            pref_tf = meta.get("preferred_transform") or audit.best_transform
            tf = CoordinateTransform(
                pref_tf,
                lower_bound=float(bounds_cfg[0]) if (bounds_cfg and bounds_cfg[0] is not None) else 0.0,
                upper_bound=float(bounds_cfg[1]) if (bounds_cfg and len(bounds_cfg) > 1 and bounds_cfg[1] is not None) else 100.0,
            ).fit(tr_y)
            full_df["Y_norm_seed1"] = tf.transform(full_df["Y"].to_numpy(dtype=np.float64))
            full_df["log_jacobian_seed1"] = tf.log_abs_det_jacobian(full_df["Y"].to_numpy(dtype=np.float64))
            row_info.update(
                {
                    "pos_rate_train": np.nan,
                    "raw_skewness": audit.raw_skewness,
                    "raw_excess_kurtosis": audit.raw_excess_kurtosis,
                    "raw_ks_stat": audit.raw_ks_stat,
                    "selected_transform": pref_tf,
                    "best_auto_transform": audit.best_transform,
                    "transformed_skewness": audit.transformed_skewness,
                    "transformed_excess_kurtosis": audit.transformed_excess_kurtosis,
                    "transformed_ks_stat": audit.transformed_ks_stat,
                    "heavy_tail_or_multimodal": audit.recommend_heavy_tail_or_mixture,
                }
            )
        else:
            row_info.update(
                {
                    "pos_rate_train": float(np.mean(tr_y)),
                    "raw_skewness": np.nan,
                    "raw_excess_kurtosis": np.nan,
                    "raw_ks_stat": np.nan,
                    "selected_transform": "bernoulli",
                    "best_auto_transform": "bernoulli",
                    "transformed_skewness": np.nan,
                    "transformed_excess_kurtosis": np.nan,
                    "transformed_ks_stat": np.nan,
                    "heavy_tail_or_multimodal": False,
                }
            )

        summary_rows.append(row_info)
        full_df.to_csv(out_dir / f"{endpoint_id}.csv", index=False)

        # Accumulate into unified multi-property compound table
        for smi, sf_s, y_val in zip(
            full_df["canonical_smiles"], full_df["selfies"], full_df["Y"]
        ):
            rec = all_compound_records.setdefault(
                smi, {"canonical_smiles": smi, "selfies": sf_s}
            )
            rec[endpoint_id] = float(y_val)

    # Build multi-property compound matrix with coupled experimental + physicochemical properties
    multi_rows: list[dict[str, Any]] = []
    for smi, rec in all_compound_records.items():
        mol = Chem.MolFromSmiles(smi)
        if mol is not None:
            rec["physchem_mw"] = float(Descriptors.MolWt(mol))
            rec["physchem_clogp"] = float(Crippen.MolLogP(mol))
            rec["physchem_tpsa"] = float(rdMolDescriptors.CalcTPSA(mol))
            rec["physchem_qed"] = float(QED.qed(mol))
            rec["physchem_fsp3"] = float(rdMolDescriptors.CalcFractionCSP3(mol))
            rec["physchem_hbd"] = float(Lipinski.NumHDonors(mol))
            rec["physchem_hba"] = float(Lipinski.NumHAcceptors(mol))
        n_exp = sum(1 for k in admet_cfg if k in rec)
        rec["n_observed_admet_endpoints"] = n_exp
        multi_rows.append(rec)

    multi_df = pd.DataFrame(multi_rows)
    multi_df.to_csv(out_dir / "admet_multiproperty_matrix.csv", index=False)

    summary_df = pd.DataFrame(summary_rows)
    summary_df.to_csv(out_dir / "admet_audit_summary.csv", index=False)

    n_multi_2plus = int((multi_df["n_observed_admet_endpoints"] >= 2).sum())
    n_multi_3plus = int((multi_df["n_observed_admet_endpoints"] >= 3).sum())

    return {
        "n_endpoints": len(summary_df),
        "n_unique_molecules": len(multi_df),
        "n_molecules_2plus_admet": n_multi_2plus,
        "n_molecules_3plus_admet": n_multi_3plus,
        "summary": summary_rows,
    }
