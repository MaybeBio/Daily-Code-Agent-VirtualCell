"""Curation & official 3-state relational evaluation for AbRank (Liu, Pelissier et al. 2026)
and AIntibody SARS-CoV-2 RBD Affinity + Kinetics + Developability (Erasmus et al., Nature Biotechnology 2026).

Provides:
1. `curate_aintibody_multimodal()`:
   - `Dataset 3`: Wet-lab characterized paired `(VH, VL)` antibodies against `SARSCoV2_RBD`
     with simultaneous:
       * 10 continuous coordinates (oriented so higher = more favorable therapeutic profile):
         `pKd_SPR`, `pKd_KinExA`, `log10_ka`, `neg_log10_kd`, `log10_abund_1nM`,
         `neg_HIC_RT`, `neg_BVP_score`, `Tm_C`, `Tagg_C`, `neg_ACSINS_dPW`.
       * Experimental technical replicate SPR uncertainty `sigma_pKd_SPR` derived by delta-method
         propagation from `KD_SPR` and `STDEV_SPR` across multi-replicate measurements.
       * 5 discrete 3-class clinical construct pass/questionable/fail coordinates
         (`0 = Failing`, `1 = Questionable`, `2 = Passing`) across `HIC`, `BVP`, `Tm`, `Tagg`, `AC-SINS`.
       * Composite `total_developability_score` and strict co-optimal therapeutic lead label
         (`KD_SPR <= 1.0 nM` AND `total_developability_score == 0`).
   - `Dataset 2`: `32,059` paired affinity-maturation clones across lineages `27F`, `28F`, `47F`
     with `10 nM` and `1 nM` relative abundance for discrete `LogiCA` CDR conditioning.
2. `load_abrank_unseen_ag_benchmark()`:
   - Loads `AbRank` `<50%` antigen / `<80%` lineage `unseen_ag` 3-state splits (`{-1, 0, +1}`)
     and builds a Coronavirus/RBD-free `AbRank` pretraining table (`0%` Spike/RBD antigen overlap)
     for strict zero-leakage antigen transfer onto `AIntibody`.
3. `evaluate_abrank_3state()`:
   - Official swap-symmetric per-antigen macro-averaged evaluator (`>= 5` pairs) for:
     * `sign_auc` (`+1` vs. `-1`),
     * `impact_auc` (`+-1` vs. `0`),
     * `ordinal_auc` (`-1 < 0 < +1`),
     * `selective_hit_auc` (`+1` vs. `{0, -1}`).
"""

from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

from poma.config import PROCESSED_DATA_DIR, RAW_DATA_DIR
from poma.data.antibodies import clean_aa_sequence
from poma.data.download import download_abrank, download_aintibody

SARS_COV2_RBD_SEQ = (
    "RVQPTESIVRFPNITNLCPFGEVFNATRFASVYAWNRKRISNCVADYSVLYNSASFSTFKCYGVSPTKLNDLCFTNVY"
    "ADSFVIRGDEVRQIAPGQTGKIADYNYKLPDDFTGCVIAWNSNNLDSKVGGNYNYLYRLFRKSNLKPFERDISTEIYQ"
    "AGSTPCNGVEGFNCYFPLQSYGFQPTNGVGYQPYRVVVLSFELLHAPATVCGPKKSTNLVKNKCVNF"
)

AINTIBODY_CONT_COLS = [
    "pKd_SPR",
    "pKd_KinExA",
    "log10_ka",
    "neg_log10_kd",
    "log10_abund_1nM",
    "neg_HIC_RT",
    "neg_BVP_score",
    "Tm_C",
    "Tagg_C",
    "neg_ACSINS_dPW",
]

AINTIBODY_CAT_COLS = [
    "cat_HIC",
    "cat_BVP",
    "cat_Tm",
    "cat_Tagg",
    "cat_ACSINS",
]


def seq_sha1_16(seq: str) -> str:
    return hashlib.sha1(seq.encode("ascii")).hexdigest()[:16]


def pair_sha1_16(vh: str, vl: str) -> str:
    return hashlib.sha1(f"{vh}|{vl}".encode("ascii")).hexdigest()[:16]


def _encode_construct_gate(series: pd.Series) -> np.ndarray:
    """Map `Failing -> 0`, `Questionable -> 1`, `Passing -> 2`, missing -> `-1`."""
    mapping = {"failing": 0, "fail": 0, "questionable": 1, "borderline": 1, "passing": 2, "pass": 2}
    out = np.full(len(series), -1, dtype=np.int64)
    for idx, val in enumerate(series):
        if pd.isna(val):
            continue
        key = str(val).strip().lower()
        if key in mapping:
            out[idx] = mapping[key]
    return out


def curate_aintibody_multimodal(
    raw_dir: Path = RAW_DATA_DIR,
    processed_dir: Path = PROCESSED_DATA_DIR,
) -> dict[str, pd.DataFrame]:
    """Curate AIntibody Dataset 3 (wet-lab kinetics + 5-assay developability) and Dataset 2 (32K AM clones)."""
    ain_dir = download_aintibody(raw_dir)
    xlsx_path = ain_dir / "41587_2026_3238_MOESM4_ESM.xlsx"
    out_dir = processed_dir / "aintibody"
    out_dir.mkdir(parents=True, exist_ok=True)

    d3_csv = out_dir / "aintibody_d3_multimodal.csv"
    d2_csv = out_dir / "aintibody_d2_display.csv"
    if d3_csv.exists() and d2_csv.exists():
        df_d3 = pd.read_csv(d3_csv)
        df_d2 = pd.read_csv(d2_csv)
        return {
            "d3": df_d3,
            "d2": df_d2,
            "d3_multimodal": df_d3,
            "d2_display": df_d2,
        }

    xl = pd.ExcelFile(xlsx_path)
    d3 = xl.parse("Dataset 3", header=1)
    d3["vh_clean"] = d3["sequence_aa_heavy"].map(clean_aa_sequence)
    d3["vl_clean"] = d3["sequence_aa_light"].map(clean_aa_sequence)
    d3 = d3[(d3["vh_clean"] != "") & (d3["vl_clean"] != "")].reset_index(drop=True)

    kd_spr = pd.to_numeric(d3["KD_SPR"], errors="coerce")
    # Valid SPR measurements (`0 < KD_SPR <= 1e-6 M`, excluding non-binder sentinel values)
    valid_spr = kd_spr.notna() & (kd_spr > 0.0) & (kd_spr <= 1.0e-6)
    pkd_spr = np.where(valid_spr, -np.log10(np.clip(kd_spr.to_numpy(dtype=float), 1e-14, 1.0)), np.nan)

    stdev_spr = pd.to_numeric(d3["STDEV_SPR"], errors="coerce")
    n_spr = pd.to_numeric(d3["n_spr"], errors="coerce")
    valid_rep = valid_spr & stdev_spr.notna() & (stdev_spr > 0.0) & (n_spr.fillna(1.0) >= 2.0)
    # Delta-method standard deviation in log10(KD) = STDEV_SPR / (KD_SPR * ln(10))
    sigma_pkd_spr = np.where(
        valid_rep,
        stdev_spr.to_numpy(dtype=float) / (np.clip(kd_spr.to_numpy(dtype=float), 1e-14, 1.0) * np.log(10.0)),
        np.nan,
    )

    kd_kin = pd.to_numeric(d3["KD_KinExA"], errors="coerce")
    valid_kin = kd_kin.notna() & (kd_kin > 0.0) & (kd_kin <= 1.0e-6)
    pkd_kin = np.where(valid_kin, -np.log10(np.clip(kd_kin.to_numpy(dtype=float), 1e-14, 1.0)), np.nan)

    ka = pd.to_numeric(d3["mean_ka"], errors="coerce")
    log10_ka = np.where(ka.notna() & (ka > 0.0), np.log10(np.clip(ka.to_numpy(dtype=float), 1.0, 1e10)), np.nan)

    kd_off = pd.to_numeric(d3["mean_kd"], errors="coerce")
    neg_log10_kd = np.where(kd_off.notna() & (kd_off > 0.0), -np.log10(np.clip(kd_off.to_numpy(dtype=float), 1e-8, 10.0)), np.nan)

    ab1 = pd.to_numeric(d3["relative_abundance_1nM"], errors="coerce")
    log10_abund_1nm = np.where(ab1.notna() & (ab1 >= 0.0), np.log10(np.clip(ab1.to_numpy(dtype=float), 1e-6, 1.0) + 1e-5), np.nan)

    hic = pd.to_numeric(d3["HIC RT in gradient (min)"], errors="coerce")
    bvp = pd.to_numeric(d3["average BVP score"], errors="coerce")
    tm = pd.to_numeric(d3["Tm, C"], errors="coerce")
    tagg = pd.to_numeric(d3["Tagg, C"], errors="coerce")
    dpw = pd.to_numeric(d3["average dPW"], errors="coerce")
    tot_dev = pd.to_numeric(d3["total_developability_score"], errors="coerce")

    out_d3 = pd.DataFrame(
        {
            "antibody_id": d3["ID"].astype(str),
            "paper_team": d3["PAPER_ID"].fillna(d3["company_group"]).astype(str),
            "challenge_str": d3["Challenge"].fillna(d3["challenge"]).astype(str).str.strip(),
            "lineage_cluster": d3["cluster"].fillna("DeNovo_or_Humanized").astype(str).str.strip(),
            "vh_clean": d3["vh_clean"],
            "vl_clean": d3["vl_clean"],
            "cdr1_h": d3["cdr1_aa_heavy"].fillna("").astype(str),
            "cdr2_h": d3["cdr2_aa_heavy"].fillna("").astype(str),
            "cdr3_h": d3["cdr3_aa_heavy"].fillna("").astype(str),
            "cdr1_l": d3["cdr1_aa_light"].fillna("").astype(str),
            "cdr2_l": d3["cdr2_aa_light"].fillna("").astype(str),
            "cdr3_l": d3["cdr3_aa_light"].fillna("").astype(str),
            "ag_seq": SARS_COV2_RBD_SEQ,
            "KD_SPR_M": np.where(valid_spr, kd_spr.to_numpy(dtype=float), np.nan),
            "pKd_SPR": pkd_spr,
            "sigma_pKd_SPR": sigma_pkd_spr,
            "pKd_KinExA": pkd_kin,
            "log10_ka": log10_ka,
            "neg_log10_kd": neg_log10_kd,
            "log10_abund_1nM": log10_abund_1nm,
            "neg_HIC_RT": -hic.to_numpy(dtype=float),
            "neg_BVP_score": -bvp.to_numpy(dtype=float),
            "Tm_C": tm.to_numpy(dtype=float),
            "Tagg_C": tagg.to_numpy(dtype=float),
            "neg_ACSINS_dPW": -dpw.to_numpy(dtype=float),
            "cat_HIC": _encode_construct_gate(d3["construct performance, HIC RT"]),
            "cat_BVP": _encode_construct_gate(d3["construct performance, BVP"]),
            "cat_Tm": _encode_construct_gate(d3["construct performance, Tm"]),
            "cat_Tagg": _encode_construct_gate(d3["construct performance, Tagg"]),
            "cat_ACSINS": _encode_construct_gate(d3["construct performance, AC-SINS"]),
            "total_developability_score": tot_dev.to_numpy(dtype=float),
        }
    )
    # Deduplicate exact `(vh_clean, vl_clean)` pairs keeping most complete measurement row
    out_d3["_n_obs"] = out_d3[AINTIBODY_CONT_COLS].notna().sum(axis=1)
    out_d3 = (
        out_d3.sort_values("_n_obs", ascending=False)
        .drop_duplicates(["vh_clean", "vl_clean"])
        .drop(columns=["_n_obs"])
        .reset_index(drop=True)
    )
    out_d3["co_optimal_sub1nM"] = (
        (out_d3["KD_SPR_M"] <= 1.0e-9) & (out_d3["total_developability_score"] == 0.0)
    ).astype(int)
    out_d3.to_csv(d3_csv, index=False)

    d2 = xl.parse("Dataset 2", header=1)
    d2["vh_clean"] = d2["sequence_aa_heavy"].map(clean_aa_sequence)
    d2["vl_clean"] = d2["sequence_aa_light"].map(clean_aa_sequence)
    d2 = d2[(d2["vh_clean"] != "") & (d2["vl_clean"] != "")].reset_index(drop=True)
    ab10_2 = pd.to_numeric(d2["relative_abundance_10nM"], errors="coerce").fillna(0.0).to_numpy(dtype=float)
    ab1_2 = pd.to_numeric(d2["relative_abundance_1nM"], errors="coerce").fillna(0.0).to_numpy(dtype=float)
    out_d2 = pd.DataFrame(
        {
            "vh_clean": d2["vh_clean"],
            "vl_clean": d2["vl_clean"],
            "cdr3_h": d2["cdr3_aa_heavy"].fillna("").astype(str),
            "cdr3_l": d2["cdr3_aa_light"].fillna("").astype(str),
            "cluster_cdr3_heavy": d2["cluster_cdr3_heavy"].fillna("").astype(str),
            "log10_abund_10nM": np.log10(np.clip(ab10_2, 0.0, 1.0) + 1e-5),
            "log10_abund_1nM": np.log10(np.clip(ab1_2, 0.0, 1.0) + 1e-5),
        }
    )
    out_d2.to_csv(d2_csv, index=False)

    return {"d3": out_d3, "d2": out_d2, "d3_multimodal": out_d3, "d2_display": out_d2}


def load_abrank_unseen_ag_benchmark(raw_dir: Path = RAW_DATA_DIR) -> dict[str, pd.DataFrame]:
    """Load AbRank `assays_kd.tsv`, `<50%` antigen / `<80%` lineage `unseen_ag` splits,
    and construct a Coronavirus/Spike/RBD-excluded pretraining partition for zero-leakage transfer."""
    ab_dir = download_abrank(raw_dir)
    if not (ab_dir / "assays_kd.tsv").exists() and (ab_dir / "repo" / "data" / "benchmark" / "assays_kd.tsv").exists():
        ab_dir = ab_dir / "repo" / "data" / "benchmark"
    if not (ab_dir / "assays_kd.tsv").exists():
        raise FileNotFoundError(
            f"AbRank benchmark table `assays_kd.tsv` not found under {ab_dir}. "
            "Set `ABRANK_DIR=/path/to/Abrank` or place `assays_kd.tsv` and `unseen_ag/*.tsv` in `data/raw/abrank/`."
        )

    kd = pd.read_csv(ab_dir / "assays_kd.tsv", sep="\t", low_memory=False)
    kd["Ab_light_chain_seq"] = kd["Ab_light_chain_seq"].fillna("").astype(str)
    sp_dir = ab_dir / "unseen_ag" if (ab_dir / "unseen_ag").exists() else (ab_dir / "splits" / "unseen_ag")

    out: dict[str, pd.DataFrame] = {"assays_kd": kd}
    for name in ("train", "val", "test", "test_candidates", "test_pointwise"):
        fp = sp_dir / f"{name}.tsv"
        if fp.exists():
            out[name] = pd.read_csv(fp, sep="\t", low_memory=False)

    # Zero-leakage pretraining corpus excluding ALL Coronavirus / SARS / Spike / RBD records
    ag_str = (kd["Ag_name"].astype(str) + " " + kd["Ag_group"].astype(str) + " " + kd["Dataset"].astype(str)).str.lower()
    non_cov_mask = ~ag_str.str.contains("sars|cov|rbd|spike|aintibody|shanker|kirby")
    out["assays_kd_no_coronavirus"] = kd[non_cov_mask].reset_index(drop=True)
    return out


def evaluate_abrank_3state(
    split_df: pd.DataFrame,
    pred_diff: np.ndarray,
    pred_impact: np.ndarray | None = None,
    min_pairs_per_antigen: int = 5,
) -> dict[str, float]:
    """Official AbRank swap-symmetric per-antigen macro-averaged 3-state evaluator (`>= 5` pairs)."""
    if pred_impact is None:
        pred_impact = np.abs(pred_diff)

    df = split_df.copy()
    df["_pdiff"] = np.asarray(pred_diff, dtype=float)
    df["_pimp"] = np.asarray(pred_impact, dtype=float)
    ag_col = "Ag_group_1" if "Ag_group_1" in df.columns else "Ag_name_1"

    sign_aucs, impact_aucs, ordinal_aucs, hit_aucs = [], [], [], []
    for _, grp in df.groupby(ag_col):
        if len(grp) < min_pairs_per_antigen:
            continue
        y = grp["label"].to_numpy(dtype=int)
        d = grp["_pdiff"].to_numpy(dtype=float)
        q = grp["_pimp"].to_numpy(dtype=float)

        # 1. Directional Sign AUC (+1 vs -1)
        m_pm = (y == 1) | (y == -1)
        if int((y == 1).sum()) >= 2 and int((y == -1).sum()) >= 2:
            sign_aucs.append(float(roc_auc_score((y[m_pm] == 1).astype(int), d[m_pm])))

        # 2. Hot-Spot Impact AUC (+-1 vs 0)
        y_imp = (y != 0).astype(int)
        if int((y_imp == 1).sum()) >= 2 and int((y_imp == 0).sum()) >= 2:
            impact_aucs.append(float(roc_auc_score(y_imp, q)))

        # 3. 3-Class Pairwise Ordinal Concordance (-1 < 0 < +1)
        ord_num, ord_den = 0.0, 0.0
        for lo_c, hi_c in [(-1, 0), (0, 1), (-1, 1)]:
            d_lo = d[y == lo_c]
            d_hi = d[y == hi_c]
            if len(d_lo) > 0 and len(d_hi) > 0:
                diff_grid = d_hi[:, None] - d_lo[None, :]
                ord_num += float((diff_grid > 0).sum() + 0.5 * (diff_grid == 0).sum())
                ord_den += float(diff_grid.size)
        if ord_den >= 5.0:
            ordinal_aucs.append(ord_num / ord_den)

        # 4. Selective Hit AUC (+1 vs {0, -1})
        y_hit = (y == 1).astype(int)
        if int((y_hit == 1).sum()) >= 2 and int((y_hit == 0).sum()) >= 2:
            hit_aucs.append(float(roc_auc_score(y_hit, d)))

    return {
        "sign_auc": float(np.mean(sign_aucs)) if sign_aucs else float("nan"),
        "impact_auc": float(np.mean(impact_aucs)) if impact_aucs else float("nan"),
        "ordinal_auc": float(np.mean(ordinal_aucs)) if ordinal_aucs else float("nan"),
        "selective_hit_auc": float(np.mean(hit_aucs)) if hit_aucs else float("nan"),
        "num_evaluable_antigens": float(len(ordinal_aucs)),
    }
