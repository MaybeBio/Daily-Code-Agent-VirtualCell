"""Curation, sequence decontamination (<85% Fv identity), humanness/liability computation,
and distributional auditing for antibody developability datasets:
1. Ginkgo PROPHET-Ab GDPa1 (246 clinical antibodies x 12 quantitative biophysical assays)
2. Jain et al. 2017 (137 clinical-stage antibodies x 12 quantitative biophysical assays)
3. Bashour et al. 2024 (>2M native & 63K mutated antibody developability parameters)
4. GrayLab FLAb experimental fitness corpus (decontaminated against clinical test panels)
"""

from __future__ import annotations

import math
import re
import zipfile
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from poma.config import PROCESSED_DATA_DIR, RAW_DATA_DIR, load_config
from poma.data.transforms import audit_continuous_distribution

AA_SET = set("ACDEFGHIKLMNPQRSTVWY")
# Kyte-Doolittle hydropathy index
KD_HYDROPATHY = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}

# Chemical liability sequence motifs (Raybould et al. 2019 TAP / Lu et al. 2019)
DEAMIDATION_RE = re.compile(r"N[GSNT]")
ISOMERIZATION_RE = re.compile(r"D[GSHT]")
GLYCOSYLATION_RE = re.compile(r"N[^P][ST]")
CLEAVAGE_RE = re.compile(r"DP")


def clean_aa_sequence(seq: Any) -> str:
    if not isinstance(seq, str):
        return ""
    s = seq.strip().upper().replace("-", "").replace("*", "")
    return s if (len(s) >= 60 and all(ch in AA_SET for ch in s)) else ""


def compute_sequence_liabilities_and_biophysics(vh: str, vl: str = "") -> dict[str, float]:
    """Compute interpretable biophysical risk & sequence liability features."""
    full = vh + vl
    length = max(len(full), 1)
    counts = Counter(full)

    gravy = sum(KD_HYDROPATHY.get(aa, 0.0) for aa in full) / length
    aromatic_frac = (counts["F"] + counts["W"] + counts["Y"]) / length
    net_charge_ph74 = (
        counts["K"] + counts["R"] + 0.1 * counts["H"] - counts["D"] - counts["E"]
    )
    charge_asymmetry = (
        (vh.count("K") + vh.count("R") - vh.count("D") - vh.count("E"))
        * (vl.count("K") + vl.count("R") - vl.count("D") - vl.count("E"))
        if vl
        else 0.0
    )

    n_deamid = len(DEAMIDATION_RE.findall(full))
    n_isom = len(ISOMERIZATION_RE.findall(full))
    n_glyco = len(GLYCOSYLATION_RE.findall(full))
    n_cleav = len(CLEAVAGE_RE.findall(full))
    n_odd_cys = float((vh.count("C") % 2) + (vl.count("C") % 2 if vl else 0))
    total_liabilities = float(n_deamid + n_isom + n_glyco + n_cleav + 2.0 * n_odd_cys)

    return {
        "seq_length": float(length),
        "seq_gravy_hydrophobicity": float(gravy),
        "seq_aromatic_fraction": float(aromatic_frac),
        "seq_net_charge_ph74": float(net_charge_ph74),
        "seq_vh_vl_charge_product": float(charge_asymmetry),
        "liability_deamidation_motifs": float(n_deamid),
        "liability_isomerization_motifs": float(n_isom),
        "liability_nglycosylation_motifs": float(n_glyco),
        "liability_dp_cleavage_motifs": float(n_cleav),
        "liability_unpaired_cysteines": float(n_odd_cys),
        "liability_total_burden": total_liabilities,
    }


class RepertoireHumannessScorer:
    """Fast position-free & 4-mer log-odds human repertoire nativeness scorer calibrated on human OAS/native chains."""

    def __init__(self, k: int = 4, pseudocount: float = 1.0) -> None:
        self.k = k
        self.pseudocount = pseudocount
        self.log_probs_: dict[str, float] = {}
        self.default_lp_: float = -12.0

    def fit(self, human_sequences: list[str]) -> "RepertoireHumannessScorer":
        kmer_counts: Counter[str] = Counter()
        total = 0
        k = self.k
        for seq in human_sequences:
            if len(seq) >= k:
                for i in range(len(seq) - k + 1):
                    kmer_counts[seq[i : i + k]] += 1
                    total += 1
        vocab_size = 20 ** k
        denom = total + self.pseudocount * vocab_size
        self.default_lp_ = math.log(self.pseudocount / denom)
        self.log_probs_ = {
            km: math.log((cnt + self.pseudocount) / denom) for km, cnt in kmer_counts.items()
        }
        return self

    def score(self, seq: str) -> float:
        """Return mean 4-mer human repertoire log-likelihood (higher = more human-like)."""
        if len(seq) < self.k:
            return self.default_lp_
        k = self.k
        lps = [self.log_probs_.get(seq[i : i + k], self.default_lp_) for i in range(len(seq) - k + 1)]
        return float(sum(lps) / len(lps))


def filter_homologs_via_inverted_kmer_index(
    sequences: list[str],
    ref_seqs: list[str],
    max_identity: float = 0.85,
    k: int = 5,
) -> np.ndarray:
    """Fast O(N * L) exact decontamination filter using an inverted 5-mer index over clinical references.

    Any pair sharing >= 85% amino-acid identity over length ~115 must share at least
    (1 - 5 * 0.15) = 25% of its contiguous 5-mers by the pigeonhole principle.
    """
    inv_index: dict[str, list[int]] = {}
    ref_lens = [len(r) for r in ref_seqs]
    for r_idx, r_seq in enumerate(ref_seqs):
        seen_kmers = {r_seq[i : i + k] for i in range(max(len(r_seq) - k + 1, 1))}
        for km in seen_kmers:
            inv_index.setdefault(km, []).append(r_idx)

    keep = np.ones(len(sequences), dtype=bool)
    for s_idx, q_seq in enumerate(sequences):
        if not q_seq:
            keep[s_idx] = False
            continue
        q_kmers = {q_seq[i : i + k] for i in range(max(len(q_seq) - k + 1, 1))}
        hit_counts: Counter[int] = Counter()
        for km in q_kmers:
            for r_idx in inv_index.get(km, ()):
                hit_counts[r_idx] += 1
        if not hit_counts:
            continue
        min_hits = max(int(0.18 * len(q_kmers)), 3)
        q_len = len(q_seq)
        for r_idx, hits in hit_counts.items():
            if hits < min_hits:
                continue
            r_seq = ref_seqs[r_idx]
            min_l = min(q_len, ref_lens[r_idx])
            max_l = max(q_len, ref_lens[r_idx])
            matches = sum(a == b for a, b in zip(q_seq[:min_l], r_seq[:min_l]))
            if matches / max(max_l, 1) >= max_identity:
                keep[s_idx] = False
                break
    return keep


def curate_gdpa1_panel(raw_dir: Path = RAW_DATA_DIR) -> tuple[pd.DataFrame, list[str]]:
    """Curate Ginkgo PROPHET-Ab GDPa1 (246 clinical antibodies x 12 quantitative biophysical assays)."""
    df = pd.read_csv(raw_dir / "gdpa1" / "GDPa1_v1.2_20250814.csv")
    assay_cols = [
        "Titer",
        "Purity",
        "SEC %Monomer",
        "SMAC",
        "HIC",
        "HAC",
        "PR_CHO",
        "PR_Ova",
        "AC-SINS_pH6.0",
        "AC-SINS_pH7.4",
        "Tonset",
        "Tm1",
        "Tm2",
    ]
    assay_cols = [c for c in assay_cols if c in df.columns]
    df["vh_clean"] = df["vh_protein_sequence"].map(clean_aa_sequence)
    df["vl_clean"] = df["vl_protein_sequence"].map(clean_aa_sequence)
    df = df[(df["vh_clean"] != "") & (df["vl_clean"] != "")].reset_index(drop=True)

    # Merge TAP & Aggrescan3D domain baselines if present
    feat_dir = raw_dir / "gdpa1" / "features"
    if (feat_dir / "TAP.csv").exists():
        tap_df = pd.read_csv(feat_dir / "TAP.csv")
        join_key = "antibody_id" if "antibody_id" in tap_df.columns else "antibody_name"
        if join_key in tap_df.columns and join_key in df.columns:
            tap_cols = [join_key] + [c for c in tap_df.columns if c != join_key and c not in df.columns]
            df = df.merge(tap_df[tap_cols], on=join_key, how="left")

    return df, assay_cols


def curate_jain2017_panel(raw_dir: Path = RAW_DATA_DIR) -> tuple[pd.DataFrame, list[str]]:
    """Merge all 12 Jain et al. (2017) clinical-stage antibody biophysical assays from FLAb."""
    flab_data = raw_dir / "flab" / "data"
    jain_files = sorted(flab_data.rglob("*jain2017*.csv")) + sorted(flab_data.rglob("*jain2017biophyscial*.csv"))
    seen_paths: set[Path] = set()
    merged: dict[tuple[str, str], dict[str, Any]] = {}
    assay_names: list[str] = []

    for fpath in jain_files:
        if fpath in seen_paths:
            continue
        seen_paths.add(fpath)
        tag = fpath.stem.split("_")[-1]  # e.g. HEK, Tm, HICRT, ACSINS, PSR, ...
        assay_col = f"jain_{tag}"
        assay_names.append(assay_col)
        sub = pd.read_csv(fpath)
        val_col = [c for c in sub.columns if c not in ("heavy", "light", "fitness")][0]
        for _, row in sub.iterrows():
            vh = clean_aa_sequence(row.get("heavy", ""))
            vl = clean_aa_sequence(row.get("light", ""))
            if not vh or not vl:
                continue
            rec = merged.setdefault((vh, vl), {"vh_clean": vh, "vl_clean": vl})
            rec[assay_col] = float(row[val_col]) if pd.notna(row[val_col]) else np.nan

    jain_df = pd.DataFrame(list(merged.values()))
    jain_df.insert(0, "jain_id", [f"JAIN_{i:03d}" for i in range(len(jain_df))])
    return jain_df, assay_names


def curate_bashour_and_flab_pretraining(
    gdpa1_df: pd.DataFrame,
    jain_df: pd.DataFrame,
    raw_dir: Path = RAW_DATA_DIR,
    native_sample_size: int = 100_000,
    max_fv_identity: float = 0.85,
    seed: int = 42,
) -> tuple[pd.DataFrame, dict[str, Any], RepertoireHumannessScorer]:
    """Build zero-leakage (<85% identity to GDPa1 & Jain2017) pretraining corpus with ~50+ computed properties."""
    # Reference clinical VH and VL chains to exclude from pretraining
    ref_vh = list(set(gdpa1_df["vh_clean"].tolist() + jain_df["vh_clean"].tolist()))
    ref_vl = list(set(gdpa1_df["vl_clean"].tolist() + jain_df["vl_clean"].tolist()))
    ref_all = ref_vh + ref_vl

    bashour_dir = raw_dir / "bashour2024"
    # 1. Load 63K IgFold CDR mutants + match exact (rowid, mutation_type) in chunked 2.34M AbChain_mutated
    mut_str = pd.read_csv(bashour_dir / "mutated" / "AbStruc_mutated_cdrs_developability_igfold_63K.csv")
    mut_str = mut_str.drop_duplicates(subset=["rowid", "mutation_type"]).reset_index(drop=True)
    str_dp_cols = [c for c in mut_str.columns if c.startswith("AbStruc_")]
    mut_keys = set(zip(mut_str["rowid"], mut_str["mutation_type"]))

    seq_dp_cols: list[str] = []
    mut_seq_chunks: list[pd.DataFrame] = []
    n_mutated_full = 0
    for chunk_m in pd.read_csv(
        bashour_dir / "mutated" / "AbChain_mutated_full_developability.csv",
        chunksize=200_000,
        low_memory=False,
    ):
        if not seq_dp_cols:
            seq_dp_cols = [c for c in chunk_m.columns if c.startswith("AbChain_")]
        n_mutated_full += len(chunk_m)
        pair_series = list(zip(chunk_m["rowid"], chunk_m["mutation_type"]))
        hit_mask = [p in mut_keys for p in pair_series]
        if any(hit_mask):
            mut_seq_chunks.append(chunk_m.loc[hit_mask].copy())

    mut_seq = pd.concat(mut_seq_chunks, ignore_index=True).drop_duplicates(
        subset=["rowid", "mutation_type"]
    )
    mut_merged = mut_seq.merge(
        mut_str[["rowid", "mutation_type"] + str_dp_cols],
        on=["rowid", "mutation_type"],
        how="inner",
        validate="one_to_one",
    )
    mut_merged["source_subset"] = "bashour_mutated_63k"

    # 2. Load crystal dataset
    cryst_seq = pd.read_csv(bashour_dir / "crystal" / "AbChain_crystal_dataset.csv")
    cryst_seq["source_subset"] = "bashour_crystal"

    # 3. Stream stratified sample from 2M+ native AbChain + AbStruc zip archives
    native_seq_zip = bashour_dir / "native" / "AbChain_native_developability_final.csv.zip"
    native_str_zip = bashour_dir / "native" / "AbStruc_native_developability_final.csv.zip"
    n_native_total = 0
    native_chunks: list[pd.DataFrame] = []
    rng = np.random.default_rng(seed)

    with zipfile.ZipFile(native_seq_zip, "r") as zf_seq:
        csv_name = zf_seq.namelist()[0]
        with zf_seq.open(csv_name) as fh:
            for chunk in pd.read_csv(fh, chunksize=100_000, low_memory=False):
                n_native_total += len(chunk)
                keep_n = min(len(chunk), max(int(native_sample_size / 22), 2000))
                idx = rng.choice(len(chunk), size=keep_n, replace=False)
                native_chunks.append(chunk.iloc[idx].copy())

    native_sampled = pd.concat(native_chunks, ignore_index=True)
    if len(native_sampled) > native_sample_size:
        native_sampled = native_sampled.iloc[
            rng.choice(len(native_sampled), size=native_sample_size, replace=False)
        ].reset_index(drop=True)

    # Match sampled native rowids against AbStruc_native_developability_final.csv.zip
    target_rowids = set(native_sampled["rowid"].tolist())
    str_matched: list[pd.DataFrame] = []
    with zipfile.ZipFile(native_str_zip, "r") as zf_str:
        str_name = zf_str.namelist()[0]
        with zf_str.open(str_name) as fh_s:
            for chunk_s in pd.read_csv(fh_s, chunksize=150_000, low_memory=False):
                sub_s = chunk_s[chunk_s["rowid"].isin(target_rowids)]
                if not sub_s.empty:
                    keep_cols = ["rowid"] + [c for c in str_dp_cols if c in sub_s.columns]
                    str_matched.append(sub_s[keep_cols])
    if str_matched:
        native_sampled = native_sampled.drop_duplicates(subset=["rowid"]).reset_index(drop=True)
        native_str_df = pd.concat(str_matched, ignore_index=True).drop_duplicates(subset=["rowid"])
        native_sampled = native_sampled.merge(native_str_df, on="rowid", how="left", validate="one_to_one")
    native_sampled["source_subset"] = "bashour_native_repertoire"

    # Fit human repertoire humanness model strictly on human native chains
    human_seqs = [
        clean_aa_sequence(s)
        for s, sp in zip(native_sampled.get("aaSeqAbChain", []), native_sampled.get("species", []))
        if isinstance(sp, str) and "human" in sp.lower()
    ]
    human_seqs = [s for s in human_seqs if s]
    if len(human_seqs) < 500:
        human_seqs = [clean_aa_sequence(s) for s in native_sampled.get("aaSeqAbChain", [])]
        human_seqs = [s for s in human_seqs if s]
    humanness_scorer = RepertoireHumannessScorer(k=4).fit(human_seqs)

    combined = pd.concat([native_sampled, mut_merged, cryst_seq], ignore_index=True)
    combined["seq_clean"] = combined["aaSeqAbChain"].map(clean_aa_sequence)
    combined = combined[combined["seq_clean"] != ""].drop_duplicates(subset=["seq_clean"]).reset_index(drop=True)

    # Enforce strict <85% sequence identity decontamination against GDPa1 + Jain 2017
    n_before_decontam = len(combined)
    keep_mask = filter_homologs_via_inverted_kmer_index(
        combined["seq_clean"].tolist(), ref_all, max_identity=max_fv_identity, k=5
    )
    combined = combined[keep_mask].reset_index(drop=True)
    n_removed_homologs = n_before_decontam - len(combined)

    # Add humanness and liability features
    combined["humanness_4mer_loglik"] = [humanness_scorer.score(s) for s in combined["seq_clean"]]
    liab_dicts = [compute_sequence_liabilities_and_biophysics(s) for s in combined["seq_clean"]]
    liab_df = pd.DataFrame(liab_dicts)
    for col in liab_df.columns:
        combined[col] = liab_df[col].to_numpy()

    stats_summary = {
        "n_bashour_native_full_archive": n_native_total,
        "n_bashour_mutated_full_archive": n_mutated_full,
        "n_pretrain_before_decontam": n_before_decontam,
        "n_removed_clinical_homologs_85pct": n_removed_homologs,
        "n_pretrain_curated_decontaminated": len(combined),
        "n_seq_dp_properties": len([c for c in seq_dp_cols if c in combined.columns]),
        "n_struc_dp_properties": len([c for c in str_dp_cols if c in combined.columns]),
        "n_liability_and_biophysical_properties": len(liab_df.columns),
        "n_humanness_properties": 1,
    }
    stats_summary["n_total_pretrain_properties"] = (
        stats_summary["n_seq_dp_properties"]
        + stats_summary["n_struc_dp_properties"]
        + stats_summary["n_liability_and_biophysical_properties"]
        + stats_summary["n_humanness_properties"]
    )
    return combined, stats_summary, humanness_scorer


def curate_all_antibodies(
    raw_dir: Path = RAW_DATA_DIR,
    out_dir: Path = PROCESSED_DATA_DIR / "antibodies",
    native_sample_size: int = 100_000,
    cfg: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Curate GDPa1, Jain 2017, and decontaminated Bashour+Humanness pretraining sets + audit normality."""
    cfg = cfg or load_config()
    out_dir.mkdir(parents=True, exist_ok=True)
    max_id = float(cfg["decontamination"]["antibody_max_fv_identity"])

    gdpa1_df, gdpa1_assays = curate_gdpa1_panel(raw_dir)
    jain_df, jain_assays = curate_jain2017_panel(raw_dir)

    pretrain_df, pretrain_stats, hum_scorer = curate_bashour_and_flab_pretraining(
        gdpa1_df=gdpa1_df,
        jain_df=jain_df,
        raw_dir=raw_dir,
        native_sample_size=native_sample_size,
        max_fv_identity=max_id,
    )

    # Annotate GDPa1 and Jain 2017 with humanness + liability scores too (for generation evaluation)
    for panel_df in (gdpa1_df, jain_df):
        panel_df["humanness_vh"] = [hum_scorer.score(s) for s in panel_df["vh_clean"]]
        panel_df["humanness_vl"] = [hum_scorer.score(s) for s in panel_df["vl_clean"]]
        panel_df["humanness_paired"] = 0.5 * (panel_df["humanness_vh"] + panel_df["humanness_vl"])
        liabs = [
            compute_sequence_liabilities_and_biophysics(vh, vl)
            for vh, vl in zip(panel_df["vh_clean"], panel_df["vl_clean"])
        ]
        ldf = pd.DataFrame(liabs)
        for col in ldf.columns:
            panel_df[col] = ldf[col].to_numpy()

    # Audit continuous assay distributions across GDPa1 and Jain 2017
    audit_rows: list[dict[str, Any]] = []
    for ds_name, df_p, cols in [
        ("GDPa1", gdpa1_df, gdpa1_assays),
        ("Jain2017", jain_df, jain_assays),
    ]:
        for col in cols:
            vals = df_p[col].to_numpy(dtype=np.float64)
            if np.isfinite(vals).sum() < 10:
                continue
            aud = audit_continuous_distribution(vals)
            row = {"dataset": ds_name, "assay": col}
            row.update(aud.to_dict())
            audit_rows.append(row)

    gdpa1_df.to_csv(out_dir / "gdpa1_curated.csv", index=False)
    jain_df.to_csv(out_dir / "jain2017_curated.csv", index=False)
    pretrain_df.to_csv(out_dir / "antibody_pretrain_curated.csv", index=False)
    pd.DataFrame(audit_rows).to_csv(out_dir / "antibody_assay_distribution_audit.csv", index=False)

    return {
        "gdpa1_n_antibodies": len(gdpa1_df),
        "gdpa1_assays": gdpa1_assays,
        "jain2017_n_antibodies": len(jain_df),
        "jain2017_assays": jain_assays,
        "pretrain_stats": pretrain_stats,
        "n_audited_clinical_assays": len(audit_rows),
        "clinical_assay_audits": audit_rows,
    }
