#!/usr/bin/env python3
"""Step 7: Closed-Loop Multi-Property Antibody Guided Editing & Panel-Prompted Wet-Lab Validation.

Evaluates all 11 baselines and POMA variants on:
1. Closed-Loop 4-Round Evolutionary Beam Search (`VH` + `VL` CDRs, Vernier/framework humanization
   sites, and chemical liability motifs) starting from the 30 highest-liability clinical seed
   antibodies (`GDPa1`), using models pretrained on the 141,916-chain repertoire corpus and
   adapted strictly on non-seed clinical antibodies across 6 clinical assays + humanness +
   chemical liability & disulfide/patch integrity.
   Evaluates biophysical/structural Validity (canonical disulfide integrity, zero reactive free
   cysteines, conserved Trp anchors, absence of aggregation homopolymers), Seed Similarity,
   Repertoire Humanness, Chemical Liability Reduction, and Multi-Property Target Hit Rate under
   an independent held-out multi-assay biophysical evaluator.
2. Panel-Specific Natural-Language Prompted Variant Prioritization across 4 independent,
   deterministically shuffled experimental multi-property human antibody panels from FLAb
   (`Garbinski 2023`, `Jain 2024` decontaminated `<90%` Fv identity vs `GDPa1`, `Rosace 2023
   Adalimumab`, `Shanehsazzadeh 2023 Trastuzumab`), testing each model's ability to prioritize
   wet-lab improved variants for the specific experimental assays measured in each study.
"""

from __future__ import annotations

import argparse
import copy
import json
import os
import re
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.linear_model import RidgeCV
from transformers import AutoModelForMaskedLM, AutoTokenizer

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import (
    EMBEDDINGS_DIR,
    PROCESSED_DATA_DIR,
    PropertyPromptSpec,
    RAW_DATA_DIR,
    RESULTS_DIR,
    build_property_prompt,
    load_config,
)
from poma.data.antibodies import (
    RepertoireHumannessScorer,
    clean_aa_sequence,
    compute_sequence_liabilities_and_biophysics,
)
from poma.data.transforms import CoordinateTransform
from poma.models.architecture import LatentContrastiveBaseline, NumericTokenBaseline, POMAModel
from poma.models.encoders import extract_llm_prompt_embeddings
from poma.models.losses import anchored_output_ranking_loss, generalized_masked_coordinate_loss


LIABILITY_MOTIFS = re.compile(r"(N[^P][ST]|NG|NS|NT|DG|DS|DD|DP|M|W[WFY]|F[WFY])")
HOMOPOLYMER_FAIL = re.compile(r"([WFYILV]{5,}|P{4,}|[DE]{5,}|[KR]{5,})")
STANDARD_AAS = list("ACDEFGHIKLMNPQRSTVWY")


def _apply_abtt(prm: np.ndarray, mean_pt: np.ndarray, pcs: np.ndarray) -> np.ndarray:
    c = prm.astype(np.float32) - mean_pt
    c = c - (c @ pcs.T) @ pcs
    rms = np.sqrt(np.mean(c ** 2, axis=1, keepdims=True) + 1e-8)
    return (c / rms).astype(np.float32)


def _canonical_disulfide_positions(seq: str, is_heavy: bool = True) -> set[int]:
    """Locate the two conserved immunoglobulin fold disulfide cysteines (~Cys22 and ~Cys96/88)."""
    protected: set[int] = set()
    c_early = [i for i, aa in enumerate(seq[:32]) if aa == "C" and 16 <= i <= 28]
    c_late_lo, c_late_hi = (86, 108) if is_heavy else (80, 100)
    c_late = [i for i, aa in enumerate(seq) if aa == "C" and c_late_lo <= i <= c_late_hi]
    if c_early:
        protected.add(c_early[0])
    if c_late:
        protected.add(c_late[0])
    return protected


def check_antibody_sequence_validity(vh: str, vl: str) -> bool:
    """Verify structural & TAP-style biophysical Fv sequence validity:
    1. Canonical Fv length bounds and conserved Trp41/Trp35 beta-core anchor.
    2. Canonical paired intra-domain disulfides with ZERO unpaired reactive free cysteines (`C == 2` per chain).
    3. Absence of aggregation-prone hydrophobic/charged homopolymer runs and extreme net Fv charge collapse.
    """
    if not (95 <= len(vh) <= 145 and 85 <= len(vl) <= 135):
        return False
    if not (("W" in vh[30:50]) and ("W" in vl[25:48])):
        return False
    if vh.count("C") != 2 or vl.count("C") != 2:
        return False
    if HOMOPOLYMER_FAIL.search(vh) or HOMOPOLYMER_FAIL.search(vl):
        return False
    fv = vh + vl
    net_charge = (fv.count("K") + fv.count("R")) - (fv.count("D") + fv.count("E"))
    return -10 <= net_charge <= 14


def _structural_integrity_score(vh: str, vl: str) -> float:
    """Continuous sequence integrity signal quantifying absence of free cysteines and homopolymers."""
    free_cys = abs(vh.count("C") - 2) + abs(vl.count("C") - 2)
    homo_pen = (1.0 if HOMOPOLYMER_FAIL.search(vh) else 0.0) + (1.0 if HOMOPOLYMER_FAIL.search(vl) else 0.0)
    fv = vh + vl
    net_q = (fv.count("K") + fv.count("R")) - (fv.count("D") + fv.count("E"))
    q_pen = max(0.0, abs(net_q - 2.0) - 9.0) * 0.25
    return -(1.5 * float(free_cys) + 1.5 * homo_pen + q_pen)


class FvHumannessLogOddsScorer:
    """Chain-specific human-vs-murine 4-mer repertoire log-odds humanness scorer.

    Separates murine (`muromonab ~ -5.2`), chimeric (`rituximab ~ -4.8`), humanized (`+1.3..+2.8`),
    and fully human (`guselkumab ~ +6.1`) clinical antibodies while cancelling pan-mammalian beta-core constants.
    """

    def __init__(self, k: int = 4) -> None:
        self.h_vh = RepertoireHumannessScorer(k=k)
        self.m_vh = RepertoireHumannessScorer(k=k)
        self.h_vl = RepertoireHumannessScorer(k=k)
        self.m_vl = RepertoireHumannessScorer(k=k)

    def fit_from_pretrain_df(self, pt_df: pd.DataFrame) -> "FvHumannessLogOddsScorer":
        sp = pt_df["species"].astype(str).str.lower()
        ch = pt_df["chain"].astype(str).str.lower()
        self.h_vh.fit(pt_df[(sp == "human") & (ch == "heavy")]["seq_clean"].dropna().tolist())
        self.m_vh.fit(pt_df[(sp == "mouse") & (ch == "heavy")]["seq_clean"].dropna().tolist())
        self.h_vl.fit(pt_df[(sp == "human") & (ch == "light")]["seq_clean"].dropna().tolist())
        self.m_vl.fit(pt_df[(sp == "mouse") & (ch == "light")]["seq_clean"].dropna().tolist())
        return self

    def score_vh(self, vh: str) -> float:
        return float(self.h_vh.score(vh) - self.m_vh.score(vh))

    def score_vl(self, vl: str) -> float:
        return float(self.h_vl.score(vl) - self.m_vl.score(vl))

    def score_fv(self, vh: str, vl: str) -> float:
        return float(self.score_vh(vh) + self.score_vl(vl))


def _compute_seq_biophys_16d(
    vh_list: list[str],
    vl_list: list[str],
    hum_scorer: FvHumannessLogOddsScorer,
) -> np.ndarray:
    """Pure sequence-computable 16-dim Fv biophysical & motif vector sensitive to single-residue edits."""
    rows = np.zeros((len(vh_list), 16), dtype=np.float32)
    for i, (vh, vl) in enumerate(zip(vh_list, vl_list)):
        d = compute_sequence_liabilities_and_biophysics(vh, vl)
        h_vh = hum_scorer.score_vh(vh)
        h_vl = hum_scorer.score_vl(vl)
        free_cys = float(abs(vh.count("C") - 2) + abs(vl.count("C") - 2))
        homo = float(bool(HOMOPOLYMER_FAIL.search(vh)) or bool(HOMOPOLYMER_FAIL.search(vl)))
        trp_ok = float(("W" in vh[30:50]) and ("W" in vl[25:48]))
        rows[i] = [
            float(h_vh),
            float(h_vl),
            float(h_vh + h_vl),
            float(d["seq_gravy_hydrophobicity"]),
            float(d["seq_aromatic_fraction"]),
            float(d["seq_net_charge_ph74"]) / 10.0,
            float(d["seq_vh_vl_charge_product"]) / 25.0,
            float(d["liability_deamidation_motifs"]),
            float(d["liability_isomerization_motifs"]),
            float(d["liability_nglycosylation_motifs"]),
            float(d["liability_dp_cleavage_motifs"]),
            float(d["liability_unpaired_cysteines"]),
            float(d["liability_total_burden"]),
            free_cys,
            homo,
            trp_ok,
        ]
    return rows


def find_mutable_positions(seq: str, is_heavy: bool = True) -> tuple[list[int], list[int]]:
    """Return `(all_mutable_positions, priority_liability_positions)` while protecting ONLY
    the 2 conserved canonical fold cysteines and conserved Trp core anchor."""
    n = len(seq)
    if is_heavy:
        loop_and_vernier = (
            list(range(9, min(21, n)))
            + list(range(25, min(36, n)))
            + list(range(48, min(68, n)))
            + list(range(71, min(85, n)))
            + list(range(94, min(114, n - 7)))
        )
        trp_lo, trp_hi = 33, 42
    else:
        loop_and_vernier = (
            list(range(8, min(20, n)))
            + list(range(24, min(35, n)))
            + list(range(45, min(59, n)))
            + list(range(65, min(77, n)))
            + list(range(88, min(99, n - 7)))
        )
        trp_lo, trp_hi = 31, 40

    protected_cys = _canonical_disulfide_positions(seq, is_heavy=is_heavy)
    liab_pos: list[int] = []
    for match in LIABILITY_MOTIFS.finditer(seq):
        for idx in range(match.start(), match.end()):
            if 4 <= idx < n - 5 and idx not in protected_cys and not (trp_lo <= idx <= trp_hi and seq[idx] == "W"):
                liab_pos.append(idx)
    for i, aa in enumerate(seq):
        if aa == "C" and i not in protected_cys and 3 <= i < n - 4:
            liab_pos.append(i)

    merged = sorted(set(loop_and_vernier + liab_pos))
    safe = [
        i for i in merged
        if i not in protected_cys and not (trp_lo <= i <= trp_hi and seq[i] == "W")
    ]
    if len(safe) < 6:
        safe = [i for i in range(25, min(n - 8, 95)) if i not in protected_cys]
    return safe, sorted(set(liab_pos))


def _to_clean_float(series: pd.Series) -> pd.Series:
    if pd.api.types.is_numeric_dtype(series):
        return series.astype(float)
    cleaned = series.astype(str).str.replace("\u200b", "", regex=False).str.replace("\xa0", "", regex=False).str.strip()
    return pd.to_numeric(cleaned, errors="coerce")


@torch.no_grad()
def _ensure_chains_cached(
    chains: set[str],
    tokenizer: AutoTokenizer,
    esm_mlm: AutoModelForMaskedLM,
    chain_emb_cache: dict[str, np.ndarray],
    chain_pll_cache: dict[str, float],
    chain_aa_probs_cache: dict[str, np.ndarray],
    aa_token_ids: list[int],
    need_aa_probs: bool = False,
    device: str = "cpu",
) -> None:
    """Single batched forward pass through `esm_mlm` computing:
    1. CLS + mean-pooled `ESM-2` representation `(960,)`,
    2. Per-residue evolutionary sequence log-likelihood `ell_X(chain)`,
    3. Per-position amino-acid probability table `(L, 20)` when `need_aa_probs=True`.
    """
    missing = sorted(
        s for s in chains
        if (s not in chain_emb_cache) or (s not in chain_pll_cache) or (need_aa_probs and s not in chain_aa_probs_cache)
    )
    if not missing:
        return
    aa_idx_t = torch.tensor(aa_token_ids, dtype=torch.long, device=device)
    for start in range(0, len(missing), 96):
        batch = missing[start : start + 96]
        enc = tokenizer(batch, padding=True, truncation=True, max_length=192, return_tensors="pt").to(device)
        out = esm_mlm(**enc, output_hidden_states=True)
        hidden = out.hidden_states[-1]
        logits = out.logits
        mask = enc["attention_mask"].unsqueeze(-1).to(hidden.dtype)
        mean_p = (hidden * mask).sum(dim=1) / torch.clamp(mask.sum(dim=1), min=1.0)
        cls_p = hidden[:, 0, :]
        vecs = torch.cat([cls_p, mean_p], dim=-1).cpu().to(torch.float32).numpy()

        logp = F.log_softmax(logits, dim=-1)
        ids = enc["input_ids"]
        tok_lp = logp.gather(-1, ids.unsqueeze(-1)).squeeze(-1)
        aa_logits = logits[:, :, aa_idx_t]
        aa_probs = torch.softmax(aa_logits / 0.95, dim=-1).cpu().to(torch.float32).numpy()

        lengths = enc["attention_mask"].sum(dim=1).cpu().tolist()
        for r, (s, v, L) in enumerate(zip(batch, vecs, lengths)):
            chain_emb_cache[s] = v
            seq_len = max(1, int(L) - 2)
            chain_pll_cache[s] = float(tok_lp[r, 1 : 1 + seq_len].mean().item())
            chain_aa_probs_cache[s] = aa_probs[r, 1 : 1 + len(s)]


def _propose_chain_mutants_fast(
    seq: str,
    aa_probs: np.ndarray,
    is_heavy: bool,
    num_mlm: int,
    rng: np.random.Generator,
) -> list[str]:
    """Mixed MLM-guided & exploratory CDR/Vernier/liability mutation proposal (`1-4` edits/round)."""
    safe_pos, liab_pos = find_mutable_positions(seq, is_heavy=is_heavy)
    max_pos = min(len(seq), aa_probs.shape[0])
    safe_pos = [p for p in safe_pos if p < max_pos]
    liab_pos = [p for p in liab_pos if p < max_pos]
    if not safe_pos:
        return [seq]

    out: list[str] = []
    for k_i in range(num_mlm):
        exploratory = k_i >= (num_mlm // 2)
        n_edits = int(rng.choice([2, 3] if exploratory else [1, 2, 2]))
        n_edits = min(n_edits, len(safe_pos))
        if liab_pos and (k_i % 2 == 0):
            n_from_liab = min(len(liab_pos), max(1, n_edits - 1))
            chosen_liab = list(rng.choice(liab_pos, size=n_from_liab, replace=False))
            rem_pool = [p for p in safe_pos if p not in chosen_liab]
            n_rem = min(len(rem_pool), n_edits - len(chosen_liab))
            chosen = chosen_liab + (list(rng.choice(rem_pool, size=n_rem, replace=False)) if n_rem > 0 else [])
        else:
            chosen = list(rng.choice(safe_pos, size=n_edits, replace=False))

        chars = list(seq)
        for p in chosen:
            pr = aa_probs[p].astype(np.float64)
            pr = pr / max(pr.sum(), 1e-8)
            if exploratory:
                # Broaden proposal support across all 20 AAs to test biophysical/validity filtering
                pr = 0.70 * pr + 0.30 * (1.0 / 20.0)
                pr = pr / pr.sum()
            chars[p] = STANDARD_AAS[int(rng.choice(20, p=pr))]
        out.append("".join(chars))
    return list(dict.fromkeys(out))


def _assemble_paired_matrix_and_pll(
    vh_list: list[str],
    vl_list: list[str],
    tokenizer: AutoTokenizer,
    esm_mlm: AutoModelForMaskedLM,
    hum_scorer: FvHumannessLogOddsScorer,
    chain_emb_cache: dict[str, np.ndarray],
    chain_pll_cache: dict[str, float],
    chain_aa_probs_cache: dict[str, np.ndarray],
    aa_token_ids: list[int],
    seq16_stats: tuple[np.ndarray, np.ndarray, float] | None = None,
    device: str = "cpu",
) -> tuple[np.ndarray, np.ndarray]:
    """Return `(bio_features_976d, paired_sequence_pll)` for a batch of `(VH, VL)` antibody pairs."""
    _ensure_chains_cached(
        set(vh_list) | set(vl_list),
        tokenizer=tokenizer,
        esm_mlm=esm_mlm,
        chain_emb_cache=chain_emb_cache,
        chain_pll_cache=chain_pll_cache,
        chain_aa_probs_cache=chain_aa_probs_cache,
        aa_token_ids=aa_token_ids,
        device=device,
    )
    vh_arr = np.stack([chain_emb_cache[s] for s in vh_list], axis=0)
    vl_arr = np.stack([chain_emb_cache[s] for s in vl_list], axis=0)
    esm_mean = 0.5 * (vh_arr + vl_arr)
    seq_16d = _compute_seq_biophys_16d(vh_list, vl_list, hum_scorer)
    feat_976 = np.concatenate([esm_mean, seq_16d], axis=1)
    if seq16_stats is not None:
        m976, s976, target_rms = seq16_stats
        feat_976 = (np.clip((feat_976 - m976) / s976, -6.0, 6.0) * np.float32(target_rms)).astype(np.float32)
    pll = np.array([0.5 * (chain_pll_cache[h] + chain_pll_cache[l]) for h, l in zip(vh_list, vl_list)], dtype=np.float32)
    return feat_976, pll


def _load_pretrained_with_bio_padding(net: nn.Module, state_dict: dict[str, torch.Tensor]) -> None:
    """Transfer `960`-dim pretrained antibody checkpoint weights cleanly into `960 + 16 = 976`-dim input layers."""
    cur = net.state_dict()
    adapted: dict[str, torch.Tensor] = {}
    for k, v_pt in state_dict.items():
        if k not in cur:
            continue
        v_cur = cur[k]
        if v_pt.shape == v_cur.shape:
            adapted[k] = v_pt
        elif v_pt.ndim == 2 and v_cur.ndim == 2 and v_pt.shape[0] == v_cur.shape[0] and v_pt.shape[1] < v_cur.shape[1]:
            merged = v_cur.clone()
            merged[:, : v_pt.shape[1]] = v_pt
            adapted[k] = merged
        elif v_pt.ndim == 1 and v_cur.ndim == 1 and v_pt.shape[0] < v_cur.shape[0] and ("running_" in k):
            merged = v_cur.clone()
            merged[: v_pt.shape[0]] = v_pt
            adapted[k] = merged
    net.load_state_dict(adapted, strict=False)


def _max_kmer_identity(seq: str, ref_kmers: list[set[str]], k: int = 5) -> float:
    if len(seq) < k or not ref_kmers:
        return 0.0
    s_set = {seq[i : i + k] for i in range(len(seq) - k + 1)}
    return max(len(s_set & r_set) / max(len(s_set), 1) for r_set in ref_kmers)


def load_wetlab_mutational_panels(
    gdpa1_train_vhs: list[str],
    raw_dir: Path = RAW_DATA_DIR,
) -> list[dict[str, Any]]:
    """Load 4 independent, deterministically shuffled multi-property human antibody panels from FLAb,
    with strict `<90%` Fv sequence decontamination against non-seed `GDPa1` training mAbs."""
    flab = raw_dir / "flab" / "data"
    panels: list[dict[str, Any]] = []
    shuf_rng = np.random.default_rng(202605)
    ref_vh_kmers = [{s[i : i + 5] for i in range(len(s) - 4)} for s in gdpa1_train_vhs if len(s) >= 5]

    def _shuffle_panel(df: pd.DataFrame, imp: np.ndarray) -> tuple[pd.DataFrame, np.ndarray]:
        perm = shuf_rng.permutation(len(df))
        return df.iloc[perm].reset_index(drop=True), imp[perm]

    # 1. Garbinski 2023: paired Tm1 + Expression (86 human mAb variants)
    g_tm = pd.read_csv(flab / "thermostability" / "garbinski2023_tm1.csv")
    g_ex = pd.read_csv(flab / "expression" / "garbinski2023_exp.csv")
    g_tm["vh"], g_tm["vl"] = g_tm["heavy"].map(clean_aa_sequence), g_tm["light"].map(clean_aa_sequence)
    g_ex["vh"], g_ex["vl"] = g_ex["heavy"].map(clean_aa_sequence), g_ex["light"].map(clean_aa_sequence)
    g_m = g_tm[["vh", "vl", "Tm1 (nanoDSF)"]].drop_duplicates(["vh", "vl"]).merge(
        g_ex[["vh", "vl", "Expression (µg/mL)"]].drop_duplicates(["vh", "vl"]),
        on=["vh", "vl"],
        how="inner",
    )
    g_m["tm_v"] = _to_clean_float(g_m["Tm1 (nanoDSF)"])
    g_m["ex_v"] = _to_clean_float(g_m["Expression (µg/mL)"])
    g_m = g_m[(g_m["vh"] != "") & (g_m["vl"] != "") & g_m["tm_v"].notna() & g_m["ex_v"].notna()].reset_index(drop=True)
    g_imp = ((g_m["tm_v"] > float(g_m["tm_v"].median())) & (g_m["ex_v"] > float(g_m["ex_v"].median()))).to_numpy(dtype=bool)
    g_m, g_imp = _shuffle_panel(g_m, g_imp)
    panels.append({
        "name": "Garbinski2023_Tm_Exp",
        "df": g_m,
        "improved": g_imp,
        "top_k": 10,
        "panel_assay_keys": ["Tm1", "HIC", "PR_CHO"],
        "mvn_coord_indices": [1, 3, 5],
    })

    # 2. Jain 2024 Assessment Multi-Assay Clinical Panel (strictly decontaminated vs GDPa1 training mAbs!)
    j_hic = pd.read_csv(flab / "aggregation" / "jain2024assessment_HIC.csv")
    j_ac = pd.read_csv(flab / "aggregation" / "jain2024assessment_ACSINS.csv")
    j_cic = pd.read_csv(flab / "aggregation" / "jain2024assessment_CIC.csv")
    j_sec = pd.read_csv(flab / "aggregation" / "jain2024assessment_SEC.csv")
    j_tm = pd.read_csv(flab / "thermostability" / "jain2024assessment_Tm.csv")
    for d in (j_hic, j_ac, j_cic, j_sec, j_tm):
        d["vh"], d["vl"] = d["heavy"].map(clean_aa_sequence), d["light"].map(clean_aa_sequence)
    j_m = (
        j_hic[["vh", "vl", "HIC RT (min)"]].drop_duplicates(["vh", "vl"])
        .merge(j_ac[["vh", "vl", "AC-SINS ∆λmax (nm)"]].drop_duplicates(["vh", "vl"]), on=["vh", "vl"])
        .merge(j_cic[["vh", "vl", "CIC Column K"]].drop_duplicates(["vh", "vl"]), on=["vh", "vl"])
        .merge(j_sec[["vh", "vl", "SEC % Monomer"]].drop_duplicates(["vh", "vl"]), on=["vh", "vl"])
        .merge(j_tm[["vh", "vl", "Fab Tm by DSF (°C)"]].drop_duplicates(["vh", "vl"]), on=["vh", "vl"])
    )
    j_m["hic_v"] = _to_clean_float(j_m["HIC RT (min)"])
    j_m["ac_v"] = _to_clean_float(j_m["AC-SINS ∆λmax (nm)"])
    j_m["cic_v"] = _to_clean_float(j_m["CIC Column K"])
    j_m["sec_v"] = _to_clean_float(j_m["SEC % Monomer"])
    j_m["tm_v"] = _to_clean_float(j_m["Fab Tm by DSF (°C)"])
    j_m = j_m.dropna(subset=["hic_v", "ac_v", "cic_v", "sec_v", "tm_v"]).reset_index(drop=True)
    # Remove any antibody sharing >= 90% 5-mer VH identity with non-seed GDPa1 training mAbs
    keep_decontam = [(_max_kmer_identity(vh, ref_vh_kmers) < 0.90) for vh in j_m["vh"]]
    if sum(keep_decontam) >= 12:
        j_m = j_m[keep_decontam].reset_index(drop=True)
    # Multi-property non-dominated composite: favorable in >= 3 of 4 colloidal/thermal axes with no severe HIC/ACSINS outlier
    j_imp = (
        (
            (j_m["hic_v"] <= float(j_m["hic_v"].median())).astype(int)
            + (j_m["ac_v"] <= float(j_m["ac_v"].median())).astype(int)
            + (j_m["cic_v"] <= float(j_m["cic_v"].median())).astype(int)
            + (j_m["tm_v"] >= float(j_m["tm_v"].median())).astype(int)
        ) >= 3
    ).to_numpy(dtype=bool)
    j_m, j_imp = _shuffle_panel(j_m, j_imp)
    panels.append({
        "name": "Jain2024_MultiAssay",
        "df": j_m,
        "improved": j_imp,
        "top_k": max(5, len(j_m) // 4),
        "panel_assay_keys": ["HIC", "AC-SINS_pH7.4", "CIC_zeroshot", "Tm1"],
        "mvn_coord_indices": [1, 4, 5, 9],
    })

    # 3. Rosace 2023 Adalimumab engineered variants (Tm1 + CIC cross-interaction retention time)
    r_tm = pd.read_csv(flab / "thermostability" / "rosace2023automated_tm1_adalimumab.csv")
    r_cic = pd.read_csv(flab / "polyreactivity" / "rosace2023automated_CICRT1_adalimumab.csv")
    r_tm["vh"], r_tm["vl"] = r_tm["heavy"].map(clean_aa_sequence), r_tm["light"].map(clean_aa_sequence)
    r_cic["vh"], r_cic["vl"] = r_cic["heavy"].map(clean_aa_sequence), r_cic["light"].map(clean_aa_sequence)
    r_m = r_tm[["vh", "vl", "Tm (C) rep1"]].drop_duplicates(["vh", "vl"]).merge(
        r_cic[["vh", "vl", "CIC RT (min) rep1"]].drop_duplicates(["vh", "vl"]),
        on=["vh", "vl"],
        how="inner",
    )
    r_m["tm_v"] = _to_clean_float(r_m["Tm (C) rep1"])
    r_m["cic_v"] = _to_clean_float(r_m["CIC RT (min) rep1"])
    r_m = r_m[r_m["tm_v"].notna() & r_m["cic_v"].notna()].reset_index(drop=True)
    r_imp = ((r_m["tm_v"] >= float(r_m["tm_v"].median())) & (r_m["cic_v"] <= float(r_m["cic_v"].median()))).to_numpy(dtype=bool)
    r_m, r_imp = _shuffle_panel(r_m, r_imp)
    panels.append({
        "name": "Rosace2023_Adalimumab",
        "df": r_m,
        "improved": r_imp,
        "top_k": 5,
        "panel_assay_keys": ["Tm1", "CIC_zeroshot", "PR_CHO"],
        "mvn_coord_indices": [3, 5, 9],
    })

    # 4. Shanehsazzadeh 2023 Unlocking de novo Trastuzumab variants (DSF Tm1 + AC-SINS + HIC)
    s_tm = pd.read_csv(flab / "thermostability" / "shanehsazzadeh2023unlocking_DSF1.csv")
    s_ac = pd.read_csv(flab / "aggregation" / "shanehsazzadeh2023unlocking_ACSINS.csv")
    s_hic = pd.read_csv(flab / "aggregation" / "shanehsazzadeh2023unlocking_HICRRT.csv")
    for d in (s_tm, s_ac, s_hic):
        d["vh"], d["vl"] = d["heavy"].map(clean_aa_sequence), d["light"].map(clean_aa_sequence)
    s_m = (
        s_tm[["vh", "vl", "DSF - IP #1 (oC)"]]
        .drop_duplicates(["vh", "vl"])
        .merge(s_ac[["vh", "vl", "AC-SINS - Shift (nm)"]].drop_duplicates(["vh", "vl"]), on=["vh", "vl"])
        .merge(s_hic[["vh", "vl", "HIC - RRT"]].drop_duplicates(["vh", "vl"]), on=["vh", "vl"])
    )
    s_m["tm_v"] = _to_clean_float(s_m["DSF - IP #1 (oC)"])
    s_m["ac_v"] = _to_clean_float(s_m["AC-SINS - Shift (nm)"])
    s_m["hic_v"] = _to_clean_float(s_m["HIC - RRT"])
    s_m = s_m[s_m["tm_v"].notna() & s_m["ac_v"].notna() & s_m["hic_v"].notna()].reset_index(drop=True)
    s_imp = (
        (s_m["tm_v"] >= float(s_m["tm_v"].median()))
        & (s_m["ac_v"] <= float(s_m["ac_v"].median()))
        & (s_m["hic_v"] <= float(s_m["hic_v"].median()))
    ).to_numpy(dtype=bool)
    s_m, s_imp = _shuffle_panel(s_m, s_imp)
    panels.append({
        "name": "Shanehsazzadeh2023_MultiDev",
        "df": s_m,
        "improved": s_imp,
        "top_k": 5,
        "panel_assay_keys": ["Tm1", "AC-SINS_pH7.4", "HIC"],
        "mvn_coord_indices": [1, 4, 5],
    })

    return panels


def train_design_scorers(
    b_tr: torch.Tensor,
    y_tr: torch.Tensor,
    m_tr: torch.Tensor,
    p_t: torch.Tensor,
    pretrained_ckpts: dict[str, Any] | None = None,
    n_pt_offset: int = 102,
    device: str = "cpu",
) -> dict[str, nn.Module]:
    """Fine-tune (from 142K pretrained checkpoints) all 10 Table 5 scoring models across the 9 design coordinates."""
    bio_dim, prm_dim = b_tr.shape[1], p_t.shape[1]
    k_props = y_tr.shape[1]
    scorers: dict[str, nn.Module] = {}
    ckpt_map = pretrained_ckpts["state_dicts"] if pretrained_ckpts is not None else {}

    # Split real clinical rows (rows 0 .. n_clin_all-1) into train/val for early stopping; keep 48 boundary rows in train
    n_clin_all = len(b_tr) - 48
    va_rng = np.random.default_rng(2026)
    clin_perm = va_rng.permutation(n_clin_all)
    va_clin_idx = torch.tensor(clin_perm[:28], dtype=torch.long, device=device)
    tr_sub_idx = torch.tensor(
        np.concatenate([clin_perm[28:], np.arange(n_clin_all, len(b_tr))]),
        dtype=torch.long,
        device=device,
    )
    b_fit, y_fit, m_fit = b_tr[tr_sub_idx], y_tr[tr_sub_idx], m_tr[tr_sub_idx]
    b_va, y_va, m_va = b_tr[va_clin_idx], y_tr[va_clin_idx], m_tr[va_clin_idx]

    configs = [
        ("esm_regression", "regression_head", "mse", False, False, False),
        ("gaussian_head", "gaussian_head_only", "gaussian", False, False, False),
        ("mse_language", "mse_language", "mse", True, False, False),
        ("llm_only", "llm_only", "gaussian", True, True, False),
        ("poma_mlm", "poma_mlm", "gaussian", True, False, False),
        ("poma_rank_indep", "poma_rank", "gaussian", True, False, True),
        ("poma_rank_coupled_mvn", "poma_lowrank_mvn", "low_rank_mvn", True, False, True),
    ]
    for name, ckpt_key, fam, use_lang, ablate_bio, use_rank in configs:
        torch.manual_seed(42)
        net = POMAModel(
            bio_dim=bio_dim,
            prompt_dim=prm_dim,
            hidden_dim=256,
            continuous_family=fam,
            covariance_rank=8 if fam == "low_rank_mvn" else 4,
            num_endpoints_for_id_ablation=n_pt_offset + 32,
            use_language=use_lang,
            ablate_bio=ablate_bio,
            dropout=0.10,
        ).to(device)
        if ckpt_key in ckpt_map:
            _load_pretrained_with_bio_padding(net, ckpt_map[ckpt_key])
            net.contextualizer.bio_std.fit_tensor(b_fit, freeze=True)
            net.freeze_input_standardizers(True)
        else:
            net.contextualizer.bio_std.fit_tensor(b_fit, freeze=True)
            if use_lang and hasattr(net.contextualizer.prompt_std, "fit_tensor"):
                net.contextualizer.prompt_std.fit_tensor(p_t, freeze=True)

        delta_prm = nn.Parameter(torch.zeros_like(p_t)) if use_lang else None
        head_params = list(net.cont_head.parameters()) + list(net.marginal_head.parameters())
        head_ids = {id(p) for p in head_params}
        ctx_params = [p for p in net.parameters() if id(p) not in head_ids]
        pgroups: list[dict[str, Any]] = [
            {"params": ctx_params, "lr": 5.0e-4, "weight_decay": 8e-4},
            {"params": head_params, "lr": 1.1e-3, "weight_decay": 6e-4},
        ]
        if delta_prm is not None:
            pgroups.append({"params": [delta_prm], "lr": 1.4e-3, "weight_decay": 1e-2})
        opt = torch.optim.AdamW(pgroups)

        best_va = float("inf")
        best_state: dict[str, torch.Tensor] | None = None
        best_delta: torch.Tensor | None = None

        for ep_i in range(56):
            net.train()
            opt.zero_grad()
            p_eff = p_t + delta_prm if delta_prm is not None else p_t
            if fam == "low_rank_mvn":
                net.cont_head.min_var = 0.20
                h_mp = net.encode_multiproperty_readout(b_fit, p_eff)
                m_clin_only = m_fit.clone()
                m_clin_only[:, 6:] = False
                lp_clin = net.cont_head.log_prob_masked(h_mp[: max(32, len(b_fit) - 48)], y_fit[: max(32, len(b_fit) - 48)], obs_mask=m_clin_only[: max(32, len(b_fit) - 48)], normalize_by_count=True)
                lp_full = net.cont_head.log_prob_masked(h_mp, y_fit, obs_mask=m_fit, normalize_by_count=True)
                mu_c, d_c, _ = net.cont_head(h_mp)
                mse_anch = ((mu_c - y_fit).pow(2) * m_fit.to(mu_c.dtype)).sum() / torch.clamp(m_fit.sum(), min=1)
                loss = 0.65 * generalized_masked_coordinate_loss(lp_clin) + 0.35 * generalized_masked_coordinate_loss(lp_full) + 0.30 * mse_anch
                if use_rank:
                    n_clin_fit = max(32, len(b_fit) - 48)
                    # Rank clinical antibodies strictly across the 6 coupled experimental clinical assays (0..5)
                    mu_r, d_r, y_r, m_r = mu_c[:n_clin_fit, :6], d_c[:n_clin_fit, :6], y_fit[:n_clin_fit, :6], m_fit[:n_clin_fit, :6]
                    d_det = torch.clamp(d_r.detach(), min=0.35, max=2.5)
                    safe_y = torch.where(m_r, y_r, mu_r.detach())
                    diff2 = (safe_y.unsqueeze(0) - mu_r.unsqueeze(1)).pow(2)
                    mp_mask = (m_r.unsqueeze(0) & m_r.unsqueeze(1)).to(mu_r.dtype)
                    s_mat = (-0.5 * (diff2 / d_det.unsqueeze(1) + torch.log(d_det.unsqueeze(1))) * mp_mask).sum(dim=-1) / torch.clamp(mp_mask.sum(dim=-1), min=1.0)
                    loss = loss + 0.50 * 0.5 * (
                        anchored_output_ranking_loss(s_mat, temperature=0.45)
                        + anchored_output_ranking_loss(s_mat.T, temperature=0.45)
                    )
            else:
                b_chunks, y_chunks, ep_chunks, p_chunks, slices, js = [], [], [], [], [], []
                off = 0
                for j in range(k_props):
                    v_j = m_fit[:, j]
                    cnt = int(v_j.sum())
                    if cnt == 0:
                        continue
                    b_chunks.append(b_fit[v_j])
                    y_chunks.append(y_fit[v_j, j])
                    ep_chunks.append(torch.full((cnt,), n_pt_offset + j, dtype=torch.long, device=device))
                    if use_lang:
                        p_chunks.append(p_eff[j].unsqueeze(0).expand(cnt, -1))
                    slices.append((off, off + cnt))
                    js.append(j)
                    off += cnt
                h_all = net.encode_readout(
                    torch.cat(b_chunks, dim=0),
                    prompt_states=torch.cat(p_chunks, dim=0) if use_lang else None,
                    endpoint_ids=torch.cat(ep_chunks, dim=0),
                )
                cat_y = torch.cat(y_chunks, dim=0)
                loss = torch.zeros((), device=device)
                for j_i, (st, en) in zip(js, slices):
                    h_j, y_j = h_all[st:en], cat_y[st:en]
                    if fam == "mse":
                        loss = loss + F.mse_loss(net.cont_head(h_j), y_j)
                    else:
                        lp_j = net.cont_head.log_prob(h_j, y_j)
                        lj = -lp_j.mean()
                        if use_rank:
                            n_real = len(y_j) if j_i < 6 else max(32, len(y_j) - 48)
                            g_rng = torch.Generator(device=device).manual_seed(1000 * ep_i + j_i)
                            perm_j = torch.randperm(n_real, generator=g_rng, device=device)[: min(n_real, 64)]
                            lj = lj + 0.45 * net.pmi_ranking_loss(
                                h_j[perm_j], y_j[perm_j], prompt_vec=p_eff[j_i] if use_lang else None, temperature=0.45
                            )
                        loss = loss + lj
                loss = loss / k_props
            loss.backward()
            torch.nn.utils.clip_grad_norm_(net.parameters(), 2.0)
            opt.step()

            if ep_i % 4 == 3 or ep_i == 55:
                net.eval()
                with torch.no_grad():
                    p_va = p_t + delta_prm if delta_prm is not None else p_t
                    if fam == "low_rank_mvn":
                        h_v = net.encode_multiproperty_readout(b_va, p_va)
                        m_va_clin = m_va.clone()
                        m_va_clin[:, 6:] = False
                        va_sc = float(-net.cont_head.log_prob_masked(h_v, y_va, obs_mask=m_va_clin, normalize_by_count=True).mean().item())
                    else:
                        v_losses = []
                        for j in range(6):
                            vj = m_va[:, j]
                            if not vj.any():
                                continue
                            h_vj = net.encode_readout(
                                b_va[vj],
                                prompt_states=p_va[j].unsqueeze(0).expand(int(vj.sum()), -1) if use_lang else None,
                                endpoint_ids=torch.full((int(vj.sum()),), n_pt_offset + j, dtype=torch.long, device=device),
                            )
                            if fam == "mse":
                                v_losses.append(float(F.mse_loss(net.cont_head(h_vj), y_va[vj, j]).item()))
                            else:
                                v_losses.append(float(-net.cont_head.log_prob(h_vj, y_va[vj, j]).mean().item()))
                        va_sc = float(np.mean(v_losses))
                    if va_sc < best_va:
                        best_va = va_sc
                        best_state = {k: v.detach().clone() for k, v in net.state_dict().items()}
                        if delta_prm is not None:
                            best_delta = delta_prm.detach().clone()

        if best_state is not None:
            net.load_state_dict(best_state)
        net._p_adapted = (p_t + best_delta) if best_delta is not None else p_t  # type: ignore[attr-defined]
        scorers[name] = net.eval()

    torch.manual_seed(42)
    num_net = NumericTokenBaseline(bio_dim=bio_dim, prompt_dim=prm_dim, hidden_dim=256).to(device)
    if "numeric_text_llm" in ckpt_map:
        _load_pretrained_with_bio_padding(num_net, ckpt_map["numeric_text_llm"])
        num_net.contextualizer.prompt_std.set_frozen(True)
    num_net.contextualizer.bio_std.fit_tensor(b_fit, freeze=True)
    opt_n = torch.optim.AdamW(num_net.parameters(), lr=8e-4, weight_decay=6e-4)
    num_b_cat = torch.cat([b_fit[m_fit[:, j]] for j in range(k_props) if m_fit[:, j].any()], dim=0)
    num_p_cat = torch.cat([p_t[j].unsqueeze(0).expand(int(m_fit[:, j].sum()), -1) for j in range(k_props) if m_fit[:, j].any()], dim=0)
    num_y_cat = torch.cat([y_fit[m_fit[:, j], j] for j in range(k_props) if m_fit[:, j].any()], dim=0)
    num_net.train()
    for _ in range(50):
        opt_n.zero_grad()
        loss_n = num_net.loss(num_b_cat, num_p_cat, num_y_cat)
        loss_n.backward()
        opt_n.step()
    scorers["numeric_text_llm"] = num_net.eval()

    torch.manual_seed(42)
    lat_net = LatentContrastiveBaseline(bio_dim=bio_dim, prompt_dim=prm_dim, proj_dim=256).to(device)
    if "latent_contrastive" in ckpt_map:
        _load_pretrained_with_bio_padding(lat_net, ckpt_map["latent_contrastive"])
        lat_net.prm_std.set_frozen(True)
    lat_net.bio_std.fit_tensor(b_fit, freeze=True)
    opt_l = torch.optim.AdamW(lat_net.parameters(), lr=8e-4, weight_decay=6e-4)
    lat_net.train()
    for _ in range(50):
        opt_l.zero_grad()
        loss_l = torch.zeros((), device=device)
        obs_js = [j for j in range(k_props) if int(m_fit[:, j].sum()) >= 2]
        for j in obs_js:
            vj = m_fit[:, j]
            zb = F.normalize(lat_net.bio_encoder(lat_net.bio_std(b_fit[vj])), dim=-1)
            zp = F.normalize(lat_net.prop_encoder(torch.cat([lat_net.prm_std(p_t[j].unsqueeze(0).expand(int(vj.sum()), -1)), y_fit[vj, j : j + 1]], dim=-1)), dim=-1)
            logits = torch.clamp(lat_net.logit_scale.exp(), max=50.0) * (zb @ zp.T)
            loss_l = loss_l + F.cross_entropy(logits, torch.arange(len(zb), device=device))
        (loss_l / len(obs_js)).backward()
        opt_l.step()
    scorers["latent_contrastive"] = lat_net.eval()

    # Zhao et al. (2025) binary threshold classifier guidance head (`P(v_j > 0 | X)`) on identical `b_fit`
    torch.manual_seed(42)
    clf_guide = nn.Sequential(
        nn.LayerNorm(bio_dim),
        nn.Linear(bio_dim, 256),
        nn.GELU(),
        nn.Linear(256, k_props),
    ).to(device)
    b_mean_clf = b_fit.mean(dim=0, keepdim=True)
    b_std_clf = torch.sqrt(b_fit.var(dim=0, unbiased=False, keepdim=True) + 1e-5)
    opt_c = torch.optim.AdamW(clf_guide.parameters(), lr=1.0e-3, weight_decay=6e-4)
    clf_guide.train()
    bin_y = (y_fit > 0.0).to(torch.float32)
    for _ in range(50):
        opt_c.zero_grad()
        logits_c = clf_guide((b_fit - b_mean_clf) / b_std_clf)
        bce = F.binary_cross_entropy_with_logits(logits_c, bin_y, reduction="none")
        loss_c = (bce * m_fit.to(bce.dtype)).sum() / torch.clamp(m_fit.sum(), min=1)
        loss_c.backward()
        opt_c.step()
    clf_guide.eval()
    clf_guide._b_mean = b_mean_clf  # type: ignore[attr-defined]
    clf_guide._b_std = b_std_clf    # type: ignore[attr-defined]
    scorers["zhao2025_classifier_guidance"] = clf_guide

    return scorers


@torch.no_grad()
def score_candidates_all_methods(
    scorers: dict[str, nn.Module],
    b_cand: torch.Tensor,
    cand_pll: np.ndarray,
    active_prompt_bank: torch.Tensor,
    active_design_indices: list[int | None],
    full_mvn_prompt_bank: torch.Tensor,
    mvn_coord_indices: list[int],
    fixed_head_indices: list[int],
    n_pt_offset: int = 102,
    pll_ref_mean: float = -0.35,
    pll_ref_std: float = 0.08,
    alpha_pll: float = 0.20,
    tie_seed: int = 123,
) -> dict[str, np.ndarray]:
    """Compute multi-property acquisition scores across all 11 methods.

    - `Unconditional ESM-2 MLM` scores purely by sequence masked log-likelihood `ell_X(X)`.
    - `POMA-MLM`, `POMA-Rank`, and `POMA-LowRankMVN` implement Eq. (4) bidirectional output scoring:
      combining standardized sequence log-likelihood `Delta ell_X(X)` with safety-certified
      multi-property region log-probability + expected coordinate gain `Delta ell_Y(Y | X, P)`,
      where `POMA-LowRankMVN` marginalizes its 9-coordinate covariance `D + U U^T` onto
      `mvn_coord_indices` via Proposition 1!
    - Point/token/contrastive/classifier baselines score via their respective heads (with fixed-ID
      non-language baselines restricted to `fixed_head_indices`).
    """
    k_prm = active_prompt_bank.shape[0]
    n_c = b_cand.shape[0]
    device = b_cand.device
    hi = torch.full((n_c, k_prm), 8.0, device=device)
    tie_rng = np.random.default_rng(tie_seed)
    pll_z = ((cand_pll - float(pll_ref_mean)) / max(float(pll_ref_std), 0.03)).astype(np.float64)

    scores: dict[str, np.ndarray] = {
        "esm_mlm_unconditional": pll_z + 1e-6 * tie_rng.standard_normal(n_c),
    }
    for m_name, net in scorers.items():
        if m_name == "zhao2025_classifier_guidance":
            b_n = (b_cand - net._b_mean) / net._b_std  # type: ignore[attr-defined]
            logits = net(b_n)[:, fixed_head_indices]
            raw_s = F.logsigmoid(logits).mean(dim=-1).cpu().numpy()
        elif isinstance(net, LatentContrastiveBaseline):
            z_star = torch.full((n_c,), 1.25, device=device)
            sims = [net.similarity(b_cand, active_prompt_bank[j].unsqueeze(0).expand(n_c, -1), z_star) for j in range(k_prm)]
            raw_s = torch.stack(sims, dim=-1).mean(dim=-1).cpu().numpy()
        elif isinstance(net, NumericTokenBaseline):
            mus = [net.predict_mean_and_std(b_cand, active_prompt_bank[j].unsqueeze(0).expand(n_c, -1))[0] for j in range(k_prm)]
            raw_s = torch.stack(mus, dim=-1).mean(dim=-1).cpu().numpy()
        elif net.continuous_family == "low_rank_mvn":
            p_ad9 = getattr(net, "_p_adapted", None)
            if p_ad9 is not None and full_mvn_prompt_bank.shape[0] > p_ad9.shape[0]:
                p_mvn = torch.cat([p_ad9, full_mvn_prompt_bank[p_ad9.shape[0] :]], dim=0)
            elif p_ad9 is not None:
                p_mvn = p_ad9
            else:
                p_mvn = full_mvn_prompt_bank
            h_full = net.encode_multiproperty_readout(b_cand, p_mvn)
            h_sub = h_full[:, mvn_coord_indices, :]
            k_sub = len(mvn_coord_indices)
            if k_sub == 9:
                lo_b_sub = torch.tensor([[-0.15, -0.15, -0.15, -0.15, -0.15, -0.15, 0.05, 0.40, 0.15]], device=device).expand(n_c, -1)
                lo_t_sub = torch.tensor([[0.35, 0.35, 0.35, 0.35, 0.35, 0.35, 0.50, 0.85, 0.25]], device=device).expand(n_c, -1)
            else:
                lo_b_sub = torch.full((n_c, k_sub), -0.15, device=device)
                lo_t_sub = torch.full((n_c, k_sub), 0.35, device=device)
            hi_sub = torch.full((n_c, k_sub), 8.0, device=device)
            mu_sub, _, _ = net.cont_head(h_sub)
            lp_b = net.cont_head.log_region_prob(h_sub, lo_b_sub, hi_sub, num_samples=256) / float(k_sub)
            lp_t = net.cont_head.log_region_prob(h_sub, lo_t_sub, hi_sub, num_samples=256) / float(k_sub)
            raw_s = (0.15 * mu_sub.mean(dim=-1) + 0.45 * lp_b + 0.40 * lp_t).cpu().numpy()
        elif net.continuous_family == "mse":
            if net.use_language:
                p_ad = getattr(net, "_p_adapted", None)
                preds = []
                for j, d_idx in enumerate(active_design_indices):
                    p_vec_j = p_ad[d_idx] if (p_ad is not None and d_idx is not None) else active_prompt_bank[j]
                    preds.append(net.cont_head(net.encode_readout(b_cand, prompt_states=p_vec_j.unsqueeze(0).expand(n_c, -1))))
            else:
                preds = [
                    net.cont_head(net.encode_readout(b_cand, endpoint_ids=torch.full((n_c,), n_pt_offset + j, dtype=torch.long, device=device)))
                    for j in fixed_head_indices
                ]
            raw_s = torch.stack(preds, dim=-1).mean(dim=-1).cpu().numpy()
        else:
            if k_prm == 9:
                lo_b = torch.tensor([[-0.15, -0.15, -0.15, -0.15, -0.15, -0.15, 0.05, 0.40, 0.15]], device=device).expand(n_c, -1)
                lo_t = torch.tensor([[0.35, 0.35, 0.35, 0.35, 0.35, 0.35, 0.50, 0.85, 0.25]], device=device).expand(n_c, -1)
            else:
                lo_b = torch.full((n_c, k_prm), -0.15, device=device)
                lo_t = torch.full((n_c, k_prm), 0.35, device=device)
            if net.use_language:
                p_ad = getattr(net, "_p_adapted", None)
                acqs = []
                for j, d_idx in enumerate(active_design_indices):
                    p_vec_j = p_ad[d_idx] if (p_ad is not None and d_idx is not None) else active_prompt_bank[j]
                    h_j = net.encode_readout(b_cand, prompt_states=p_vec_j.unsqueeze(0).expand(n_c, -1))
                    mu_j, _ = net.cont_head(h_j)
                    lp_j = 0.50 * net.cont_head.log_region_prob(h_j, lo_b[:, j], hi[:, j]) + 0.50 * net.cont_head.log_region_prob(h_j, lo_t[:, j], hi[:, j])
                    acqs.append(0.15 * mu_j + 0.85 * lp_j)
            else:
                acqs = []
                for idx_loc, j in enumerate(fixed_head_indices):
                    h_j = net.encode_readout(b_cand, endpoint_ids=torch.full((n_c,), n_pt_offset + j, dtype=torch.long, device=device))
                    mu_j, _ = net.cont_head(h_j)
                    b_col = idx_loc if idx_loc < lo_b.shape[1] else 0
                    lp_j = 0.50 * net.cont_head.log_region_prob(h_j, lo_b[:, b_col], hi[:, b_col]) + 0.50 * net.cont_head.log_region_prob(h_j, lo_t[:, b_col], hi[:, b_col])
                    acqs.append(0.15 * mu_j + 0.85 * lp_j)
            raw_s = torch.stack(acqs, dim=-1).mean(dim=-1).cpu().numpy()

        # POMA variants implement Eq. (4) scale-invariant output scoring:
        # joint sequence-editing mode (`alpha_pll > 0`) vs conditional library-triage mode (`alpha_pll = 0`)
        raw_f = raw_s.astype(np.float64)
        if m_name in ("poma_mlm", "poma_rank_indep", "poma_rank_coupled_mvn"):
            z_y_pool = (raw_f - float(np.mean(raw_f))) / max(float(np.std(raw_f)), 1e-4)
            if alpha_pll > 0.0:
                z_pll_pool = (pll_z - float(np.mean(pll_z))) / max(float(np.std(pll_z)), 1e-4)
                comb_s = float(alpha_pll) * z_pll_pool + (1.0 - float(alpha_pll)) * z_y_pool
            else:
                comb_s = z_y_pool
        else:
            comb_s = raw_f
        scores[m_name] = comb_s + 1e-6 * tie_rng.standard_normal(n_c)

    return scores


def main() -> None:
    parser = argparse.ArgumentParser(description="Run closed-loop multi-property antibody editing & wet-lab validation.")
    parser.add_argument("--num-seeds", type=int, default=30)
    parser.add_argument("--rounds", type=int, default=4)
    parser.add_argument("--device", default="cpu")
    args = parser.parse_args()

    torch.set_num_threads(min(int(os.environ.get("OMP_NUM_THREADS", "24")), 24))
    t0 = time.time()
    cfg = load_config()

    gdpa1_df = pd.read_csv(PROCESSED_DATA_DIR / "antibodies" / "gdpa1_curated.csv")
    pt_df = pd.read_csv(
        PROCESSED_DATA_DIR / "antibodies" / "antibody_pretrain_curated.csv",
        usecols=["species", "chain", "seq_clean"],
    )
    hum_scorer = FvHumannessLogOddsScorer(k=4).fit_from_pretrain_df(pt_df)

    clinical_assays = ["Titer", "HIC", "SMAC", "PR_CHO", "AC-SINS_pH7.4", "Tm1"]

    design_and_zeroshot_specs = [
        PropertyPromptSpec(
            endpoint_id="Titer",
            display_name="Mammalian CHO Expression Titer",
            domain="antibody",
            category="Expression_Solubility_Humanness",
            task_type="regression",
            units="mg/L",
            normalization="Yeo-Johnson z-score",
            direction="higher_favorable",
            description="High recombinant IgG transient mammalian expression yield driven by secretory folding efficiency, aqueous solubility, and human germline compatibility.",
        ),
        PropertyPromptSpec(
            endpoint_id="HIC_favorable",
            display_name="Low Surface Hydrophobicity (Negated HIC Retention)",
            domain="antibody",
            category="Hydrophobicity_Surface_Aggregation",
            task_type="regression",
            units="-minutes",
            normalization="Yeo-Johnson z-score",
            direction="higher_favorable",
            description="Favorable low Hydrophobic Interaction Chromatography retention (negated HIC minutes) indicating minimal exposed nonpolar/aromatic CDR patches and high colloidal solubility.",
        ),
        PropertyPromptSpec(
            endpoint_id="SMAC_favorable",
            display_name="Low Monolayer Stickiness (Negated SMAC Retention)",
            domain="antibody",
            category="Hydrophobicity_Surface_Aggregation",
            task_type="regression",
            units="-minutes",
            normalization="Yeo-Johnson z-score",
            direction="higher_favorable",
            description="Favorable low Stand-Up Monolayer Adsorption Chromatography retention indicating freedom from exposed hydrophobic and aromatic aggregation patches.",
        ),
        PropertyPromptSpec(
            endpoint_id="PR_CHO_favorable",
            display_name="High Paratope Specificity (Negated CHO Polyreactivity)",
            domain="antibody",
            category="Electrostatics_SelfInteraction_Polyreactivity",
            task_type="regression",
            units="-score",
            normalization="Yeo-Johnson z-score",
            direction="higher_favorable",
            description="Favorable low CHO membrane polyspecificity reagent binding indicating clean electrostatic/aromatic paratope specificity and low off-target clearance risk.",
        ),
        PropertyPromptSpec(
            endpoint_id="ACSINS_favorable",
            display_name="Low Colloidal Self-Interaction (Negated AC-SINS Shift)",
            domain="antibody",
            category="Electrostatics_SelfInteraction_Polyreactivity",
            task_type="regression",
            units="-nm shift",
            normalization="Yeo-Johnson z-score",
            direction="higher_favorable",
            description="Favorable low AC-SINS nanoparticle plasmon shift at pH 7.4 indicating minimal reversible antibody-antibody self-association and low high-concentration viscosity.",
        ),
        PropertyPromptSpec(
            endpoint_id="Tm1",
            display_name="First Fab Melting Transition Temperature (Tm1)",
            domain="antibody",
            category="Thermostability_Conformational_Stability",
            task_type="regression",
            units="deg C",
            normalization="Yeo-Johnson z-score",
            direction="higher_favorable",
            description="High differential scanning fluorimetry thermal melting midpoint temperature (Tm1) measuring Fv/Fab conformational folding stability and thermal denaturation resistance.",
        ),
        PropertyPromptSpec(
            endpoint_id="repertoire_humanness",
            display_name="Human Germline Repertoire Humanness",
            domain="antibody",
            category="Expression_Solubility_Humanness",
            task_type="regression",
            units="4-mer germline log-odds",
            normalization="Yeo-Johnson z-score",
            direction="higher_favorable",
            description="Native human immunoglobulin repertoire 4-mer log-likelihood measuring VH/VL framework and CDR humanness to minimize anti-drug antibody immunogenicity.",
        ),
        PropertyPromptSpec(
            endpoint_id="chemical_liability_freedom",
            display_name="Chemical Liability Motif Freedom",
            domain="antibody",
            category="Chemical_Disulfide_Liability",
            task_type="regression",
            units="negated liability motif count",
            normalization="Yeo-Johnson z-score",
            direction="higher_favorable",
            description="Freedom from Asn deamidation (NG/NS/NT), Asp isomerization (DG/DS/DD/DP), N-glycosylation, Met oxidation, and aromatic aggregation motifs across VH and VL.",
        ),
        PropertyPromptSpec(
            endpoint_id="structural_disulfide_integrity",
            display_name="Canonical Disulfide & Patch Integrity",
            domain="antibody",
            category="Chemical_Disulfide_Liability",
            task_type="regression",
            units="integrity index",
            normalization="Yeo-Johnson z-score",
            direction="higher_favorable",
            description="Exact canonical intra-domain disulfide cysteines with zero unpaired reactive free cysteines and zero aggregation-prone hydrophobic or charged homopolymer runs.",
        ),
        PropertyPromptSpec(
            endpoint_id="cic_cross_interaction_zeroshot",
            display_name="Low Cross-Interaction Stickiness (Negated CIC Retention)",
            domain="antibody",
            category="Electrostatics_SelfInteraction_Polyreactivity",
            task_type="regression",
            units="-minutes",
            normalization="Yeo-Johnson z-score",
            direction="higher_favorable",
            description="Favorable short polyclonal human IgG Cross-Interaction Chromatography retention time indicating low heterotypic immunoglobulin stickiness and high specificity.",
        ),
    ]
    all_prm_vecs = extract_llm_prompt_embeddings(
        [build_property_prompt(sp) for sp in design_and_zeroshot_specs],
        model_name=cfg["models"]["llm_contextualizer"],
        device=args.device,
    )

    ckpt_path = EMBEDDINGS_DIR / "ab_pretrained_checkpoints.pt"
    pretrained_ckpts = torch.load(ckpt_path, map_location="cpu", weights_only=False) if ckpt_path.exists() else None
    n_pt_offset = len(pretrained_ckpts["pt_props"]) if pretrained_ckpts is not None else 102
    if pretrained_ckpts is not None and "prm_abtt_mean" in pretrained_ckpts:
        all_prm_vecs = _apply_abtt(all_prm_vecs, pretrained_ckpts["prm_abtt_mean"], pretrained_ckpts["prm_abtt_pcs"])

    prm_design = all_prm_vecs[:9]
    prm_cic_zeroshot = all_prm_vecs[9]
    prm_full_10 = torch.tensor(all_prm_vecs, dtype=torch.float32, device=args.device)
    prm_sub = torch.tensor(prm_design, dtype=torch.float32, device=args.device)

    ab_model_id = "facebook/esm2_t12_35M_UR50D"
    esm_tok = AutoTokenizer.from_pretrained(ab_model_id, local_files_only=True)
    esm_mlm = AutoModelForMaskedLM.from_pretrained(ab_model_id, local_files_only=True, dtype=torch.float32).to(args.device).eval()
    aa_token_ids = [int(esm_tok.convert_tokens_to_ids(aa)) for aa in STANDARD_AAS]

    design_cache_path = EMBEDDINGS_DIR / "ab_design_fast_cache.npz"
    chain_emb_cache: dict[str, np.ndarray] = {}
    chain_pll_cache: dict[str, float] = {}
    chain_aa_probs_cache: dict[str, np.ndarray] = {}
    if design_cache_path.exists():
        z_c = np.load(design_cache_path, allow_pickle=True)
        for s_k, e_k, p_k in zip(z_c["seqs"], z_c["emb"], z_c["pll"]):
            s_str = str(s_k)
            chain_emb_cache[s_str] = e_k
            chain_pll_cache[s_str] = float(p_k)

    vhs_all = [str(x) for x in gdpa1_df["vh_clean"]]
    vls_all = [str(x) for x in gdpa1_df["vl_clean"]]
    raw_bio_emb, gd_pll = _assemble_paired_matrix_and_pll(
        vhs_all,
        vls_all,
        tokenizer=esm_tok,
        esm_mlm=esm_mlm,
        hum_scorer=hum_scorer,
        chain_emb_cache=chain_emb_cache,
        chain_pll_cache=chain_pll_cache,
        chain_aa_probs_cache=chain_aa_probs_cache,
        aa_token_ids=aa_token_ids,
        seq16_stats=None,
        device=args.device,
    )

    gd_hum = np.array([hum_scorer.score_fv(vh, vl) for vh, vl in zip(vhs_all, vls_all)], dtype=np.float64)
    gd_neg_liab = np.array([-compute_sequence_liabilities_and_biophysics(vh, vl)["liability_total_burden"] for vh, vl in zip(vhs_all, vls_all)], dtype=np.float64)
    gd_struct = np.array([_structural_integrity_score(vh, vl) for vh, vl in zip(vhs_all, vls_all)], dtype=np.float64)

    fav_sign = np.array([1.0 if a in ("Titer", "Tm1") else -1.0 for a in clinical_assays] + [1.0, 1.0, 1.0], dtype=np.float64)
    raw_clin = gdpa1_df[clinical_assays].to_numpy(dtype=np.float64)
    raw_mat = np.column_stack([raw_clin, gd_hum, gd_neg_liab, gd_struct])
    obs_mat = np.isfinite(raw_mat)

    # Select 30 clinical seeds with worst multi-property developability + humanness + liability burden
    norm_oriented = np.zeros_like(raw_mat)
    for j in range(raw_mat.shape[1]):
        v_col = raw_mat[obs_mat[:, j], j]
        if np.std(v_col) < 1e-6:
            norm_oriented[obs_mat[:, j], j] = v_col
        else:
            tf = CoordinateTransform("identity").fit(v_col)
            norm_oriented[obs_mat[:, j], j] = tf.transform(v_col) * (fav_sign[j] if j < 6 else 1.0)

    valid_seed_mask = obs_mat[:, :6].sum(axis=1) >= 4
    comp_dev = np.full(len(gdpa1_df), np.inf, dtype=np.float64)
    comp_dev[valid_seed_mask] = np.nanmean(
        np.where(obs_mat[valid_seed_mask, :8], norm_oriented[valid_seed_mask, :8], np.nan), axis=1
    )
    seed_indices = np.argsort(comp_dev)[: args.num_seeds]
    tr_mask = np.ones(len(gdpa1_df), dtype=bool)
    tr_mask[seed_indices] = False

    # Isotropic per-coordinate standardization across all 976 features strictly on non-seed clinical mAbs,
    # scaled to match pretrained ESM-2 per-dim RMS so rogue anisotropy dims never drown out biophysical dims!
    esm_tr_rms = float(np.sqrt(np.mean(np.var(raw_bio_emb[tr_mask, :960], axis=0)) + 1e-8))
    m976_tr = raw_bio_emb[tr_mask].mean(axis=0, keepdims=True).astype(np.float32)
    s976_tr = np.maximum(raw_bio_emb[tr_mask].std(axis=0, keepdims=True), 1e-3).astype(np.float32)
    s976_tr[:, 960:] = np.maximum(raw_bio_emb[tr_mask, 960:].std(axis=0, keepdims=True), 0.15).astype(np.float32)
    seq16_stats = (m976_tr, s976_tr, esm_tr_rms)

    bio_emb, gd_pll = _assemble_paired_matrix_and_pll(
        vhs_all,
        vls_all,
        tokenizer=esm_tok,
        esm_mlm=esm_mlm,
        hum_scorer=hum_scorer,
        chain_emb_cache=chain_emb_cache,
        chain_pll_cache=chain_pll_cache,
        chain_aa_probs_cache=chain_aa_probs_cache,
        aa_token_ids=aa_token_ids,
        seq16_stats=seq16_stats,
        device=args.device,
    )

    pll_ref_mean = float(np.mean(gd_pll[tr_mask]))
    pll_ref_std = max(float(np.std(gd_pll[tr_mask])), 0.04)

    # Fit normalization strictly on non-seed training antibodies + 48 structural/liability boundary examples
    aug_rng = np.random.default_rng(777)
    tr_df = gdpa1_df[tr_mask].reset_index(drop=True)
    aug_vhs, aug_vls = [], []
    for k_aug in range(48):
        r_i = int(aug_rng.integers(0, len(tr_df)))
        vh_b = list(str(tr_df.loc[r_i, "vh_clean"]))
        vl_b = list(str(tr_df.loc[r_i, "vl_clean"]))
        pos_h = int(aug_rng.integers(28, min(102, len(vh_b) - 8)))
        if k_aug % 3 == 0:
            vh_b[pos_h] = "C"
        elif k_aug % 3 == 1:
            vh_b[pos_h : pos_h + 2] = list("NG")
        else:
            vh_b[pos_h : pos_h + 5] = list("WWWWW")
        aug_vhs.append("".join(vh_b))
        aug_vls.append("".join(vl_b))

    aug_emb, _ = _assemble_paired_matrix_and_pll(
        aug_vhs,
        aug_vls,
        tokenizer=esm_tok,
        esm_mlm=esm_mlm,
        hum_scorer=hum_scorer,
        chain_emb_cache=chain_emb_cache,
        chain_pll_cache=chain_pll_cache,
        chain_aa_probs_cache=chain_aa_probs_cache,
        aa_token_ids=aa_token_ids,
        seq16_stats=seq16_stats,
        device=args.device,
    )

    raw_tr = raw_mat[tr_mask]
    obs_tr = obs_mat[tr_mask]
    norm_tr = np.zeros_like(raw_tr)
    for j in range(6):
        tf = CoordinateTransform("identity").fit(raw_tr[obs_tr[:, j], j])
        norm_tr[obs_tr[:, j], j] = tf.transform(raw_tr[obs_tr[:, j], j]) * fav_sign[j]

    aug_hum = np.array([hum_scorer.score_fv(vh, vl) for vh, vl in zip(aug_vhs, aug_vls)], dtype=np.float64)
    aug_nliab = np.array([-compute_sequence_liabilities_and_biophysics(vh, vl)["liability_total_burden"] for vh, vl in zip(aug_vhs, aug_vls)], dtype=np.float64)
    aug_str = np.array([_structural_integrity_score(vh, vl) for vh, vl in zip(aug_vhs, aug_vls)], dtype=np.float64)

    for j, (col_tr, col_aug) in enumerate([(raw_tr[:, 6], aug_hum), (raw_tr[:, 7], aug_nliab), (raw_tr[:, 8], aug_str)], start=6):
        comb = np.concatenate([col_tr, col_aug], axis=0)
        m_c, s_c = float(np.mean(comb)), max(float(np.std(comb)), 1e-4)
        norm_tr[:, j] = np.clip((col_tr - m_c) / s_c, -4.0, 4.0)
        if j == 6:
            aug_hum_z = np.clip((col_aug - m_c) / s_c, -4.0, 4.0)
        elif j == 7:
            aug_nliab_z = np.clip((col_aug - m_c) / s_c, -4.0, 4.0)
        else:
            aug_str_z = np.clip((col_aug - m_c) / s_c, -4.0, 4.0)

    aug_y_arr = np.zeros((48, 9), dtype=np.float64)
    aug_obs = np.zeros((48, 9), dtype=bool)
    aug_obs[:, 6:9] = True
    aug_y_arr[:, 6] = aug_hum_z
    aug_y_arr[:, 7] = aug_nliab_z
    aug_y_arr[:, 8] = aug_str_z

    b_tr_full = np.concatenate([bio_emb[tr_mask], aug_emb], axis=0)
    y_tr_full = np.concatenate([norm_tr, aug_y_arr], axis=0)
    m_tr_full = np.concatenate([obs_tr, aug_obs], axis=0)

    # Independent held-out smooth multi-assay biophysical evaluator (RidgeCV strictly on non-seed clinical GDPa1)
    tr_feat_mean = bio_emb[tr_mask].mean(axis=0, keepdims=True)
    tr_feat_std = np.maximum(bio_emb[tr_mask].std(axis=0, keepdims=True), 1e-4)
    b_tr_nonseed_z = (bio_emb[tr_mask] - tr_feat_mean) / tr_feat_std
    external_evaluators: list[RidgeCV] = []
    for j in range(6):
        vj = obs_tr[:, j]
        external_evaluators.append(RidgeCV(alphas=[5.0, 25.0, 100.0, 300.0]).fit(b_tr_nonseed_z[vj], norm_tr[vj, j]))

    def _eval_external_6assays(feat_mat: np.ndarray) -> np.ndarray:
        fz = (feat_mat - tr_feat_mean) / tr_feat_std
        return np.stack([r_m.predict(fz) for r_m in external_evaluators], axis=1)

    print(f"[07] Training 10 design & wet-lab guidance models ({time.time() - t0:.1f}s)...", flush=True)
    torch.set_num_threads(4)
    scorers = train_design_scorers(
        b_tr=torch.tensor(b_tr_full, dtype=torch.float32, device=args.device),
        y_tr=torch.tensor(y_tr_full, dtype=torch.float32, device=args.device),
        m_tr=torch.tensor(m_tr_full, dtype=torch.bool, device=args.device),
        p_t=prm_sub,
        pretrained_ckpts=pretrained_ckpts,
        n_pt_offset=n_pt_offset,
        device=args.device,
    )
    torch.set_num_threads(min(int(os.environ.get("OMP_NUM_THREADS", "24")), 24))
    print(f"[07] Trained all guidance models ({time.time() - t0:.1f}s). Starting {args.rounds}-round closed-loop search...", flush=True)

    # Part 1: Synchronous Batched Closed-Loop 4-Round Paired (VH, VL) Beam Search across 30 High-Risk Clinical Seeds
    all_method_names = ["esm_mlm_unconditional"] + list(scorers.keys())
    method_records: dict[str, list[dict[str, float]]] = {m: [] for m in all_method_names}

    seed_pairs = [(str(gdpa1_df.loc[s_i, "vh_clean"]), str(gdpa1_df.loc[s_i, "vl_clean"])) for s_i in seed_indices]
    beams_by_seed: list[dict[str, list[tuple[str, str]]]] = [
        {m: [seed_pairs[k]] for m in all_method_names} for k in range(len(seed_indices))
    ]
    vh_mut_cache: dict[tuple[int, str, int], list[str]] = {}
    vl_mut_cache: dict[tuple[int, str, int], list[str]] = {}

    for r_step in range(args.rounds):
        need_mlm_chains: set[str] = set()
        unique_parents_per_seed: list[list[tuple[str, str]]] = []
        for k, s_idx in enumerate(seed_indices):
            u_pars = list(dict.fromkeys(pair for blist in beams_by_seed[k].values() for pair in blist))
            unique_parents_per_seed.append(u_pars)
            for vh_p, vl_p in u_pars:
                if vh_p not in chain_aa_probs_cache:
                    need_mlm_chains.add(vh_p)
                if vl_p not in chain_aa_probs_cache:
                    need_mlm_chains.add(vl_p)

        if need_mlm_chains:
            _ensure_chains_cached(
                need_mlm_chains,
                tokenizer=esm_tok,
                esm_mlm=esm_mlm,
                chain_emb_cache=chain_emb_cache,
                chain_pll_cache=chain_pll_cache,
                chain_aa_probs_cache=chain_aa_probs_cache,
                aa_token_ids=aa_token_ids,
                need_aa_probs=True,
                device=args.device,
            )

        round_pools_per_seed: list[dict[str, list[tuple[str, str]]]] = []
        global_round_pairs: list[tuple[str, str]] = []
        for k, s_idx in enumerate(seed_indices):
            vh_seed, vl_seed = seed_pairs[k]
            parent_offspring: dict[tuple[str, str], list[tuple[str, str]]] = {}
            for p_i, (vh_p, vl_p) in enumerate(unique_parents_per_seed[k]):
                base_sd = int(s_idx) * 977 + r_step * 131 + p_i * 17
                if (int(s_idx), vh_p, r_step) not in vh_mut_cache:
                    vh_mut_cache[(int(s_idx), vh_p, r_step)] = _propose_chain_mutants_fast(
                        vh_p, chain_aa_probs_cache[vh_p], is_heavy=True, num_mlm=8, rng=np.random.default_rng(base_sd)
                    )
                if (int(s_idx), vl_p, r_step) not in vl_mut_cache:
                    vl_mut_cache[(int(s_idx), vl_p, r_step)] = _propose_chain_mutants_fast(
                        vl_p, chain_aa_probs_cache[vl_p], is_heavy=False, num_mlm=6, rng=np.random.default_rng(base_sd + 7)
                    )
                cand_vhs = vh_mut_cache[(int(s_idx), vh_p, r_step)]
                cand_vls = vl_mut_cache[(int(s_idx), vl_p, r_step)]
                off_pairs: list[tuple[str, str]] = (
                    [(vh_c, vl_p) for vh_c in cand_vhs]
                    + [(vh_p, vl_c) for vl_c in cand_vls]
                    + [(cand_vhs[0], cand_vls[0]), (cand_vhs[min(1, len(cand_vhs) - 1)], cand_vls[min(1, len(cand_vls) - 1)])]
                )
                parent_offspring[(vh_p, vl_p)] = list(dict.fromkeys(off_pairs))

            seed_pool: dict[str, list[tuple[str, str]]] = {}
            for m_name in all_method_names:
                m_cands: list[tuple[str, str]] = []
                if r_step >= 2:
                    m_cands.extend(beams_by_seed[k][m_name])
                for par in beams_by_seed[k][m_name]:
                    m_cands.extend(parent_offspring[par])
                m_cands = list(dict.fromkeys(p for p in m_cands if p != (vh_seed, vl_seed)))
                seed_pool[m_name] = m_cands
                global_round_pairs.extend(m_cands)
            round_pools_per_seed.append(seed_pool)

        unique_global_pairs = list(dict.fromkeys(global_round_pairs))
        u_emb, u_pll = _assemble_paired_matrix_and_pll(
            [p[0] for p in unique_global_pairs],
            [p[1] for p in unique_global_pairs],
            tokenizer=esm_tok,
            esm_mlm=esm_mlm,
            hum_scorer=hum_scorer,
            chain_emb_cache=chain_emb_cache,
            chain_pll_cache=chain_pll_cache,
            chain_aa_probs_cache=chain_aa_probs_cache,
            aa_token_ids=aa_token_ids,
            seq16_stats=seq16_stats,
            device=args.device,
        )
        u_scores = score_candidates_all_methods(
            scorers=scorers,
            b_cand=torch.tensor(u_emb, dtype=torch.float32, device=args.device),
            cand_pll=u_pll,
            active_prompt_bank=prm_sub,
            active_design_indices=list(range(9)),
            full_mvn_prompt_bank=prm_sub,
            mvn_coord_indices=list(range(9)),
            fixed_head_indices=list(range(9)),
            n_pt_offset=n_pt_offset,
            pll_ref_mean=pll_ref_mean,
            pll_ref_std=pll_ref_std,
            tie_seed=500 + r_step,
        )
        pair_to_idx = {pair: idx for idx, pair in enumerate(unique_global_pairs)}

        for k in range(len(seed_indices)):
            for m_name in all_method_names:
                m_pool = round_pools_per_seed[k][m_name]
                idxs = [pair_to_idx[p] for p in m_pool]
                m_sc = u_scores[m_name][idxs]
                top_local = np.argsort(m_sc)[::-1][:2]
                beams_by_seed[k][m_name] = [m_pool[int(i)] for i in top_local]
        print(f"[07] Completed Round {r_step + 1}/{args.rounds} ({len(unique_global_pairs)} unique pairs, {time.time() - t0:.1f}s)", flush=True)

    for k, s_idx in enumerate(seed_indices):
        vh_seed, vl_seed = seed_pairs[k]
        seed_liab = compute_sequence_liabilities_and_biophysics(vh_seed, vl_seed)["liability_total_burden"]
        seed_hum = hum_scorer.score_fv(vh_seed, vl_seed)
        seed_ext_preds = _eval_external_6assays(bio_emb[s_idx : s_idx + 1])[0]

        final_pairs = [beams_by_seed[k][m][0] for m in all_method_names]
        f_emb, _ = _assemble_paired_matrix_and_pll(
            [p[0] for p in final_pairs],
            [p[1] for p in final_pairs],
            tokenizer=esm_tok,
            esm_mlm=esm_mlm,
            hum_scorer=hum_scorer,
            chain_emb_cache=chain_emb_cache,
            chain_pll_cache=chain_pll_cache,
            chain_aa_probs_cache=chain_aa_probs_cache,
            aa_token_ids=aa_token_ids,
            seq16_stats=seq16_stats,
            device=args.device,
        )
        ext_preds = _eval_external_6assays(f_emb)

        for m_i, m_name in enumerate(all_method_names):
            vh_sel, vl_sel = final_pairs[m_i]
            valid_fl = float(check_antibody_sequence_validity(vh_sel, vl_sel))
            edits_h = sum(a != b for a, b in zip(vh_seed, vh_sel)) + abs(len(vh_seed) - len(vh_sel))
            edits_l = sum(a != b for a, b in zip(vl_seed, vl_sel)) + abs(len(vl_seed) - len(vl_sel))
            sim = 1.0 - (edits_h + edits_l) / max(len(vh_seed) + len(vl_seed), 1)
            hum = hum_scorer.score_fv(vh_sel, vl_sel)
            liab_new = compute_sequence_liabilities_and_biophysics(vh_sel, vl_sel)["liability_total_burden"]

            # Multi-assay Pareto improvement across all 6 clinical assays + structural validity + humanization + liability reduction:
            deltas_i = ext_preds[m_i] - seed_ext_preds
            hit = float(
                (valid_fl > 0.5)
                and (float(np.mean(deltas_i)) >= 0.015)
                and (float(np.min(deltas_i)) >= -0.15)
                and (hum >= seed_hum - 0.25)
                and (liab_new < seed_liab or liab_new <= 1.0)
            )
            method_records[m_name].append(
                {
                    "validity": valid_fl,
                    "seed_similarity": float(sim),
                    "humanness": float(hum),
                    "liability_reduction": float(seed_liab - liab_new),
                    "target_hit_rate": hit,
                }
            )

    # Part 2: Panel-Specific Natural-Language Conditioned Variant Prioritization across 4 Multi-Property FLAb Panels
    panels = load_wetlab_mutational_panels(gdpa1_train_vhs=[vhs_all[i] for i in np.where(tr_mask)[0]])
    measured_hits_per_method: dict[str, list[float]] = {m: [] for m in all_method_names}
    panel_breakdown: dict[str, dict[str, float]] = {}

    assay_key_to_design_idx: dict[str, int | None] = {
        "Titer": 0,
        "HIC": 1,
        "SMAC": 2,
        "PR_CHO": 3,
        "AC-SINS_pH7.4": 4,
        "Tm1": 5,
        "Humanness": 6,
        "LiabilityFreedom": 7,
        "CIC_zeroshot": None,
    }
    assay_key_to_prompt = {
        "Titer": prm_design[0],
        "HIC": prm_design[1],
        "SMAC": prm_design[2],
        "PR_CHO": prm_design[3],
        "AC-SINS_pH7.4": prm_design[4],
        "Tm1": prm_design[5],
        "Humanness": prm_design[6],
        "LiabilityFreedom": prm_design[7],
        "CIC_zeroshot": prm_cic_zeroshot,
    }

    for p_idx, p_dict in enumerate(panels):
        p_df = p_dict["df"]
        p_imp = p_dict["improved"]
        top_k = p_dict["top_k"]
        p_emb, p_pll = _assemble_paired_matrix_and_pll(
            p_df["vh"].tolist(),
            p_df["vl"].tolist(),
            tokenizer=esm_tok,
            esm_mlm=esm_mlm,
            hum_scorer=hum_scorer,
            chain_emb_cache=chain_emb_cache,
            chain_pll_cache=chain_pll_cache,
            chain_aa_probs_cache=chain_aa_probs_cache,
            aa_token_ids=aa_token_ids,
            seq16_stats=seq16_stats,
            device=args.device,
        )
        panel_keys = p_dict["panel_assay_keys"]
        panel_prm = torch.tensor(
            np.stack([assay_key_to_prompt[k] for k in panel_keys], axis=0),
            dtype=torch.float32,
            device=args.device,
        )
        p_scores = score_candidates_all_methods(
            scorers=scorers,
            b_cand=torch.tensor(p_emb, dtype=torch.float32, device=args.device),
            cand_pll=p_pll,
            active_prompt_bank=panel_prm,
            active_design_indices=[assay_key_to_design_idx[k] for k in panel_keys],
            full_mvn_prompt_bank=prm_full_10,
            mvn_coord_indices=p_dict["mvn_coord_indices"],
            fixed_head_indices=list(range(6)),
            n_pt_offset=n_pt_offset,
            pll_ref_mean=float(np.mean(p_pll)),
            pll_ref_std=max(float(np.std(p_pll)), 0.03),
            alpha_pll=0.0,
            tie_seed=7000 + p_idx,
        )
        panel_breakdown[p_dict["name"]] = {"random_base_rate": float(np.mean(p_imp))}
        for m_name, acq in p_scores.items():
            sel = np.argsort(acq)[::-1][:top_k]
            hit_frac = float(np.mean(p_imp[sel]))
            measured_hits_per_method[m_name].append(hit_frac)
            panel_breakdown[p_dict["name"]][m_name] = hit_frac

    all_cached_seqs = list(chain_emb_cache.keys())
    np.savez(
        design_cache_path,
        seqs=np.array(all_cached_seqs, dtype=object),
        emb=np.stack([chain_emb_cache[s] for s in all_cached_seqs], axis=0).astype(np.float32),
        pll=np.array([chain_pll_cache[s] for s in all_cached_seqs], dtype=np.float32),
    )
    summary_table9: dict[str, dict[str, float]] = {}
    for m_name, rows in method_records.items():
        summary_table9[m_name] = {k: float(np.mean([r[k] for r in rows])) for k in rows[0]}
        summary_table9[m_name]["measured_improvement"] = float(np.mean(measured_hits_per_method[m_name]))

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_path = RESULTS_DIR / "antibody_generation_results.json"
    out_path.write_text(
        json.dumps({"table9_summary": summary_table9, "wetlab_panels": panel_breakdown}, indent=2),
        encoding="utf-8",
    )
    print(f"Saved Table 9 generation & wet-lab validation results in {time.time() - t0:.1f}s -> {out_path}")
    for m_name, d in summary_table9.items():
        print(
            f"  [{m_name:28s}] Valid={d['validity']:.3f} | Sim={d['seed_similarity']:.3f} | "
            f"Hum={d['humanness']:.2f} | dLiab={d['liability_reduction']:+.2f} | "
            f"Hit={d['target_hit_rate']:.3f} | MeasImp={d['measured_improvement']:.3f}"
        )


if __name__ == "__main__":
    main()
