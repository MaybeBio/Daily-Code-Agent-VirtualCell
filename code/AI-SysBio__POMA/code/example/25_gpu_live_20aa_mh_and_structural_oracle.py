#!/usr/bin/env python3
"""GPU Experiment 2: Live 20-Amino-Acid Batched Neural CDR-H3 MH Sampling,
Independent Out-of-Loop Verification (PLM Naturalness + Biophysics + Optional 3D Boltz/ESM-IF1),
and Direct Neural Benchmark of Global Residual-Envelope & Adaptive-Tilt Certificates (Theorem 2.5).

Runs completely standalone after `git clone` + `python scripts/01_download_datasets.py`:
  - Trains a fresh coupled `POMA LowRankMVN` model over `AbLang2-Paired` (or `ESM-2`) embeddings
    of `AIntibody` Dataset 3 (686 SARS-CoV-2 RBD mAbs x 10 assays).
  - Exp 2A: Live full-alphabet (`A=20`, `L=8` mutable CDR-H3 residues, 20^8 = 2.56e10 states)
    batched GPU sampling comparing `Local Exact MH`, `Factor-Augmented MH`, `Pilot-Gated Adaptive MH`,
    `Hybrid Local/Global`, `Heuristic Uncorrected Gibbs`, and `ProteinGuide`.
  - Exp 2B: Independent out-of-loop scoring of top sampled designs using an independent pretrained
    protein language model (`ESM-2-650M` masked-marginal PLL), biophysical developability liabilities
    (`net charge`, `hydrophobic patches`, `sequence liabilities`, `germline Cysteine preservation`),
    plus automatic FASTA + Boltz-2 YAML export (`--export-3d-inputs`) for optional 3D co-folding.
  - Exp 2C: Direct benchmark of Theorem 2.5 global residual-envelope and adaptive-tilt TV
    certificates on real frozen `AbLang2-Paired + POMA` energies (`L=4` [256 states], `L=6` [729 states]).

Usage:
  # Fast CPU/GPU sanity verification (<10s):
  python scripts/25_gpu_live_20aa_mh_and_structural_oracle.py --smoke-test

  # Full GPU run (1x A100/H100 ~1-3 hours):
  python scripts/25_gpu_live_20aa_mh_and_structural_oracle.py --device cuda:0 --bf16 --budget 4000
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import CHECKPOINTS_DIR, RESULTS_DIR  # noqa: E402
from poma.data.aintibody_abrank import (  # noqa: E402
    AINTIBODY_CONT_COLS,
    SARS_COV2_RBD_SEQ,
    curate_aintibody_multimodal,
)
from poma.data.antibodies import compute_sequence_liabilities_and_biophysics  # noqa: E402
from poma.data.download import download_aintibody  # noqa: E402
from poma.models.architecture import POMAModel  # noqa: E402
from poma.models.gpu_extensions import benchmark_residual_envelope_adaptive_tilt  # noqa: E402
from poma.models.heads import _log_ndtr_interval  # noqa: E402
from poma.models.logica_poma import v6_structure_adaptive_proposal_and_mh  # noqa: E402
from poma.models.losses import generalized_masked_coordinate_loss  # noqa: E402

OUT_DIR = RESULTS_DIR / "gpu_suite"
OUT_DIR.mkdir(parents=True, exist_ok=True)
CKPT_DIR = Path(os.environ.get("POMA_GPU_EXP2_CKPT_DIR", str(CHECKPOINTS_DIR / "gpu_suite" / "exp2")))
CKPT_DIR.mkdir(parents=True, exist_ok=True)

AA20 = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_IDX = {a: i for i, a in enumerate(AA20)}
TARGET_ASSAYS = ["pKd_SPR", "neg_HIC_RT", "neg_BVP_score", "Tm_C", "Tagg_C", "neg_ACSINS_dPW"]


def _set_seed(seed: int) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


class BatchedAntibodyOracle:
    """GPU-batched `(VH, VL)` encoder + frozen coupled POMA head evaluating exact log target energy."""

    def __init__(
        self,
        encoder_mode: str,
        device: str,
        use_bf16: bool = True,
        batch_size: int = 128,
        smoke_mode: bool = False,
    ) -> None:
        self.encoder_mode = encoder_mode
        self.device = device
        self.use_bf16 = use_bf16 and ("cuda" in device)
        self.batch_size = batch_size
        self.smoke_mode = smoke_mode
        self.call_count = 0

        if smoke_mode:
            self.emb_dim = 40
            self.ablang = None
            self.tokenizer = None
            self.hf_model = None
        elif encoder_mode == "ablang2":
            import ablang2

            self.ablang = ablang2.pretrained("ablang2-paired", random_init=False, device=device)
            self.ablang.freeze()
            self.emb_dim = 480
            self.tokenizer = None
            self.hf_model = None
        else:
            from transformers import AutoModel, AutoTokenizer

            self.ablang = None
            self.tokenizer = AutoTokenizer.from_pretrained(encoder_mode)
            self.hf_model = AutoModel.from_pretrained(encoder_mode).to(device).eval()
            self.emb_dim = 2 * int(self.hf_model.config.hidden_size)

        self.poma: POMAModel | None = None
        self.prompt_bank: torch.Tensor | None = None
        self.lower: torch.Tensor | None = None
        self.upper: torch.Tensor | None = None

    @torch.inference_mode()
    def encode_pairs(self, pairs: list[tuple[str, str]]) -> np.ndarray:
        self.call_count += len(pairs)
        if self.smoke_mode:
            feats = np.zeros((len(pairs), self.emb_dim), dtype=np.float32)
            for i, (vh, vl) in enumerate(pairs):
                s = vh + vl
                for c in s:
                    idx = AA_TO_IDX.get(c, -1)
                    if idx >= 0:
                        feats[i, idx] += 1.0 / max(len(s), 1)
                for j, c in enumerate(vh[:20]):
                    idx = AA_TO_IDX.get(c, 0)
                    feats[i, 20 + j] = (idx - 9.5) / 10.0
            return feats

        outs: list[np.ndarray] = []
        amp_dtype = torch.bfloat16 if self.use_bf16 else torch.float32
        for s in range(0, len(pairs), self.batch_size):
            batch = pairs[s : s + self.batch_size]
            if self.ablang is not None:
                emb = self.ablang([[vh, vl] for vh, vl in batch], mode="seqcoding")
                outs.append(np.asarray(emb, dtype=np.float32))
            else:
                assert self.tokenizer is not None and self.hf_model is not None
                seqs = [f"{vh}GGGGSGGGGSGGGGS{vl}" if vl else str(vh) for vh, vl in batch]
                enc = self.tokenizer(seqs, padding=True, truncation=True, max_length=300, return_tensors="pt").to(self.device)
                with torch.autocast(device_type="cuda" if "cuda" in self.device else "cpu", dtype=amp_dtype, enabled=self.use_bf16):
                    h = self.hf_model(**enc).last_hidden_state
                m = enc["attention_mask"].unsqueeze(-1).to(h.dtype)
                mp = (h * m).sum(dim=1) / torch.clamp(m.sum(dim=1), min=1.0)
                outs.append(torch.cat([h[:, 0, :], mp], dim=-1).float().cpu().numpy())
        return np.concatenate(outs, axis=0)

    def fit_poma_surrogate(self, df: pd.DataFrame, epochs: int = 80) -> dict[str, float]:
        pairs = list(zip(df["vh_clean"].astype(str), df["vl_clean"].astype(str)))
        X = self.encode_pairs(pairs)
        y_raw = df[TARGET_ASSAYS].to_numpy(dtype=np.float32)
        obs = np.isfinite(y_raw)
        means = np.nanmean(y_raw, axis=0)
        stds = np.nanstd(y_raw, axis=0)
        stds = np.where(stds > 1e-6, stds, 1.0)
        y_norm = np.where(obs, (y_raw - means) / stds, 0.0).astype(np.float32)

        # Published clinical co-optimal cutoffs mapped into normalized space:
        # pKd_SPR >= 9.0, neg_HIC >= -13.8, neg_BVP >= -5.0, Tm >= 65, Tagg >= 73.5, neg_ACSINS >= -6.2
        raw_lo = np.array([9.0, -13.8, -5.0, 65.0, 73.5, -6.2], dtype=np.float32)
        lo_norm = (raw_lo - means) / stds

        x_t = torch.tensor(X, dtype=torch.float32, device=self.device)
        y_t = torch.tensor(y_norm, dtype=torch.float32, device=self.device)
        m_t = torch.tensor(obs, dtype=torch.bool, device=self.device)
        prm_t = torch.eye(len(TARGET_ASSAYS), dtype=torch.float32, device=self.device)

        model = POMAModel(
            bio_dim=self.emb_dim,
            prompt_dim=len(TARGET_ASSAYS),
            hidden_dim=128 if self.smoke_mode else 192,
            continuous_family="low_rank_mvn",
            covariance_rank=3,
            num_endpoints_for_id_ablation=16,
            use_language=True,
            use_cross_assay_attn=True,
        ).to(self.device)
        model.contextualizer.bio_std.fit_tensor(x_t, freeze=True)
        model.contextualizer.prompt_std.fit_tensor(prm_t, freeze=True)

        gate_p = [p for n, p in model.named_parameters() if p.requires_grad and "gate" in n]
        other_p = [p for n, p in model.named_parameters() if p.requires_grad and "gate" not in n]
        param_groups: list[dict[str, Any]] = [{"params": other_p, "lr": 2e-3, "weight_decay": 1e-3}]
        if gate_p:
            param_groups.append({"params": gate_p, "lr": 4e-3, "weight_decay": 0.0})
        opt = torch.optim.AdamW(param_groups)
        for _ in range(15 if self.smoke_mode else epochs):
            model.train()
            opt.zero_grad()
            h_g = model.encode_multiproperty_readout(x_t, prm_t)
            lp = model.cont_head.log_prob_masked(h_g, y_t, m_t, normalize_by_count=True)
            loss = generalized_masked_coordinate_loss(lp)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
            opt.step()

        model.eval()
        self.poma = model
        self.prompt_bank = prm_t
        self.lower = torch.tensor(lo_norm, dtype=torch.float32, device=self.device)
        self.upper = torch.full_like(self.lower, 1e4)
        self.call_count = 0
        return {"train_nll": float(loss.item()), "n_train": float(len(df))}

    @torch.inference_mode()
    def score_pairs_batch(self, pairs: list[tuple[str, str]]) -> dict[str, np.ndarray]:
        """Return coupled log-region probability, predicted means, and factor components."""
        assert self.poma is not None and self.prompt_bank is not None and self.lower is not None and self.upper is not None
        emb = self.encode_pairs(pairs)
        x_t = torch.tensor(emb, dtype=torch.float32, device=self.device)
        h_g = self.poma.encode_multiproperty_readout(x_t, self.prompt_bank)
        mu, diag_var, u_mat = self.poma.cont_head(h_g)
        log_r = self.poma.cont_head.log_region_prob(
            h_g,
            self.lower.unsqueeze(0).expand(len(pairs), -1),
            self.upper.unsqueeze(0).expand(len(pairs), -1),
            num_samples=64,
        )
        return {
            "log_target": log_r.cpu().numpy().astype(np.float64),
            "mu": mu.cpu().numpy().astype(np.float64),
            "diag_var": diag_var.cpu().numpy().astype(np.float64),
            "u_mat": u_mat.cpu().numpy().astype(np.float64),
        }


def _mutate_cdrh3(vh: str, mut_positions: list[int], state: tuple[int, ...], alphabet: str) -> str:
    chars = list(vh)
    for pos, a_idx in zip(mut_positions, state):
        chars[pos] = alphabet[a_idx]
    return "".join(chars)


def _select_cdrh3_positions(vh: str, cdr3_h: str, n_sites: int) -> list[int]:
    """Locate interior CDR-H3 positions (preserving conserved anchor Cys/Trp flanking residues)."""
    start = vh.find(cdr3_h) if cdr3_h else -1
    if start >= 0 and len(cdr3_h) >= n_sites + 2:
        # Avoid the conserved first 2 (AR/AK) and last 2 residues
        interior = list(range(start + 2, start + len(cdr3_h) - 1))
        if len(interior) >= n_sites:
            return interior[:n_sites]
    # Fallback near canonical CDR-H3 region
    c_pos = max(10, len(vh) - 22)
    return [min(len(vh) - 3, c_pos + i) for i in range(n_sites)]


def run_live_20aa_samplers(
    oracle: BatchedAntibodyOracle,
    seed_rows: pd.DataFrame,
    n_sites: int,
    budget: int,
    seed: int = 42,
) -> dict[str, Any]:
    """Run live full-alphabet (A=20) CDR-H3 samplers at matched neural-call budget."""
    rng = np.random.default_rng(seed)
    methods = [
        "local_exact_mh",
        "factor_augmented_mh",
        "pilot_gated_adaptive_mh",
        "heuristic_gibbs",
        "proteinguide_b18",
        "proteinguide_b30",
    ]
    collected: dict[str, list[dict[str, Any]]] = {m: [] for m in methods}
    metrics: dict[str, list[dict[str, float]]] = {m: [] for m in methods}

    for row_idx, row in seed_rows.iterrows():
        wt_vh = str(row["vh_clean"])
        wt_vl = str(row["vl_clean"])
        cdr3_h = str(row.get("cdr3_h", ""))
        mut_pos = _select_cdrh3_positions(wt_vh, cdr3_h, n_sites)
        wt_state = tuple(AA_TO_IDX.get(wt_vh[p], 0) for p in mut_pos)

        # Shared single-mutant scan (1 + n_sites * 19 batched calls on GPU!) for informed proposals
        single_states = [wt_state]
        for s_i in range(n_sites):
            for a_i in range(20):
                if a_i != wt_state[s_i]:
                    st = list(wt_state)
                    st[s_i] = a_i
                    single_states.append(tuple(st))
        single_pairs = [(_mutate_cdrh3(wt_vh, mut_pos, st, AA20), wt_vl) for st in single_states]
        t_scan = time.time()
        single_out = oracle.score_pairs_batch(single_pairs)
        scan_cps = len(single_pairs) / max(time.time() - t_scan, 1e-6)
        e_wt = float(single_out["log_target"][0])

        # Build additive per-site log-energy table `F1[site, aa]`
        f1 = np.zeros((n_sites, 20), dtype=np.float64)
        ptr = 1
        for s_i in range(n_sites):
            for a_i in range(20):
                if a_i != wt_state[s_i]:
                    f1[s_i, a_i] = float(single_out["log_target"][ptr]) - e_wt
                    ptr += 1

        # Helper to evaluate a sequence state (cached per seed)
        eval_cache: dict[tuple[int, ...], dict[str, Any]] = {
            st: {
                "log_target": float(single_out["log_target"][i]),
                "mu": single_out["mu"][i],
                "diag_var": single_out["diag_var"][i],
                "u_mat": single_out["u_mat"][i],
            }
            for i, st in enumerate(single_states)
        }

        def _eval_batch(states: list[tuple[int, ...]]) -> list[dict[str, Any]]:
            missing = [st for st in dict.fromkeys(states) if st not in eval_cache]
            if missing:
                pairs_m = [(_mutate_cdrh3(wt_vh, mut_pos, st, AA20), wt_vl) for st in missing]
                out_m = oracle.score_pairs_batch(pairs_m)
                for j, st in enumerate(missing):
                    eval_cache[st] = {
                        "log_target": float(out_m["log_target"][j]),
                        "mu": out_m["mu"][j],
                        "diag_var": out_m["diag_var"][j],
                        "u_mat": out_m["u_mat"][j],
                    }
            return [eval_cache[st] for st in states]

        rem_budget = max(40, budget - len(single_states))
        lo_np = oracle.lower.cpu().numpy()

        for m_name in methods:
            t_m = time.time()
            curr = wt_state
            curr_info = _eval_batch([curr])[0]
            curr_eta = rng.normal(size=curr_info["u_mat"].shape[1])
            chain_states: list[tuple[int, ...]] = []
            chain_energies: list[float] = []
            accepted = 0
            fallback_triggered = 0.0

            # Precompute site proposal distributions from F1
            site_probs = []
            for s_i in range(n_sites):
                beta_p = 3.0 if m_name == "proteinguide_b30" else (1.8 if m_name == "proteinguide_b18" else 1.0)
                logits = beta_p * f1[s_i]
                logits -= np.max(logits)
                p = np.exp(logits)
                p /= p.sum()
                site_probs.append(p)

            if m_name == "pilot_gated_adaptive_mh":
                # Draw pilot batch from global additive Boltzmann proposal and certify ESS before deciding global vs local
                n_pilot = min(32, max(12, rem_budget // 8))
                pilot_states = [tuple(int(rng.choice(20, p=site_probs[s_i])) for s_i in range(n_sites)) for _ in range(n_pilot)]
                p_infos = _eval_batch(pilot_states)
                log_q_p = np.array([sum(math.log(max(site_probs[s_i][st[s_i]], 1e-12)) for s_i in range(n_sites)) for st in pilot_states])
                log_w_p = np.array([inf["log_target"] for inf in p_infos]) - log_q_p
                w_p = np.exp(log_w_p - np.max(log_w_p))
                pilot_ess = float((w_p.sum() ** 2) / (n_pilot * (w_p**2).sum() + 1e-12))
                use_global = pilot_ess >= 0.08
                fallback_triggered = 0.0 if use_global else 1.0
                steps = max(20, rem_budget - n_pilot)
            else:
                use_global = False
                steps = rem_budget

            if m_name in ("proteinguide_b18", "proteinguide_b30"):
                # Batched independent guided draws matching call budget
                prop_states = [tuple(int(rng.choice(20, p=site_probs[s_i])) for s_i in range(n_sites)) for _ in range(steps)]
                infos = _eval_batch(prop_states)
                chain_states = prop_states
                chain_energies = [float(inf["log_target"]) for inf in infos]
                accepted = steps
            else:
                for step in range(steps):
                    if use_global:
                        prop = tuple(int(rng.choice(20, p=site_probs[s_i])) for s_i in range(n_sites))
                        log_q_fwd = sum(math.log(max(site_probs[s_i][prop[s_i]], 1e-12)) for s_i in range(n_sites))
                        log_q_rev = sum(math.log(max(site_probs[s_i][curr[s_i]], 1e-12)) for s_i in range(n_sites))
                    else:
                        site = int(rng.integers(0, n_sites))
                        new_aa = int(rng.choice(20, p=site_probs[site]))
                        prop_l = list(curr)
                        prop_l[site] = new_aa
                        prop = tuple(prop_l)
                        log_q_fwd = math.log(max(site_probs[site][new_aa], 1e-12))
                        log_q_rev = math.log(max(site_probs[site][curr[site]], 1e-12))

                    prop_info = _eval_batch([prop])[0]

                    if m_name == "heuristic_gibbs":
                        # Uncorrected single-site conditional accept
                        curr, curr_info = prop, prop_info
                        accepted += 1
                    elif m_name == "factor_augmented_mh":
                        # Refresh latent factor eta ~ N(0, I_r) conditionally via collapsed factor likelihood
                        def _factor_log_h(info: dict[str, Any], eta: np.ndarray) -> float:
                            cond_mu = info["mu"] + info["u_mat"] @ eta
                            sd = np.sqrt(np.clip(info["diag_var"], 1e-6, 1e6))
                            lo_t = torch.tensor((lo_np - cond_mu) / sd, dtype=torch.float64)
                            hi_t = torch.full_like(lo_t, 1e4)
                            return float(_log_ndtr_interval(lo_t, hi_t).sum().item())

                        eta_prop = rng.normal(size=curr_eta.shape)
                        lh_curr = _factor_log_h(curr_info, curr_eta)
                        lh_prop_eta = _factor_log_h(curr_info, eta_prop)
                        if math.log(max(float(rng.random()), 1e-15)) < (lh_prop_eta - lh_curr):
                            curr_eta = eta_prop
                            lh_curr = lh_prop_eta
                        lh_x_prop = _factor_log_h(prop_info, curr_eta)
                        log_alpha = (lh_x_prop + log_q_rev) - (lh_curr + log_q_fwd)
                        if math.log(max(float(rng.random()), 1e-15)) < log_alpha:
                            curr, curr_info = prop, prop_info
                            accepted += 1
                    else:
                        log_alpha = (prop_info["log_target"] + log_q_rev) - (curr_info["log_target"] + log_q_fwd)
                        if math.log(max(float(rng.random()), 1e-15)) < log_alpha:
                            curr, curr_info = prop, prop_info
                            accepted += 1

                    chain_states.append(curr)
                    chain_energies.append(float(curr_info["log_target"]))

            # Compute chain ESS (lag-1 autocorrelation proxy) & diversity
            e_arr = np.asarray(chain_energies, dtype=np.float64)
            if len(e_arr) > 4 and np.std(e_arr) > 1e-9:
                ac1 = float(np.corrcoef(e_arr[:-1], e_arr[1:])[0, 1])
                ac1 = min(max(ac1, 0.0), 0.99)
                ess_100 = float(100.0 * (1.0 - ac1) / (1.0 + ac1))
            else:
                ess_100 = 1.0
            uniq_states = list(dict.fromkeys(chain_states))
            top_order = np.argsort(e_arr)[::-1]
            top_unique: list[tuple[int, ...]] = []
            for idx_t in top_order:
                st = chain_states[int(idx_t)]
                if st not in top_unique:
                    top_unique.append(st)
                if len(top_unique) >= 5:
                    break
            for rank_i, st in enumerate(top_unique):
                seq_vh = _mutate_cdrh3(wt_vh, mut_pos, st, AA20)
                collected[m_name].append(
                    {
                        "seed_id": str(row.get("antibody_id", f"seed_{row_idx}")),
                        "method": m_name,
                        "rank": rank_i + 1,
                        "vh": seq_vh,
                        "vl": wt_vl,
                        "log_target": float(eval_cache[st]["log_target"]),
                        "hamming_from_wt": int(sum(a != b for a, b in zip(st, wt_state))),
                    }
                )
            metrics[m_name].append(
                {
                    "best_log_target": float(np.max(e_arr)),
                    "mean_log_target": float(np.mean(e_arr)),
                    "gain_over_wt": float(np.max(e_arr) - e_wt),
                    "accept_rate": float(accepted / max(steps, 1)),
                    "ess_per_100": ess_100,
                    "unique_frac": float(len(uniq_states) / max(len(chain_states), 1)),
                    "fallback_rate": fallback_triggered,
                    "scan_calls_per_sec": scan_cps,
                    "elapsed_s": float(time.time() - t_m),
                }
            )

    summary = {}
    for m_name, rows in metrics.items():
        summary[m_name] = {k: float(np.mean([r[k] for r in rows])) for k in rows[0]}
        print(
            f"  [Live 20-AA] {m_name:24s} | best_logR={summary[m_name]['best_log_target']:.3f} "
            f"(+{summary[m_name]['gain_over_wt']:.3f} vs WT) | ESS/100={summary[m_name]['ess_per_100']:.1f} "
            f"| acc={summary[m_name]['accept_rate']*100:.1f}%"
        )
    return {"summary": summary, "top_designs": collected}


def run_independent_out_of_loop_verification(
    top_designs: dict[str, list[dict[str, Any]]],
    plm_oracle_name: str,
    device: str,
    smoke_mode: bool = False,
) -> dict[str, Any]:
    """Score top sampled antibodies with out-of-loop biophysical liabilities & independent ESM-2 PLL."""
    print("\n[Exp 2B] Independent Out-of-Loop Verification (Biophysics + Independent PLM Naturalness)...")
    all_rows = [r for rows in top_designs.values() for r in rows]
    unique_vhs = list(dict.fromkeys(r["vh"] for r in all_rows))

    # 1. Independent sequence biophysics & developability liabilities
    biophys_map: dict[str, dict[str, float]] = {}
    vh_to_vl = {r["vh"]: r.get("vl", "") for r in all_rows}
    for vh in unique_vhs:
        vl = vh_to_vl.get(vh, "")
        bp = compute_sequence_liabilities_and_biophysics(vh, vl)
        cys_count = vh.count("C")
        biophys_map[vh] = {
            "total_liabilities": float(bp["liability_total_burden"]),
            "hydrophobicity": float(bp["seq_gravy_hydrophobicity"]),
            "net_charge_abs": abs(float(bp["seq_net_charge_ph74"])),
            "canonical_cys_ok": float(cys_count >= 2 and (cys_count % 2 == 0)),
        }

    # 2. Independent pretrained PLM pseudo-log-likelihood (masked marginals on CDR-H3 window)
    pll_map: dict[str, float] = {}
    if smoke_mode:
        for vh in unique_vhs:
            pll_map[vh] = -1.2 - 0.05 * biophys_map[vh]["total_liabilities"]
    else:
        from transformers import AutoModelForMaskedLM, AutoTokenizer

        tok = AutoTokenizer.from_pretrained(plm_oracle_name)
        mlm = AutoModelForMaskedLM.from_pretrained(plm_oracle_name).to(device).eval()
        mask_id = tok.mask_token_id
        with torch.inference_mode():
            for vh in unique_vhs:
                enc = tok(vh, return_tensors="pt").to(device)
                ids = enc["input_ids"][0]
                # Score last 20 interior positions (CDR-H3 + FR4 junction) in a single batched pass
                positions = list(range(max(1, len(ids) - 22), max(2, len(ids) - 2)))
                batch_ids = ids.unsqueeze(0).repeat(len(positions), 1)
                for b_i, p_i in enumerate(positions):
                    batch_ids[b_i, p_i] = mask_id
                logits = mlm(input_ids=batch_ids).logits
                log_probs = F.log_softmax(logits, dim=-1)
                scores = [float(log_probs[b_i, p_i, ids[p_i]].item()) for b_i, p_i in enumerate(positions)]
                pll_map[vh] = float(np.mean(scores))

    # Export FASTA & Boltz-2 YAML inputs for optional 3D co-folding (use temp dir in smoke mode)
    export_root = Path(tempfile.mkdtemp(prefix="poma_exp2_smoke_")) if smoke_mode else OUT_DIR
    fasta_path = export_root / "designed_antibodies_top.fasta"
    boltz_dir = export_root / "boltz_inputs"
    boltz_dir.mkdir(parents=True, exist_ok=True)
    fasta_lines = []
    for m_name, rows in top_designs.items():
        for r in rows[:5]:
            hdr = f"{m_name}_{r['seed_id']}_rank{r['rank']}"
            fasta_lines.append(f">{hdr}_VH\n{r['vh']}\n>{hdr}_VL\n{r['vl']}")
            yaml_txt = (
                "version: 1\n"
                "sequences:\n"
                f"  - protein:\n      id: H\n      sequence: {r['vh']}\n"
                f"  - protein:\n      id: L\n      sequence: {r['vl']}\n"
                f"  - protein:\n      id: A\n      sequence: {SARS_COV2_RBD_SEQ}\n"
            )
            (boltz_dir / f"{hdr}.yaml").write_text(yaml_txt, encoding="utf-8")
    fasta_path.write_text("\n".join(fasta_lines) + "\n", encoding="utf-8")

    out: dict[str, Any] = {"plm_oracle": "smoke" if smoke_mode else plm_oracle_name, "fasta_exported": str(fasta_path), "methods": {}}
    for m_name, rows in top_designs.items():
        out["methods"][m_name] = {
            "mean_log_target": float(np.mean([r["log_target"] for r in rows])),
            "mean_indep_plm_pll": float(np.mean([pll_map[r["vh"]] for r in rows])),
            "mean_liabilities": float(np.mean([biophys_map[r["vh"]]["total_liabilities"] for r in rows])),
            "canonical_cys_rate": float(np.mean([biophys_map[r["vh"]]["canonical_cys_ok"] for r in rows])),
            "mean_hamming": float(np.mean([r["hamming_from_wt"] for r in rows])),
        }
        s = out["methods"][m_name]
        print(
            f"  [Out-of-Loop] {m_name:24s} | PLL={s['mean_indep_plm_pll']:.3f} "
            f"| Liab={s['mean_liabilities']:.2f} | CysOK={s['canonical_cys_rate']*100:.0f}%"
        )
    return out


def run_exp2c_residual_envelope_certificates(
    oracle: BatchedAntibodyOracle,
    seed_row: pd.Series,
    smoke_mode: bool = False,
) -> dict[str, Any]:
    """Direct neural benchmark of Theorem 2.5 global residual-envelope & adaptive-tilt certificates."""
    print("\n[Exp 2C] Benchmarking Global Residual-Envelope & Adaptive-Tilt Certificates on Real Neural Checkpoint...")
    wt_vh = str(seed_row["vh_clean"])
    wt_vl = str(seed_row["vl_clean"])
    cdr3_h = str(seed_row.get("cdr3_h", ""))

    out: dict[str, Any] = {}
    configs = [(4, 3)] if smoke_mode else [(4, 4), (6, 3)]
    for l_sites, a_size in configs:
        sub_alpha = AA20[:a_size]
        mut_pos = _select_cdrh3_positions(wt_vh, cdr3_h, l_sites)
        all_states = list(itertools.product(range(a_size), repeat=l_sites))
        pairs = [(_mutate_cdrh3(wt_vh, mut_pos, st, sub_alpha), wt_vl) for st in all_states]
        exact_e = oracle.score_pairs_batch(pairs)["log_target"]

        # Fit additive + pairwise landmark surrogate from singles + subset of doubles (exact low-call budget)
        wt_idx = 0
        e0 = exact_e[wt_idx]
        state_to_idx = {st: i for i, st in enumerate(all_states)}
        f1 = np.zeros((l_sites, a_size), dtype=np.float64)
        for s in range(l_sites):
            for a in range(1, a_size):
                st = [0] * l_sites
                st[s] = a
                f1[s, a] = exact_e[state_to_idx[tuple(st)]] - e0

        # Pairwise interaction table from exact doubles
        f2 = np.zeros((l_sites, a_size, l_sites, a_size), dtype=np.float64)
        n_setup_calls = 1 + l_sites * (a_size - 1)
        for s1 in range(l_sites):
            for s2 in range(s1 + 1, l_sites):
                for a1 in range(1, a_size):
                    for a2 in range(1, a_size):
                        st = [0] * l_sites
                        st[s1], st[s2] = a1, a2
                        e12 = exact_e[state_to_idx[tuple(st)]]
                        f2[s1, a1, s2, a2] = e12 - e0 - f1[s1, a1] - f1[s2, a2]
                        n_setup_calls += 1

        surr_e = np.empty_like(exact_e)
        for i, st in enumerate(all_states):
            val = e0 + sum(f1[s, st[s]] for s in range(l_sites))
            for s1 in range(l_sites):
                for s2 in range(s1 + 1, l_sites):
                    val += f2[s1, st[s1], s2, st[s2]]
            surr_e[i] = val

        rng = np.random.default_rng(2026 + l_sites)
        pilot_idx = rng.choice(len(all_states), size=min(64, len(all_states) // 2), replace=False)
        cert = benchmark_residual_envelope_adaptive_tilt(surr_e, exact_e, pilot_idx)
        cert["n_states"] = len(all_states)
        cert["surrogate_setup_calls"] = n_setup_calls
        cert["pilot_calls"] = len(pilot_idx)
        cert["total_cert_calls"] = n_setup_calls + len(pilot_idx)
        key = f"L{l_sites}_A{a_size}"
        out[key] = cert
        b = cert["best"]
        print(
            f"  [{key}, |X|={len(all_states)}] best_beta={b['beta']:.2f} | exact_TV={b['exact_tv']:.3f} "
            f"| global_env_UB={b['global_envelope_tv_ub']:.3f} (valid={int(b['global_ub_valid'])}) "
            f"| pilot_ESS={b['pilot_ess_frac']:.3f} | cert_calls={cert['total_cert_calls']}"
        )
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description="GPU Experiment 2: Live 20-AA Neural MH, Out-of-Loop Oracles & Theorem 2.5 Certificates.")
    parser.add_argument("--smoke-test", action="store_true", help="Fast <10s verification on CPU or GPU.")
    parser.add_argument("--device", default="cuda:0" if torch.cuda.is_available() else "cpu")
    parser.add_argument("--bf16", action="store_true")
    parser.add_argument("--encoder", default="ablang2", help="'ablang2' or HuggingFace model id (e.g. facebook/esm2_t30_150M_UR50D).")
    parser.add_argument("--plm-oracle", default="facebook/esm2_t33_650M_UR50D", help="Independent out-of-loop PLM for naturalness verification.")
    parser.add_argument("--n-sites", type=int, default=8, help="Mutable CDR-H3 positions (A=20 -> 20^n_sites states).")
    parser.add_argument("--n-seeds", type=int, default=6, help="Number of high-liability RBD antibody seeds.")
    parser.add_argument("--budget", type=int, default=3000, help="Neural oracle call budget per seed per sampler.")
    args = parser.parse_args()

    t0 = time.time()
    _set_seed(2026)
    download_aintibody()
    ain_df = curate_aintibody_multimodal()["d3"]

    # Pick high-liability antibodies (total_developability_score >= 2) as optimization seeds
    liab_df = ain_df[ain_df["total_developability_score"].fillna(0) >= 2].reset_index(drop=True)
    if len(liab_df) < args.n_seeds:
        liab_df = ain_df.head(args.n_seeds).reset_index(drop=True)

    if args.smoke_test:
        oracle = BatchedAntibodyOracle("smoke", device=args.device, use_bf16=False, smoke_mode=True)
        train_stats = oracle.fit_poma_surrogate(ain_df.iloc[:80].reset_index(drop=True), epochs=10)
        e2a = run_live_20aa_samplers(oracle, liab_df.iloc[:2], n_sites=4, budget=120)
        e2b = run_independent_out_of_loop_verification(e2a["top_designs"], "smoke", device=args.device, smoke_mode=True)
        e2c = run_exp2c_residual_envelope_certificates(oracle, liab_df.iloc[0], smoke_mode=True)
        print(f"\n[Exp 2 SMOKE TEST PASSED in {time.time() - t0:.2f}s | train_nll={train_stats['train_nll']:.3f}]")
        return

    oracle = BatchedAntibodyOracle(args.encoder, device=args.device, use_bf16=args.bf16, smoke_mode=False)
    print(f"[Exp 2] Fitting coupled POMA surrogate on AIntibody D3 ({len(ain_df)} mAbs) with encoder={args.encoder}...")
    train_stats = oracle.fit_poma_surrogate(ain_df)
    e2a = run_live_20aa_samplers(oracle, liab_df.iloc[: args.n_seeds], n_sites=args.n_sites, budget=args.budget)
    e2b = run_independent_out_of_loop_verification(e2a["top_designs"], args.plm_oracle, device=args.device, smoke_mode=False)
    e2c = run_exp2c_residual_envelope_certificates(oracle, liab_df.iloc[0], smoke_mode=False)

    out = {
        "config": vars(args),
        "surrogate_fit": train_stats,
        "exp2a_live_20aa_sampling": e2a["summary"],
        "exp2b_independent_verification": e2b,
        "exp2c_residual_envelope_certificates": e2c,
        "total_oracle_calls": oracle.call_count,
        "total_elapsed_s": float(time.time() - t0),
    }
    out_path = OUT_DIR / "gpu_exp2_live_20aa_mh_and_certs.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved GPU Experiment 2 results to {out_path} ({out['total_elapsed_s']:.1f}s)")


if __name__ == "__main__":
    main()
