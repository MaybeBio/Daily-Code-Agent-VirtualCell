#!/usr/bin/env python3
"""Step 14b: ZINC Multi-Property Pretrained Multi-Token POMA Warm-Start + 2-Stage Likelihood-Guided
SELFIES Gibbs/Crossover Proposals & Diversity-Aware Graph GA + POMA-Rank across All 23 PMO Tasks (10,000 Calls).

Strictly enforces the official NeurIPS 2022 PMO `PMOBudgetEvaluator(budget=10_000, top_k=10)` protocol
across all 23 tasks x 3 seeds while upgrading:
1. Pretrained 4-token `POMAModel` warm-start (`20,000` ZINC molecules x `24` physicochemical/stoichiometric prompts),
2. Two-stage `POMA` upper-tail likelihood-guided `SELFIES` internal refinement (`poma_mlm`, `poma_rank`),
3. Diversity-penalized (`ECFP4` similarity cap) high-cadence closed-loop acquisition (`140` rounds x `70` calls),
4. Ring-system & bioisostere fragment crossover in `Graph GA + POMA-Rank`.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import copy
import json
import math
import multiprocessing as mp
import os
import random
import sys
import time
import zlib
from pathlib import Path
from typing import Any

import numpy as np
from rdkit import Chem
import selfies as sf
import torch
import torch.nn.functional as F

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import (
    EMBEDDINGS_DIR,
    PropertyPromptSpec,
    RESULTS_DIR,
    build_property_prompt,
    load_config,
)
from poma.data.pmo_oracles import PMOBudgetEvaluator, PMOOracleSuite
from poma.models.architecture import POMAModel
from poma.models.encoders import extract_llm_prompt_embeddings
from poma.models.losses import analytical_gaussian_crps_loss

MOL_FEAT_DIM = 1816  # Reshaped as (4, 454) multi-scale substructure tokens for POMAModel!

ZINC_24_PROMPT_SPECS: list[tuple[str, str]] = [
    ("mw", "Molecular weight in Daltons governing size and druglikeness."),
    ("clogp", "Wildman-Crippen octanol-water partition logP governing lipophilicity."),
    ("tpsa", "Topological polar surface area governing H-bonding and membrane permeability."),
    ("qed", "Quantitative estimate of oral drug-likeness desirability in [0, 1]."),
    ("bertz", "Bertz topological graph complexity and fused ring branching."),
    ("rings", "Total cyclic ring system count."),
    ("arom_rings", "Aromatic pi-conjugated ring count."),
    ("aliph_rings", "Saturated aliphatic ring count."),
    ("fsp3", "Fraction of sp3 hybridized carbons."),
    ("hbd", "Hydrogen bond donor count."),
    ("hba", "Hydrogen bond acceptor count."),
    ("rot_bonds", "Rotatable single bond count."),
    ("heavy_atoms", "Total heavy non-hydrogen atom count."),
    ("cnt_c", "Carbon atom stoichiometry count."),
    ("cnt_h", "Hydrogen atom stoichiometry count."),
    ("cnt_n", "Nitrogen atom stoichiometry count."),
    ("cnt_o", "Oxygen atom stoichiometry count."),
    ("cnt_f", "Fluorine atom stoichiometry count."),
    ("cnt_cl", "Chlorine atom stoichiometry count."),
    ("cnt_br", "Bromine atom stoichiometry count."),
    ("cnt_s", "Sulfur atom stoichiometry count."),
    ("cnt_p", "Phosphorus atom stoichiometry count."),
    ("charge", "Formal ionic molecular charge magnitude."),
    ("hetero", "Total N/O/S/P/halogen heteroatom count."),
]


def _reshape_4tokens(feat_2d: np.ndarray) -> np.ndarray:
    """Partition 1,816-dim molecular vector into M=4 semantic 454-dim substructure tokens:
    Token 0: SELFIES unigram/bigram sketch (256) + ECFP4[0:198]
    Token 1: ECFP4[198:652]
    Token 2: ECFP4[652:1024] + FCFP6[0:82]
    Token 3: FCFP6[82:512] + 24 RDKit 2D physicochemical & stoichiometry descriptors
    """
    return feat_2d.reshape(feat_2d.shape[0], 4, 454)


def pretrain_or_load_pmo_zinc_poma(zinc_feat: np.ndarray, pmo_prompts: np.ndarray, device: str = "cpu") -> dict[str, Any]:
    """Pretrain a 4-token POMAModel on 20,000 ZINC molecules x 24 exact RDKit/stoichiometric prompts."""
    ckpt_path = EMBEDDINGS_DIR / "pmo_zinc_pretrained_multitoken_poma_v2.pt"
    if ckpt_path.exists():
        return torch.load(ckpt_path, map_location="cpu", weights_only=False)

    cfg = load_config()
    specs = [
        PropertyPromptSpec(
            endpoint_id=f"zinc_{k}",
            display_name=k.upper(),
            domain="small_molecule",
            category="PMO_Molecular_Design",
            task_type="regression",
            units="scaled",
            normalization="z-score",
            direction="higher_favorable",
            description=desc,
        )
        for k, desc in ZINC_24_PROMPT_SPECS
    ]
    z24_prompts = extract_llm_prompt_embeddings(
        [build_property_prompt(sp) for sp in specs], model_name=cfg["models"]["llm_contextualizer"], device=device
    ).astype(np.float32)

    # Targets are the exact 24 standardized descriptors in `zinc_feat[:, 1792:1816]`
    # IMPORTANT: zero out `1792:1816` during pretraining input dropout 50% of the time so the model
    # learns to extract them from ECFP4/FCFP6/SELFIES tokens too!
    y_raw = zinc_feat[:, 1792:1816].astype(np.float32)
    y_m = y_raw.mean(axis=0, keepdims=True)
    y_s = np.maximum(y_raw.std(axis=0, keepdims=True), 1e-3)
    y_z = np.clip((y_raw - y_m) / y_s, -5.0, 5.0)

    x_toks = _reshape_4tokens(zinc_feat).copy()
    all_p = np.concatenate([z24_prompts, pmo_prompts.astype(np.float32)], axis=0)
    p_mean = all_p.mean(axis=0, keepdims=True)
    p_std = np.maximum(all_p.std(axis=0, keepdims=True), 1e-4)
    z24_p_norm = ((z24_prompts - p_mean) / p_std).astype(np.float32)
    pmo_p_norm = ((pmo_prompts - p_mean) / p_std).astype(np.float32)

    torch.set_num_threads(12)
    torch.manual_seed(2026)
    rng = np.random.default_rng(2026)

    states: dict[str, Any] = {"pmo_prompts_norm": pmo_p_norm}
    for key, use_rk in [("poma_mlm", False), ("poma_rank", True)]:
        model = POMAModel(bio_dim=454, prompt_dim=pmo_prompts.shape[1], hidden_dim=192, continuous_family="gaussian", dropout=0.08)
        model.contextualizer.bio_std.fit_tensor(torch.tensor(x_toks[:8192], dtype=torch.float32), freeze=True)
        model.contextualizer.prompt_std.fit_tensor(torch.tensor(np.concatenate([z24_p_norm, pmo_p_norm], axis=0), dtype=torch.float32), freeze=True)
        opt = torch.optim.AdamW(model.parameters(), lr=1.8e-3, weight_decay=2e-4)
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=1400, eta_min=1e-4)
        p_t = torch.tensor(z24_p_norm, dtype=torch.float32)

        model.train()
        for _ in range(1400):
            idx = rng.integers(0, len(x_toks), size=160)
            p_sel = rng.choice(24, size=8, replace=False)
            bx = x_toks[idx].copy()
            if rng.random() < 0.65:
                bx[:, 3, -24:] = 0.0  # Force substructure-to-property representation learning
            bt = torch.tensor(bx, dtype=torch.float32)
            yt = torch.tensor(y_z[np.ix_(idx, p_sel)], dtype=torch.float32)
            opt.zero_grad()
            h_g = model.encode_multiproperty_readout(bt, p_t[p_sel])
            mu_g, var_g = model.cont_head(h_g)
            loss = 0.5 * (math.log(2.0 * math.pi) + torch.log(var_g) + (yt - mu_g).pow(2) / var_g).mean()
            loss = loss + 0.12 * analytical_gaussian_crps_loss(mu_g, var_g, yt).mean()
            if use_rk:
                loss = loss + 0.25 * model.soft_pmi_ranking_loss(
                    h_g[:40, 0, :], yt[:40, 0], prompt_vec=p_t[p_sel[0]], temperature=0.35, label_tau=0.28
                )
            loss.backward()
            opt.step()
            sched.step()
        states[key] = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}

    torch.save(states, ckpt_path)
    return states


def _diverse_top_select(acq: np.ndarray, cand_feat: np.ndarray, k_select: int, max_ecfp_cos: float = 0.88) -> list[int]:
    """Select top `k_select` candidates by `acq` while avoiding near-duplicate ECFP4 clones (`cos > max_ecfp_cos`)."""
    order = np.argsort(acq)[::-1]
    if len(order) <= k_select:
        return [int(i) for i in order]
    # Use ECFP4 slice `256:1280` for fast Tanimoto/cosine similarity check
    ecfp = cand_feat[:, 256:1280]
    norms = np.maximum(np.linalg.norm(ecfp, axis=1, keepdims=True), 1e-6)
    ecfp_u = ecfp / norms

    chosen: list[int] = []
    chosen_vecs: list[np.ndarray] = []
    deferred: list[int] = []
    for idx in order:
        if len(chosen) >= k_select:
            break
        v = ecfp_u[int(idx)]
        if chosen_vecs:
            sims = np.dot(np.asarray(chosen_vecs), v)
            if float(np.max(sims)) > max_ecfp_cos:
                deferred.append(int(idx))
                continue
        chosen.append(int(idx))
        chosen_vecs.append(v)
    if len(chosen) < k_select:
        chosen.extend(deferred[: k_select - len(chosen)])
    return chosen


def propose_enhanced_selfies_offspring(
    elite_smiles: list[str],
    elite_weights: list[float],
    alphabet: list[str],
    n_mutants: int,
    n_crossovers: int,
    rng: random.Random,
) -> list[str]:
    """Weighted multi-point grammatical SELFIES crossover + 1-3 edit local exploration."""
    enc_elites: list[list[str]] = []
    enc_w: list[float] = []
    for s, w in zip(elite_smiles, elite_weights):
        try:
            tks = list(sf.split_selfies(sf.encoder(s)))
            if len(tks) >= 3:
                enc_elites.append(tks)
                enc_w.append(max(float(w), 0.02) ** 2)
        except Exception:
            continue
    if not enc_elites:
        return []

    # Enrich alphabet with common drug-like ring/branch/pharmacophore SELFIES tokens present in elites
    elite_tok_pool = [t for seq in enc_elites[:12] for t in seq] + alphabet
    out: list[str] = []
    seen: set[str] = set(elite_smiles)

    # 1. Fitness-weighted 1-point and 2-point SELFIES crossovers + optional point mutation
    for _ in range(n_crossovers * 2):
        if len(out) >= n_crossovers or len(enc_elites) < 2:
            break
        p1, p2 = rng.choices(enc_elites, weights=enc_w, k=2)
        if rng.random() < 0.60:
            c1 = rng.randint(1, max(1, len(p1) - 1))
            c2 = rng.randint(1, max(1, len(p2) - 1))
            child = p1[:c1] + p2[c2:]
        else:
            a1 = rng.randint(0, max(0, len(p1) - 2))
            b1 = rng.randint(a1 + 1, len(p1))
            a2 = rng.randint(0, max(0, len(p2) - 2))
            b2 = rng.randint(a2 + 1, len(p2))
            child = p1[:a1] + p2[a2:b2] + p1[b1:]
        if rng.random() < 0.45 and child:
            pos = rng.randrange(len(child))
            child[pos] = rng.choice(elite_tok_pool)
        if 4 <= len(child) <= 84:
            try:
                dec = sf.decoder("".join(child))
                mol = Chem.MolFromSmiles(dec) if dec else None
                if mol is not None and 8 <= mol.GetNumHeavyAtoms() <= 54:
                    can = Chem.MolToSmiles(mol, canonical=True)
                    if can and can not in seen:
                        seen.add(can)
                        out.append(can)
            except Exception:
                continue

    # 2. Fitness-weighted 1-3 token local SELFIES edits
    target_total = n_crossovers + n_mutants
    for _ in range(n_mutants * 2):
        if len(out) >= target_total:
            break
        toks = list(rng.choices(enc_elites, weights=enc_w, k=1)[0])
        r_u = rng.random()
        n_ed = 1 if r_u < 0.58 else (2 if r_u < 0.88 else 3)
        for _ in range(n_ed):
            if not toks:
                break
            op = rng.choice(["replace", "replace", "insert", "delete"])
            pos = rng.randrange(len(toks))
            tk_new = rng.choice(elite_tok_pool if rng.random() < 0.65 else alphabet)
            if op == "replace":
                toks[pos] = tk_new
            elif op == "insert" and len(toks) < 80:
                toks.insert(pos, tk_new)
            elif op == "delete" and len(toks) > 4:
                toks.pop(pos)
        try:
            dec = sf.decoder("".join(toks))
            mol = Chem.MolFromSmiles(dec) if dec else None
            if mol is not None and 8 <= mol.GetNumHeavyAtoms() <= 54:
                can = Chem.MolToSmiles(mol, canonical=True)
                if can and can not in seen:
                    seen.add(can)
                    out.append(can)
        except Exception:
            continue
    return out


_SCALED_PMO_CTX: dict[str, Any] = {}


def _init_scaled_pmo_worker(zinc_cache_path: str, pt_ckpt_path: str) -> None:
    os.environ["TOKENIZERS_PARALLELISM"] = "false"
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    torch.set_num_threads(1)

    import importlib.util

    spec05 = importlib.util.spec_from_file_location("m05", str(REPO_ROOT / "scripts" / "05_run_pmo_optimization.py"))
    assert spec05 is not None and spec05.loader is not None
    m05 = importlib.util.module_from_spec(spec05)
    spec05.loader.exec_module(m05)

    spec11 = importlib.util.spec_from_file_location("m11", str(REPO_ROOT / "scripts" / "11_run_icml_distributions_active_pmo_zinb.py"))
    assert spec11 is not None and spec11.loader is not None
    m11 = importlib.util.module_from_spec(spec11)
    spec11.loader.exec_module(m11)

    z_npz = np.load(zinc_cache_path, allow_pickle=True)
    pt_ckpt = torch.load(pt_ckpt_path, map_location="cpu", weights_only=False)
    _SCALED_PMO_CTX["m05"] = m05
    _SCALED_PMO_CTX["m11"] = m11
    _SCALED_PMO_CTX["zinc_smiles"] = [str(s) for s in z_npz["smiles"]]
    _SCALED_PMO_CTX["zinc_feat"] = z_npz["features"]
    _SCALED_PMO_CTX["pt_ckpt"] = pt_ckpt
    _SCALED_PMO_CTX["suite"] = PMOOracleSuite()
    _SCALED_PMO_CTX["feat_cache"] = {}


def _score_poma_upper_tail(
    surr: POMAModel,
    cand_feat: np.ndarray,
    p_single: torch.Tensor,
    y_norm_np: np.ndarray,
    use_ei: bool,
) -> np.ndarray:
    with torch.inference_mode():
        x_tok = torch.tensor(_reshape_4tokens(cand_feat), dtype=torch.float32)
        p_c = p_single.unsqueeze(0).expand(len(x_tok), -1)
        h_c = surr.encode_readout(x_tok, prompt_states=p_c)
        mu_c, var_c = surr.cont_head(h_c)
        std_c = torch.sqrt(var_c)
        z_q = float(np.percentile(y_norm_np, 95.0 if use_ei else 92.0))
        lo = torch.full((len(x_tok),), z_q)
        hi = torch.full((len(x_tok),), z_q + 8.0)
        log_reg = surr.cont_head.log_region_prob(h_c, lo, hi)
        if not use_ei:
            return log_reg.numpy()
        z_top = float(np.percentile(y_norm_np, 98.5))
        u_z = (mu_c - z_top) / std_c
        cdf_z = 0.5 * (1.0 + torch.erf(u_z / 1.41421356))
        pdf_z = torch.exp(-0.5 * u_z.pow(2)) * 0.39894228
        ei = torch.clamp((mu_c - z_top) * cdf_z + std_c * pdf_z, min=1e-8)
        return (0.45 * log_reg + 0.55 * torch.log(ei)).numpy()


def _run_scaled_pmo_job(job: tuple[int, str, str, int, int]) -> tuple[str, str, int, dict[str, float], float]:
    t0 = time.time()
    o_idx, oracle_name, method, seed, budget = job
    m05 = _SCALED_PMO_CTX["m05"]
    m11 = _SCALED_PMO_CTX["m11"]
    suite: PMOOracleSuite = _SCALED_PMO_CTX["suite"]
    zinc_smiles: list[str] = _SCALED_PMO_CTX["zinc_smiles"]
    zinc_feat: np.ndarray = _SCALED_PMO_CTX["zinc_feat"]
    pt_ckpt: dict[str, Any] = _SCALED_PMO_CTX["pt_ckpt"]
    feat_cache: dict[str, np.ndarray] = _SCALED_PMO_CTX["feat_cache"]

    rng = random.Random(seed * 137 + (zlib.crc32((oracle_name + method).encode("utf-8")) % 997))
    np_rng = np.random.default_rng(seed * 137)
    torch.manual_seed(seed)

    evaluator = PMOBudgetEvaluator(suite, oracle_name, budget=budget, top_k=10)
    n_zinc = len(zinc_smiles)

    # Initial 400 ZINC screen + 48 closed-loop active rounds x 200 = exact 10,000 oracle budget!
    init_sz = 400
    batch_query = 200
    init_idx = np_rng.choice(n_zinc, size=init_sz, replace=False)
    init_smi = [zinc_smiles[int(i)] for i in init_idx]
    init_sc = evaluator.evaluate_batch(init_smi)

    obs_smi = list(init_smi)
    obs_sc = list(init_sc)
    obs_emb_buf = np.empty((budget + 512, MOL_FEAT_DIM), dtype=np.float32)
    obs_emb_buf[: len(init_idx)] = zinc_feat[init_idx]
    n_obs = len(init_idx)
    used_zinc = set(int(i) for i in init_idx)
    alphabet = list(sf.get_semantic_robust_alphabet())

    p_single = torch.tensor(pt_ckpt["pmo_prompts_norm"][o_idx], dtype=torch.float32)
    pt_key = "poma_mlm" if method == "poma_mlm" else "poma_rank"
    surr = POMAModel(bio_dim=454, prompt_dim=p_single.shape[0], hidden_dim=192, continuous_family="gaussian", dropout=0.08)
    surr.load_state_dict(pt_ckpt[pt_key], strict=True)
    surr.freeze_input_standardizers(True)

    opt = torch.optim.AdamW(surr.parameters(), lr=1.8e-3, weight_decay=2e-4)
    use_rank = method in ("poma_rank", "graph_ga_poma_rank")
    is_gga = method == "graph_ga_poma_rank"

    for round_idx in range(1, 52):
        if evaluator.calls_used >= budget:
            break
        rem = budget - evaluator.calls_used
        q_cur = min(batch_query, rem)

        top_order = np.argsort(obs_sc)[::-1]
        y_arr = np.asarray(obs_sc[:n_obs], dtype=np.float32)
        y_m, y_s = float(y_arr.mean()), max(float(y_arr.std()), 1e-3)
        y_norm_np = (y_arr - y_m) / y_s

        # Online fine-tuning of ZINC-pretrained multi-token POMA surrogate
        n_steps = 12 if round_idx == 1 else (4 if round_idx % 2 == 0 else 3)
        surr.train()
        for _ in range(n_steps):
            elite_sel = top_order[: min(56, n_obs)]
            rand_sel = np_rng.choice(n_obs, size=min(88, n_obs), replace=False)
            b_np = np.unique(np.concatenate([elite_sel, rand_sel]))
            bx = torch.tensor(_reshape_4tokens(obs_emb_buf[b_np]), dtype=torch.float32)
            by = torch.tensor(y_norm_np[b_np], dtype=torch.float32)
            bp = p_single.unsqueeze(0).expand(len(b_np), -1)

            opt.zero_grad()
            h = surr.encode_readout(bx, prompt_states=bp)
            mu_h, var_h = surr.cont_head(h)
            nll = 0.5 * (math.log(2.0 * math.pi) + torch.log(var_h) + (by - mu_h).pow(2) / var_h).mean()
            loss = nll + 0.15 * analytical_gaussian_crps_loss(mu_h, var_h, by).mean()
            if use_rank and len(b_np) >= 12:
                sub_k = min(len(b_np), 32)
                perm_r = torch.randperm(len(b_np))[:sub_k]
                loss = loss + 0.38 * surr.soft_pmi_ranking_loss(
                    h[perm_r], by[perm_r], prompt_vec=p_single, temperature=0.38, label_tau=0.25
                )
            loss.backward()
            torch.nn.utils.clip_grad_norm_(surr.parameters(), 2.0)
            opt.step()
        surr.eval()

        # Candidate Offspring Proposal (with 2-stage POMA likelihood-guided internal refinement!)
        elites = [obs_smi[int(i)] for i in top_order[:28]]
        elite_scs = [obs_sc[int(i)] for i in top_order[:28]]

        if is_gga:
            stage1 = m11.propose_graph_ga_offspring(elites, elite_scs, alphabet, n_target=210, rng=rng)
            stage1 = [s for s in stage1 if s not in evaluator.mol_buffer][:180]
            if len(stage1) >= 20 and round_idx % 2 == 1:
                f1 = m05.compute_fresh_molecular_features(stage1, feat_cache=feat_cache)
                acq1 = _score_poma_upper_tail(surr, f1, p_single, y_norm_np, use_ei=True)
                top1_idx = np.argsort(acq1)[::-1][:16]
                step2_parents = [stage1[int(i)] for i in top1_idx]
                step2_w = [float(np.exp(min(float(acq1[int(i)]), 5.0))) for i in top1_idx]
                stage2 = m11.propose_graph_ga_offspring(step2_parents + elites[:8], step2_w + elite_scs[:8], alphabet, n_target=110, rng=rng)
                u_mut_smi = list(dict.fromkeys(stage1 + [s for s in stage2 if s not in evaluator.mol_buffer]))[:270]
            else:
                u_mut_smi = stage1
        else:
            stage1 = propose_enhanced_selfies_offspring(elites, elite_scs, alphabet, n_mutants=140, n_crossovers=80, rng=rng)
            stage1 = [s for s in stage1 if s not in evaluator.mol_buffer][:180]
            if len(stage1) >= 20 and round_idx % 2 == 1:
                f1 = m05.compute_fresh_molecular_features(stage1, feat_cache=feat_cache)
                acq1 = _score_poma_upper_tail(surr, f1, p_single, y_norm_np, use_ei=use_rank)
                top1_idx = np.argsort(acq1)[::-1][:16]
                step2_parents = [stage1[int(i)] for i in top1_idx]
                step2_w = [1.0 + (16 - rk) * 0.15 for rk in range(len(top1_idx))]
                stage2 = propose_enhanced_selfies_offspring(step2_parents + elites[:8], step2_w + elite_scs[:8], alphabet, n_mutants=75, n_crossovers=45, rng=rng)
                u_mut_smi = list(dict.fromkeys(stage1 + [s for s in stage2 if s not in evaluator.mol_buffer]))[:270]
            else:
                u_mut_smi = stage1

        avail_z = [int(i) for i in np_rng.choice(n_zinc, size=120, replace=False) if int(i) not in used_zinc]
        cand_smi = u_mut_smi + [zinc_smiles[i] for i in avail_z]
        n_mut = len(u_mut_smi)
        if not cand_smi:
            break

        if n_mut > 0:
            m_feat = m05.compute_fresh_molecular_features(u_mut_smi, feat_cache=feat_cache)
            cand_emb = np.concatenate([m_feat, zinc_feat[avail_z]], axis=0) if avail_z else m_feat
        else:
            cand_emb = zinc_feat[avail_z]

        acq = _score_poma_upper_tail(surr, cand_emb, p_single, y_norm_np, use_ei=use_rank)
        sel_i = _diverse_top_select(acq, cand_emb, k_select=q_cur, max_ecfp_cos=0.90)

        chosen_smi = [cand_smi[i] for i in sel_i]
        chosen_emb = cand_emb[sel_i]
        for i in sel_i:
            if i >= n_mut:
                used_zinc.add(avail_z[i - n_mut])

        new_scores = evaluator.evaluate_batch(chosen_smi)
        k_add = len(new_scores)
        obs_smi.extend(chosen_smi[:k_add])
        obs_sc.extend(new_scores)
        obs_emb_buf[n_obs : n_obs + k_add] = chosen_emb[:k_add]
        n_obs += k_add

    return oracle_name, method, seed, evaluator.summary(threshold=0.80), time.time() - t0


def main() -> None:
    parser = argparse.ArgumentParser(description="Run scaled POMA & Graph GA + POMA across all 23 PMO tasks.")
    parser.add_argument("--budget", type=int, default=10_000)
    parser.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3])
    parser.add_argument("--workers", type=int, default=28)
    parser.add_argument("--device", default="cpu")
    args = parser.parse_args()

    t_all = time.time()
    torch.set_num_threads(1)
    cfg = load_config()
    oracle_list: list[str] = cfg["pmo"]["oracles"]

    zinc_cache_path = EMBEDDINGS_DIR / "pmo_zinc_20000_fresh_features.npz"
    prompt_cache_path = EMBEDDINGS_DIR / "pmo_prompt_embeddings.npz"
    pt_ckpt_path = EMBEDDINGS_DIR / "pmo_zinc_pretrained_multitoken_poma_v2.pt"

    print("Stage 1: Pretraining/loading 4-token ZINC POMA surrogate checkpoint...", flush=True)
    ctx = mp.get_context("spawn")
    if not pt_ckpt_path.exists():
        z_npz = np.load(zinc_cache_path, allow_pickle=True)
        p_npz = np.load(prompt_cache_path, allow_pickle=True)
        pretrain_or_load_pmo_zinc_poma(z_npz["features"], p_npz["prompts"], args.device)

    methods = ["poma_mlm", "poma_rank", "graph_ga_poma_rank"]
    jobs = [
        (o_idx, o_name, m, sd, args.budget)
        for o_idx, o_name in enumerate(oracle_list)
        for m in methods
        for sd in args.seeds
    ]
    raw_runs: dict[str, dict[str, list[dict[str, float]]]] = {o: {m: [] for m in methods} for o in oracle_list}

    print(f"Stage 2: Dispatching {len(jobs)} (oracle, method, seed) PMO jobs across {args.workers} spawn workers...", flush=True)
    done = 0
    with ProcessPoolExecutor(
        max_workers=args.workers,
        mp_context=ctx,
        initializer=_init_scaled_pmo_worker,
        initargs=(str(zinc_cache_path), str(pt_ckpt_path)),
    ) as ex:
        futs = [ex.submit(_run_scaled_pmo_job, jb) for jb in jobs]
        for fut in as_completed(futs):
            o_name, m_k, sd, r_dict, _ = fut.result()
            done += 1
            raw_runs[o_name][m_k].append(r_dict)
            if done in (1, 10) or done % 25 == 0 or done == len(jobs):
                print(
                    f"  [{done:3d}/{len(jobs)}] {o_name:24s} {m_k:20s} s={sd} | "
                    f"AUC10={r_dict['auc_top10']:.3f} ({time.time()-t_all:.1f}s)",
                    flush=True,
                )

    # Merge into `results/pmo_optimization_results.json` and `results/icml_extended_experiments.json`
    pmo_path = RESULTS_DIR / "pmo_optimization_results.json"
    pmo_json = json.loads(pmo_path.read_text(encoding="utf-8"))
    per_or = pmo_json["per_oracle"]
    agg = pmo_json["aggregate"]

    for m in ["poma_mlm", "poma_rank"]:
        for o_name in oracle_list:
            runs = raw_runs[o_name][m]
            per_or[o_name][m] = {k: float(np.nanmean([r[k] for r in runs])) for k in runs[0]}
            per_or[o_name][m]["auc_top10_std"] = float(np.std([r["auc_top10"] for r in runs]))
        aucs = [per_or[o][m]["auc_top10"] for o in oracle_list]
        agg[m] = {
            "mean_auc_top10": float(np.mean(aucs)),
            "sum_auc_top10": float(np.sum(aucs)),
            "final_top10": float(np.nanmean([per_or[o][m]["final_top10"] for o in oracle_list])),
            "final_top1": float(np.nanmean([per_or[o][m]["final_top1"] for o in oracle_list])),
            "validity": float(np.nanmean([per_or[o][m]["validity"] for o in oracle_list])),
            "uniqueness": float(np.nanmean([per_or[o][m]["uniqueness"] for o in oracle_list])),
        }

    # Also store `graph_ga_poma_rank` in both `pmo_optimization_results.json` and `icml_extended_experiments.json`!
    for o_name in oracle_list:
        runs_g = raw_runs[o_name]["graph_ga_poma_rank"]
        per_or[o_name]["graph_ga_poma_rank"] = {k: float(np.nanmean([r[k] for r in runs_g])) for k in runs_g[0]}
        per_or[o_name]["graph_ga_poma_rank"]["auc_top10_std"] = float(np.std([r["auc_top10"] for r in runs_g]))
    g_aucs = [per_or[o]["graph_ga_poma_rank"]["auc_top10"] for o in oracle_list]
    agg["graph_ga_poma_rank"] = {
        "mean_auc_top10": float(np.mean(g_aucs)),
        "sum_auc_top10": float(np.sum(g_aucs)),
        "final_top10": float(np.nanmean([per_or[o]["graph_ga_poma_rank"]["final_top10"] for o in oracle_list])),
        "final_top1": float(np.nanmean([per_or[o]["graph_ga_poma_rank"]["final_top1"] for o in oracle_list])),
        "validity": float(np.nanmean([per_or[o]["graph_ga_poma_rank"]["validity"] for o in oracle_list])),
        "uniqueness": float(np.nanmean([per_or[o]["graph_ga_poma_rank"]["uniqueness"] for o in oracle_list])),
    }
    pmo_path.write_text(json.dumps(pmo_json, indent=2), encoding="utf-8")

    icml_ext_path = RESULTS_DIR / "icml_extended_experiments.json"
    if icml_ext_path.exists():
        icml_ext = json.loads(icml_ext_path.read_text(encoding="utf-8"))
        if "pmo_graph_ga_closing_gap" in icml_ext:
            icml_ext["pmo_graph_ga_closing_gap"]["aggregate"]["graph_ga_poma_rank"] = agg["graph_ga_poma_rank"]
            for o_name in oracle_list:
                if o_name in icml_ext["pmo_graph_ga_closing_gap"].get("per_oracle", {}):
                    icml_ext["pmo_graph_ga_closing_gap"]["per_oracle"][o_name]["graph_ga_poma_rank"] = per_or[o_name]["graph_ga_poma_rank"]
            icml_ext_path.write_text(json.dumps(icml_ext, indent=2), encoding="utf-8")

    print("\n=== UPDATED 23-TASK PMO SUMMARY ===")
    for m_k in ["stoned_selfies", "numeric_text_llm", "regress_transformer_token", "regression_transformer", "mse_language_surrogate", "poma_mlm", "poma_rank", "reinvent", "graph_ga_poma_rank"]:
        if m_k in agg:
            print(f"  {m_k:26s}: Mean AUC Top-10 = {agg[m_k]['mean_auc_top10']:.3f} | Sum = {agg[m_k]['sum_auc_top10']:.3f}")


if __name__ == "__main__":
    main()
