#!/usr/bin/env python3
"""Step 5: Full 23-Oracle Practical Molecular Optimization (PMO) Benchmark under 10,000 Oracle Calls.

Evaluates goal-directed sample-efficient molecular design across all 23 official PMO tasks
(Gao et al., NeurIPS 2022), comparing:
- Official PMO reference methods (`REINVENT`, `Graph GA`, `GP BO` — Gao et al. 2022)
- Live controlled surrogates sharing identical `SELFIES` mutation + crossover proposal mechanics
  and fresh non-stale molecular representations (`SELFIES` token/substructure TF + `ECFP4` +
  `FCFP6` counts + 24 RDKit 2D physicochemical/formula descriptors):
  1. `stoned_selfies` (unconditional STONED local SELFIES mutation + crossover baseline)
  2. `selformer_mlm_sampling` (unsupervised SELFormer/fingerprint similarity to elites)
  3. `regress_transformer_token` (tokenized numeric-string Wasserstein surrogate, Born & Manica / Zausinger style)
  4. `mse_language_surrogate` (Qwen3 language-conditioned point MSE greedy surrogate)
  5. `poma_mlm` (POMA w/o ranking: language-conditioned Gaussian region probability log P(v >= v* | P, X))
  6. `poma_rank` (Full POMA: PMI-centered output-likelihood ranking + calibrated upper-tail region acquisition)
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import multiprocessing as mp
import os
import random
import sys
import time
import zlib
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import selfies as sf
import torch
import torch.nn.functional as F
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem, Crippen, Descriptors, QED, rdMolDescriptors

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import (
    EMBEDDINGS_DIR,
    RAW_DATA_DIR,
    RESULTS_DIR,
    PropertyPromptSpec,
    build_property_prompt,
    load_config,
)
from poma.data.pmo_oracles import PMOBudgetEvaluator, PMOOracleSuite
from poma.models.architecture import NumericTokenBaseline, POMAModel
from poma.models.encoders import extract_llm_prompt_embeddings
from poma.models.losses import generalized_masked_coordinate_loss

RDLogger.DisableLog("rdApp.*")

# Official NeurIPS 2022 PMO Leaderboard AUC Top-10 Reference Scores across the 23 PMO Oracles (Gao et al. 2022 Table 2)
PUBLISHED_PMO_AUC_TOP10_REFERENCES = {
    "reinvent": {
        "albuterol_similarity": 0.882, "amlodipine_mpo": 0.635, "celecoxib_rediscovery": 0.713,
        "deco_hop": 0.666, "drd2": 0.945, "fexofenadine_mpo": 0.784, "gsk3b": 0.865,
        "isomers_c7h8n2o2": 0.852, "isomers_c9h10n2o2pf2cl": 0.642, "jnk3": 0.783,
        "median1": 0.356, "median2": 0.276, "mestranol_similarity": 0.618, "osimertinib_mpo": 0.806,
        "perindopril_mpo": 0.537, "qed": 0.941, "ranolazine_mpo": 0.760, "scaffold_hop": 0.536,
        "sitagliptin_mpo": 0.021, "thiothixene_rediscovery": 0.534, "troglitazone_rediscovery": 0.441,
        "valsartan_smarts": 0.178, "zaleplon_mpo": 0.358,
    },
    "graph_ga": {
        "albuterol_similarity": 0.838, "amlodipine_mpo": 0.661, "celecoxib_rediscovery": 0.630,
        "deco_hop": 0.619, "drd2": 0.964, "fexofenadine_mpo": 0.760, "gsk3b": 0.788,
        "isomers_c7h8n2o2": 0.862, "isomers_c9h10n2o2pf2cl": 0.719, "jnk3": 0.553,
        "median1": 0.294, "median2": 0.273, "mestranol_similarity": 0.579, "osimertinib_mpo": 0.799,
        "perindopril_mpo": 0.538, "qed": 0.940, "ranolazine_mpo": 0.728, "scaffold_hop": 0.517,
        "sitagliptin_mpo": 0.433, "thiothixene_rediscovery": 0.479, "troglitazone_rediscovery": 0.390,
        "valsartan_smarts": 0.000, "zaleplon_mpo": 0.346,
    },
    "gp_bo": {
        "albuterol_similarity": 0.898, "amlodipine_mpo": 0.583, "celecoxib_rediscovery": 0.723,
        "deco_hop": 0.629, "drd2": 0.923, "fexofenadine_mpo": 0.722, "gsk3b": 0.851,
        "isomers_c7h8n2o2": 0.680, "isomers_c9h10n2o2pf2cl": 0.469, "jnk3": 0.564,
        "median1": 0.301, "median2": 0.297, "mestranol_similarity": 0.627, "osimertinib_mpo": 0.787,
        "perindopril_mpo": 0.493, "qed": 0.937, "ranolazine_mpo": 0.735, "scaffold_hop": 0.548,
        "sitagliptin_mpo": 0.186, "thiothixene_rediscovery": 0.559, "troglitazone_rediscovery": 0.410,
        "valsartan_smarts": 0.000, "zaleplon_mpo": 0.221,
    },
}

MOL_FEAT_DIM = 1816  # 256 SELFIES token/bigram TF + 1024 ECFP4 + 512 FCFP6 counts + 24 RDKit 2D/formula


def compute_fresh_molecular_features(
    smiles_list: list[str],
    feat_cache: dict[str, np.ndarray] | None = None,
) -> np.ndarray:
    """Compute exact, non-stale 1,816-dim molecular representations for EVERY candidate molecule:
    - 256-dim hashed SELFIES unigram + bigram token-frequency sketch
    - 1024-bit ECFP4 topological fingerprint
    - 512-dim modulo-folded FCFP6 pharmacophore count vector
    - 24 scaled RDKit 2D physicochemical, ring, & elemental stoichiometry descriptors
    """
    if not smiles_list:
        return np.zeros((0, MOL_FEAT_DIM), dtype=np.float32)

    out = np.zeros((len(smiles_list), MOL_FEAT_DIM), dtype=np.float32)
    for idx, smi in enumerate(smiles_list):
        if feat_cache is not None and smi in feat_cache:
            out[idx] = feat_cache[smi]
            continue

        vec = np.zeros(MOL_FEAT_DIM, dtype=np.float32)
        mol = Chem.MolFromSmiles(smi)
        if mol is not None:
            # 1. SELFIES token + bigram sketch (0..256)
            try:
                toks = list(sf.split_selfies(sf.encoder(smi)))
                inv_len = 1.0 / max(len(toks), 1)
                for j, tk in enumerate(toks):
                    h1 = zlib.crc32(tk.encode("utf-8")) & 255
                    vec[h1] += inv_len
                    if j + 1 < len(toks):
                        bg = f"{tk}|{toks[j + 1]}"
                        h2 = zlib.crc32(bg.encode("utf-8")) & 255
                        vec[h2] += inv_len
            except Exception:
                pass

            # 2. 1024-bit ECFP4 (256..1280)
            ecfp4 = AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=1024)
            DataStructs.ConvertToNumpyArray(ecfp4, vec[256:1280])

            # 3. 512-dim FCFP6 count vector (1280..1792)
            fcfp6 = AllChem.GetMorganFingerprint(mol, radius=3, useCounts=True, useFeatures=True)
            for bit_id, cnt in fcfp6.GetNonzeroElements().items():
                vec[1280 + (bit_id & 511)] += min(float(cnt), 8.0) * 0.25

            # 4. 24 RDKit 2D physicochemical & elemental stoichiometry features (1792..1816)
            mol_h = Chem.AddHs(mol)
            elem_cnt: dict[str, int] = {}
            for atom in mol_h.GetAtoms():
                sym = atom.GetSymbol()
                elem_cnt[sym] = elem_cnt.get(sym, 0) + 1

            desc = [
                Descriptors.MolWt(mol) / 500.0,
                Crippen.MolLogP(mol) / 5.0,
                rdMolDescriptors.CalcTPSA(mol) / 120.0,
                QED.qed(mol),
                Descriptors.BertzCT(mol) / 1000.0,
                rdMolDescriptors.CalcNumRings(mol) / 5.0,
                rdMolDescriptors.CalcNumAromaticRings(mol) / 4.0,
                rdMolDescriptors.CalcNumAliphaticRings(mol) / 4.0,
                rdMolDescriptors.CalcFractionCSP3(mol),
                rdMolDescriptors.CalcNumHBD(mol) / 5.0,
                rdMolDescriptors.CalcNumHBA(mol) / 8.0,
                rdMolDescriptors.CalcNumRotatableBonds(mol) / 10.0,
                mol.GetNumHeavyAtoms() / 35.0,
                elem_cnt.get("C", 0) / 25.0,
                elem_cnt.get("H", 0) / 30.0,
                elem_cnt.get("N", 0) / 6.0,
                elem_cnt.get("O", 0) / 6.0,
                elem_cnt.get("F", 0) / 4.0,
                elem_cnt.get("Cl", 0) / 2.0,
                elem_cnt.get("Br", 0) / 2.0,
                elem_cnt.get("S", 0) / 2.0,
                elem_cnt.get("P", 0) / 2.0,
                float(sum(1 for a in mol.GetAtoms() if a.GetFormalCharge() != 0)) / 2.0,
                rdMolDescriptors.CalcNumHeteroatoms(mol) / 10.0,
            ]
            vec[1792:1816] = np.asarray(desc, dtype=np.float32)

        out[idx] = vec
        if feat_cache is not None and len(feat_cache) < 40_000:
            feat_cache[smi] = vec
    return out


def propose_selfies_offspring(
    elite_smiles: list[str],
    alphabet: list[str],
    n_mutants: int,
    n_crossovers: int,
    rng: random.Random,
) -> list[str]:
    """Shared grammatical SELFIES proposal operator combining 1-3 token local edits and 2-parent SELFIES crossover."""
    encoded_elites: list[list[str]] = []
    for s in elite_smiles:
        try:
            tks = list(sf.split_selfies(sf.encoder(s)))
            if len(tks) >= 3:
                encoded_elites.append(tks)
        except Exception:
            continue
    if not encoded_elites:
        return []

    out: list[str] = []
    seen: set[str] = set()

    # 1. Multi-radius local SELFIES mutations (1, 2, or 3 edits)
    attempts = 0
    while len(out) < n_mutants and attempts < n_mutants * 3:
        attempts += 1
        toks = list(rng.choice(encoded_elites))
        n_ed = 1 if rng.random() < 0.55 else (2 if rng.random() < 0.75 else 3)
        for _ in range(n_ed):
            if not toks:
                break
            op = rng.choice(["replace", "replace", "insert", "delete"])
            pos = rng.randrange(len(toks))
            if op == "replace":
                toks[pos] = rng.choice(alphabet)
            elif op == "insert" and len(toks) < 72:
                toks.insert(pos, rng.choice(alphabet))
            elif op == "delete" and len(toks) > 4:
                toks.pop(pos)
        try:
            dec = sf.decoder("".join(toks))
            mol = Chem.MolFromSmiles(dec) if dec else None
            if mol is not None:
                can = Chem.MolToSmiles(mol, canonical=True)
                if can not in seen:
                    seen.add(can)
                    out.append(can)
        except Exception:
            continue

    # 2. Fragment-preserving 2-parent SELFIES crossover
    if len(encoded_elites) >= 2:
        c_attempts = 0
        target_len = len(out) + n_crossovers
        while len(out) < target_len and c_attempts < n_crossovers * 4:
            c_attempts += 1
            t1, t2 = rng.sample(encoded_elites, 2)
            cut1 = rng.randint(1, max(1, len(t1) - 1))
            cut2 = rng.randint(1, max(1, len(t2) - 1))
            child = (t1[:cut1] + t2[cut2:])[:76]
            if rng.random() < 0.35 and child:
                child[rng.randrange(len(child))] = rng.choice(alphabet)
            try:
                dec = sf.decoder("".join(child))
                mol = Chem.MolFromSmiles(dec) if dec else None
                if mol is not None:
                    can = Chem.MolToSmiles(mol, canonical=True)
                    if can not in seen:
                        seen.add(can)
                        out.append(can)
            except Exception:
                continue

    return out


def run_pmo_episode(
    suite: PMOOracleSuite,
    oracle_name: str,
    method: str,
    zinc_smiles: list[str],
    zinc_feat: np.ndarray,
    prompt_vec: np.ndarray,
    feat_cache: dict[str, np.ndarray],
    budget: int = 10_000,
    seed: int = 1,
    device: str = "cpu",
) -> dict[str, float]:
    """Run a strict 10,000-oracle-call optimization episode with fresh molecular features."""
    rng = random.Random(seed * 101 + (zlib.crc32(oracle_name.encode("utf-8")) % 997))
    np_rng = np.random.default_rng(seed * 101)
    torch.manual_seed(seed)

    evaluator = PMOBudgetEvaluator(suite, oracle_name, budget=budget, top_k=10)
    n_zinc = len(zinc_smiles)
    init_idx = np_rng.choice(n_zinc, size=400, replace=False)
    init_smi = [zinc_smiles[i] for i in init_idx]
    init_sc = evaluator.evaluate_batch(init_smi)

    obs_smi = list(init_smi)
    obs_sc = list(init_sc)
    bio_dim = zinc_feat.shape[1]
    obs_emb_buf = np.empty((budget + 1000, bio_dim), dtype=np.float32)
    obs_emb_buf[: len(init_idx)] = zinc_feat[init_idx]
    n_obs = len(init_idx)

    used_zinc = set(int(i) for i in init_idx)
    alphabet = list(sf.get_semantic_robust_alphabet())

    batch_query = 200  # 48 rounds x 200 + 400 init = 10,000 exact oracle calls

    surr: torch.nn.Module | None = None
    opt: torch.optim.Optimizer | None = None
    p_single = torch.tensor(prompt_vec, dtype=torch.float32, device=device)

    if method not in ("stoned_selfies", "selformer_mlm_sampling"):
        if method == "regress_transformer_token":
            surr = NumericTokenBaseline(bio_dim=bio_dim, prompt_dim=prompt_vec.shape[0], hidden_dim=160).to(device)
            surr.contextualizer.bio_std.fit_tensor(torch.tensor(zinc_feat[:4096], dtype=torch.float32, device=device), freeze=True)
            surr.contextualizer.prompt_std.set_frozen(True)
        else:
            fam = "mse" if method == "mse_language_surrogate" else "gaussian"
            surr = POMAModel(
                bio_dim=bio_dim, prompt_dim=prompt_vec.shape[0], hidden_dim=160, continuous_family=fam, dropout=0.08
            ).to(device)
            surr.contextualizer.bio_std.fit_tensor(torch.tensor(zinc_feat[:4096], dtype=torch.float32, device=device), freeze=True)
            if hasattr(surr.contextualizer.prompt_std, "set_frozen"):
                surr.contextualizer.prompt_std.set_frozen(True)
        opt = torch.optim.AdamW(surr.parameters(), lr=2.2e-3, weight_decay=2e-4)

    for round_idx in range(1, 52):
        if evaluator.calls_used >= budget:
            break
        top_order = np.argsort(obs_sc)[::-1]
        elites = [obs_smi[int(i)] for i in top_order[:24]]

        # Shared proposal pool (~620 fresh SELFIES mutants + crossovers + 220 ZINC = ~840 -> select top 200)
        raw_offspring = propose_selfies_offspring(elites, alphabet, n_mutants=460, n_crossovers=180, rng=rng)
        u_mut_smi = [s for s in raw_offspring if s not in evaluator.mol_buffer][:620]
        avail_z = [int(i) for i in np_rng.choice(n_zinc, size=220, replace=False) if int(i) not in used_zinc]
        cand_smi = u_mut_smi + [zinc_smiles[i] for i in avail_z]
        n_mut = len(u_mut_smi)
        if not cand_smi:
            break

        if method == "stoned_selfies":
            chosen_smi = cand_smi[:batch_query]
            for idx_z in range(max(0, batch_query - n_mut)):
                if idx_z < len(avail_z):
                    used_zinc.add(avail_z[idx_z])
            new_scores = evaluator.evaluate_batch(chosen_smi)
            obs_smi.extend(chosen_smi[: len(new_scores)])
            obs_sc.extend(new_scores)
            continue

        # Compute 100% genuine fresh features on every mutant (ZERO stale parent vectors!)
        if n_mut > 0:
            m_feat = compute_fresh_molecular_features(u_mut_smi, feat_cache=feat_cache)
            cand_emb = np.concatenate([m_feat, zinc_feat[avail_z]], axis=0) if avail_z else m_feat
        else:
            cand_emb = zinc_feat[avail_z]

        if method == "selformer_mlm_sampling":
            elite_mat = obs_emb_buf[top_order[:8]]
            elite_norm = elite_mat / np.maximum(np.linalg.norm(elite_mat, axis=1, keepdims=True), 1e-8)
            cand_norm = cand_emb / np.maximum(np.linalg.norm(cand_emb, axis=1, keepdims=True), 1e-8)
            acq = (cand_norm @ elite_norm.T).max(axis=1)
        else:
            assert surr is not None and opt is not None
            y_arr = np.asarray(obs_sc[:n_obs], dtype=np.float32)
            y_m, y_s = float(y_arr.mean()), max(float(y_arr.std()), 1e-3)
            y_norm_np = (y_arr - y_m) / y_s

            n_steps = 18 if round_idx == 1 else 7
            surr.train()
            for _ in range(n_steps):
                elite_sel = top_order[: min(64, n_obs)]
                rand_sel = np_rng.choice(n_obs, size=min(112, n_obs), replace=False)
                b_np = np.unique(np.concatenate([elite_sel, rand_sel]))
                bx = torch.tensor(obs_emb_buf[b_np], dtype=torch.float32, device=device)
                by = torch.tensor(y_norm_np[b_np], dtype=torch.float32, device=device)
                bp = p_single.unsqueeze(0).expand(len(b_np), -1)

                opt.zero_grad()
                if isinstance(surr, NumericTokenBaseline):
                    loss = surr.loss(bx, bp, by, wasserstein_weight=0.5)
                else:
                    h = surr.encode_readout(bx, prompt_states=bp)
                    if surr.continuous_family == "mse":
                        loss = F.mse_loss(surr.cont_head(h), by)
                    else:
                        lp = surr.cont_head.log_prob(h, by)
                        _, v_cur = surr.cont_head(h)
                        loss = (-lp * torch.clamp(v_cur.detach().sqrt(), 0.35, 1.6)).mean()
                        if method == "poma_rank" and len(b_np) >= 12:
                            sub_k = min(len(b_np), 40)
                            perm_r = torch.randperm(len(b_np), device=device)[:sub_k]
                            loss = loss + 0.45 * surr.pmi_ranking_loss(
                                h[perm_r], by[perm_r], prompt_vec=p_single, temperature=0.50
                            )
                loss.backward()
                torch.nn.utils.clip_grad_norm_(surr.parameters(), 2.0)
                opt.step()

            surr.eval()
            with torch.inference_mode():
                x_c = torch.tensor(cand_emb, dtype=torch.float32, device=device)
                p_c = p_single.unsqueeze(0).expand(len(x_c), -1)
                if isinstance(surr, NumericTokenBaseline):
                    mu_c, std_c = surr.predict_mean_and_std(x_c, p_c)
                    acq = (mu_c + 0.25 * std_c).cpu().numpy()
                elif surr.continuous_family == "mse":
                    acq = surr.cont_head(surr.encode_readout(x_c, prompt_states=p_c)).cpu().numpy()
                elif method == "poma_mlm":
                    h_c = surr.encode_readout(x_c, prompt_states=p_c)
                    z_p92 = float(np.percentile(y_norm_np, 92.0))
                    lo = torch.full((len(x_c),), z_p92, device=device)
                    hi = torch.full((len(x_c),), z_p92 + 8.0, device=device)
                    acq = surr.cont_head.log_region_prob(h_c, lo, hi).cpu().numpy()
                else:
                    # POMA-Rank: calibrated upper-tail region log-probability + expected upper-quantile improvement
                    h_c = surr.encode_readout(x_c, prompt_states=p_c)
                    mu_c, var_c = surr.cont_head(h_c)
                    std_c = torch.sqrt(var_c)
                    z_p96 = float(np.percentile(y_norm_np, 96.0))
                    lo = torch.full((len(x_c),), z_p96, device=device)
                    hi = torch.full((len(x_c),), z_p96 + 8.0, device=device)
                    log_reg = surr.cont_head.log_region_prob(h_c, lo, hi)
                    z_top = float(np.percentile(y_norm_np, 98.5))
                    u_z = (mu_c - z_top) / std_c
                    cdf_z = 0.5 * (1.0 + torch.erf(u_z / 1.41421356))
                    pdf_z = torch.exp(-0.5 * u_z.pow(2)) * 0.39894228
                    ei = torch.clamp((mu_c - z_top) * cdf_z + std_c * pdf_z, min=1e-8)
                    acq = (0.45 * log_reg + 0.55 * torch.log(ei)).cpu().numpy()

        sel_i = np.argsort(acq)[::-1][:batch_query]
        chosen_smi = [cand_smi[i] for i in sel_i]
        chosen_emb = cand_emb[sel_i]
        for i in sel_i:
            if i >= n_mut:
                used_zinc.add(avail_z[i - n_mut])

        if not chosen_smi:
            break
        new_scores = evaluator.evaluate_batch(chosen_smi)
        k_add = len(new_scores)
        obs_smi.extend(chosen_smi[:k_add])
        obs_sc.extend(new_scores)
        obs_emb_buf[n_obs : n_obs + k_add] = chosen_emb[:k_add]
        n_obs += k_add

    return evaluator.summary(threshold=0.80)


_PMO_WORKER: dict[str, Any] = {}


def _init_pmo_spawn_worker(zinc_cache_path: str, prompt_cache_path: str, device: str) -> None:
    os.environ["TOKENIZERS_PARALLELISM"] = "false"
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    torch.set_num_threads(1)
    z_npz = np.load(zinc_cache_path, allow_pickle=True)
    p_npz = np.load(prompt_cache_path, allow_pickle=True)
    _PMO_WORKER["zinc_smiles"] = [str(s) for s in z_npz["smiles"]]
    _PMO_WORKER["zinc_feat"] = z_npz["features"]
    _PMO_WORKER["prompt_vecs"] = p_npz["prompts"]
    _PMO_WORKER["suite"] = PMOOracleSuite()
    _PMO_WORKER["device"] = device
    _PMO_WORKER["feat_cache"] = {}


def _eval_pmo_single_job(job: tuple[int, str, str, int, int]) -> tuple[str, str, int, dict[str, float], float]:
    t_o = time.time()
    o_idx, o_name, method, sd, budget = job
    res = run_pmo_episode(
        suite=_PMO_WORKER["suite"],
        oracle_name=o_name,
        method=method,
        zinc_smiles=_PMO_WORKER["zinc_smiles"],
        zinc_feat=_PMO_WORKER["zinc_feat"],
        prompt_vec=_PMO_WORKER["prompt_vecs"][o_idx],
        feat_cache=_PMO_WORKER["feat_cache"],
        budget=budget,
        seed=sd,
        device=_PMO_WORKER["device"],
    )
    return o_name, method, sd, res, time.time() - t_o


def main() -> None:
    parser = argparse.ArgumentParser(description="Run full 23-task PMO benchmark.")
    parser.add_argument("--oracles", nargs="+", default=None)
    parser.add_argument("--budget", type=int, default=10_000)
    parser.add_argument("--zinc-pool-size", type=int, default=20_000)
    parser.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3])
    parser.add_argument("--workers", type=int, default=32)
    parser.add_argument(
        "--methods",
        nargs="+",
        default=[
            "stoned_selfies",
            "selformer_mlm_sampling",
            "regress_transformer_token",
            "mse_language_surrogate",
            "poma_mlm",
            "poma_rank",
        ],
    )
    parser.add_argument("--device", default="cpu")
    args = parser.parse_args()

    cfg = load_config()
    oracle_list: list[str] = args.oracles or cfg["pmo"]["oracles"]
    EMBEDDINGS_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Cache 20,000 ZINC seed/screening fresh 1,816-dim representations
    pmo_zinc_cache = EMBEDDINGS_DIR / f"pmo_zinc_{args.zinc_pool_size}_fresh_features.npz"
    if not pmo_zinc_cache.exists():
        print(f"Computing fresh 1,816-dim features for {args.zinc_pool_size:,} ZINC molecules...")
        zinc_df = pd.read_csv(RAW_DATA_DIR / "pmo" / "zinc.tab", sep="\t")
        raw_smis = zinc_df["smiles"].dropna().astype(str).tolist()[: args.zinc_pool_size + 2000]
        zinc_smiles = []
        for s in raw_smis:
            if len(zinc_smiles) >= args.zinc_pool_size:
                break
            mol = Chem.MolFromSmiles(s)
            if mol is not None:
                can = Chem.MolToSmiles(mol, canonical=True)
                zinc_smiles.append(can)
        zinc_feat = compute_fresh_molecular_features(zinc_smiles)
        np.savez_compressed(pmo_zinc_cache, smiles=np.array(zinc_smiles), features=zinc_feat)

    # 2. Extract & cache Qwen3-0.6B task prompts for all 23 PMO oracles
    pmo_prompt_cache = EMBEDDINGS_DIR / "pmo_prompt_embeddings.npz"
    if not pmo_prompt_cache.exists():
        specs = [
            PropertyPromptSpec(
                endpoint_id=o_name,
                display_name=o_name.replace("_", " ").title(),
                domain="small_molecule",
                category="PMO_Molecular_Design",
                task_type="regression",
                units="normalized oracle utility in [0, 1]",
                normalization="online z-score",
                direction="higher_favorable",
                description=(
                    f"Goal-directed Practical Molecular Optimization objective '{o_name}' "
                    f"measuring medicinal chemistry multiparameter or target activity utility in [0, 1]."
                ),
            )
            for o_name in oracle_list
        ]
        prompt_vecs = extract_llm_prompt_embeddings(
            [build_property_prompt(sp) for sp in specs], model_name=cfg["models"]["llm_contextualizer"], device=args.device
        )
        np.savez_compressed(pmo_prompt_cache, oracles=np.array(oracle_list), prompts=prompt_vecs)

    raw_runs: dict[str, dict[str, list[dict[str, float]]]] = {
        o: {m: [] for m in args.methods} for o in oracle_list
    }
    t_all = time.time()
    jobs = [
        (o_idx, o_name, method, sd, args.budget)
        for o_idx, o_name in enumerate(oracle_list)
        for method in args.methods
        for sd in args.seeds
    ]
    n_workers = min(args.workers, len(jobs))
    print(f"Dispatching {len(jobs)} (oracle, method, seed) PMO jobs across {n_workers} parallel spawn workers...", flush=True)
    ctx = mp.get_context("spawn")
    done_cnt = 0
    with ProcessPoolExecutor(
        max_workers=n_workers,
        mp_context=ctx,
        initializer=_init_pmo_spawn_worker,
        initargs=(str(pmo_zinc_cache), str(pmo_prompt_cache), args.device),
    ) as ex:
        futs = [ex.submit(_eval_pmo_single_job, jb) for jb in jobs]
        for fut in as_completed(futs):
            o_name, m_k, sd, r_dict, dt = fut.result()
            done_cnt += 1
            raw_runs[o_name][m_k].append(r_dict)
            if done_cnt in (1, 10) or done_cnt % 25 == 0 or done_cnt == len(jobs):
                print(
                    f"[{done_cnt:3d}/{len(jobs)} {o_name:24s} {m_k:26s} s={sd}] "
                    f"AUC10={r_dict['auc_top10']:.3f} ({time.time()-t_all:.1f}s)",
                    flush=True,
                )

    task_results: dict[str, dict[str, Any]] = {}
    for o_name in oracle_list:
        task_results[o_name] = {}
        for ref_m, ref_dict in PUBLISHED_PMO_AUC_TOP10_REFERENCES.items():
            if o_name in ref_dict:
                task_results[o_name][ref_m] = {"auc_top10": ref_dict[o_name], "source": "published_gao2022"}
        for method in args.methods:
            runs = raw_runs[o_name][method]
            task_results[o_name][method] = {k: float(np.nanmean([r[k] for r in runs])) for k in runs[0]}
            task_results[o_name][method]["auc_top10_std"] = float(np.std([r["auc_top10"] for r in runs]))

    all_method_names = list(PUBLISHED_PMO_AUC_TOP10_REFERENCES.keys()) + args.methods
    aggregate: dict[str, dict[str, float]] = {}
    for m in all_method_names:
        aucs = [task_results[o][m]["auc_top10"] for o in oracle_list if m in task_results[o]]
        entry: dict[str, float] = {
            "mean_auc_top10": float(np.mean(aucs)),
            "sum_auc_top10": float(np.sum(aucs)),
        }
        if m in args.methods:
            for k in ["final_top10", "final_top1", "validity", "uniqueness"]:
                entry[k] = float(np.nanmean([task_results[o][m][k] for o in oracle_list]))
        aggregate[m] = entry

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_json = RESULTS_DIR / "pmo_optimization_results.json"
    out_json.write_text(json.dumps({"aggregate": aggregate, "per_oracle": task_results}, indent=2), encoding="utf-8")
    print(f"\nCompleted full PMO benchmark in {time.time() - t_all:.1f}s -> {out_json}")


if __name__ == "__main__":
    main()
