#!/usr/bin/env python3
"""Evaluate Google DeepMind's CellGemma (google/cellgemma-e4b) across all 33 D-SPIN LODO folds.

Follows CellGemma's official two-stage residual perturbation protocol and all 6
Best Practices (https://huggingface.co/google/cellgemma-e4b):
  1. Sampling: ``do_sample=True``, ``temperature=0.7``, ``max_new_tokens=8192``, ``bfloat16``.
  2. Prompt format: verbatim Gemma 4 turn wrapper (``add_special_tokens=False``),
     verbatim preamble, ``Source:`` -> ``Mean Global prediction:`` -> ``Target:``.
  3. Preprocessing (Best Practice #3): sum raw UMI counts (``.layers["counts"]``)
     -> subset strictly to 14,501 matched protein-coding genes -> CP10K normalize -> ``log1p``.
     Constructs ``n_samples=4`` non-overlapping ``k=20`` control micro-pseudobulks per
     ``(drug, cell_type)`` with independent RNG streams and equal-condition-weighted
     fold-train ``mean_delta_global`` (zero held-out leakage).
  4. Perturbation metadata: clean drug display name (``Dexrazoxane HCI`` -> ``Dexrazoxane HCl``),
     canonical RDKit SMILES, and explicit concentration with units (``10 uM``).
  5. Stage-2 decoders: official zero-shot pretrained ``tahoe`` decoder and leakage-free
     fold-trained ``dspin_fit`` Eq. M.9/M.10 (alpha=50) MLP trained on fold-train
     ``k=20`` micro-pseudobulks with z-score residual DEG selection.
  6. Output handling: single shared ``seen_any`` set so first (highest-rank) emitted
     token wins across both ``+GENE`` and ``-GENE`` (no opposite-sign overwrite).

Writes all outputs strictly under:
    ``model_output/baseline_comparison/lodo_sota_comparison/cellgemma_dspin/``

Run from EPPT root (in ``.venv_cellgemma`` for Stage 1+2, or ``.venv`` with ``--redecode-only``)::

    caffeinate -is .venv_cellgemma/bin/python \\
      scripts/model_result_comparison/helpers/run_cellgemma_dspin_lodo.py \\
      --device mps --n-samples 4 --gen-batch-size 16 --resume
"""

from __future__ import annotations

import argparse
import gc
import json
import os
import re
import sys
import time
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_eppt")
# Cap PyTorch MPS Metal buffer cache so it releases old KV-cache allocations instead of hoarding RAM.
os.environ.setdefault("PYTORCH_MPS_HIGH_WATERMARK_RATIO", "0.55")
os.environ.setdefault("PYTORCH_MPS_LOW_WATERMARK_RATIO", "0.35")

import decoupler as dc
import numpy as np
import pandas as pd
import safetensors.torch
import scanpy as sc
import torch
from scipy import sparse
from scipy.stats import rankdata
from torch import nn

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from scripts.model_result_comparison.helpers.cellgemma_dspin_3suite_lib import (  # noqa: E402
    CELLTYPE_COL,
    CONDITION_COL,
    CONTROL_VALUE,
    DEFAULT_CG_VOCAB_JSON,
    DEFAULT_DEG_CACHE,
    DEFAULT_OUT_DIR,
    DSPIN_H5AD,
    DSPIN_LFC_PARAMS_JSON,
    DSPIN_LODO_DIR,
    DSPIN_SIGNIF_CSV,
    DSPIN_SPLIT_JSON,
    REPORT_TO_DATASET_DRUG,
    evaluate_suite1_sota_hvg,
    evaluate_suite2_eppt_full_lfc,
    evaluate_suite3_cellgemma_celleval,
    get_protein_mask,
    load_cellgemma_protein_vocab,
    load_wilcoxon_deg_cache,
    safe_key,
)

MODEL_ID = "google/cellgemma-e4b"
SAMPLE_COL = "sample_batch"
DEFAULT_FLOOR = 0.0313999124019684
DEFAULT_CAP = 2.0
DSPIN_SMILES_JSON = Path("path/to/dspin_drug_smiles.json")
EPPT_PREDS_NPZ = DEFAULT_OUT_DIR / "eppt_pseudobulk_preds.npz"

# Exact verbatim preamble from google/cellgemma-e4b README.md (Best Practice #2)
PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)

# Normalize dataset-key typos before formatting into the CellGemma prompt
PROMPT_DRUG_NAME_FIXES = {
    "Dexrazoxane HCI": "Dexrazoxane HCl",
}

IFN_MARKERS = {"IFIT1", "IFIT2", "IFIT3", "OAS1", "OAS2", "MX1"}


# ── Exact EPPT LFC, HVG, and fold-discovery utilities ──────────────────────


def _to_dense(X) -> np.ndarray:
    if hasattr(X, "toarray"):
        return X.toarray()
    if hasattr(X, "to_memory"):
        return np.array(X.to_memory())
    return np.array(X)


def compress_lfc_tail(
    lfc: np.ndarray,
    ctrl_mean: np.ndarray,
    pert_mean: np.ndarray,
    floor: float = DEFAULT_FLOOR,
    cap: float = DEFAULT_CAP,
) -> np.ndarray:
    small = np.minimum(ctrl_mean, pert_mean)
    artifact = small < floor
    mag = np.abs(lfc)
    tail = np.where(mag > cap, cap + np.log1p(np.maximum(mag - cap, 0.0)), mag)
    return np.where(artifact, np.sign(lfc) * tail, lfc)


def compute_split_lfc_targets(
    adata: sc.AnnData,
    condition_col: str,
    control_value: str,
    perturbed_value: list[str],
    sample_col: str,
    celltype_col: str,
    split_masks: dict,
    return_control: bool = False,
    floor: float = DEFAULT_FLOOR,
    cap: float = DEFAULT_CAP,
):
    def _pseudobulk_mean(cell_mask):
        if not np.any(cell_mask):
            return None
        sub = adata[cell_mask].copy()
        sub.obs["_combo"] = "x"
        pdata = dc.pp.pseudobulk(
            sub, sample_col=sample_col, groups_col="_combo", mode="mean"
        )
        return _to_dense(pdata.X).mean(axis=0).flatten()

    eps = 1e-6
    train_mask = np.asarray(split_masks["train"])
    ctrl_ref = {}
    for celltype in adata.obs[celltype_col].unique():
        m = (
            train_mask
            & (adata.obs[condition_col] == control_value).values
            & (adata.obs[celltype_col] == celltype).values
        )
        mean = _pseudobulk_mean(m)
        if mean is not None:
            ctrl_ref[celltype] = mean

    cell_y = np.zeros((len(adata), adata.n_vars), dtype=np.float32)
    for _, mask in split_masks.items():
        mask = np.asarray(mask)
        for celltype in adata.obs[celltype_col].unique():
            if celltype not in ctrl_ref:
                continue
            ctrl_mean = ctrl_ref[celltype]
            for pert in perturbed_value:
                pert_cells = (
                    mask
                    & (adata.obs[condition_col] == pert).values
                    & (adata.obs[celltype_col] == celltype).values
                )
                if not np.any(pert_cells):
                    continue
                pert_mean = _pseudobulk_mean(pert_cells)
                lfc = np.log2((pert_mean + eps) / (ctrl_mean + eps))
                lfc = compress_lfc_tail(lfc, ctrl_mean, pert_mean, floor=floor, cap=cap)
                cell_y[pert_cells] = lfc

    cell_y_tensor = torch.tensor(cell_y, dtype=torch.float32)
    if return_control:
        return cell_y_tensor, ctrl_ref
    return cell_y_tensor


def select_fold_hvgs(
    adata: sc.AnnData,
    fold_train_indices: np.ndarray,
    n_hvgs: int,
    ctrl_ref: dict[str, np.ndarray],
    lfc_floor: float,
) -> np.ndarray:
    ctrl_stack = np.stack(
        [np.asarray(v, dtype=np.float32) for v in ctrl_ref.values()], axis=0
    )
    above_ctrl_all = (ctrl_stack >= lfc_floor).all(axis=0)
    x_tr = adata[fold_train_indices].X
    train_mean = np.asarray(x_tr.mean(axis=0)).ravel()
    eligible_mask = above_ctrl_all & (train_mean >= lfc_floor)
    eligible_idx = np.flatnonzero(eligible_mask)
    if n_hvgs <= 0 or n_hvgs >= len(eligible_idx):
        return eligible_idx.astype(np.int64)
    cand_sub = adata[fold_train_indices, eligible_idx].copy()
    sc.pp.highly_variable_genes(
        cand_sub, n_top_genes=n_hvgs, flavor="seurat", inplace=True
    )
    hvg_local = np.flatnonzero(np.asarray(cand_sub.var["highly_variable"], dtype=bool))
    return eligible_idx[hvg_local].astype(np.int64)


def per_sample_correlation(
    preds: np.ndarray, y: np.ndarray, method: str = "pearson"
) -> np.ndarray:
    if method == "spearman":
        a = rankdata(preds, axis=1).astype(np.float64)
        b = rankdata(y, axis=1).astype(np.float64)
    else:
        a = preds.astype(np.float64)
        b = y.astype(np.float64)
    ac = a - a.mean(axis=1, keepdims=True)
    bc = b - b.mean(axis=1, keepdims=True)
    num = (ac * bc).sum(axis=1)
    den = np.sqrt((ac * ac).sum(axis=1) * (bc * bc).sum(axis=1))
    out = np.zeros(a.shape[0], dtype=np.float64)
    valid = (preds.std(axis=1) > 1e-12) & (y.std(axis=1) > 1e-12) & (den > 1e-12)
    out[valid] = num[valid] / den[valid]
    return out


def _safe_name(drug: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", drug.strip()).strip("_")


def load_lfc_params(params_json: Path) -> tuple[float, float]:
    try:
        if params_json.is_file():
            with open(params_json, encoding="utf-8") as f:
                p = json.load(f)
            print(
                f"Loaded LFC params from {params_json.name}: "
                f"floor={p['floor']:.6f}, cap={p['cap']:.6f}"
            )
            return float(p["floor"]), float(p["cap"])
    except OSError:
        pass
    print(
        f"Using calibrated D-SPIN defaults: floor={DEFAULT_FLOOR:.6f}, cap={DEFAULT_CAP:.6f}"
    )
    return DEFAULT_FLOOR, DEFAULT_CAP


def discover_dspin_folds(lodo_dir: Path, all_drugs: list[str]) -> dict[str, Path]:
    if not lodo_dir.is_dir():
        raise FileNotFoundError(f"D-SPIN LODO directory not found: {lodo_dir}")
    safe_map = {_safe_name(d): d for d in all_drugs}
    found: dict[str, Path] = {}
    for fold_dir in sorted(lodo_dir.iterdir()):
        if not fold_dir.is_dir():
            continue
        assignments = fold_dir / "split_assignments.csv"
        if not assignments.is_file():
            continue
        heldout_drug = None
        res_p = fold_dir / "fold_result.json"
        if res_p.is_file():
            with open(res_p, encoding="utf-8") as f:
                raw = json.load(f).get("held_out_drug")
            if raw is not None:
                heldout_drug = REPORT_TO_DATASET_DRUG.get(
                    str(raw).strip(), str(raw).strip()
                )
        if heldout_drug is None:
            heldout_drug = safe_map.get(fold_dir.name)
        if heldout_drug is not None:
            found[heldout_drug] = assignments
    return found


def read_dspin_fold_indices(
    assignments_path: Path,
    perturbations: np.ndarray,
    cell_types: np.ndarray,
    heldout_drug: str,
    all_drugs: list[str],
) -> tuple[np.ndarray, np.ndarray]:
    heldout_indices = np.flatnonzero(perturbations == heldout_drug)
    train_mask = (perturbations == CONTROL_VALUE) | np.isin(
        perturbations, [d for d in all_drugs if d != heldout_drug]
    )
    training_indices = np.flatnonzero(train_mask)
    assignments = pd.read_csv(assignments_path)
    if len(assignments) != len(training_indices):
        raise ValueError(
            f"{assignments_path}: {len(assignments)} rows != expected {len(training_indices)}"
        )
    if "perturbation" in assignments:
        actual = (
            assignments["perturbation"]
            .astype(str)
            .str.strip()
            .replace(REPORT_TO_DATASET_DRUG)
            .to_numpy()
        )
        expected = np.char.strip(perturbations[training_indices])
        if not np.array_equal(actual, expected):
            raise ValueError(f"{assignments_path}: perturbation ordering mismatch")
    if CELLTYPE_COL in assignments:
        actual_ct = assignments[CELLTYPE_COL].astype(str).str.strip().to_numpy()
        if not np.array_equal(actual_ct, cell_types[training_indices]):
            raise ValueError(f"{assignments_path}: cell-type ordering mismatch")
    splits = assignments["split"].astype(str).to_numpy()
    fold_train_indices = training_indices[splits == "train"]
    return fold_train_indices, heldout_indices


# ── CellGemma Stage-1 & Stage-2 (verbatim from google/cellgemma-e4b) ─────


class ExpressionDecoder(nn.Module):
    """Official CellGemma Stage-2 ExpressionDecoder MLP (verbatim from model card)."""

    def __init__(
        self, input_dim: int, hidden_dims: list[int], max_exp_arg: float = 88.0
    ):
        super().__init__()
        self.input_dim = input_dim
        self.max_exp_arg = max_exp_arg
        self.bn0 = nn.BatchNorm1d(input_dim + 1)
        layers: list[nn.Module] = [self.bn0]
        d = input_dim + 1
        for h in hidden_dims:
            layers += [nn.Linear(d, h), nn.ReLU()]
            d = h
        self.mlp = nn.Sequential(*layers, nn.Linear(d, 1))

    def forward(
        self, features: torch.Tensor, control_expression: torch.Tensor
    ) -> torch.Tensor:
        eps = 1e-6
        ctrl = control_expression.view(-1, 1)
        x = self.mlp(torch.cat([features, ctrl], dim=1))
        ctrl_safe = ctrl - torch.where(x >= 0, eps, -eps)
        exp_term = (x / ctrl_safe).clamp(max=self.max_exp_arg)
        neg_delta = ctrl_safe * (torch.exp(exp_term) - 1.0)
        return torch.where(x > 0, x, neg_delta) + eps


def load_cellgemma_model(device: torch.device):
    from transformers import AutoModelForCausalLM, AutoTokenizer

    print(f"Loading {MODEL_ID} on {device} (bfloat16)...")
    tokenizer = AutoTokenizer.from_pretrained(MODEL_ID)
    if device.type == "cuda":
        model = AutoModelForCausalLM.from_pretrained(
            MODEL_ID, device_map="auto", dtype=torch.bfloat16
        ).eval()
    else:
        model = (
            AutoModelForCausalLM.from_pretrained(MODEL_ID, dtype=torch.bfloat16)
            .to(device)
            .eval()
        )
    return tokenizer, model


def load_local_pretrained_decoder(decoder_name: str) -> ExpressionDecoder:
    """Load pretrained CellGemma Stage-2 ExpressionDecoder directly from local HF cache."""
    hf_home = Path(os.environ.get("HF_HOME", Path.home() / ".cache/huggingface"))
    hub_dir = hf_home / "hub/models--google--cellgemma-e4b/snapshots"
    matches = sorted(hub_dir.glob(f"*/decoders/{decoder_name}/config.json"))
    if not matches:
        raise FileNotFoundError(
            f"Cached CellGemma decoder '{decoder_name}' not found under {hub_dir}"
        )
    dec_dir = matches[-1].parent
    with open(dec_dir / "config.json", encoding="utf-8") as f:
        cfg = json.load(f)
    decoder = ExpressionDecoder(cfg["input_dim"], cfg["hidden_dims"])
    decoder.load_state_dict(
        safetensors.torch.load_file(str(dec_dir / "model.safetensors"))
    )
    decoder.eval()
    return decoder


def generate_cellgemma_batch(
    tokenizer,
    model,
    prompts: list[str],
    temperature: float,
    max_new_tokens: int,
    seed: int,
) -> list[str]:
    """Batched Stage-1 generation with explicit MPS Metal buffer cleanup per batch."""
    torch.manual_seed(seed)
    wrapped = [f"<bos><|turn>user\n{p}<turn|>\n<|turn>model\n" for p in prompts]
    orig_side = tokenizer.padding_side
    tokenizer.padding_side = "left"
    if tokenizer.pad_token_id is None:
        tokenizer.pad_token_id = tokenizer.eos_token_id
    try:
        inputs = tokenizer(
            wrapped,
            return_tensors="pt",
            padding=True,
            add_special_tokens=False,
        ).to(model.device)
    finally:
        tokenizer.padding_side = orig_side
    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    eos_ids = [i for i in (tokenizer.eos_token_id, eot_id) if i is not None]
    with torch.inference_mode():
        outputs = model.generate(
            **inputs,
            max_new_tokens=max_new_tokens,
            do_sample=(temperature > 0),
            temperature=temperature if temperature > 0 else None,
            pad_token_id=tokenizer.pad_token_id,
            eos_token_id=eos_ids,
        )
    in_len = inputs["input_ids"].shape[1]
    out_cpu = outputs[:, in_len:].detach().cpu()
    del inputs, outputs
    if model.device.type == "mps":
        torch.mps.synchronize()
        torch.mps.empty_cache()
    gc.collect()
    return [
        tokenizer.decode(out_cpu[i], skip_special_tokens=True).strip()
        for i in range(len(prompts))
    ]


def load_cached_generations(jsonl_path: Path) -> dict[tuple[str, str, int], dict]:
    cache: dict[tuple[str, str, int], dict] = {}
    if not jsonl_path.is_file():
        return cache
    with open(jsonl_path, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            rec = json.loads(line)
            key = (rec["heldout_drug"], rec["cell_type"], int(rec["sample_idx"]))
            cache[key] = rec
    return cache


def append_generation(jsonl_path: Path, rec: dict):
    jsonl_path.parent.mkdir(parents=True, exist_ok=True)
    with open(jsonl_path, "a", encoding="utf-8") as f:
        f.write(json.dumps(rec) + "\n")


# ── Best Practice #3 preprocessing (counts -> 14.5k PC -> CP10K -> log1p) ─


def counts_to_pb_log1p(
    counts_sub, target_sum: float = 10000.0
) -> np.ndarray:
    """Sum raw UMI counts over rows (already subset to PC genes), normalize, then log1p."""
    c_sum = np.asarray(counts_sub.sum(axis=0), dtype=np.float64).ravel()
    total = float(c_sum.sum())
    if total <= 0.0:
        return np.zeros_like(c_sum, dtype=np.float32)
    return np.log1p(c_sum * (target_sum / total)).astype(np.float32)


def sample_micro_pseudobulk_indices(
    cell_indices: np.ndarray,
    n_samples: int,
    cells_per_pb: int,
    rng: np.random.Generator,
) -> list[np.ndarray]:
    """Draw ``n_samples`` balanced non-overlapping micro-pseudobulks of size ``cells_per_pb``."""
    n_avail = len(cell_indices)
    if n_avail == 0:
        return []
    k = min(cells_per_pb, n_avail)
    perm = rng.permutation(cell_indices)
    groups: list[np.ndarray] = []
    if n_avail >= n_samples * k:
        for s in range(n_samples):
            groups.append(perm[s * k : (s + 1) * k])
    else:
        for _ in range(n_samples):
            groups.append(rng.choice(cell_indices, size=k, replace=(n_avail < k)))
    return groups


def top_genes_sentence_pc(
    expr_pc: np.ndarray, pc_gene_symbols_upper: list[str], k: int = 1000
) -> str:
    valid_idx = np.flatnonzero(expr_pc > 0)
    if len(valid_idx) == 0:
        return ""
    order = valid_idx[np.argsort(expr_pc[valid_idx])[::-1][:k]]
    return " ".join(pc_gene_symbols_upper[i] for i in order)


def build_cellgemma_prompt(
    drug_name_display: str,
    smiles: str,
    concentration: str,
    ctrl_pc: np.ndarray,
    baseline_pc: np.ndarray,
    pc_gene_symbols_upper: list[str],
    top_k: int = 1000,
) -> str:
    pert_text = (
        f"Drug name: {drug_name_display}\n"
        f"Drug SMILES: {smiles}\n"
        f"Concentration: {concentration}"
    )
    src = top_genes_sentence_pc(ctrl_pc, pc_gene_symbols_upper, k=top_k)
    mean_pred = top_genes_sentence_pc(baseline_pc, pc_gene_symbols_upper, k=top_k)
    return (
        f"{PREAMBLE}\n\n{pert_text}\n\n"
        f"Source: {src}\n\n"
        f"Mean Global prediction: {mean_pred}\n"
        "Target: "
    )


# ── Output parsing & Stage-2 decoding (single shared seen set) ───────────


def parse_residual_genes(
    text: str, pc_gene_to_idx: dict[str, int]
) -> tuple[list[str], list[str], dict[str, int]]:
    """Parse +GENE / -GENE with a single shared seen set (first occurrence wins)."""
    tokens = text.split()
    up, down = [], []
    seen_any: set[str] = set()
    seen_up_raw: set[str] = set()
    seen_dn_raw: set[str] = set()
    dup_tokens = 0
    non_pm_tokens = 0

    for t in tokens:
        if t.startswith("+"):
            g = t[1:].upper()
            if g in pc_gene_to_idx:
                seen_up_raw.add(g)
                if g not in seen_any:
                    up.append(g)
                    seen_any.add(g)
                else:
                    dup_tokens += 1
        elif t.startswith("-"):
            g = t[1:].upper()
            if g in pc_gene_to_idx:
                seen_dn_raw.add(g)
                if g not in seen_any:
                    down.append(g)
                    seen_any.add(g)
                else:
                    dup_tokens += 1
        else:
            non_pm_tokens += 1

    diag = {
        "n_words": len(tokens),
        "n_up": len(up),
        "n_down": len(down),
        "dup_tokens": dup_tokens,
        "opp_sign_raw": len(seen_up_raw & seen_dn_raw),
        "non_pm_tokens": non_pm_tokens,
        "has_ifn_up": int(any(g in up for g in IFN_MARKERS)),
        "hit_runon": int(len(tokens) >= 3500),
    }
    return up, down, diag


def reconstruct_expression_pc(
    text: str,
    pc_gene_to_idx: dict[str, int],
    baseline_pc: np.ndarray,
    decoder: ExpressionDecoder,
) -> tuple[np.ndarray, dict[str, int]]:
    """Decode Stage-1 tokens into continuous PC expression (no opposite-sign collision)."""
    up, down, diag = parse_residual_genes(text, pc_gene_to_idx)
    residual_vec = np.zeros_like(baseline_pc, dtype=np.float32)
    if up or down:
        task_oh = [0.0] * 7 + [1.0]  # Mean Global residual task (matches prompt)
        feats, base_vals, idxs = [], [], []
        for is_up, g_list in ((1.0, up), (0.0, down)):
            for rank, g in enumerate(g_list):
                idx = pc_gene_to_idx[g]
                feats.append(
                    [is_up, float(rank), float(len(up)), float(len(down))] + task_oh
                )
                base_vals.append(float(baseline_pc[idx]))
                idxs.append(idx)
        with torch.no_grad():
            deltas = decoder(
                torch.tensor(feats, dtype=torch.float32),
                torch.tensor(base_vals, dtype=torch.float32),
            )
        residual_vec[idxs] = deltas.cpu().numpy().flatten()
    pred_pc = np.clip(baseline_pc + residual_vec, 0.0, None).astype(np.float32)
    return pred_pc, diag


# ── Fold-train Mean Global prior & micro-PB Eq. M.10 Stage-2 decoder ─────


def compute_fold_train_priors_pb(
    counts_pc,
    fold_train_indices: np.ndarray,
    perturbations: np.ndarray,
    cell_types: np.ndarray,
    target_sum: float = 10000.0,
    min_cells: int = 10,
) -> tuple[np.ndarray, dict[str, np.ndarray], dict[str, np.ndarray]]:
    """Compute fold-train raw-count->PC->CP10K->log1p priors with zero leakage.

    Returns:
      - ``mean_delta_global``: equal-condition-weighted mean shift across all
        training ``(drug, cell_type)`` conditions with >= ``min_cells`` cells.
      - ``ctrl_pb_by_ct``: control pseudobulk ``log1p(CP10K)`` per cell type.
      - ``pert_mean_pb_by_ct``: equal-drug-weighted perturbed pseudobulk mean per
        cell type.
    """
    train_ctrl_idx = fold_train_indices[
        perturbations[fold_train_indices] == CONTROL_VALUE
    ]
    train_pert_idx = fold_train_indices[
        perturbations[fold_train_indices] != CONTROL_VALUE
    ]

    ctrl_pb_by_ct: dict[str, np.ndarray] = {}
    pert_mean_pb_by_ct: dict[str, np.ndarray] = {}
    all_deltas: list[np.ndarray] = []

    for ct in sorted(set(cell_types[train_ctrl_idx])):
        ct_ctrl = train_ctrl_idx[cell_types[train_ctrl_idx] == ct]
        ctrl_pb = counts_to_pb_log1p(counts_pc[ct_ctrl], target_sum=target_sum)
        ctrl_pb_by_ct[ct] = ctrl_pb

        ct_pert = train_pert_idx[cell_types[train_pert_idx] == ct]
        ct_drugs = perturbations[ct_pert]
        ct_drug_pbs: list[np.ndarray] = []
        for d in sorted(set(ct_drugs)):
            d_idx = ct_pert[ct_drugs == d]
            if len(d_idx) < min_cells:
                continue
            y_pb = counts_to_pb_log1p(counts_pc[d_idx], target_sum=target_sum)
            ct_drug_pbs.append(y_pb)
            all_deltas.append(y_pb - ctrl_pb)
        if ct_drug_pbs:
            pert_mean_pb_by_ct[ct] = np.mean(ct_drug_pbs, axis=0).astype(np.float32)
        else:
            pert_mean_pb_by_ct[ct] = ctrl_pb.copy()

    mean_delta_global = np.mean(all_deltas, axis=0).astype(np.float32)
    return mean_delta_global, ctrl_pb_by_ct, pert_mean_pb_by_ct


def train_dspin_fold_decoder(
    counts_pc,
    fold_train_indices: np.ndarray,
    perturbations: np.ndarray,
    cell_types: np.ndarray,
    mean_delta_global: np.ndarray,
    target_sum: float = 10000.0,
    cells_per_pb: int = 20,
    max_micro_pbs: int = 4,
    z_thresh: float = 2.0,
    min_abs_delta: float = 0.05,
    alpha: float = 50.0,
    epochs: int = 5,
    batch_size: int = 4096,
    lr: float = 1e-3,
    seed: int = 42,
) -> tuple[ExpressionDecoder, dict[str, float]]:
    """Train fold-specific D-SPIN Stage-2 ExpressionDecoder on micro-pseudobulks.

    Constructs matched ``k=20`` micro-pseudobulks (counts -> 14.5k PC -> CP10K -> log1p)
    strictly on ``fold_train_indices``, selects residual DEGs via baseline z-score
    (``|z| > z_thresh & |delta_res| > min_abs_delta``) so ``BatchNorm1d(13)`` statistics
    match CellGemma's official Tahoe decoder, and fits the verbatim Eq. M.9/M.10 MLP
    (asymmetric MSE loss with overprediction penalty ``alpha = 50``).
    """
    t0 = time.time()
    rng = np.random.default_rng(seed)

    train_ctrl_idx = fold_train_indices[
        perturbations[fold_train_indices] == CONTROL_VALUE
    ]
    train_pert_idx = fold_train_indices[
        perturbations[fold_train_indices] != CONTROL_VALUE
    ]

    task_oh = np.array([0.0] * 7 + [1.0], dtype=np.float32)
    feat_chunks: list[np.ndarray] = []
    base_chunks: list[np.ndarray] = []
    targ_chunks: list[np.ndarray] = []
    n_up_list: list[int] = []
    n_dn_list: list[int] = []

    for ct in sorted(set(cell_types[train_pert_idx])):
        ct_ctrl = train_ctrl_idx[cell_types[train_ctrl_idx] == ct]
        ct_pert = train_pert_idx[cell_types[train_pert_idx] == ct]
        if len(ct_ctrl) < cells_per_pb or len(ct_pert) == 0:
            continue

        n_ctrl_pool = min(40, max(8, len(ct_ctrl) // cells_per_pb))
        ctrl_groups = sample_micro_pseudobulk_indices(
            ct_ctrl, n_samples=n_ctrl_pool, cells_per_pb=cells_per_pb, rng=rng
        )
        ctrl_pbs = np.vstack(
            [counts_to_pb_log1p(counts_pc[g], target_sum=target_sum) for g in ctrl_groups]
        )
        base_pool = np.maximum(0.0, ctrl_pbs + mean_delta_global[None, :]).astype(
            np.float32
        )
        base_sd = np.std(base_pool, axis=0, ddof=1).astype(np.float32) + 1e-4

        ct_drugs = perturbations[ct_pert]
        for d in sorted(set(ct_drugs)):
            d_idx = ct_pert[ct_drugs == d]
            if len(d_idx) < 10:
                continue
            m_pb = min(max_micro_pbs, max(1, len(d_idx) // cells_per_pb))
            d_groups = sample_micro_pseudobulk_indices(
                d_idx, n_samples=m_pb, cells_per_pb=cells_per_pb, rng=rng
            )
            for g_cells in d_groups:
                y_pb = counts_to_pb_log1p(counts_pc[g_cells], target_sum=target_sum)
                b_pb = base_pool[int(rng.integers(0, len(base_pool)))]
                delta = y_pb - b_pb
                z = delta / base_sd

                up_pos = np.flatnonzero((z > z_thresh) & (delta > min_abs_delta))
                dn_pos = np.flatnonzero((z < -z_thresh) & (delta < -min_abs_delta))
                up_ord = (
                    up_pos[np.argsort(z[up_pos])[::-1]]
                    if len(up_pos) > 0
                    else np.empty(0, dtype=np.int64)
                )
                dn_ord = (
                    dn_pos[np.argsort(z[dn_pos])]
                    if len(dn_pos) > 0
                    else np.empty(0, dtype=np.int64)
                )
                n_up, n_dn = len(up_ord), len(dn_ord)
                if n_up + n_dn == 0:
                    continue
                n_up_list.append(n_up)
                n_dn_list.append(n_dn)

                for is_up_val, ord_idx in ((1.0, up_ord), (0.0, dn_ord)):
                    n_s = len(ord_idx)
                    if n_s == 0:
                        continue
                    f = np.empty((n_s, 12), dtype=np.float32)
                    f[:, 0] = is_up_val
                    f[:, 1] = np.arange(n_s, dtype=np.float32)
                    f[:, 2] = float(n_up)
                    f[:, 3] = float(n_dn)
                    f[:, 4:] = task_oh
                    feat_chunks.append(f)
                    base_chunks.append(b_pb[ord_idx])
                    targ_chunks.append(delta[ord_idx])

    X_feat = torch.from_numpy(np.concatenate(feat_chunks, axis=0))
    X_base = torch.from_numpy(np.concatenate(base_chunks, axis=0))
    Y_targ = torch.from_numpy(np.concatenate(targ_chunks, axis=0))

    torch.manual_seed(seed)
    decoder = ExpressionDecoder(input_dim=12, hidden_dims=[32, 32, 32])
    decoder.train()
    opt = torch.optim.Adam(decoder.parameters(), lr=lr)
    n_total = X_feat.shape[0]
    g_gen = torch.Generator().manual_seed(seed)

    for _ in range(epochs):
        perm = torch.randperm(n_total, generator=g_gen)
        for start in range(0, n_total, batch_size):
            b_idx = perm[start : start + batch_size]
            if len(b_idx) < 2:
                continue
            pred = decoder(X_feat[b_idx], X_base[b_idx]).squeeze(-1)
            by = Y_targ[b_idx]
            w = torch.where(torch.abs(pred) > torch.abs(by), alpha, 1.0)
            loss = (w * (pred - by) ** 2).mean()
            opt.zero_grad()
            loss.backward()
            opt.step()

    decoder.eval()
    stats = {
        "n_micro_pbs": len(n_up_list),
        "n_instances": int(n_total),
        "train_n_up_median": float(np.median(n_up_list)) if n_up_list else 0.0,
        "train_n_up_mean": float(np.mean(n_up_list)) if n_up_list else 0.0,
        "train_n_dn_median": float(np.median(n_dn_list)) if n_dn_list else 0.0,
        "train_n_dn_mean": float(np.mean(n_dn_list)) if n_dn_list else 0.0,
        "fit_seconds": round(time.time() - t0, 2),
    }
    print(
        f"    [dspin_fit] Fitted Eq.M10 MLP ({stats['n_micro_pbs']} micro-PBs, "
        f"{n_total:,} inst, med N_up={stats['train_n_up_median']:.0f}, "
        f"med N_dn={stats['train_n_dn_median']:.0f}, {stats['fit_seconds']:.1f}s)"
    )
    return decoder, stats


def pb_pc_pred_to_full_lfc(
    pred_pc_by_ct: dict[str, np.ndarray],
    ctrl_pc_by_ct: dict[str, np.ndarray],
    heldout_cts: np.ndarray,
    protein_idx: np.ndarray,
    n_genes_full: int,
    floor: float,
    cap: float,
    eps: float = 1e-6,
) -> np.ndarray:
    """Convert CellGemma PC pseudobulk log1p(CP10K) predictions to EPPT compressed LFC.

    Uses CellGemma's own matching ``ctrl_pc_by_ct`` in numerator/denominator so
    there is zero log1p-order scale offset (and no_change yields exact 0.0 LFC).
    """
    n_cells = len(heldout_cts)
    full_lfc = np.zeros((n_cells, n_genes_full), dtype=np.float32)
    for ct, pred_pc in pred_pc_by_ct.items():
        mask = heldout_cts == ct
        if not np.any(mask):
            continue
        p = np.clip(pred_pc.astype(np.float64), 0.0, None)
        c = np.clip(ctrl_pc_by_ct[ct].astype(np.float64), 0.0, None)
        raw_lfc = np.log2((p + eps) / (c + eps))
        comp_lfc = compress_lfc_tail(raw_lfc, c, p, floor=floor, cap=cap).astype(
            np.float32
        )
        full_lfc[np.ix_(mask, protein_idx)] = comp_lfc[None, :]
    return full_lfc


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h5ad", type=Path, default=DSPIN_H5AD)
    parser.add_argument("--lodo-dir", type=Path, default=DSPIN_LODO_DIR)
    parser.add_argument("--lfc-params", type=Path, default=DSPIN_LFC_PARAMS_JSON)
    parser.add_argument("--split-json", type=Path, default=DSPIN_SPLIT_JSON)
    parser.add_argument("--smiles-json", type=Path, default=DSPIN_SMILES_JSON)
    parser.add_argument("--signif-csv", type=Path, default=DSPIN_SIGNIF_CSV)
    parser.add_argument("--vocab-json", type=Path, default=DEFAULT_CG_VOCAB_JSON)
    parser.add_argument("--deg-cache", type=Path, default=DEFAULT_DEG_CACHE)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--n-samples", type=int, default=4)
    parser.add_argument("--cells-per-pb", type=int, default=20)
    parser.add_argument("--gen-batch-size", type=int, default=16)
    parser.add_argument("--temperature", type=float, default=0.7)
    parser.add_argument("--max-new-tokens", type=int, default=8192)
    parser.add_argument("--concentration", default="10 uM")
    parser.add_argument("--n-hvgs", type=int, default=2000)
    parser.add_argument("--decoder-alpha", type=float, default=50.0)
    parser.add_argument("--decoder-epochs", type=int, default=5)
    parser.add_argument("--z-thresh", type=float, default=2.0)
    parser.add_argument("--min-abs-delta", type=float, default=0.05)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument(
        "--device", choices=["auto", "cuda", "mps", "cpu"], default="auto"
    )
    parser.add_argument("--max-folds", type=int, default=0)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--redecode-only", action="store_true")
    return parser.parse_args()


def resolve_device(req: str) -> torch.device:
    if req != "auto":
        return torch.device(req)
    if torch.cuda.is_available():
        return torch.device("cuda")
    if torch.backends.mps.is_available():
        return torch.device("mps")
    return torch.device("cpu")


def main():
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    device = resolve_device(args.device)
    print(
        f"Device: {device} | n_samples={args.n_samples} | "
        f"cells_per_pb={args.cells_per_pb} | gen_batch_size={args.gen_batch_size}"
    )

    jsonl_path = args.output_dir / "cellgemma_dspin_generations.jsonl"
    metrics_csv = args.output_dir / "cellgemma_dspin_33fold_3suite_metrics.csv"
    diag_csv = args.output_dir / "cellgemma_dspin_generation_diagnostics.csv"

    lfc_floor, lfc_cap = load_lfc_params(args.lfc_params)
    print(f"D-SPIN LFC params: floor={lfc_floor:.6f}, cap={lfc_cap:.4f}")

    with open(args.split_json, encoding="utf-8") as f:
        split_drugs = json.load(f)
    if "drugs" in split_drugs:
        all_drugs = [str(d).strip() for d in split_drugs["drugs"]]
    else:
        all_drugs = sorted(
            set(split_drugs.get("train", []))
            | set(split_drugs.get("val", []))
            | set(split_drugs.get("test", []))
        )
    sig_df = pd.read_csv(args.signif_csv)
    d_col = "heldout_drug" if "heldout_drug" in sig_df.columns else "fold"
    target_drugs = sorted(
        {
            REPORT_TO_DATASET_DRUG.get(str(d).strip(), str(d).strip())
            for d in sig_df[d_col].dropna().unique()
        }
    )
    folds = discover_dspin_folds(args.lodo_dir, all_drugs)
    target_drugs = [d for d in target_drugs if d in folds]
    if args.max_folds > 0:
        target_drugs = target_drugs[: args.max_folds]
    print(f"Evaluating {len(target_drugs)} D-SPIN LODO folds.")

    with open(args.smiles_json, encoding="utf-8") as f:
        smiles_map = json.load(f)

    protein_vocab = load_cellgemma_protein_vocab(args.vocab_json)
    deg_cache = load_wilcoxon_deg_cache(args.deg_cache)

    print(f"Loading D-SPIN h5ad: {args.h5ad}")
    adata = sc.read_h5ad(str(args.h5ad))
    if "counts" not in adata.layers:
        raise KeyError("Expected raw integer UMI counts in adata.layers['counts']")

    protein_mask = get_protein_mask(adata, protein_vocab)
    protein_idx = np.flatnonzero(protein_mask)
    n_genes_full = adata.n_vars
    gene_symbols_upper = [str(g).upper() for g in adata.var["gene_name"]]
    pc_gene_symbols_upper = [gene_symbols_upper[i] for i in protein_idx]
    pc_gene_to_idx = {g: i for i, g in enumerate(pc_gene_symbols_upper)}
    print(f"Matched protein-coding genes: {len(protein_idx):,} / {n_genes_full:,}")

    counts_pc = adata.layers["counts"][:, protein_idx]
    if sparse.issparse(counts_pc):
        counts_pc = counts_pc.tocsr()
    perturbations = adata.obs[CONDITION_COL].astype(str).to_numpy(dtype=str)
    cell_types = adata.obs[CELLTYPE_COL].astype(str).to_numpy(dtype=str)

    gen_cache = load_cached_generations(jsonl_path) if args.resume else {}
    print(f"Loaded {len(gen_cache)} cached generations from {jsonl_path.name}")

    # ── Phase 1: Prepare micro-pseudobulks & run batched Stage-1 LLM generation ──
    fold_context: dict[str, dict] = {}
    pending_jobs: list[dict] = []

    for f_idx, heldout_drug in enumerate(target_drugs):
        assignments_path = folds[heldout_drug]
        fold_train_idx, heldout_idx = read_dspin_fold_indices(
            assignments_path, perturbations, cell_types, heldout_drug, all_drugs
        )
        train_ctrl_idx = fold_train_idx[perturbations[fold_train_idx] == CONTROL_VALUE]
        heldout_cts = cell_types[heldout_idx]
        present_cts = sorted(set(heldout_cts))

        mean_delta_global, ctrl_pb_by_ct, _ = compute_fold_train_priors_pb(
            counts_pc=counts_pc,
            fold_train_indices=fold_train_idx,
            perturbations=perturbations,
            cell_types=cell_types,
        )

        prompt_drug_name = PROMPT_DRUG_NAME_FIXES.get(heldout_drug, heldout_drug)
        smiles = smiles_map[heldout_drug]
        micro_ctrls_by_ct: dict[str, list[np.ndarray]] = {}
        micro_bases_by_ct: dict[str, list[np.ndarray]] = {}
        true_pb_by_ct: dict[str, np.ndarray] = {}
        counts_by_ct: dict[str, int] = {}

        for ct_idx, ct in enumerate(present_cts):
            ct_ctrl = train_ctrl_idx[cell_types[train_ctrl_idx] == ct]
            ct_held = heldout_idx[heldout_cts == ct]
            true_pb_by_ct[ct] = counts_to_pb_log1p(counts_pc[ct_held])
            counts_by_ct[ct] = int(len(ct_held))

            rng_ct = np.random.default_rng(args.seed + f_idx * 1000 + ct_idx * 100)
            micro_groups = sample_micro_pseudobulk_indices(
                ct_ctrl,
                n_samples=args.n_samples,
                cells_per_pb=args.cells_per_pb,
                rng=rng_ct,
            )
            micro_ctrls_by_ct[ct] = []
            micro_bases_by_ct[ct] = []
            for s_idx, grp in enumerate(micro_groups):
                c_pb = counts_to_pb_log1p(counts_pc[grp])
                b_pb = np.maximum(0.0, c_pb + mean_delta_global).astype(np.float32)
                micro_ctrls_by_ct[ct].append(c_pb)
                micro_bases_by_ct[ct].append(b_pb)

                key = (heldout_drug, ct, s_idx)
                if key not in gen_cache:
                    prompt = build_cellgemma_prompt(
                        drug_name_display=prompt_drug_name,
                        smiles=smiles,
                        concentration=args.concentration,
                        ctrl_pc=c_pb,
                        baseline_pc=b_pb,
                        pc_gene_symbols_upper=pc_gene_symbols_upper,
                    )
                    pending_jobs.append(
                        {
                            "heldout_drug": heldout_drug,
                            "prompt_drug_name": prompt_drug_name,
                            "cell_type": ct,
                            "sample_idx": s_idx,
                            "smiles": smiles,
                            "prompt": prompt,
                            "seed": args.seed + f_idx * 1000 + ct_idx * 100 + s_idx,
                        }
                    )

        fold_context[heldout_drug] = {
            "f_idx": f_idx,
            "fold_train_idx": fold_train_idx,
            "heldout_idx": heldout_idx,
            "heldout_cts": heldout_cts,
            "present_cts": present_cts,
            "mean_delta_global": mean_delta_global,
            "ctrl_pb_by_ct": ctrl_pb_by_ct,
            "micro_ctrls_by_ct": micro_ctrls_by_ct,
            "micro_bases_by_ct": micro_bases_by_ct,
            "true_pb_by_ct": true_pb_by_ct,
            "counts_by_ct": counts_by_ct,
        }

    print(
        f"Pending Stage-1 LLM generations: {len(pending_jobs)} "
        f"(batch_size={args.gen_batch_size})"
    )

    if pending_jobs:
        if args.redecode_only:
            raise RuntimeError(
                f"{len(pending_jobs)} missing generations under --redecode-only"
            )
        tokenizer, llm = load_cellgemma_model(device)
        t_all = time.time()
        bsz = max(1, args.gen_batch_size)
        for b_start in range(0, len(pending_jobs), bsz):
            batch = pending_jobs[b_start : b_start + bsz]
            b_t0 = time.time()
            texts = generate_cellgemma_batch(
                tokenizer=tokenizer,
                model=llm,
                prompts=[j["prompt"] for j in batch],
                temperature=args.temperature,
                max_new_tokens=args.max_new_tokens,
                seed=batch[0]["seed"],
            )
            b_elapsed = time.time() - b_t0
            per_item = round(b_elapsed / len(batch), 2)
            for job, text in zip(batch, texts):
                _, _, d_info = parse_residual_genes(text, pc_gene_to_idx)
                rec = {
                    "heldout_drug": job["heldout_drug"],
                    "prompt_drug_name": job["prompt_drug_name"],
                    "cell_type": job["cell_type"],
                    "sample_idx": job["sample_idx"],
                    "smiles": job["smiles"],
                    "concentration": args.concentration,
                    "temperature": args.temperature,
                    "max_new_tokens": args.max_new_tokens,
                    "cells_per_pb": args.cells_per_pb,
                    "seed": job["seed"],
                    "gen_seconds": per_item,
                    "batch_seconds": round(b_elapsed, 2),
                    "text": text,
                    **d_info,
                }
                append_generation(jsonl_path, rec)
                gen_cache[(job["heldout_drug"], job["cell_type"], job["sample_idx"])] = rec

            done = b_start + len(batch)
            rate = (time.time() - t_all) / done
            eta_min = rate * (len(pending_jobs) - done) / 60.0
            med_words = int(np.median([len(t.split()) for t in texts]))
            runons = sum(len(t.split()) >= 3500 for t in texts)
            print(
                f"  [Gen {done:3d}/{len(pending_jobs)}] batch={b_elapsed:.1f}s "
                f"({per_item:.1f}s/prompt) | med_words={med_words} | "
                f"runons={runons}/{len(batch)} | ETA={eta_min:.1f}m",
                flush=True,
            )
            del texts
            gc.collect()
            if device.type == "mps":
                torch.mps.empty_cache()

        del llm, tokenizer
        gc.collect()
        if device.type == "mps":
            torch.mps.empty_cache()

    # ── Phase 2: Stage-2 decoding + 3-Suite scoring across all folds ──
    print("\n=== Phase 2: Stage-2 Decoding & 3-Suite Evaluation ===")
    tahoe_decoder = load_local_pretrained_decoder("tahoe")

    metric_rows: list[dict] = []
    diag_rows: list[dict] = []

    for heldout_drug in target_drugs:
        ctx = fold_context[heldout_drug]
        f_idx = ctx["f_idx"]
        fold_train_idx = ctx["fold_train_idx"]
        heldout_idx = ctx["heldout_idx"]
        heldout_cts = ctx["heldout_cts"]
        present_cts = ctx["present_cts"]
        mean_delta_global = ctx["mean_delta_global"]
        ctrl_pb_by_ct = ctx["ctrl_pb_by_ct"]
        micro_ctrls_by_ct = ctx["micro_ctrls_by_ct"]
        micro_bases_by_ct = ctx["micro_bases_by_ct"]
        true_pb_by_ct = ctx["true_pb_by_ct"]
        counts_by_ct = ctx["counts_by_ct"]

        print(f"\n[{f_idx + 1}/{len(target_drugs)}] Scoring {heldout_drug}...")

        train_control_indices = fold_train_idx[
            perturbations[fold_train_idx] == CONTROL_VALUE
        ]
        eval_indices = np.concatenate([train_control_indices, heldout_idx])
        n_ctrl = len(train_control_indices)
        eval_split_masks = {
            "train": np.arange(len(eval_indices)) < n_ctrl,
            "heldout": np.arange(len(eval_indices)) >= n_ctrl,
        }
        heldout_targets, ctrl_ref = compute_split_lfc_targets(
            adata=adata[eval_indices].copy(),
            condition_col=CONDITION_COL,
            control_value=CONTROL_VALUE,
            perturbed_value=[heldout_drug],
            sample_col=SAMPLE_COL,
            celltype_col=CELLTYPE_COL,
            split_masks=eval_split_masks,
            return_control=True,
            floor=lfc_floor,
            cap=lfc_cap,
        )
        test_y_full = heldout_targets[n_ctrl:].numpy()
        hvg_idx = select_fold_hvgs(
            adata,
            fold_train_idx,
            args.n_hvgs,
            ctrl_ref=ctrl_ref,
            lfc_floor=lfc_floor,
        )
        test_y_hvg = test_y_full[:, hvg_idx]

        dspin_fit_dec, fit_stats = train_dspin_fold_decoder(
            counts_pc=counts_pc,
            fold_train_indices=fold_train_idx,
            perturbations=perturbations,
            cell_types=cell_types,
            mean_delta_global=mean_delta_global,
            cells_per_pb=args.cells_per_pb,
            z_thresh=args.z_thresh,
            min_abs_delta=args.min_abs_delta,
            alpha=args.decoder_alpha,
            epochs=args.decoder_epochs,
            seed=args.seed + f_idx,
        )

        def _pc_dict_to_full(d_pc: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
            out = {}
            for ct, v in d_pc.items():
                full = np.zeros(n_genes_full, dtype=np.float32)
                full[protein_idx] = v
                out[ct] = full
            return out

        true_full_pb = _pc_dict_to_full(true_pb_by_ct)
        ctrl_full_pb = _pc_dict_to_full(ctrl_pb_by_ct)

        def _append_method(
            method_name: str,
            preds_full_lfc: np.ndarray,
            pred_pc_by_ct: dict[str, np.ndarray] | None,
            is_no_change: bool = False,
            extra: dict | None = None,
        ):
            s1 = evaluate_suite1_sota_hvg(
                preds_hvg=preds_full_lfc[:, hvg_idx],
                true_hvg=test_y_hvg,
                is_no_change=is_no_change,
            )
            s2 = evaluate_suite2_eppt_full_lfc(
                preds_full=preds_full_lfc,
                true_full=test_y_full,
                heldout_cts=heldout_cts,
                protein_mask=protein_mask,
                thresh=1.0,
            )
            s3 = (
                evaluate_suite3_cellgemma_celleval(
                    heldout_drug=heldout_drug,
                    pred_by_ct=_pc_dict_to_full(pred_pc_by_ct),
                    true_by_ct=true_full_pb,
                    ctrl_by_ct=ctrl_full_pb,
                    cell_counts_by_ct=counts_by_ct,
                    protein_mask=protein_mask,
                    deg_cache=deg_cache,
                )
                if pred_pc_by_ct is not None
                else {}
            )
            row = {
                "dataset": "dspin",
                "heldout_drug": heldout_drug,
                "method": method_name,
                "n_cells": int(len(heldout_idx)),
                "n_genes_hvg": int(len(hvg_idx)),
                **s1,
                **s2,
                **s3,
            }
            if extra:
                row.update(extra)
            metric_rows.append(row)

        # Decode both Stage-2 decoders across all n_samples micro-pseudobulks
        for dname, dec in (("dspin_fit", dspin_fit_dec), ("tahoe", tahoe_decoder)):
            pred_pc_by_ct: dict[str, np.ndarray] = {}
            up_list, dn_list = [], []
            for ct in present_cts:
                delta_samples = []
                for s_idx in range(args.n_samples):
                    rec = gen_cache[(heldout_drug, ct, s_idx)]
                    pred_s, diag = reconstruct_expression_pc(
                        text=rec["text"],
                        pc_gene_to_idx=pc_gene_to_idx,
                        baseline_pc=micro_bases_by_ct[ct][s_idx],
                        decoder=dec,
                    )
                    delta_samples.append(pred_s - micro_ctrls_by_ct[ct][s_idx])
                    up_list.append(diag["n_up"])
                    dn_list.append(diag["n_down"])
                    if dname == "dspin_fit":
                        diag_rows.append(
                            {
                                "heldout_drug": heldout_drug,
                                "cell_type": ct,
                                "sample_idx": s_idx,
                                **diag,
                            }
                        )
                mean_delta_pred = np.mean(delta_samples, axis=0).astype(np.float32)
                pred_pc_by_ct[ct] = np.clip(
                    ctrl_pb_by_ct[ct] + mean_delta_pred, 0.0, None
                ).astype(np.float32)

            cg_lfc_full = pb_pc_pred_to_full_lfc(
                pred_pc_by_ct=pred_pc_by_ct,
                ctrl_pc_by_ct=ctrl_pb_by_ct,
                heldout_cts=heldout_cts,
                protein_idx=protein_idx,
                n_genes_full=n_genes_full,
                floor=lfc_floor,
                cap=lfc_cap,
            )
            _append_method(
                f"cellgemma_{dname}",
                cg_lfc_full,
                pred_pc_by_ct,
                extra={
                    "mean_up_tokens": float(np.mean(up_list)),
                    "mean_down_tokens": float(np.mean(dn_list)),
                    "train_n_up_median": (
                        fit_stats["train_n_up_median"] if dname == "dspin_fit" else np.nan
                    ),
                    "train_n_dn_median": (
                        fit_stats["train_n_dn_median"] if dname == "dspin_fit" else np.nan
                    ),
                },
            )

        # 1) mean_shift_expr: CellGemma's exact Mean Global prior (residual = 0)
        mg_pc_by_ct = {
            ct: np.clip(ctrl_pb_by_ct[ct] + mean_delta_global, 0.0, None).astype(np.float32)
            for ct in present_cts
        }
        _append_method(
            "mean_shift_expr",
            pb_pc_pred_to_full_lfc(
                mg_pc_by_ct, ctrl_pb_by_ct, heldout_cts, protein_idx, n_genes_full, lfc_floor, lfc_cap
            ),
            mg_pc_by_ct,
        )

        # 2) no_change in native PB space
        _append_method(
            "no_change",
            np.zeros((len(heldout_idx), n_genes_full), dtype=np.float32),
            ctrl_pb_by_ct,
            is_no_change=True,
        )

        # 3) context_mean (exact fold-train mean compressed LFC across all 21,145 genes)
        train_drugs_present = sorted(
            {d for d in perturbations[fold_train_idx] if d != CONTROL_VALUE}
        )
        train_y_full = compute_split_lfc_targets(
            adata=adata[fold_train_idx].copy(),
            condition_col=CONDITION_COL,
            control_value=CONTROL_VALUE,
            perturbed_value=train_drugs_present,
            sample_col=SAMPLE_COL,
            celltype_col=CELLTYPE_COL,
            split_masks={"train": np.ones(len(fold_train_idx), dtype=bool)},
            floor=lfc_floor,
            cap=lfc_cap,
        ).numpy()
        cm_pred_full = np.broadcast_to(
            train_y_full.mean(axis=0, keepdims=True), test_y_full.shape
        ).copy()
        _append_method("context_mean", cm_pred_full, None)

        del heldout_targets, test_y_full, train_y_full
        gc.collect()

    df_out = pd.DataFrame(metric_rows)
    df_out.to_csv(metrics_csv, index=False, encoding="utf-8-sig")
    pd.DataFrame(diag_rows).to_csv(diag_csv, index=False, encoding="utf-8-sig")

    print(f"\nSaved {len(df_out)} metric rows to {metrics_csv}")
    print(f"Saved {len(diag_rows)} generation diagnostic rows to {diag_csv}")


if __name__ == "__main__":
    main()
