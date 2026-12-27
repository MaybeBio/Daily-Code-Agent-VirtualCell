"""Exact prompt formatting, token parsing, and Stage-2 ExpressionDecoder for CellGemma.

Matches `google/cellgemma-e4b` (Apache 2.0) verbatim:
- Fixed instruction preamble (must not be reworded).
- Gemma 4 turn wrapper with `add_special_tokens=False`.
- Ranked top-1,000 expressed genes for `Source:` and `Mean Global prediction:`.
- Residual `+GENE` / `-GENE` token parsing and 12-D Stage-2 MLP feature encoding.
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np

if TYPE_CHECKING:
    import torch

DEFAULT_MODEL_ID = "google/cellgemma-e4b"

# Word-for-word preamble from google/cellgemma-e4b model card. Do not alter.
PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)

# Native library-size normalization targets (sum of expm1 across decoder gene universe).
# `tahoe` (1543.0) and `k562` (12142.0) match google/cellgemma-e4b/controls_sample.json exactly.
DECODER_TARGET_SUMS: dict[str, float] = {
    "tahoe": 1543.0,
    "k562": 12142.0,
    "jurkat": 10000.0,
    "hepg2": 10000.0,
    "rpe1": 10000.0,
    "parse": 10000.0,
    "dong": 10000.0,
    "sciplex": 10000.0,
    "emeraldbay": 10000.0,
    "l1000": 10000.0,
    "norman": 10000.0,
    "tisch": 10000.0,
    "vcc": 10000.0,
}

_SAFE_DRUG_NAME_RE = re.compile(r"[^A-Za-z0-9 \-()_/+.]")
_SMILES_CHAR_RE = re.compile(r"^[A-Za-z0-9@+\-\[\]\(\)=#$%/\\.,:~*]{1,2000}$")


def canonicalize_smiles(smiles: str, strip_salts: bool = True) -> str:
    """Validate and canonicalize a SMILES string, optionally keeping the largest organic fragment."""
    cleaned = smiles.strip()
    if not cleaned or not _SMILES_CHAR_RE.match(cleaned):
        raise ValueError(f"Invalid SMILES characters or empty string: {smiles!r}")

    try:
        from rdkit import Chem

        mol = Chem.MolFromSmiles(cleaned)
        if mol is not None and mol.GetNumAtoms() > 0:
            if strip_salts:
                frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
                if len(frags) > 1:
                    mol = max(
                        frags,
                        key=lambda m: (
                            sum(1 for a in m.GetAtoms() if a.GetAtomicNum() == 6),
                            m.GetNumHeavyAtoms(),
                        ),
                    )
            return str(Chem.MolToSmiles(mol, canonical=True))
    except ImportError:
        pass

    if strip_salts and "." in cleaned:
        fragments = [frag.strip() for frag in cleaned.split(".") if frag.strip()]
        cleaned = max(fragments, key=lambda f: (f.count("C") + f.count("c"), len(f)))
    return cleaned


def normalize_to_log1p(
    raw_counts: dict[str, float],
    genes: list[str],
    target_sum: float = 10000.0,
) -> np.ndarray:
    """Subset to decoder gene universe, library-size normalize to `target_sum`, and apply log1p."""
    upper_counts: dict[str, float] = {}
    for sym, val in raw_counts.items():
        if val > 0:
            key = sym.strip().upper()
            upper_counts[key] = upper_counts.get(key, 0.0) + float(val)

    vec = np.array([upper_counts.get(g.upper(), 0.0) for g in genes], dtype=np.float64)
    total = float(vec.sum())
    if total > 0.0 and target_sum > 0.0:
        vec = vec * (target_sum / total)
    return np.log1p(vec).astype(np.float32)


def compute_mean_baseline(
    ctrl_expr: np.ndarray,
    genes: list[str],
    mean_deltas: dict[str, float],
) -> np.ndarray:
    """Compute the dataset mean-shift baseline `max(0, ctrl_expr + mean_delta_global)`."""
    upper_deltas = {k.upper(): float(v) for k, v in mean_deltas.items()}
    mean_vec = np.array([upper_deltas.get(g.upper(), 0.0) for g in genes], dtype=np.float32)
    result: np.ndarray = np.maximum(0.0, ctrl_expr.astype(np.float32) + mean_vec).astype(np.float32)
    return result


def format_top_genes(vec: np.ndarray, genes: list[str], k: int = 1000) -> str:
    """Format the top-k expressed genes (> 0), highest expression first, as a space-separated sentence."""
    order = np.argsort(vec, kind="mergesort")[::-1]
    ranked = [genes[int(i)].upper() for i in order if vec[int(i)] > 0.0][:k]
    return " ".join(ranked)


def format_drug_perturbation(
    drug_name: str,
    smiles: str,
    concentration_um: float = 1.0,
    strip_salts: bool = True,
) -> str:
    """Format small-molecule perturbation block matching CellGemma's training template."""
    safe_name = _SAFE_DRUG_NAME_RE.sub("", drug_name or "Compound")[:80].strip() or "Compound"
    canon = canonicalize_smiles(smiles, strip_salts=strip_salts)
    conc_str = f"{concentration_um:g}"
    return f"Drug name: {safe_name}\nDrug SMILES: {canon}\nConcentration: {conc_str} uM"


def format_crispr_perturbation(gene: str, kg_sentence: str) -> str:
    """Format single-gene CRISPR knockdown block using CellGemma's KG sentence."""
    sent = kg_sentence.strip()
    if not sent:
        raise ValueError(f"Empty KG sentence for gene knockdown {gene!r}")
    return f"Gene knockdown: {sent}"


def format_cytokine_perturbation(gene: str, kg_sentence: str) -> str:
    """Format cytokine perturbation block as `<GENE> <kg_sentence>`."""
    sym = gene.strip().upper()
    sent = kg_sentence.strip()
    if not sym or not sent:
        raise ValueError(f"Gene and KG sentence required for cytokine {gene!r}")
    if sent.upper().startswith(sym + " ") or sent.upper().startswith(sym + "\n"):
        return sent
    return f"{sym} {sent}"


def build_prompt(
    perturbation_text: str,
    genes: list[str],
    ctrl_expr: np.ndarray,
    baseline: np.ndarray,
    top_k: int = 1000,
) -> str:
    """Build the exact inner prompt expected by CellGemma."""
    source_sent = format_top_genes(ctrl_expr, genes, k=top_k)
    mean_sent = format_top_genes(baseline, genes, k=top_k)
    return (
        f"{PREAMBLE}\n\n{perturbation_text.strip()}\n\n"
        f"Source: {source_sent}\n\n"
        f"Mean Global prediction: {mean_sent}\n"
        "Target: "
    )


def wrap_gemma4_turn(prompt: str) -> str:
    """Wrap inner prompt in Gemma 4 turn tokens (tokenize with `add_special_tokens=False`)."""
    return f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n"


def parse_residual_tokens(
    text: str,
    gene_to_idx: dict[str, int],
) -> tuple[list[str], list[str]]:
    """Split Stage-1 output into deduplicated upregulated (`+GENE`) and downregulated (`-GENE`) lists."""
    up: list[str] = []
    down: list[str] = []
    seen: set[str] = set()
    for tok in text.split():
        if len(tok) < 2 or tok[0] not in ("+", "-"):
            continue
        sym = tok[1:].upper()
        if sym in gene_to_idx and sym not in seen:
            seen.add(sym)
            if tok[0] == "+":
                up.append(sym)
            else:
                down.append(sym)
    return up, down


def classify_sign_collapse(text: str) -> dict[str, Any]:
    """Detect Stage-1 sign-pattern collapse (`+`-only or terminal `+ +` / `- -` tails).

    Classifies a Stage-1 prediction string into one of:
    - ``"none"``: balanced alternating tokens without a terminal single-sign tail
    - ``"pure_plus"``: ``n_down == 0`` and ``n_up > 0`` (only ``+`` genes emitted)
    - ``"pure_minus"``: ``n_up == 0`` and ``n_down > 0``
    - ``"midway_plus_tail"``: ``n_down > 0``, hits a ``+ +`` break with no ``-`` afterward
    - ``"midway_minus_tail"``: ``n_up > 0``, hits a ``- -`` break with no ``+`` afterward
    - ``"empty"``: no valid signed tokens found
    """
    signed = [tok for tok in text.split() if len(tok) >= 2 and tok[0] in ("+", "-")]
    n_up_raw = sum(1 for t in signed if t[0] == "+")
    n_down_raw = len(signed) - n_up_raw

    if not signed:
        return {
            "sign_collapse_kind": "empty",
            "has_sign_collapse": True,
            "first_break_word_idx": 0,
            "n_up_tokens": 0,
            "n_down_tokens": 0,
        }
    if n_down_raw == 0:
        return {
            "sign_collapse_kind": "pure_plus",
            "has_sign_collapse": True,
            "first_break_word_idx": 0,
            "n_up_tokens": n_up_raw,
            "n_down_tokens": 0,
        }
    if n_up_raw == 0:
        return {
            "sign_collapse_kind": "pure_minus",
            "has_sign_collapse": True,
            "first_break_word_idx": 0,
            "n_up_tokens": 0,
            "n_down_tokens": n_down_raw,
        }

    for i in range(len(signed) - 1):
        if signed[i][0] == "+" and signed[i + 1][0] == "+":
            if not any(t[0] == "-" for t in signed[i + 2 :]):
                return {
                    "sign_collapse_kind": "midway_plus_tail",
                    "has_sign_collapse": True,
                    "first_break_word_idx": i,
                    "n_up_tokens": n_up_raw,
                    "n_down_tokens": n_down_raw,
                }
            break

    for i in range(len(signed) - 1):
        if signed[i][0] == "-" and signed[i + 1][0] == "-":
            if not any(t[0] == "+" for t in signed[i + 2 :]):
                return {
                    "sign_collapse_kind": "midway_minus_tail",
                    "has_sign_collapse": True,
                    "first_break_word_idx": i,
                    "n_up_tokens": n_up_raw,
                    "n_down_tokens": n_down_raw,
                }
            break

    return {
        "sign_collapse_kind": "none",
        "has_sign_collapse": False,
        "first_break_word_idx": None,
        "n_up_tokens": n_up_raw,
        "n_down_tokens": n_down_raw,
    }


def build_decoder_features(
    up: list[str],
    down: list[str],
    gene_to_idx: dict[str, int],
    baseline: np.ndarray,
    is_truncated: bool = False,
) -> tuple[np.ndarray, np.ndarray, list[int]]:
    """Construct exact 12-D Stage-2 ExpressionDecoder input matrix, baseline values, and gene indices."""
    task_oh = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0]  # mean_global residual task
    eff_up = float(max(len(up), 550) if is_truncated else len(up))
    eff_dn = float(max(len(down), 550) if is_truncated else len(down))

    feats: list[list[float]] = []
    ctrl_vals: list[float] = []
    idxs: list[int] = []
    for is_up, gene_list in ((1.0, up), (0.0, down)):
        for rank, gene in enumerate(gene_list):
            idx = gene_to_idx[gene]
            feats.append([is_up, float(rank), eff_up, eff_dn, *task_oh])
            ctrl_vals.append(float(baseline[idx]))
            idxs.append(idx)

    if not feats:
        return (
            np.zeros((0, 12), dtype=np.float32),
            np.zeros((0,), dtype=np.float32),
            [],
        )
    return (
        np.asarray(feats, dtype=np.float32),
        np.asarray(ctrl_vals, dtype=np.float32),
        idxs,
    )


def create_expression_decoder(
    input_dim: int,
    hidden_dims: list[int],
    max_exp_arg: float = 88.0,
) -> torch.nn.Module:
    """Instantiate the exact PyTorch Stage-2 ExpressionDecoder architecture."""
    import torch
    from torch import nn

    class ExpressionDecoder(nn.Module):
        """MLP decoder predicting continuous residual expression change relative to baseline."""

        def __init__(self) -> None:
            super().__init__()
            self.input_dim = input_dim
            self.max_exp_arg = max_exp_arg
            self.bn0 = nn.BatchNorm1d(input_dim + 1)
            layers: list[nn.Module] = [self.bn0]
            dim = input_dim + 1
            for hidden in hidden_dims:
                layers.extend([nn.Linear(dim, hidden), nn.ReLU()])
                dim = hidden
            self.mlp = nn.Sequential(*layers, nn.Linear(dim, 1))

        def forward(
            self,
            features: torch.Tensor,
            control_expression: torch.Tensor,
        ) -> torch.Tensor:
            eps = 1e-6
            ctrl = control_expression.view(-1, 1)
            x = self.mlp(torch.cat([features, ctrl], dim=1))
            ctrl_safe = ctrl - torch.where(x >= 0, eps, -eps)
            exp_term = (x / ctrl_safe).clamp(max=self.max_exp_arg)
            neg_delta = ctrl_safe * (torch.exp(exp_term) - 1.0)
            return torch.where(x > 0, x, neg_delta) + eps

    return ExpressionDecoder()


def load_hf_json(filename: str, model_id: str = DEFAULT_MODEL_ID, token: str | None = None) -> Any:
    """Download and parse a JSON file from the CellGemma Hugging Face repository."""
    from huggingface_hub import hf_hub_download

    path = Path(hf_hub_download(model_id, filename, token=token))
    return json.loads(path.read_text(encoding="utf-8"))


def load_decoder_assets(
    dataset: str,
    model_id: str = DEFAULT_MODEL_ID,
    token: str | None = None,
) -> tuple[torch.nn.Module, dict[str, float], list[str]]:
    """Load a dataset-specific ExpressionDecoder, its mean_delta_global map, and sorted gene universe."""
    import safetensors.torch
    from huggingface_hub import hf_hub_download

    cfg = load_hf_json(f"decoders/{dataset}/config.json", model_id=model_id, token=token)
    decoder = create_expression_decoder(int(cfg["input_dim"]), [int(h) for h in cfg["hidden_dims"]])
    weights_path = hf_hub_download(
        model_id,
        f"decoders/{dataset}/model.safetensors",
        token=token,
    )
    state_dict = safetensors.torch.load_file(weights_path)
    decoder.load_state_dict(state_dict)
    decoder.eval()

    raw_deltas: dict[str, float] = load_hf_json(
        f"decoders/{dataset}/mean_delta_global.json",
        model_id=model_id,
        token=token,
    )
    mean_deltas = {k.upper(): float(v) for k, v in raw_deltas.items()}
    genes = list(mean_deltas.keys())
    return decoder, mean_deltas, genes


def reconstruct_expression(
    raw_text: str,
    genes: list[str],
    ctrl_expr: np.ndarray,
    baseline: np.ndarray,
    decoder: torch.nn.Module,
    is_truncated: bool = False,
) -> tuple[list[str], list[str], np.ndarray, np.ndarray, np.ndarray]:
    """Reconstruct `(up, down, residual_vec, predicted_expr, predicted_lfc)` via Stage-2 decoder."""
    import torch

    gene_to_idx = {g.upper(): i for i, g in enumerate(genes)}
    up, down = parse_residual_tokens(raw_text, gene_to_idx)
    feats, ctrl_vals, idxs = build_decoder_features(
        up=up,
        down=down,
        gene_to_idx=gene_to_idx,
        baseline=baseline,
        is_truncated=is_truncated,
    )

    residual_vec = np.zeros_like(baseline, dtype=np.float32)
    if idxs:
        with torch.no_grad():
            deltas = decoder(
                torch.from_numpy(feats),
                torch.from_numpy(ctrl_vals),
            )
        residual_vec[idxs] = deltas.detach().cpu().numpy().reshape(-1).astype(np.float32)

    predicted_expr = np.maximum(0.0, baseline.astype(np.float32) + residual_vec).astype(np.float32)
    predicted_lfc = (predicted_expr - ctrl_expr.astype(np.float32)).astype(np.float32)
    return up, down, residual_vec, predicted_expr, predicted_lfc
