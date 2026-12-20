#!/usr/bin/env python3
"""Stage 1 zero-shot single-cell perturbation modeling with CellGemma (google/cellgemma-e4b).

Evaluates the transcriptional response of 2.0 uM Dp44mT against six virtual genetic
perturbation anchors (TFEB and PPARG activation; FLCN, NR3C1, MTOR, and KEAP1 knockdown),
the catalytic mTOR inhibitor Torin-1 (0.5 uM), and cross-single-cell baseline controls
(Dp44mT 2.0 uM on Tahoe-100M Cell #58 vs. Cell #0; G = 19,720 human protein-coding genes).

All file paths are resolved relative to the repository root or passed via CLI/environment
variables (e.g., CELLGEMMA_MODEL_DIR).
"""

from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.stats import fisher_exact

REPO_ROOT = Path(__file__).resolve().parents[1]
LOCAL_MODEL_DEFAULT = REPO_ROOT / "models" / "cellgemma-e4b"
DEFAULT_MODEL_DIR = os.environ.get(
    "CELLGEMMA_MODEL_DIR",
    str(LOCAL_MODEL_DEFAULT) if LOCAL_MODEL_DEFAULT.is_dir() else "google/cellgemma-e4b",
)
DEFAULT_OUTPUT_JSON = REPO_ROOT / "results" / "cellgemma_dp44mt_results.json"

PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)

# Curated lysosomal biogenesis and selective autophagy gene sets evaluated in the manuscript
GENE_SETS: Dict[str, List[str]] = {
    "TFEB_CLEAR_LYSOSOME": [
        "GPNMB", "LAMP1", "LAMP2", "CTSD", "CTSB", "CTSL",
        "ATP6V1H", "ATP6V0D1", "ATP6V1A", "ATP6V0C", "MCOLN1",
        "SQSTM1", "UVRAG", "RRAGD", "GLA", "HEXA", "GABARAP", "PSAP",
    ],
    "ALS_LYSO_AUTOPHAGY_AXIS": [
        "SQSTM1", "OPTN", "TBK1", "GRN", "GPNMB",
        "C9ORF72", "VCP", "UBQLN2", "TARDBP", "FUS",
    ],
}

# RDKit-standardized canonical isomeric SMILES (PubChem CIDs: 10334137, 49836027)
SMILES: Dict[str, str] = {
    "Dp44mT": "CN(C)C(=S)NN=C(c1ccccn1)c1ccccn1",
    "Torin-1": "CCC(=O)N1CCN(c2ccc(-n3c(=O)ccc4cnc5ccc(-c6cnc7ccccc7c6)cc5c43)cc2C(F)(F)F)CC1",
}


def load_json(path: Path) -> dict:
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def resolve_model_asset(model_source: str, relative_path: str) -> Path:
    """Resolve auxiliary JSON assets from a local model directory or Hugging Face Hub."""
    local_dir = Path(model_source)
    local_candidate = local_dir / relative_path
    if local_candidate.is_file():
        return local_candidate

    if local_dir.exists() or model_source.startswith(("/", "./", "../", "~")):
        raise FileNotFoundError(
            f"Missing required CellGemma asset '{relative_path}' inside local path '{local_dir}'. "
            "Download google/cellgemma-e4b locally or pass '--model-dir google/cellgemma-e4b' "
            "to load directly from Hugging Face Hub."
        )

    from huggingface_hub import hf_hub_download

    downloaded = hf_hub_download(repo_id=model_source, filename=relative_path)
    return Path(downloaded)


def top_genes(values: np.ndarray, genes: List[str], k: int = 1000) -> str:
    ranked = [genes[i] for i in np.argsort(values)[::-1] if values[i] > 0]
    return " ".join(ranked[:k])


def prepare_cell_context(
    controls_all: dict,
    dataset: str,
    cell_idx: int,
    mean_deltas: dict,
) -> Tuple[List[str], np.ndarray, np.ndarray, str]:
    controls = controls_all[dataset]
    genes = [g.upper() for g in controls["genes"]]
    cell = controls["cells"][cell_idx]
    ctrl_expr = np.array(cell["expression"], dtype=np.float32)
    mean_deltas_up = {k.upper(): float(v) for k, v in mean_deltas.items()}
    mean_vec = np.array([mean_deltas_up.get(g, 0.0) for g in genes], dtype=np.float32)
    baseline = np.maximum(0.0, ctrl_expr + mean_vec)
    return genes, ctrl_expr, baseline, cell["cell_id"]


def build_prompt(
    perturbation_text: str,
    genes: List[str],
    ctrl_expr: np.ndarray,
    baseline: np.ndarray,
) -> str:
    return (
        f"{PREAMBLE}\n\n{perturbation_text}\n\n"
        f"Source: {top_genes(ctrl_expr, genes)}\n\n"
        f"Mean Global prediction: {top_genes(baseline, genes)}\n"
        "Target: "
    )


def parse_genes(text: str, valid_genes: set) -> Tuple[List[str], List[str]]:
    tokens = text.split()
    up_raw = [t[1:].upper() for t in tokens if t.startswith("+")]
    down_raw = [t[1:].upper() for t in tokens if t.startswith("-")]
    up = list(dict.fromkeys(g for g in up_raw if g in valid_genes))
    down_excl = set(up)
    down = list(dict.fromkeys(g for g in down_raw if g in valid_genes and g not in down_excl))
    return up, down


def generate_repeats(
    model,
    tokenizer,
    prompt: str,
    n_repeats: int = 4,
    temperature: float = 0.7,
    max_new_tokens: int = 8192,
) -> List[str]:
    import torch

    formatted = f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n"
    inputs = tokenizer(
        formatted,
        return_tensors="pt",
        add_special_tokens=False,
    ).to(model.device)
    prompt_len = inputs["input_ids"].shape[1]
    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    pad_id = tokenizer.pad_token_id if tokenizer.pad_token_id is not None else tokenizer.eos_token_id
    stop_ids = {tokenizer.eos_token_id, eot_id, pad_id} - {None}

    with torch.no_grad():
        outputs = model.generate(
            **inputs,
            max_new_tokens=max_new_tokens,
            num_return_sequences=n_repeats,
            do_sample=True,
            temperature=temperature,
            pad_token_id=pad_id,
            eos_token_id=[x for x in (tokenizer.eos_token_id, eot_id) if x is not None],
        )

    decoded = []
    for b in range(n_repeats):
        gen_ids = outputs[b, prompt_len:].tolist()
        for pos, tid in enumerate(gen_ids):
            if tid in stop_ids:
                gen_ids = gen_ids[:pos]
                break
        decoded.append(tokenizer.decode(gen_ids, skip_special_tokens=True).strip())
    return decoded


def compute_signed_rank_vector(
    repeats_up_down: List[Tuple[List[str], List[str]]],
    gene_to_idx: Dict[str, int],
) -> np.ndarray:
    """Aggregate ranked residual outputs across replicates into a consensus vector w in [-1, 1]^G."""
    acc = np.zeros(len(gene_to_idx), dtype=np.float32)
    for up, down in repeats_up_down:
        n_up = max(len(up), 1)
        n_dn = max(len(down), 1)
        for rank_idx, gene in enumerate(up):
            acc[gene_to_idx[gene]] += 1.0 - (rank_idx / n_up)
        for rank_idx, gene in enumerate(down):
            acc[gene_to_idx[gene]] -= 1.0 - (rank_idx / n_dn)
    return acc / max(len(repeats_up_down), 1)


def score_gene_sets(
    repeats_up_down: List[Tuple[List[str], List[str]]],
    consensus_vec: np.ndarray,
    gene_to_idx: Dict[str, int],
) -> Dict[str, dict]:
    total_genes = len(gene_to_idx)
    up_counts: Dict[str, int] = {}
    dn_counts: Dict[str, int] = {}
    up_ranks: Dict[str, List[int]] = {}
    for up, down in repeats_up_down:
        for rank_idx, gene in enumerate(up):
            up_counts[gene] = up_counts.get(gene, 0) + 1
            up_ranks.setdefault(gene, []).append(rank_idx + 1)
        for gene in down:
            dn_counts[gene] = dn_counts.get(gene, 0) + 1

    n_rep = len(repeats_up_down)
    reproducible_up = {g for g, c in up_counts.items() if c >= max(2, n_rep // 2)}
    any_up = set(up_counts.keys())

    out = {}
    for gs_name, gs_genes in GENE_SETS.items():
        valid_gs = [g for g in gs_genes if g in gene_to_idx]
        hits_repro = [g for g in valid_gs if g in reproducible_up]
        hits_any = [g for g in valid_gs if g in any_up]
        dn_any = [g for g in valid_gs if g in dn_counts]

        a = len(hits_repro)
        b = len(valid_gs) - a
        c = max(len(reproducible_up) - a, 0)
        d = max(total_genes - len(valid_gs) - c, 0)
        odds_ratio, p_val = fisher_exact([[a, b], [c, d]], alternative="greater")

        mean_signed_score = float(np.mean([consensus_vec[gene_to_idx[g]] for g in valid_gs]))
        hit_details = [
            f"{g}(+{up_counts[g]}/{n_rep},rk~{int(np.mean(up_ranks[g]))})"
            for g in sorted(hits_any, key=lambda x: (-up_counts[x], np.mean(up_ranks[x])))
        ]
        out[gs_name] = {
            "set_size": len(valid_gs),
            "repro_up_hits": len(hits_repro),
            "any_up_hits": len(hits_any),
            "any_dn_hits": len(dn_any),
            "mean_signed_rank_score": round(mean_signed_score, 4),
            "fisher_odds_ratio": round(float(odds_ratio), 2) if np.isfinite(odds_ratio) else 999.0,
            "fisher_p": float(p_val),
            "up_hit_genes": hit_details,
        }
    return out


def compute_concordance(vec_a: np.ndarray, vec_b: np.ndarray, top_k: int = 200) -> dict:
    norm_a = np.linalg.norm(vec_a)
    norm_b = np.linalg.norm(vec_b)
    cosine = float(np.dot(vec_a, vec_b) / (norm_a * norm_b + 1e-8))

    co_mask = (np.abs(vec_a) > 0.15) & (np.abs(vec_b) > 0.15)
    n_co = int(np.sum(co_mask))
    dir_match = float(np.mean(np.sign(vec_a[co_mask]) == np.sign(vec_b[co_mask]))) if n_co > 0 else 0.0

    top_up_a = set(np.argsort(vec_a)[::-1][:top_k]) & set(np.where(vec_a > 0)[0])
    top_up_b = set(np.argsort(vec_b)[::-1][:top_k]) & set(np.where(vec_b > 0)[0])
    union_up = len(top_up_a | top_up_b)
    jaccard_up = len(top_up_a & top_up_b) / union_up if union_up > 0 else 0.0

    return {
        "signed_cosine": round(cosine, 4),
        "co_active_genes": n_co,
        "direction_match": round(dir_match, 4),
        "top200_up_overlap_count": len(top_up_a & top_up_b),
        "top200_up_jaccard": round(jaccard_up, 4),
    }


def build_manuscript_conditions(
    genes_tahoe: List[str],
    ctrl_cell58: np.ndarray,
    base_cell58: np.ndarray,
    cid_cell58: str,
    ctrl_cell0: np.ndarray,
    base_cell0: np.ndarray,
    cid_cell0: str,
    kg: Dict[str, str],
) -> List[dict]:
    tahoe_g2i = {g: i for i, g in enumerate(genes_tahoe)}
    tahoe_valid = set(genes_tahoe)

    def make_entry(
        cid: str,
        group: str,
        label: str,
        pert_text: str,
        use_cell0: bool = False,
    ) -> dict:
        return {
            "id": cid,
            "group": group,
            "label": label,
            "context": f"tahoe_cell0 ({cid_cell0})" if use_cell0 else f"tahoe_cell58 ({cid_cell58})",
            "genes": genes_tahoe,
            "ctrl": ctrl_cell0 if use_cell0 else ctrl_cell58,
            "base": base_cell0 if use_cell0 else base_cell58,
            "g2i": tahoe_g2i,
            "valid": tahoe_valid,
            "pert_text": pert_text,
        }

    return [
        # Primary compound (2.0 uM Dp44mT) on Tahoe Cell #58 and independent Cell #0 QC baseline
        make_entry(
            "Dp44mT_2.0uM_neuro",
            "drug_neuro",
            "Dp44mT (2.0 uM)",
            f"Drug name: Dp44mT\nDrug SMILES: {SMILES['Dp44mT']}\nConcentration: 2.0 uM",
        ),
        make_entry(
            "Dp44mT_2.0uM_cell0",
            "drug_cell0",
            "Dp44mT (2.0 uM) [Cell #0]",
            f"Drug name: Dp44mT\nDrug SMILES: {SMILES['Dp44mT']}\nConcentration: 2.0 uM",
            use_cell0=True,
        ),
        # Pharmacological reference comparator on Tahoe Cell #58
        make_entry(
            "Torin1_0.5uM_neuro",
            "drug_neuro",
            "Torin-1 (0.5 uM, mTORi ref)",
            f"Drug name: Torin-1\nDrug SMILES: {SMILES['Torin-1']}\nConcentration: 0.5 uM",
        ),
        # Six virtual genetic perturbation anchors on identical Tahoe Cell #58 background
        make_entry(
            "CRISPRa_TFEB_neuro",
            "genetic_neuro",
            "Gene activation: TFEB",
            f"Gene activation: {kg['TFEB'].strip()}",
        ),
        make_entry(
            "CRISPRi_FLCN_neuro",
            "genetic_neuro",
            "Gene knockdown: FLCN",
            f"Gene knockdown: {kg['FLCN'].strip()}",
        ),
        make_entry(
            "CRISPRi_NR3C1_neuro",
            "genetic_neuro",
            "Gene knockdown: NR3C1",
            f"Gene knockdown: {kg['NR3C1'].strip()}",
        ),
        make_entry(
            "CRISPRa_PPARG_neuro",
            "genetic_neuro",
            "Gene activation: PPARG",
            f"Gene activation: {kg['PPARG'].strip()}",
        ),
        make_entry(
            "CRISPRi_MTOR_neuro",
            "genetic_neuro",
            "Gene knockdown: MTOR",
            f"Gene knockdown: {kg['MTOR'].strip()}",
        ),
        make_entry(
            "CRISPRi_KEAP1_neuro",
            "genetic_neuro",
            "Gene knockdown: KEAP1",
            f"Gene knockdown: {kg['KEAP1'].strip()}",
        ),
    ]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run Stage 1 zero-shot CellGemma inference for the Dp44mT (2.0 uM) study."
    )
    parser.add_argument(
        "--model-dir",
        type=str,
        default=DEFAULT_MODEL_DIR,
        help=(
            "Local directory containing google/cellgemma-e4b weights and auxiliary JSONs, "
            "or a Hugging Face model ID (e.g., 'google/cellgemma-e4b'). "
            "Can also be set via CELLGEMMA_MODEL_DIR."
        ),
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=DEFAULT_OUTPUT_JSON,
        help="Path to write the output JSON summary (default: results/cellgemma_dp44mt_results.json).",
    )
    parser.add_argument(
        "--device",
        type=str,
        default="cuda:0",
        help="PyTorch device map target (default: cuda:0).",
    )
    parser.add_argument(
        "--dtype",
        type=str,
        choices=("bfloat16", "float16", "float32"),
        default="bfloat16",
        help="Model weight precision (default: bfloat16).",
    )
    parser.add_argument(
        "--n-repeats",
        type=int,
        default=4,
        help="Number of independent stochastic replicates per condition (default: 4).",
    )
    parser.add_argument(
        "--temperature",
        type=float,
        default=0.7,
        help="Sampling temperature for Stage 1 decoding (default: 0.7).",
    )
    parser.add_argument(
        "--max-new-tokens",
        type=int,
        default=8192,
        help="Maximum generated tokens per replicate (default: 8192).",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=42,
        help="Random seed for reproducibility (default: 42).",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Validate auxiliary files and prompt construction without loading GPU model weights.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    t0 = time.time()

    controls_path = resolve_model_asset(args.model_dir, "controls_sample.json")
    kg_path = resolve_model_asset(args.model_dir, "kg_sentences.json")
    mean_delta_path = resolve_model_asset(args.model_dir, "decoders/tahoe/mean_delta_global.json")

    controls_all = load_json(controls_path)
    kg = load_json(kg_path)
    tahoe_mean_deltas = load_json(mean_delta_path)

    genes_tahoe, ctrl_cell58, base_cell58, cid_cell58 = prepare_cell_context(
        controls_all, "tahoe", 58, tahoe_mean_deltas
    )
    _, ctrl_cell0, base_cell0, cid_cell0 = prepare_cell_context(
        controls_all, "tahoe", 0, tahoe_mean_deltas
    )

    conditions = build_manuscript_conditions(
        genes_tahoe=genes_tahoe,
        ctrl_cell58=ctrl_cell58,
        base_cell58=base_cell58,
        cid_cell58=cid_cell58,
        ctrl_cell0=ctrl_cell0,
        base_cell0=base_cell0,
        cid_cell0=cid_cell0,
        kg=kg,
    )

    if args.dry_run:
        print(f"[Dry Run] Verified assets from: {args.model_dir}")
        print(f"[Dry Run] Vocabulary size G = {len(genes_tahoe)} | Conditions = {len(conditions)}")
        for cond in conditions:
            prompt = build_prompt(cond["pert_text"], cond["genes"], cond["ctrl"], cond["base"])
            print(f"  - {cond['id']:<22} ({cond['context']}): prompt chars={len(prompt)}")
        return

    import torch
    from transformers import AutoModelForCausalLM, AutoTokenizer

    dtype_map = {
        "bfloat16": torch.bfloat16,
        "float16": torch.float16,
        "float32": torch.float32,
    }
    torch.manual_seed(args.seed)
    np.random.seed(args.seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(args.seed)

    print(f"[1/4] Loading CellGemma from {args.model_dir} ({args.dtype} on {args.device}) ...")
    tokenizer = AutoTokenizer.from_pretrained(args.model_dir)
    model = AutoModelForCausalLM.from_pretrained(
        args.model_dir,
        device_map=args.device,
        dtype=dtype_map[args.dtype],
    ).eval()
    vram_gb = torch.cuda.max_memory_allocated() / (1024 ** 3) if torch.cuda.is_available() else 0.0
    print(f"      Model loaded in {time.time() - t0:.1f}s | Allocated VRAM: {vram_gb:.2f} GB")

    print(
        f"[2/4] Running Stage 1 zero-shot inference across {len(conditions)} conditions "
        f"x {args.n_repeats} replicates (T={args.temperature}, max_new_tokens={args.max_new_tokens}) ..."
    )

    all_records: Dict[str, dict] = {}
    consensus_vecs: Dict[str, np.ndarray] = {}

    for idx, cond in enumerate(conditions, 1):
        c_start = time.time()
        prompt = build_prompt(cond["pert_text"], cond["genes"], cond["ctrl"], cond["base"])
        raw_texts = generate_repeats(
            model,
            tokenizer,
            prompt,
            n_repeats=args.n_repeats,
            temperature=args.temperature,
            max_new_tokens=args.max_new_tokens,
        )
        parsed = [parse_genes(txt, cond["valid"]) for txt in raw_texts]

        up_lens = [len(u) for u, _ in parsed]
        dn_lens = [len(d) for _, d in parsed]
        consensus_vec = compute_signed_rank_vector(parsed, cond["g2i"])
        consensus_vecs[cond["id"]] = consensus_vec

        gs_scores = score_gene_sets(parsed, consensus_vec, cond["g2i"])

        inv_genes = cond["genes"]
        top_up_idx = [i for i in np.argsort(consensus_vec)[::-1][:25] if consensus_vec[i] > 0]
        top_up_genes = [f"{inv_genes[i]}({consensus_vec[i]:+.2f})" for i in top_up_idx]

        elapsed = time.time() - c_start
        clear_info = gs_scores["TFEB_CLEAR_LYSOSOME"]
        auto_info = gs_scores["ALS_LYSO_AUTOPHAGY_AXIS"]
        print(
            f"  [{idx:02d}/{len(conditions):02d}] {cond['label']:<28} | {elapsed:5.1f}s | "
            f"+DEG={np.mean(up_lens):6.1f}, -DEG={np.mean(dn_lens):6.1f} | "
            f"CLEAR={clear_info['mean_signed_rank_score']:+.4f} | "
            f"Auto={auto_info['mean_signed_rank_score']:+.4f}"
        )

        all_records[cond["id"]] = {
            "id": cond["id"],
            "label": cond["label"],
            "group": cond["group"],
            "context": cond["context"],
            "elapsed_sec": round(elapsed, 2),
            "mean_up_deg_count": round(float(np.mean(up_lens)), 1),
            "mean_dn_deg_count": round(float(np.mean(dn_lens)), 1),
            "top25_consensus_up": top_up_genes,
            "gene_set_scores": gs_scores,
        }

    print("[3/4] Computing 2.0 uM Dp44mT Cross-Cell Reproducibility (Cell #58 vs. Cell #0) ...")
    cross_cell_checks = {
        "Dp44mT_2.0uM_cell58_vs_cell0": compute_concordance(
            consensus_vecs["Dp44mT_2.0uM_neuro"],
            consensus_vecs["Dp44mT_2.0uM_cell0"],
        ),
    }

    print(f"[4/4] Writing results to {args.output} ...")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    peak_vram_gb = torch.cuda.max_memory_allocated() / (1024 ** 3) if torch.cuda.is_available() else 0.0
    payload = {
        "model_id": "google/cellgemma-e4b",
        "precision": args.dtype,
        "seed": args.seed,
        "n_repeats": args.n_repeats,
        "temperature": args.temperature,
        "max_new_tokens": args.max_new_tokens,
        "genome_size": len(genes_tahoe),
        "total_runtime_sec": round(time.time() - t0, 2),
        "peak_vram_gb": round(peak_vram_gb, 2),
        "conditions": all_records,
        "cross_cell_robustness": cross_cell_checks,
    }
    args.output.write_text(json.dumps(payload, indent=2, ensure_ascii=True) + "\n", encoding="utf-8")
    print(f"Completed in {time.time() - t0:.1f}s | Peak GPU VRAM: {peak_vram_gb:.2f} GB")


if __name__ == "__main__":
    main()
