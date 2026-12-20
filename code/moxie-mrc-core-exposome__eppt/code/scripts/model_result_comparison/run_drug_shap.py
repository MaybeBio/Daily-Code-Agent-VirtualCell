"""Per-drug gene-level integrated-gradient ("SHAP") attributions for trained EPPT.

Implements the sciplex-3 reframing from the SHAP design notes:

* The composite sub-exposure decomposition is diagonal for sciplex-3 (one drug
  column selected per cell via ``perturb_idx``), so attribution is kept at
  **gene level** — one IG score per input GNN gene.
* The scalar IG target is the mean predicted LFC over the drug's CTD genes
  (NOT one backward per output gene — that is infeasible).
* The forward wrapper passes ``perturb_idx`` (the ``calulate_shap`` bug).
* IG runs over ``gnn_x`` with a zero baseline.

Outputs per drug (``--output-dir``):
  shap_<drug>.npz          — ig_scores [n_cells, Lk], gene_names, cell_line,
                             cell_indices, target_gene_names
  ig_beeswarm_<drug>.png   — beeswarm: y = top-N genes, x = IG score,
                             point = cell, hue = cell line
  ig_beeswarm_<drug>.pdf

CAPTION NOTE: IG is taken over ``gnn_x`` — the gene *embeddings* — so a score
is the sensitivity of the prediction to a gene's representation, not a causal
gene effect.  Phrase figure captions accordingly.

Usage::

    # One drug, its LODO fold checkpoint (checkpoints/lodo/<drug>/phase1.pt)
    python scripts/attention_analysis/run_drug_shap.py --drugs "(+)-JQ1"

    # All drugs, one shared checkpoint
    python scripts/attention_analysis/run_drug_shap.py \\
        --checkpoint path/to/v4_phase2_all_drugs.pt

Memory: one cell's attribution is [1, Lk, D_concat] ≈ several hundred MB at
full precision.  Keep ``--internal-batch-size 1`` unless you have headroom;
``--n-steps`` scales compute linearly.
"""

import argparse
import json
import os
import re
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import torch
from captum.attr import IntegratedGradients

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))

from eppt.context_models.load_gnn_bulk import GNNBulkConfig, GNNBulkEmbedding  # noqa: E402
from eppt.model import EPPTModel  # noqa: E402
from eppt.utils import load_scgpt_embeddings  # noqa: E402

# ── Paths  ─────────────────
H5AD_PATH = "path/to/sciplex3_processed.h5ad"
GENELIST_DIR = "path/to/ctd_genelists_renamed"
SPLIT_JSON = "path/to/sciplex_drug_split.json"
CHECKPOINT_DIR = "path/to/lodo"

STRING_NPZ = "path/to/final_embeddings.npz"
TRRUST_NPZ = "path/to/final_embeddings.npz"

BULKFORMER_PATHS = {
    "A549": "path/to/A549_gene_embeddings.npz",
    "K562": "path/to/K562_gene_embeddings.npz",
    "MCF7": "path/to/MCF7_gene_embeddings.npz",
}
SCGPT_EMBEDDINGS_PATH = "path/to/scgpt_embeddings.npz"


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--drugs",
        nargs="*",
        default=None,
        help="Drugs to explain (default: all_active_drugs from the split JSON)",
    )
    parser.add_argument(
        "--checkpoint",
        default=None,
        help=(
            "Single checkpoint for every drug; default resolves each drug's "
            "LODO fold phase1.pt under --lodo-dir"
        ),
    )
    parser.add_argument(
        "--lodo-dir",
        default=CHECKPOINT_DIR,
        help="Directory of per-fold folders <safe_drug_name>/phase1.pt",
    )
    parser.add_argument(
        "--n-cells",
        type=int,
        default=200,
        help="Cells per drug (stratified by cell line)",
    )
    parser.add_argument("--top-n", type=int, default=30, help="Genes in the beeswarm")
    parser.add_argument("--n-steps", type=int, default=32, help="IG integration steps")
    parser.add_argument(
        "--internal-batch-size",
        type=int,
        default=1,
        help="Captum internal batch over IG steps (memory scales linearly)",
    )
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument(
        "--device", default=None, help="cuda | cpu | mps (default: auto)"
    )
    parser.add_argument("--condition-col", default="perturbation")
    parser.add_argument("--cell-line-col", default="cell_line")
    parser.add_argument("--genelist-dir", default=GENELIST_DIR)
    parser.add_argument(
        "--output-dir",
        default=str(Path(__file__).resolve().parents[2] / "model_output" / "shap"),
    )
    return parser.parse_args()


# ── Naming / CTD gene lists (mirrors run_lodo.py + compare_lodo_baselines.py) ──
def safe_name(drug: str) -> str:
    """LODO checkpoint *folder* naming (compare_lodo_baselines.safe_name)."""
    return (
        drug.strip()
        .replace("/", "_")
        .replace("?", "")
        .replace(" ", "_")
        .replace("(", "")
        .replace(")", "")[:60]
    )


def genelist_path(drug: str, genelist_dir: str) -> str:
    """CTD gene-list naming used at training time (run_lodo.build_gene_list_dicts)."""
    stem = re.sub(r"_CD3$", "", drug)
    stem = stem.strip().replace("/", "_").replace("?", "")
    return os.path.join(genelist_dir, f"{stem}_genelist.csv")


def target_gene_indices(drug: str, var_names, genelist_dir: str) -> np.ndarray:
    """Output-gene indices (into adata.var_names) of the drug's CTD gene list."""
    path = genelist_path(drug, genelist_dir)
    if not os.path.exists(path):
        raise FileNotFoundError(f"No CTD gene list for {drug!r}: {path}")
    df = pd.read_csv(path)
    if "Gene Symbol" not in df.columns:
        raise ValueError(f"Missing 'Gene Symbol' column in {path}")
    wanted = {str(g).strip().lower() for g in df["Gene Symbol"]}
    idx = np.array(
        [i for i, g in enumerate(var_names) if str(g).strip().lower() in wanted],
        dtype=np.int64,
    )
    if idx.size == 0:
        raise ValueError(f"No CTD genes for {drug!r} present in adata.var_names")
    return idx


def resolve_checkpoint(drug: str, args) -> Path:
    if args.checkpoint:
        path = Path(args.checkpoint)
    else:
        candidates = [
            Path(args.lodo_dir) / safe_name(drug) / "phase1.pt",
            Path(CHECKPOINT_DIR) / safe_name(drug) / "phase1.pt",
        ]
        path = next((c for c in candidates if c.exists()), None)
        if path is None:
            raise FileNotFoundError(
                f"No phase1.pt for {drug!r}; looked in "
                f"{[str(c) for c in candidates]} — pass --checkpoint to override"
            )
    if not path.exists():
        raise FileNotFoundError(path)
    return path


# ── GNN inputs (mirrors run_lodo.py steps 3 & 5) ───────────────────────
def build_gnn_inputs(all_drugs, args):
    composite_dict = {}
    for drug in all_drugs:
        path = genelist_path(drug, args.genelist_dir)
        if os.path.exists(path):
            composite_dict[drug] = path
        else:
            print(f"  WARNING: No CTD gene list for '{drug}' at {path}")

    gnn_config = GNNBulkConfig(
        main_gnn_embeddings_paths={"STRING GNN": STRING_NPZ, "TRRUST GNN": TRRUST_NPZ},
        composite_exposure_dictionary=composite_dict,
        bulkformer_embeddings_paths=BULKFORMER_PATHS,
    )
    gnn_model = GNNBulkEmbedding(gnn_config)
    bundle = gnn_model.load_filter_gnn()
    gene_names = list(gnn_model.all_gnn_genes)  # lowercase, row order of gnn_x

    # Append zero control column (always last — hub.py relies on this)
    compound_mask = bundle.compound_mask
    compound_mask = torch.cat(
        [compound_mask, torch.zeros(compound_mask.shape[0], 1)], dim=1
    )
    control_idx = compound_mask.shape[1] - 1
    perturb_name_to_idx = {name: i for i, name in enumerate(bundle.compound_names)}

    if bundle.bulkformer_embeddings:
        gnn_x_dict = {
            tissue: torch.cat([bundle.embeddings, bf_emb], dim=-1)
            for tissue, bf_emb in bundle.bulkformer_embeddings.items()
        }
    else:
        gnn_x_dict = None

    return (
        bundle,
        gene_names,
        compound_mask,
        control_idx,
        perturb_name_to_idx,
        gnn_x_dict,
        bundle.embeddings,
    )


def pick_gnn_source(checkpoint_path, gnn_x_dict, plain_gnn_x, device):
    """Match gnn_x to the checkpoint's gnn_proj input dim (compare_lodo heuristic)."""
    state = torch.load(checkpoint_path, weights_only=True, map_location=device)
    ckpt_gnn_dim = int(state["attn.gnn_proj.weight"].shape[1])
    full_dim = (
        next(iter(gnn_x_dict.values())).shape[-1]
        if gnn_x_dict
        else plain_gnn_x.shape[-1]
    )
    if ckpt_gnn_dim == full_dim:
        gnn_source = gnn_x_dict if gnn_x_dict else plain_gnn_x
    elif ckpt_gnn_dim == plain_gnn_x.shape[-1]:
        gnn_source = plain_gnn_x
    else:
        raise ValueError(
            f"{checkpoint_path} expects GNN dim {ckpt_gnn_dim}, but the loaded "
            f"inputs provide {full_dim} / {plain_gnn_x.shape[-1]}"
        )
    return state, ckpt_gnn_dim, gnn_source


# ── Integrated gradients ───────────────────────────────────────────────
def ig_scores_for_cell(
    model, cell_x, gnn_x_tissue, perturb_idx, tgt_idx, n_steps, internal_batch_size
):
    """One cell's gene-level IG scores — shape [Lk].

    ``cell_x`` [1, D], ``gnn_x_tissue`` [Lk, D_concat], ``perturb_idx`` [1].
    Target = scalar mean predicted LFC over the drug's CTD genes.
    """

    def _forward_fn(gnn_input):
        # NOTE: perturb_idx is required (calulate_shap omitted it → TypeError)
        pred, _ = model(cell_x, gnn_input, perturb_idx)
        return pred.index_select(1, tgt_idx).mean(dim=1)  # [B] scalar per sample

    ig = IntegratedGradients(_forward_fn)
    gnn_in = gnn_x_tissue.unsqueeze(0)  # [1, Lk, D_concat]
    attr, delta = ig.attribute(
        gnn_in,
        baselines=torch.zeros_like(gnn_in),
        n_steps=n_steps,
        internal_batch_size=internal_batch_size,
        return_convergence_delta=True,
    )
    scores = attr.mean(dim=-1).squeeze(0)  # mean over D → [Lk]
    return scores.detach().cpu().numpy(), float(delta.abs().max())


def select_cells(perturbations, cell_lines, drug, n_cells, rng):
    """Stratified subsample of the drug's cells (keeps every cell line in the hue)."""
    idx = np.flatnonzero(perturbations == drug)
    if idx.size == 0:
        raise ValueError(f"No cells for drug {drug!r}")
    if idx.size <= n_cells:
        return idx
    per_line = max(1, n_cells // max(1, len(set(cell_lines[idx]))))
    picked = []
    for cl in sorted(set(cell_lines[idx])):
        pool = idx[cell_lines[idx] == cl]
        take = min(per_line, pool.size)
        picked.append(rng.choice(pool, take, replace=False))
    picked = np.concatenate(picked)
    if picked.size < n_cells:  # top up from the remainder
        rest = np.setdiff1d(idx, picked)
        extra = min(n_cells - picked.size, rest.size)
        picked = np.concatenate([picked, rng.choice(rest, extra, replace=False)])
    return np.sort(picked)


# ── Plot ───────────────────────────────────────────────────────────────
def plot_beeswarm(scores, gene_names, cell_lines, top_n, drug, n_target, output_dir):
    """y = top-N genes, x = IG score, point = cell, hue = cell line."""
    mean_abs = np.abs(scores).mean(axis=0)
    top = np.argsort(mean_abs)[::-1][:top_n]
    n_rows = len(top)

    fig, ax = plt.subplots(figsize=(7.5, 0.32 * n_rows + 1.9), dpi=300)
    rng = np.random.default_rng(0)
    jitter = rng.uniform(-0.32, 0.32, size=scores.shape[0])
    y = np.arange(n_rows)

    for i, cl in enumerate(sorted(set(cell_lines))):
        mask = np.asarray(cell_lines) == cl
        for row, g in enumerate(top):
            ax.scatter(
                scores[mask, g],
                y[row] + jitter[mask],
                s=9,
                c=f"C{i}",
                alpha=0.7,
                edgecolors="none",
                zorder=3,
                label=cl if row == 0 else None,
            )

    ax.axvline(0.0, color="k", ls="--", lw=0.8, zorder=2)
    ax.set_yticks(y)
    ax.set_yticklabels([str(gene_names[g]).upper() for g in top], fontsize=8)
    ax.set_ylim(-0.7, n_rows - 0.3)
    ax.set_xlabel("IG score (mean over embedding dims)", fontsize=9, fontweight="bold")
    ax.set_title(
        f"{drug} — gene-level IG on predicted LFC "
        f"(target = mean over {n_target} CTD genes)",
        fontsize=10,
        fontweight="bold",
    )
    ax.legend(fontsize=8, framealpha=0.95, edgecolor="black", title="cell line")
    fig.text(
        0.5,
        0.01,
        "IG over gene embeddings (baseline = zeros): sensitivity of the prediction "
        "to gene representations, not causal gene effects.",
        ha="center",
        fontsize=7,
        style="italic",
    )
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(output_dir, f"ig_beeswarm_{safe_name(drug)}.{ext}"))
    plt.close(fig)


# ── Main ───────────────────────────────────────────────────────────────
def main():
    args = parse_args()
    rng = np.random.default_rng(args.seed)
    device = torch.device(
        args.device or ("cuda" if torch.cuda.is_available() else "cpu")
    )
    os.makedirs(args.output_dir, exist_ok=True)

    with open(SPLIT_JSON) as handle:
        split = json.load(handle)
    all_drugs = split["all_active_drugs"]
    drugs = args.drugs or all_drugs
    unknown = [d for d in drugs if d not in all_drugs]
    if unknown:
        raise ValueError(f"{unknown} not in {SPLIT_JSON} all_active_drugs")

    print("Loading scGPT embeddings + AnnData...")
    sc_embeddings, embedding_dim, adata = load_scgpt_embeddings(
        H5AD_PATH, SCGPT_EMBEDDINGS_PATH
    )
    n_genes = adata.n_vars
    var_names = np.asarray(adata.var_names)

    perturbations = np.asarray(adata.obs[args.condition_col], dtype=str)
    cell_lines = np.asarray(adata.obs[args.cell_line_col], dtype=str)

    print("Building GNN bundle + compound mask (all drugs, control column last)...")
    (
        bundle,
        gene_names,
        compound_mask,
        control_idx,
        perturb_name_to_idx,
        gnn_x_dict,
        plain_gnn_x,
    ) = build_gnn_inputs(all_drugs, args)
    if perturb_name_to_idx.keys() != set(bundle.compound_names):
        raise RuntimeError("compound_names / mask columns out of sync")

    for drug in drugs:
        print(f"\n{'=' * 70}\nSHAP: {drug}\n{'=' * 70}")
        ckpt = resolve_checkpoint(drug, args)
        state, gnn_concat_dim, gnn_source = pick_gnn_source(
            ckpt, gnn_x_dict, plain_gnn_x, device
        )
        print(f"  Checkpoint: {ckpt} (gnn_concat_dim={gnn_concat_dim})")

        model = EPPTModel(
            compound_mask=compound_mask,
            embedding_dim=embedding_dim,
            gnn_concat_dim=gnn_concat_dim,
            n_genes=n_genes,
        )
        model.load_state_dict(state)
        model = model.to(device)
        model.eval()
        model.attn.compound_mask = model.attn.compound_mask.to(device)

        tgt_idx = torch.tensor(
            target_gene_indices(drug, var_names, args.genelist_dir), device=device
        )
        drug_col = perturb_name_to_idx.get(drug, control_idx)
        if drug_col == control_idx:
            raise ValueError(f"{drug!r} has no compound_mask column")

        cells = select_cells(perturbations, cell_lines, drug, args.n_cells, rng)
        print(f"  {len(cells)} cells | target genes: {tgt_idx.numel()}")

        scores = np.zeros((len(cells), len(gene_names)), dtype=np.float32)
        max_delta = 0.0
        for row, idx in enumerate(cells):
            cl = cell_lines[idx]
            if isinstance(gnn_source, dict):
                if cl not in gnn_source:
                    raise KeyError(
                        f"Cell line {cl!r} missing from BulkFormer gnn_x keys"
                    )
                gnn_tissue = gnn_source[cl]
            else:
                gnn_tissue = gnn_source
            cell_x = (
                torch.as_tensor(sc_embeddings[idx], dtype=torch.float32)
                .unsqueeze(0)
                .to(device)
            )
            pidx = torch.tensor([drug_col], dtype=torch.long, device=device)
            scores[row], delta = ig_scores_for_cell(
                model,
                cell_x,
                gnn_tissue.to(device),
                pidx,
                tgt_idx,
                args.n_steps,
                args.internal_batch_size,
            )
            max_delta = max(max_delta, delta)
            if (row + 1) % 25 == 0 or row + 1 == len(cells):
                print(
                    f"    IG {row + 1}/{len(cells)} (max |convergence Δ| = {max_delta:.3g})"
                )

        np.savez_compressed(
            os.path.join(args.output_dir, f"shap_{safe_name(drug)}.npz"),
            ig_scores=scores,  # [n_cells, Lk]
            gene_names=np.array(gene_names),
            cell_line=cell_lines[cells],
            cell_indices=cells,
            perturbation=perturbations[cells],
            target_gene_names=var_names[tgt_idx.cpu().numpy()],
            checkpoint=str(ckpt),
        )
        plot_beeswarm(
            scores,
            gene_names,
            list(cell_lines[cells]),
            args.top_n,
            drug,
            tgt_idx.numel(),
            args.output_dir,
        )
        print(f"  Saved shap_{safe_name(drug)}.npz + beeswarm → {args.output_dir}/")


if __name__ == "__main__":
    main()
