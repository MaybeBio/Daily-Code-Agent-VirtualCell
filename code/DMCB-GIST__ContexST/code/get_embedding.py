import os
import sys
import json
import argparse
import numpy as np
import torch
import anndata as ad
import scipy.sparse as sp
from scipy.spatial import KDTree
from tqdm import tqdm

sys.path.append(os.path.dirname(os.path.abspath(__file__)))

from utils.model import ContexST


DEFAULT_CHECKPOINT = (
    "checkpoints/"
    "ContexST_full/checkpoint_epoch_2.pt"
)
DEFAULT_VOCAB = "vocab.json"
DEFAULT_GENE_EMB = "nicheformer_gene_emb.npy"


def build_model_from_checkpoint(ckpt_path, vocab_path, gene_emb_path, device,
                                neighbor_order_override=None):

    ckpt = torch.load(ckpt_path, map_location=device, weights_only=False)
    saved = ckpt["args"]

    use_random = saved.get("random_gene_emb", False)
    emb_src = None if use_random else gene_emb_path

    nbr_order = neighbor_order_override or saved.get("neighbor_order", "default")
    if neighbor_order_override is not None:
        ckpt_order = saved.get("neighbor_order", "default")
        if neighbor_order_override != ckpt_order:
            print(f"neighbor_order: ckpt='{ckpt_order}' "
                  f"inference='{neighbor_order_override}'")

    model = ContexST(
        gene_emb_path=emb_src,
        vocab_path=vocab_path,
        n_layer=saved["n_layer"],
        d_state=saved["d_state"],
        d_conv=saved["d_conv"],
        expand=saved["expand"],
        headdim=saved["headdim"],
        mamba_version=saved["mamba_version"],
        proj_hidden=saved["proj_hidden"],
        temperature=saved["temperature"],
        neighbor_drop_rate_1=saved["neighbor_drop_rate_1"],
        neighbor_drop_rate_2=saved["neighbor_drop_rate_2"],
        gene_drop_rate_1=saved["gene_drop_rate_1"],
        gene_drop_rate_2=saved["gene_drop_rate_2"],
        neighbor_gene_drop_rate=saved["neighbor_gene_drop_rate"],
        gene_emb_dim=saved.get("gene_emb_dim", 512),
        use_rel_pos=not saved.get("no_rel_pos", False),
        neighbor_order=nbr_order,
        use_contrastive_loss=not saved.get("no_contrastive_loss", False),
        use_gene_pred_loss=not saved.get("no_gene_pred_loss", False),
    )

    model.load_state_dict(ckpt["model_state_dict"])
    model.to(device).eval()

    return model, saved["n_neighbors"]


def prepare_inputs(adata, vocab):
    X = adata.X
    if sp.issparse(X):
        X = np.asarray(X.todense()).astype(np.float32)
    else:
        X = np.asarray(X).astype(np.float32)

    if "spatial" not in adata.obsm:
        raise ValueError("adata.obsm['spatial'] not found.")
    spatial = adata.obsm["spatial"].astype(np.float32).copy() 
    xy_min = spatial.min(axis=0)
    xy_max = spatial.max(axis=0)
    xy_range = xy_max - xy_min
    xy_range[xy_range == 0] = 1.0
    spatial = (spatial - xy_min) / xy_range * 1000.0 
    missing = [g for g in adata.var_names if g not in vocab] 
    if missing:
        raise ValueError(
            f"{len(missing)} genes in h5ad are not in vocab. "
            f"First 5: {missing[:5]}"
        )
    gene_indices = np.array([vocab[g] for g in adata.var_names], dtype=np.int64) # 

    return X, spatial, gene_indices


def build_cell_sequence(cell_idx, spatial, tree, n_neighbors, selection="near"):

    # target-only: sequence = [target], no neighbors
    if n_neighbors == 0:
        return (np.array([cell_idx], dtype=np.int64),
                np.zeros((1, 2), dtype=np.float32),
                np.ones(1, dtype=np.float32))

    n_cells = spatial.shape[0]
    if selection == "far":
        d = np.linalg.norm(spatial - spatial[cell_idx], axis=1)
        d[cell_idx] = -np.inf                     
        k = min(n_neighbors, n_cells - 1)
        far = np.argpartition(d, -k)[-k:]          
        order = np.argsort(d[far])[::-1]           
        nids = far[order]
        dists = d[nids]
    elif selection == "random":
        rng = np.random.default_rng(cell_idx)      # fixed per cell -> reproducible
        k = min(n_neighbors, n_cells - 1)
        cand = rng.choice(n_cells - 1, k, replace=False)
        cand[cand >= cell_idx] += 1                # skip the target itself
        d = np.linalg.norm(spatial[cand] - spatial[cell_idx], axis=1)
        order = np.argsort(d)[::-1]                # far -> near, same as near/far
        nids = cand[order]
        dists = d[order]
    else:
        k = min(n_neighbors + 1, n_cells)
        dists, nids = tree.query(spatial[cell_idx], k=k)
        mask = nids != cell_idx
        dists = dists[mask][:n_neighbors]
        nids = nids[mask][:n_neighbors]

        dists = dists[::-1]
        nids = nids[::-1]

    n_actual = len(nids)
    max_dist = max(dists[0] if n_actual > 0 else 1.0, 1e-6)

    seq_ids = np.zeros(n_neighbors + 1, dtype=np.int64)
    rel_coords = np.zeros((n_neighbors + 1, 2), dtype=np.float32)
    neighbor_mask = np.zeros(n_neighbors + 1, dtype=np.float32)

    seq_ids[:n_actual] = nids
    seq_ids[-1] = cell_idx
    rel_coords[:n_actual] = (spatial[nids] - spatial[cell_idx]) / max_dist
    neighbor_mask[:n_actual] = 1.0
    neighbor_mask[-1] = 1.0

    return seq_ids, rel_coords, neighbor_mask 


def embed_one(model, h5ad_path, vocab, n_neighbors, device,
              batch_size=32, use_mixed_precision=False, selection="near"):
    adata = ad.read_h5ad(h5ad_path)
    print(f"n_cells={adata.n_obs:,}, n_genes={adata.n_vars:,}")
    return compute_embeddings(
        model, adata, vocab, n_neighbors, device,
        batch_size=batch_size, use_mixed_precision=use_mixed_precision,
        selection=selection,
    )


@torch.no_grad()
def compute_embeddings(model, adata, vocab, n_neighbors, device,
                       batch_size=8, use_mixed_precision=False, selection="near"):
    X, spatial, gene_indices = prepare_inputs(adata, vocab)
    n_cells = X.shape[0]
    tree = KDTree(spatial)

    gene_indices_t = torch.from_numpy(gene_indices).to(device)
    d_model = model.encoder.cell_emb.emb_dim
    out = np.zeros((n_cells, d_model), dtype=np.float32)

    for start in tqdm(range(0, n_cells, batch_size), desc="Embedding"):
        end = min(start + batch_size, n_cells)
        chunk = list(range(start, end)) 

        seq_ids_list, rel_list, mask_list = [], [], []
        for c in chunk:
            sids, rel, nm = build_cell_sequence(c, spatial, tree, n_neighbors,
                                                selection=selection)
            seq_ids_list.append(sids)
            rel_list.append(rel)
            mask_list.append(nm)

        all_ids = np.unique(np.concatenate(seq_ids_list)) 
        expr_block = X[all_ids] 
        id_to_pos = np.zeros(all_ids[-1] + 1, dtype=np.int64)
        id_to_pos[all_ids] = np.arange(len(all_ids))

        expr_batch = np.stack([expr_block[id_to_pos[s]] for s in seq_ids_list]) 
        B, S, G = expr_batch.shape

        expression = torch.from_numpy(expr_batch).to(device).view(B * S, G).half() 
        rel_coords = torch.from_numpy(np.stack(rel_list)).to(device)
        neighbor_mask = torch.from_numpy(np.stack(mask_list)).to(device)

        if use_mixed_precision:
            with torch.amp.autocast("cuda", dtype=torch.bfloat16):
                emb = model.encoder(
                    expression, gene_indices_t, rel_coords,
                    seq_len=S, gene_mask=None,
                    neighbor_gene_drop_rate=0.0, keep_mask=neighbor_mask,
                )
        else:
            emb = model.encoder(
                expression.float(), gene_indices_t, rel_coords,
                seq_len=S, gene_mask=None,
                neighbor_gene_drop_rate=0.0, keep_mask=neighbor_mask,
            )

        out[start:end] = emb.float().cpu().numpy()

    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", default=None, help="Single input h5ad file.")
    ap.add_argument("--output", default=None, help="Output .npy path.")
    ap.add_argument("--h5ad_dir", default=None,
                    help="Folder of h5ad files; embed every *.h5ad in it.")
    ap.add_argument("--output_dir", default="emb_output/contexst/ContexST_full",
                    help="Output folder for batch mode; writes <stem>.npy per input.")
    ap.add_argument("--checkpoint", default=DEFAULT_CHECKPOINT)
    ap.add_argument("--vocab_path", default=DEFAULT_VOCAB)
    ap.add_argument("--gene_emb_path", default=DEFAULT_GENE_EMB)
    ap.add_argument("--batch_size", type=int, default=32)
    ap.add_argument("--n_neighbors", type=int, default=None,
                    help="Override; defaults to value stored in checkpoint.")
    ap.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    ap.add_argument("--use_mixed_precision", action="store_true")
    ap.add_argument("--neighbor_order", choices=["default", "reverse", "random"],
                    default=None,
                    help="Override the checkpoint's neighbor_order at inference time.")
    ap.add_argument("--neighbor_selection", choices=["near", "far", "random"], default="near",
                    help="Which cells fill the neighbor sequence: 'near' or 'far'")
    args = ap.parse_args()

    device = torch.device(args.device)

    print(f"Loading checkpoint: {args.checkpoint}")
    model, ckpt_n_neighbors = build_model_from_checkpoint(
        args.checkpoint, args.vocab_path, args.gene_emb_path, device,
        neighbor_order_override=args.neighbor_order,
    )
    n_neighbors = args.n_neighbors if args.n_neighbors is not None else ckpt_n_neighbors
    n_params = sum(p.numel() for p in model.parameters()) 
    print(f"params: {n_params:,} | n_neighbors: {n_neighbors} | "
          f"neighbor_selection: {args.neighbor_selection} | device: {device}")

    with open(args.vocab_path) as f:
        vocab = json.load(f)

    if args.h5ad_dir:
        os.makedirs(args.output_dir, exist_ok=True)
        files = sorted(f for f in os.listdir(args.h5ad_dir) if f.endswith(".h5ad"))
        print(f"Batch mode: {len(files)} h5ad in {args.h5ad_dir} -> {args.output_dir}")
        for fname in files:
            stem = fname[:-len(".h5ad")]
            in_path = os.path.join(args.h5ad_dir, fname)
            out_path = os.path.join(args.output_dir, f"{stem}.npy")
            if os.path.exists(out_path):
                print(f"[skip] exists: {out_path}")
                continue
            print(f"\n[{stem}] {in_path}")
            try:
                emb = embed_one(
                    model, in_path, vocab, n_neighbors, device,
                    batch_size=args.batch_size,
                    use_mixed_precision=args.use_mixed_precision,
                    selection=args.neighbor_selection,
                )
                np.save(out_path, emb)
                print(f"Saved {emb.shape} float32 {out_path}")
            except Exception as e:
                print(e)
                pass
        return

    print(f"Loading h5ad: {args.h5ad}")
    emb = embed_one(
        model, args.h5ad, vocab, n_neighbors, device,
        batch_size=args.batch_size,
        use_mixed_precision=args.use_mixed_precision,
        selection=args.neighbor_selection,
    )

    out_dir = os.path.dirname(os.path.abspath(args.output))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    np.save(args.output, emb)
    print(f"Saved {emb.shape} float32 {args.output}")


if __name__ == "__main__":
    main()
