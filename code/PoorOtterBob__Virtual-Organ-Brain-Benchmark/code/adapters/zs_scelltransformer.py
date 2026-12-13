import argparse, glob, json, math, os, sys, time
sys.path.insert(0, "/data2/brainwm/bench_final/new_fm/weights/scelltransformer")
import anndata as ad
import numpy as np
import scipy.sparse as sp
import torch
torch.backends.cuda.enable_cudnn_sdp(False)
from safetensors.torch import load_file
from pytorch_sct import sCT, sCTConfig, RotaryEmbedding

def _fixed_rotary_forward(self, q, k):
    if self.rescaling_factor is None:
        inv_freq = 1.0 / (self.upper_freq ** (torch.arange(0, self.dim, 2, device=q.device, dtype=torch.float32) / self.dim))
    else:
        updated_base = self.upper_freq * (self.rescaling_factor ** (self.dim / (self.dim - 2)))
        inv_freq = 1.0 / (updated_base ** (torch.arange(0, self.dim, 2, device=q.device, dtype=torch.float32) / self.dim))
    if self._seq_len_cached != q.shape[-3] or self._cos_cached is None or self._cos_cached.device != q.device or self._cos_cached.dtype != q.dtype:
        cos, sin = self._compute_cos_sin_tables(q, inv_freq, seq_dimension=-3)
        self._cos_cached = cos.to(device=q.device, dtype=q.dtype)
        self._sin_cached = sin.to(device=q.device, dtype=q.dtype)
    return (
        self._apply_rotary_pos_emb(q, self._cos_cached, self._sin_cached),
        self._apply_rotary_pos_emb(k, self._cos_cached, self._sin_cached),
    )
RotaryEmbedding.forward = _fixed_rotary_forward


WEIGHT_DIR = "/data2/brainwm/bench_final/new_fm/weights/scelltransformer"

def build_sct_gene_map(adata):
    ens_vocab = json.load(open(f"{WEIGHT_DIR}/data/ensembl_id_vocab.json"))
    prot_map = json.load(open(f"{WEIGHT_DIR}/data/protein_gene_map.json"))
    src_idx, dst_idx = [], []
    seen = set()
    for i, ens in enumerate(adata.var_names):
        ens_clean = str(ens).split(".")[0]
        if ens_clean in ens_vocab:
            gi = str(ens_vocab[ens_clean])
            if gi in prot_map:
                pos = int(prot_map[gi])
                if pos not in seen:
                    seen.add(pos)
                    src_idx.append(i)
                    dst_idx.append(pos)
    return np.asarray(src_idx, dtype=np.int64), np.asarray(dst_idx, dtype=np.int64), len(prot_map)

def bin_cells_batch(X_csr, cell_indices, dst_idx, cell_len, seq_len, pad_token_id, n_bins=5):
    """Exact official sCellTransformer log1p(CP10K) + 5-bin discretization."""
    n = len(cell_indices)
    out = np.zeros((n, seq_len), dtype=np.int64)
    if seq_len > cell_len:
        out[:, cell_len:] = pad_token_id
    sub = X_csr[cell_indices]
    row_sums = np.asarray(sub.sum(axis=1)).ravel().astype(np.float32)
    indptr, indices, data = sub.indptr, sub.indices, sub.data
    for r in range(n):
        a, b = indptr[r], indptr[r + 1]
        if a == b or row_sums[r] <= 0:
            continue
        cols = indices[a:b]
        vals = np.log1p(data[a:b].astype(np.float32) * (10000.0 / row_sums[r]))
        vmin, vmax = float(vals.min()), float(vals.max())
        if vmin == vmax:
            binned = np.ones_like(vals, dtype=np.int64)
        else:
            edges = np.linspace(vmin, vmax, n_bins)
            edges[-1] += 0.01
            binned = np.digitize(vals, edges)
        out[r, dst_idx[cols]] = binned
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True, choices=["mer", "bgi"])
    ap.add_argument("--bags-per-batch", type=int, default=4)
    ap.add_argument("--smoke", type=int, default=0)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    t0 = time.time()
    cfg = sCTConfig.from_pretrained(WEIGHT_DIR)
    cfg.embeddings_layers_to_save = [cfg.num_layers]
    model = sCT(cfg)
    sd = load_file(f"{WEIGHT_DIR}/model.safetensors")
    missing, unexpected = model.load_state_dict(sd, strict=False)
    print(f"[sCT] loaded missing={len(missing)} unexpected={len(unexpected)} in {time.time()-t0:.1f}s", flush=True)
    # Only need encoder + transformer for cell embeddings! Free deconv + lm_head memory.
    del model.deconv_tower, model.lm_head
    model = model.cuda().to(torch.bfloat16).eval()

    num_cells = cfg.num_cells  # 50
    seq_len = cfg.cell_len     # 19968
    tokens_per_cell = seq_len // (2 ** cfg.num_downsamples)  # 78
    pad_id = cfg.pad_token_id  # 6
    embed_dim = cfg.embed_dim  # 1024

    chunks = sorted(glob.glob(f"/data2/brainwm/bench_final/zs/nb/{args.cohort}/chunk*.h5ad"))
    ref = np.load(f"/data2/brainwm/bench_final/zs/charmony_{args.cohort}.npz")
    batch_all = np.asarray(ref["batch"])
    sp_all = None
    if args.cohort == "mer":
        sp_all = np.load("/data2/brainwm/berackey/eval_pool/merfish_with_xy/spatial.npy")[:, :2]

    all_embs = []
    offset = 0
    for ci, cp in enumerate(chunks):
        tc = time.time()
        adata = ad.read_h5ad(cp)
        n_full = adata.n_obs
        if args.smoke > 0:
            adata = adata[:args.smoke].copy()
        n = adata.n_obs
        src_idx, dst_idx, prot_len = build_sct_gene_map(adata)
        if ci == 0:
            print(f"  [sCT {args.cohort}] matched genes: {len(src_idx)}/{adata.n_vars} -> {prot_len} (seq_len={seq_len}, tok/cell={tokens_per_cell})", flush=True)

        X = adata.X
        if not sp.isspmatrix_csr(X):
            X = sp.csr_matrix(X)
        X_sub = X[:, src_idx].tocsr()

        # Order cells into coherent 50-cell bags (same batch, and spatial proximity for MERFISH+)
        b_chunk = batch_all[offset:offset + n]
        if sp_all is not None:
            xy = np.nan_to_num(sp_all[offset:offset + n], nan=0.0)
            # Morton/grid ordering inside each section so each 50-cell bag is a local spatial patch
            gx = np.floor((xy[:, 0] - xy[:, 0].min()) / 150.0).astype(np.int64)
            gy = np.floor((xy[:, 1] - xy[:, 1].min()) / 150.0).astype(np.int64)
            order = np.lexsort((gy, gx, b_chunk))
        else:
            order = np.argsort(b_chunk, kind="stable")

        n_bags = math.ceil(n / num_cells)
        padded_len = n_bags * num_cells
        if padded_len > n:
            pad_idx = np.repeat(order[-1:], padded_len - n)
            order_pad = np.concatenate([order, pad_idx])
        else:
            order_pad = order

        chunk_emb = np.empty((n, embed_dim), dtype=np.float32)
        emb_ordered = np.empty((padded_len, embed_dim), dtype=np.float32)

        with torch.inference_mode():
            for b0 in range(0, n_bags, args.bags_per_batch):
                b1 = min(b0 + args.bags_per_batch, n_bags)
                nb = b1 - b0
                c_slice = order_pad[b0 * num_cells : b1 * num_cells]
                toks = bin_cells_batch(X_sub, c_slice, dst_idx, prot_len, seq_len, pad_id)
                inp = torch.from_numpy(toks.reshape(nb, num_cells * seq_len)).cuda(non_blocking=True)
                # Run encoder + transformer only
                e = model.token_embed(inp)
                x = e.permute(0, 2, 1)
                x = model.stem_conv(x)
                for conv_block in model.conv_tower:
                    x, _ = conv_block(x)
                x = x.permute(0, 2, 1)  # (nb, 50*78, 1024)
                for layer in model.transformer_layers:
                    x = layer(x)["embeddings"]
                # Mean pool each cell's 78 compressed gene-window tokens -> (nb * 50, 1024)
                cell_e = x.reshape(nb * num_cells, tokens_per_cell, embed_dim).float().mean(dim=1)
                emb_ordered[b0 * num_cells : b1 * num_cells] = cell_e.cpu().numpy()
                if b0 % 200 == 0 and b0 > 0:
                    print(f"  [sCT {args.cohort} c{ci:03d}] {b0 * num_cells}/{n} ({time.time()-tc:.1f}s)", flush=True)

        chunk_emb[order] = emb_ordered[:n]
        assert np.isfinite(chunk_emb).all(), f"NaN/Inf in chunk {ci}"
        all_embs.append(chunk_emb)
        offset += n_full
        print(f"[sCT {args.cohort}] chunk {ci:03d}/{len(chunks)} ({n} cells) in {time.time()-tc:.1f}s", flush=True)
        if args.smoke > 0:
            break

    mu = np.concatenate(all_embs, axis=0).astype(np.float32)
    if args.smoke > 0:
        print(f"[sCT SMOKE OK] shape={mu.shape} norm={np.linalg.norm(mu, axis=1).mean():.3f} time={time.time()-t0:.1f}s mem_gb={torch.cuda.max_memory_allocated()/1e9:.2f}", flush=True)
        return

    ref_n = len(ref["batch"])
    assert ref_n == mu.shape[0], f"Row mismatch: {ref_n} vs {mu.shape[0]}"
    out = {k: ref[k] for k in ref.files if k != "mu"}
    out["mu"] = mu
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    np.savez(args.out, **out)
    print(f"[sCT SAVED] {args.out} shape={mu.shape} total={time.time()-t0:.1f}s", flush=True)

if __name__ == "__main__":
    main()
