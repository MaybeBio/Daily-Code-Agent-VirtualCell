"""Zero-shot cell embedding for AIDO.Cell-100M with pure GPU bfloat16 Flash-SDPA & cooperative multi-GPU chunk caching."""
import argparse, glob, os, sys, time
sys.path.insert(0, "/data2/brainwm/bench_final/new_fm/repos/ModelGenerator_gbcell/huggingface/gb.cell")
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch

import transformers.pytorch_utils as _pu
if not hasattr(_pu, "find_pruneable_heads_and_indices"):
    _pu.find_pruneable_heads_and_indices = lambda *a, **k: (set(), None)
if not hasattr(_pu, "prune_linear_layer"):
    _pu.prune_linear_layer = lambda l, *a, **k: l
if not hasattr(_pu, "apply_chunking_to_forward"):
    _pu.apply_chunking_to_forward = lambda fn, cs, cd, *t: fn(*t)

import gb_cell.models.modeling_cellfoundation as mcf
from gb_cell.models import CellFoundationConfig, CellFoundationModel
from gb_cell.utils.preprocessing import preprocess_counts
from safetensors.torch import load_file

def _sdpa_fwd(self, hidden_states, attention_mask=None, head_mask=None, encoder_hidden_states=None,
              encoder_attention_mask=None, past_key_value=None, output_attentions=False, rotary_pos_emb=None):
    q = self.transpose_for_scores(self.query(hidden_states))
    k = self.transpose_for_scores(self.key(hidden_states))
    v = self.transpose_for_scores(self.value(hidden_states))
    if rotary_pos_emb is not None:
        q = q.permute(2, 0, 1, 3).contiguous()
        k = k.permute(2, 0, 1, 3).contiguous()
        q = mcf.apply_rotary_pos_emb(q, rotary_pos_emb)
        k = mcf.apply_rotary_pos_emb(k, rotary_pos_emb)
        q = q.permute(1, 2, 0, 3).contiguous()
        k = k.permute(1, 2, 0, 3).contiguous()
    ctx = torch.nn.functional.scaled_dot_product_attention(q, k, v, dropout_p=0.0, is_causal=False)
    ctx = ctx.permute(0, 2, 1, 3).contiguous()
    ctx = ctx.view(ctx.size()[:-2] + (self.all_head_size,))
    return (ctx,)

mcf.CellFoundationSelfAttention.forward = _sdpa_fwd
mcf.bert_extended_attention_mask = lambda *a, **k: None

GENE_LIST = "/data2/brainwm/bench_final/new_fm/repos/ModelGenerator_gbcell/huggingface/gb.cell/gb_cell/models/gene_lists/OS_scRNA_gene_index.19264.tsv"

def claim_lock(c_lock, c_npy):
    if os.path.exists(c_npy):
        return False
    try:
        os.mkdir(c_lock)
        with open(f"{c_lock}/pid", "w") as fh:
            fh.write(str(os.getpid()))
        return True
    except FileExistsError:
        try:
            pid = int(open(f"{c_lock}/pid").read().strip())
            os.kill(pid, 0)
            return False
        except Exception:
            try:
                with open(f"{c_lock}/pid", "w") as fh:
                    fh.write(str(os.getpid()))
                return True
            except Exception:
                return False

def build_gene_mapping(adata, model_genes):
    g2i = {g: i for i, g in enumerate(model_genes)}
    syms = adata.var["gene_symbol"].astype(str).to_numpy()
    src_idx, dst_idx = [], []
    seen = set()
    for si, s in enumerate(syms):
        di = g2i.get(s)
        if di is not None and di not in seen:
            seen.add(di)
            src_idx.append(si)
            dst_idx.append(di)
    order = np.argsort(dst_idx)
    return np.asarray(src_idx, dtype=np.int64)[order], np.asarray(dst_idx, dtype=np.int64)[order]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True, choices=["mer", "bgi"])
    ap.add_argument("--model-dir", default="/data2/brainwm/bench_final/new_fm/weights/aido_cell_100m")
    ap.add_argument("--batch-size", type=int, default=32)
    ap.add_argument("--reverse", action="store_true")
    ap.add_argument("--start-idx", type=int, default=-1)
    ap.add_argument("--helper-only", action="store_true")
    ap.add_argument("--smoke", type=int, default=0)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    if args.smoke == 0 and os.path.exists(args.out):
        print(f"[AIDO] {args.out} already exists, skipping.", flush=True)
        return

    t0 = time.time()
    cache_dir = f"/data2/brainwm/bench_final/new_fm/cache/aido_{args.cohort}"
    if args.smoke == 0:
        os.makedirs(cache_dir, exist_ok=True)

    model_genes = pd.read_csv(GENE_LIST, sep="\t")["gene_name"].to_numpy()
    n_model_genes = len(model_genes)
    chunks = sorted(glob.glob(f"/data2/brainwm/bench_final/zs/nb/{args.cohort}/chunk*.h5ad"))
    idxs = list(range(len(chunks)))
    if args.reverse:
        idxs.reverse()
    elif args.start_idx >= 0:
        idxs = idxs[args.start_idx:] + idxs[:args.start_idx]

    model = None
    cfg = None
    hidden_dim = 640

    for ci in idxs:
        cp = chunks[ci]
        c_npy = f"{cache_dir}/c{ci:03d}.npy"
        c_lock = f"{cache_dir}/c{ci:03d}.lock"
        if args.smoke == 0:
            if not claim_lock(c_lock, c_npy):
                continue

        if model is None:
            cfg = CellFoundationConfig.from_pretrained(args.model_dir)
            cfg.is_decoder = False; cfg.add_cross_attention = False; cfg.chunk_size_feed_forward = 0
            model = CellFoundationModel(cfg)
            sd = load_file(os.path.join(args.model_dir, "model.safetensors"))
            sd_clean = {k[5:] if k.startswith("bert.") else k: v for k, v in sd.items() if not k.startswith("cls.")}
            miss, unexp = model.load_state_dict(sd_clean, strict=False)
            print(f"[AIDO load] missing={len(miss)} unexpected={len(unexp)}", flush=True)
            model = model.cuda().to(torch.bfloat16).eval()
            model.get_head_mask = lambda hm, n: [None] * n
            hidden_dim = cfg.hidden_size

        tc = time.time()
        adata = ad.read_h5ad(cp)
        if args.smoke > 0:
            adata = adata[:args.smoke].copy()
        src_idx, dst_idx = build_gene_mapping(adata, model_genes)
        active_pos = torch.from_numpy(np.concatenate([dst_idx, [n_model_genes, n_model_genes + 1]])).cuda()
        print(f"  [AIDO {args.cohort} c{ci:03d}] matched genes: {len(src_idx)}/{adata.n_vars} -> active_seq_len={len(active_pos)}", flush=True)
        X = adata.X
        if not sp.isspmatrix_csr(X):
            X = sp.csr_matrix(X)
        X_sub = X[:, src_idx].tocsr()
        n = adata.n_obs
        chunk_emb = np.empty((n, hidden_dim), dtype=np.float32)

        with torch.inference_mode():
            act_rope = model.rotary_pos_emb(n_model_genes + 2)[active_pos] if cfg.position_embedding_type == "rope" else None
            pos_emb_act = model.position_embedding(active_pos).unsqueeze(0).to(torch.bfloat16) if cfg.position_embedding_type == "absolute" else 0.0
            for s in range(0, n, args.batch_size):
                e = min(s + args.batch_size, n)
                sub = X_sub[s:e].toarray().astype(np.float32)
                rsum = sub.sum(axis=1)
                x_t = preprocess_counts(sub, device="cuda")  # already bfloat16 on CUDA
                if (rsum == 0).any():
                    zmask = torch.from_numpy(rsum == 0).cuda()
                    x_t[zmask, :-2] = 0.0
                h = model.gene_embedding(x_t.unsqueeze(-1)).to(torch.bfloat16) + pos_emb_act
                enc_out = model.encoder(h, attention_mask=None, head_mask=[None]*cfg.num_hidden_layers, rotary_pos_emb=act_rope)
                chunk_emb[s:e] = enc_out[0][:, :-2, :].float().mean(dim=1).cpu().numpy()
                if (s // args.batch_size) % 100 == 0 and s > 0:
                    print(f"  [AIDO {args.cohort} c{ci:03d}] {s}/{n} ({time.time()-tc:.1f}s)", flush=True)

        assert np.isfinite(chunk_emb).all()
        if args.smoke > 0:
            print(f"[AIDO SMOKE OK] shape={chunk_emb.shape} time={time.time()-t0:.1f}s", flush=True)
            if args.out and args.out != "/dev/null":
                np.save(args.out, chunk_emb)
            return
        tmp_npy = f"{c_npy}.{os.getpid()}.tmp.npy"
        np.save(tmp_npy, chunk_emb)
        os.replace(tmp_npy, c_npy)
        print(f"[AIDO {args.cohort}] chunk {ci:03d}/{len(chunks)} ({n} cells) saved in {time.time()-tc:.1f}s", flush=True)

    if args.helper_only:
        print(f"[AIDO {args.cohort}] helper worker finished!", flush=True)
        return

    if model is not None:
        del model
        torch.cuda.empty_cache()

    while not all(os.path.exists(f"{cache_dir}/c{i:03d}.npy") for i in range(len(chunks))):
        if os.path.exists(args.out):
            return
        done_n = sum(os.path.exists(f"{cache_dir}/c{i:03d}.npy") for i in range(len(chunks)))
        print(f"[AIDO {args.cohort}] waiting for helper chunks ({done_n}/{len(chunks)} ready)...", flush=True)
        time.sleep(30)

    if os.path.exists(args.out):
        return
    all_embs = [np.load(f"{cache_dir}/c{i:03d}.npy") for i in range(len(chunks))]
    mu = np.concatenate(all_embs, axis=0).astype(np.float32)
    ref = np.load(f"/data2/brainwm/bench_final/zs/charmony_{args.cohort}.npz")
    out = {k: ref[k] for k in ref.files if k != "mu"}
    out["mu"] = mu
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    tmp_out = f"{args.out}.{os.getpid()}.tmp.npz"
    np.savez(tmp_out, **out)
    os.replace(tmp_out, args.out)
    print(f"[AIDO SAVED] {args.out} shape={mu.shape} total={time.time()-t0:.1f}s", flush=True)

if __name__ == "__main__":
    main()
