"""Zero-shot cell representation extraction for Google DeepMind CellGemma-E4B (google/cellgemma-e4b).
Supports cooperative multi-GPU chunk caching via atomic lock directories in
`/data2/brainwm/bench_final/new_fm/cache/cellgemma_<cohort>/`.
"""
import argparse, glob, os, time
import anndata as ad
import numpy as np
import scipy.sparse as sp
import torch
from transformers import AutoModelForCausalLM, AutoTokenizer


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True, choices=["mer", "bgi"])
    ap.add_argument("--model-dir", default="/data2/brainwm/bench_final/new_fm/weights/cellgemma_e4b")
    ap.add_argument("--top-k", type=int, default=512)
    ap.add_argument("--batch-size", type=int, default=32)
    ap.add_argument("--reverse", action="store_true", help="Process chunks from last to first (for helper GPUs)")
    ap.add_argument("--mid-out", action="store_true", help="Process chunks from middle outward")
    ap.add_argument("--start-idx", type=int, default=-1)
    ap.add_argument("--helper-only", action="store_true", help="Exit once all chunks are claimed/done without merging")
    ap.add_argument("--smoke", type=int, default=0)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    t0 = time.time()
    cache_dir = f"/data2/brainwm/bench_final/new_fm/cache/cellgemma_{args.cohort}_k{args.top_k}"
    if args.smoke == 0:
        os.makedirs(cache_dir, exist_ok=True)

    tok = AutoTokenizer.from_pretrained(args.model_dir)
    pre_ids = tok("<bos><|turn>user\nSource:", add_special_tokens=False)["input_ids"]
    suf_ids = tok("<turn|>\n", add_special_tokens=False)["input_ids"]
    sp_id = tok.convert_tokens_to_ids("▁")
    pad_id = tok.pad_token_id if tok.pad_token_id is not None else 0

    backbone = None
    hidden_dim = 2560

    def ensure_model():
        nonlocal backbone, hidden_dim
        if backbone is None:
            tl = time.time()
            full_model = AutoModelForCausalLM.from_pretrained(
                args.model_dir, dtype=torch.bfloat16, device_map={"": 0}, attn_implementation="sdpa"
            )
            backbone = full_model.model.eval()
            del full_model
            torch.cuda.empty_cache()
            hidden_dim = backbone.config.hidden_size
            print(f"[CellGemma-E4B] loaded backbone dim={hidden_dim} in {time.time()-tl:.1f}s", flush=True)

    chunks = sorted(glob.glob(f"/data2/brainwm/bench_final/zs/nb/{args.cohort}/chunk*.h5ad"))
    idxs = list(range(len(chunks)))
    if args.reverse:
        idxs.reverse()
    elif args.mid_out:
        m = len(idxs) // 2
        idxs = sorted(idxs, key=lambda x: abs(x - m))
    elif args.start_idx >= 0:
        idxs = idxs[args.start_idx:] + idxs[:args.start_idx]

    for ci in idxs:
        cp = chunks[ci]
        c_npy = f"{cache_dir}/c{ci:03d}.npy"
        c_lock = f"{cache_dir}/c{ci:03d}.lock"
        if args.smoke == 0:
            if os.path.exists(c_npy):
                print(f"[CellGemma {args.cohort}] chunk {ci:03d} already cached -> {c_npy}", flush=True)
                continue
            try:
                os.mkdir(c_lock)
            except FileExistsError:
                print(f"[CellGemma {args.cohort}] chunk {ci:03d} claimed by another worker, skipping", flush=True)
                continue

        ensure_model()
        tc = time.time()
        adata = ad.read_h5ad(cp)
        if args.smoke > 0:
            adata = adata[:args.smoke].copy()
        syms = adata.var["gene_symbol"].astype(str).str.upper().to_numpy()

        vmap = tok.get_vocab()
        gene_tok = np.array([vmap.get(s, -1) if vmap.get(s, -1) >= 256000 else -1 for s in syms], dtype=np.int64)
        if ci == idxs[0]:
            print(f"  [CellGemma {args.cohort}] matched dedicated gene tokens: {(gene_tok >= 0).sum()}/{len(syms)}", flush=True)

        X = adata.X
        if not sp.isspmatrix_csr(X):
            X = sp.csr_matrix(X)
        indptr, indices, data = X.indptr, X.indices, X.data
        n = adata.n_obs
        chunk_emb = np.empty((n, hidden_dim), dtype=np.float32)

        nnz_arr = np.diff(indptr)
        order = np.argsort(-nnz_arr, kind="stable")

        with torch.inference_mode(), torch.autocast("cuda", dtype=torch.bfloat16):
            for s in range(0, n, args.batch_size):
                e = min(s + args.batch_size, n)
                b_idx = order[s:e]
                bsz = len(b_idx)
                seqs = []
                max_l = 1
                for r in b_idx:
                    a, b = indptr[r], indptr[r + 1]
                    cols = indices[a:b]
                    vals = data[a:b]
                    keep = (vals > 0) & (gene_tok[cols] >= 0)
                    if keep.any():
                        ck = cols[keep]; vk = vals[keep]
                        ord_g = np.argsort(-vk, kind="stable")[:args.top_k]
                        gtoks = gene_tok[ck[ord_g]]
                        body = np.empty(2 * len(gtoks), dtype=np.int64)
                        body[0::2] = sp_id
                        body[1::2] = gtoks
                        seq = np.concatenate([pre_ids, body, suf_ids])
                    else:
                        seq = np.array(pre_ids + suf_ids, dtype=np.int64)
                    seqs.append(seq)
                    if len(seq) > max_l:
                        max_l = len(seq)

                max_l = ((max_l + 7) // 8) * 8
                inp = np.full((bsz, max_l), pad_id, dtype=np.int64)
                msk = np.zeros((bsz, max_l), dtype=np.int64)
                pool_msk = np.zeros((bsz, max_l), dtype=np.float32)
                n_pre, n_suf = len(pre_ids), len(suf_ids)
                for j, seq in enumerate(seqs):
                    L = len(seq)
                    inp[j, :L] = seq
                    msk[j, :L] = 1
                    if L > n_pre + n_suf:
                        pool_msk[j, n_pre:L - n_suf] = 1.0
                    else:
                        pool_msk[j, :L] = 1.0

                inp_t = torch.from_numpy(inp).cuda(non_blocking=True)
                msk_t = torch.from_numpy(msk).cuda(non_blocking=True)
                pmsk_t = torch.from_numpy(pool_msk).unsqueeze(-1).cuda(non_blocking=True)
                out = backbone(input_ids=inp_t, attention_mask=msk_t, use_cache=False)
                h = out.last_hidden_state
                pooled = (h.float() * pmsk_t).sum(dim=1) / pmsk_t.sum(dim=1).clamp_min(1.0)
                chunk_emb[b_idx] = pooled.cpu().numpy()

                if (s // args.batch_size) % 100 == 0 and s > 0:
                    print(f"  [CellGemma {args.cohort} c{ci:03d}] {s}/{n} ({time.time()-tc:.1f}s)", flush=True)

        assert np.isfinite(chunk_emb).all()
        if args.smoke > 0:
            print(f"[CellGemma SMOKE OK] shape={chunk_emb.shape} time={time.time()-t0:.1f}s", flush=True)
            return
        tmp_npy = f"{c_npy}.{os.getpid()}.tmp.npy"
        np.save(tmp_npy, chunk_emb)
        os.replace(tmp_npy, c_npy)
        print(f"[CellGemma {args.cohort}] chunk {ci:03d}/{len(chunks)} ({n} cells) saved in {time.time()-tc:.1f}s", flush=True)

    if args.helper_only:
        print(f"[CellGemma {args.cohort}] helper worker finished!", flush=True)
        return

    # Free GPU memory while waiting for any remaining helper chunks
    if backbone is not None:
        del backbone
        torch.cuda.empty_cache()

    while not all(os.path.exists(f"{cache_dir}/c{i:03d}.npy") for i in range(len(chunks))):
        done_n = sum(os.path.exists(f"{cache_dir}/c{i:03d}.npy") for i in range(len(chunks)))
        print(f"[CellGemma {args.cohort}] waiting for helper chunks ({done_n}/{len(chunks)} ready)...", flush=True)
        time.sleep(30)

    all_embs = [np.load(f"{cache_dir}/c{i:03d}.npy") for i in range(len(chunks))]
    mu = np.concatenate(all_embs, axis=0).astype(np.float32)
    ref = np.load(f"/data2/brainwm/bench_final/zs/charmony_{args.cohort}.npz")
    out = {k: ref[k] for k in ref.files if k != "mu"}
    out["mu"] = mu
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    np.savez(args.out, **out)
    print(f"[CellGemma SAVED] {args.out} shape={mu.shape} total={time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
