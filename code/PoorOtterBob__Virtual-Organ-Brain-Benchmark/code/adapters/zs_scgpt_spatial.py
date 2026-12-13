import argparse, glob, importlib.util, json, os, sys, time, types
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch
torch.backends.cuda.enable_cudnn_sdp(False)

for _m in ["flash_attn", "flash_attn.flash_attention", "flash_attn.modules", "flash_attn.modules.mha", "torchtext", "torchtext.vocab"]:
    _mod = types.ModuleType(_m); _mod.__path__ = []; sys.modules[_m] = _mod
sys.modules["flash_attn.flash_attention"].FlashMHA = object
sys.modules["flash_attn.modules.mha"].FlashSelfAttention = object
_fl = types.ModuleType("scgpt_sp_model.flash_layers"); _fl.FlashscGPTLayer = object; _fl.FlashscGPTGenerator = object; sys.modules["scgpt_sp_model.flash_layers"] = _fl

WEIGHT_DIR = "/data2/brainwm/bench_final/new_fm/weights/scgpt_spatial/scGPT_spatial_v1"
CODE_DIR = "/data2/brainwm/bench_final/new_fm/repos/scGPT-spatial/scgpt_spatial/model"

def load_scgpt_spatial_model(device):
    pkg = types.ModuleType("scgpt_sp_model")
    pkg.__path__ = [CODE_DIR]
    sys.modules[pkg.__name__] = pkg
    spec = importlib.util.spec_from_file_location("scgpt_sp_model.model", os.path.join(CODE_DIR, "model.py"))
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)

    cfg = json.load(open(f"{WEIGHT_DIR}/args.json"))
    vocab = json.load(open(f"{WEIGHT_DIR}/vocab.json"))
    for s in [cfg["pad_token"], "<cls>", "<eoc>"]:
        if s not in vocab:
            vocab[s] = len(vocab)

    model = mod.TransformerModel(
        ntoken=len(vocab),
        d_model=cfg["embsize"],
        nhead=cfg["nheads"],
        d_hid=cfg["d_hid"],
        nlayers=cfg["nlayers"],
        nlayers_cls=cfg["n_layers_cls"],
        n_cls=1,
        vocab=vocab,
        dropout=cfg["dropout"],
        pad_token=cfg["pad_token"],
        pad_value=cfg["pad_value"],
        do_mvc=True,
        do_dab=False,
        use_generative_training=False,
        use_batch_labels=False,
        explicit_zero_prob=False,
        use_fast_transformer=False,
        pre_norm=False,
        use_MVC_impute=True,
        use_moe_dec=True,
    )
    state = torch.load(f"{WEIGHT_DIR}/best_model.pt", map_location="cpu", weights_only=False)
    state = {k.replace(".self_attn.Wqkv.", ".self_attn.in_proj_"): v for k, v in state.items()}
    own = model.state_dict()
    enc_keys = [k for k in own if k.startswith(("encoder.", "value_encoder.", "transformer_encoder."))]
    bad = [k for k in enc_keys if k not in state or state[k].shape != own[k].shape]
    assert not bad, f"Missing/misshapen encoder keys: {bad[:5]}"
    loaded = {k: v for k, v in state.items() if k in own and own[k].shape == v.shape}
    model.load_state_dict(loaded, strict=False)
    print(f"[scGPT-spatial] loaded {len(loaded)}/{len(own)} params (100% encoder matched), vocab={len(vocab)}", flush=True)
    return model.to(device).eval(), vocab, cfg

def digitize_51(x, rng, n_bins=51):
    if len(x) <= 1 or x.min() == x.max():
        return np.ones_like(x, dtype=np.float32)
    bins = np.quantile(x, np.linspace(0, 1, n_bins - 1))
    left = np.digitize(x, bins)
    right = np.digitize(x, bins, right=True)
    r = rng.random(len(x))
    return (np.where(r < 0.5, left, right)).astype(np.float32)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True, choices=["mer", "bgi"])
    ap.add_argument("--batch-size", type=int, default=256)
    ap.add_argument("--max-len", type=int, default=1200)
    ap.add_argument("--smoke", type=int, default=0)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    t0 = time.time()
    device = torch.device("cuda")
    model, vocab, cfg = load_scgpt_spatial_model(device)
    stats_df = pd.read_csv(f"{WEIGHT_DIR}/all_dict_mean_std.csv", index_col=0)
    stats_mean = stats_df["mean"].to_dict()
    pad_id = vocab[cfg["pad_token"]]
    cls_id = vocab["<cls>"]
    pad_val = float(cfg["pad_value"])
    emb_dim = int(cfg["embsize"])

    chunks = sorted(glob.glob(f"/data2/brainwm/bench_final/zs/nb/{args.cohort}/chunk*.h5ad"))
    all_embs = []
    rng = np.random.default_rng(42)

    for ci, cp in enumerate(chunks):
        tc = time.time()
        adata = ad.read_h5ad(cp)
        if args.smoke > 0:
            adata = adata[:args.smoke].copy()
        syms = adata.var["gene_symbol"].astype(str).to_numpy()
        src_idx, gids = [], []
        seen = set()
        for i, s in enumerate(syms):
            if s in vocab:
                gid = int(vocab[s])
                if gid not in seen:
                    seen.add(gid)
                    src_idx.append(i)
                    gids.append(gid)
        src_idx = np.asarray(src_idx, dtype=np.int64)
        gids = np.asarray(gids, dtype=np.int64)
        if ci == 0:
            print(f"  [scGPT-spatial {args.cohort}] matched genes: {len(src_idx)}/{adata.n_vars}", flush=True)

        X = adata.X
        if not sp.isspmatrix_csr(X):
            X = sp.csr_matrix(X)
        X_sub = X[:, src_idx].tocsr()
        nz_data = X_sub.data
        slide_mean = float(nz_data.mean()) if len(nz_data) > 0 else 1.0
        col_means = np.ones(len(gids), dtype=np.float32)
        X_csc = None
        for j, gid in enumerate(gids):
            m = stats_mean.get(gid)
            if m is not None and np.isfinite(m) and m > 0:
                col_means[j] = float(m)
            else:
                if X_csc is None:
                    X_csc = X_sub.tocsc()
                c0, c1 = X_csc.indptr[j], X_csc.indptr[j + 1]
                if c1 > c0:
                    col_means[j] = float((X_csc.data[c0:c1] / slide_mean).mean())

        n = adata.n_obs
        nnz_per_cell = np.diff(X_sub.indptr)
        order = np.argsort(nnz_per_cell)
        chunk_emb = np.empty((n, emb_dim), dtype=np.float32)
        indptr, indices, data = X_sub.indptr, X_sub.indices, X_sub.data

        with torch.inference_mode(), torch.autocast("cuda", dtype=torch.bfloat16):
            for s in range(0, n, args.batch_size):
                b_idx = order[s:s + args.batch_size]
                bsz = len(b_idx)
                max_l = int(min(args.max_len, 1 + max(0, nnz_per_cell[b_idx].max())))
                g_arr = np.full((bsz, max_l), pad_id, dtype=np.int64)
                v_arr = np.full((bsz, max_l), pad_val, dtype=np.float32)
                g_arr[:, 0] = cls_id
                v_arr[:, 0] = pad_val

                for r, cell_i in enumerate(b_idx):
                    a, b = indptr[cell_i], indptr[cell_i + 1]
                    if a == b:
                        continue
                    cols = indices[a:b]
                    vals = (data[a:b].astype(np.float32) / slide_mean) / col_means[cols]
                    if len(cols) > args.max_len - 1:
                        sel = rng.choice(len(cols), args.max_len - 1, replace=False)
                        cols = cols[sel]
                        vals = vals[sel]
                    bvals = digitize_51(vals, rng)
                    k = len(cols)
                    g_arr[r, 1:1 + k] = gids[cols]
                    v_arr[r, 1:1 + k] = bvals

                g_t = torch.from_numpy(g_arr).cuda(non_blocking=True)
                v_t = torch.from_numpy(v_arr).cuda(non_blocking=True)
                pad_mask = g_t.eq(pad_id)
                emb = model._encode(g_t, v_t, src_key_padding_mask=pad_mask)
                cls_e = emb[:, 0, :].float()
                cls_e = cls_e / cls_e.norm(dim=1, keepdim=True).clamp_min(1e-8)
                chunk_emb[b_idx] = cls_e.cpu().numpy()
                if (s // args.batch_size) % 200 == 0 and s > 0:
                    print(f"  [scGPT-spatial {args.cohort} c{ci:03d}] {s}/{n} ({time.time()-tc:.1f}s)", flush=True)

        assert np.isfinite(chunk_emb).all(), f"NaN/Inf in chunk {ci}"
        all_embs.append(chunk_emb)
        print(f"[scGPT-spatial {args.cohort}] chunk {ci:03d}/{len(chunks)} ({n} cells) in {time.time()-tc:.1f}s", flush=True)
        if args.smoke > 0:
            break

    mu = np.concatenate(all_embs, axis=0).astype(np.float32)
    if args.smoke > 0:
        print(f"[scGPT-spatial SMOKE OK] shape={mu.shape} norm={np.linalg.norm(mu, axis=1).mean():.3f} time={time.time()-t0:.1f}s mem_gb={torch.cuda.max_memory_allocated()/1e9:.2f}", flush=True)
        return

    ref = np.load(f"/data2/brainwm/bench_final/zs/charmony_{args.cohort}.npz")
    ref_n = len(ref["batch"])
    assert ref_n == mu.shape[0], f"Row mismatch: {ref_n} vs {mu.shape[0]}"
    out = {k: ref[k] for k in ref.files if k != "mu"}
    out["mu"] = mu
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    np.savez(args.out, **out)
    print(f"[scGPT-spatial SAVED] {args.out} shape={mu.shape} total={time.time()-t0:.1f}s", flush=True)

if __name__ == "__main__":
    main()
