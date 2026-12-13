import argparse, glob, json, os, sys, time
import anndata as ad
import numpy as np
import scipy.sparse as sp
import torch
import torch.nn as nn
import torch.nn.functional as F
import yaml
from safetensors.torch import load_file

torch.backends.cuda.enable_cudnn_sdp(False)

WROOT = "/data2/brainwm/bench_final/new_fm/weights/tahoe_x1"

def get_act(name: str):
    if name == "relu":
        return F.relu
    if name == "gelu":
        return F.gelu
    if name == "leaky_relu":
        return F.leaky_relu
    if name == "sigmoid":
        return torch.sigmoid
    raise ValueError(f"Unknown activation: {name}")

class PureGeneEncoder(nn.Module):
    def __init__(self, vocab_size: int, d_model: int, padding_idx: int, use_norm: bool, eps: float = 1e-5):
        super().__init__()
        self.embedding = nn.Embedding(vocab_size, d_model, padding_idx=padding_idx)
        self.use_norm = use_norm
        if use_norm:
            self.enc_norm = nn.LayerNorm(d_model, eps=eps)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        h = self.embedding(x)
        if self.use_norm:
            h = self.enc_norm(h)
        return h

class PureValueEncoder(nn.Module):
    def __init__(self, d_model: int, max_value: float, activation: str, use_norm: bool, eps: float = 1e-5):
        super().__init__()
        self.linear1 = nn.Linear(1, d_model)
        self.act = get_act(activation)
        self.linear2 = nn.Linear(d_model, d_model)
        self.use_norm = use_norm
        if use_norm:
            self.norm = nn.LayerNorm(d_model, eps=eps)
        self.max_value = float(max_value)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        x = torch.clamp(x.unsqueeze(-1), max=self.max_value)
        h = self.linear2(self.act(self.linear1(x)))
        if self.use_norm:
            h = self.norm(h)
        return h

class PureSelfAttn(nn.Module):
    def __init__(self, d_model: int, n_heads: int):
        super().__init__()
        self.d_model = d_model
        self.n_heads = n_heads
        self.head_dim = d_model // n_heads
        self.Wqkv = nn.Linear(d_model, 3 * d_model)
        self.out_proj = nn.Linear(d_model, d_model)

    def forward(self, x: torch.Tensor, attn_mask: torch.Tensor) -> torch.Tensor:
        b, s, d = x.shape
        qkv = self.Wqkv(x)
        q, k, v = qkv.chunk(3, dim=-1)
        q = q.view(b, s, self.n_heads, self.head_dim).transpose(1, 2)
        k = k.view(b, s, self.n_heads, self.head_dim).transpose(1, 2)
        v = v.view(b, s, self.n_heads, self.head_dim).transpose(1, 2)
        out = F.scaled_dot_product_attention(q, k, v, attn_mask=attn_mask, dropout_p=0.0, is_causal=False)
        out = out.transpose(1, 2).contiguous().view(b, s, d)
        return self.out_proj(out)

class PureTXBlock(nn.Module):
    def __init__(self, d_model: int, n_heads: int, expansion_ratio: int, act_name: str, eps: float = 1e-5, use_glu: bool = False):
        super().__init__()
        self.self_attn = PureSelfAttn(d_model, n_heads)
        ff_dim = d_model * expansion_ratio
        self.up_proj = nn.Linear(d_model, ff_dim)
        self.down_proj = nn.Linear(ff_dim, d_model)
        self.use_glu = use_glu
        if use_glu:
            self.gate_proj = nn.Linear(d_model, ff_dim)
        self.norm1 = nn.LayerNorm(d_model, eps=eps)
        self.norm2 = nn.LayerNorm(d_model, eps=eps)
        self.act = get_act(act_name)

    def forward(self, x: torch.Tensor, attn_mask: torch.Tensor) -> torch.Tensor:
        x = x + self.self_attn(self.norm1(x), attn_mask)
        h = self.norm2(x)
        if self.use_glu:
            ff = self.down_proj(self.act(self.gate_proj(h)) * self.up_proj(h))
        else:
            ff = self.down_proj(self.act(self.up_proj(h)))
        return x + ff

class PureTXEncoder(nn.Module):
    def __init__(self, n_layers: int, d_model: int, n_heads: int, expansion_ratio: int, act_name: str, eps: float = 1e-5, use_glu: bool = False):
        super().__init__()
        self.layers = nn.ModuleList([
            PureTXBlock(d_model, n_heads, expansion_ratio, act_name, eps=eps, use_glu=use_glu)
            for _ in range(n_layers)
        ])
        self.norm = nn.LayerNorm(d_model, eps=eps)

    def forward(self, x: torch.Tensor, key_padding_mask: torch.Tensor) -> torch.Tensor:
        # key_padding_mask: (B, S) bool, True = valid token, False = pad token
        attn_mask = key_padding_mask[:, None, None, :]
        for layer in self.layers:
            x = layer(x, attn_mask)
        return self.norm(x)

class PureTahoeX1(nn.Module):
    def __init__(self, mc: dict, cc: dict):
        super().__init__()
        d_model = mc["d_model"]
        eps = float(mc.get("norm_config", {}).get("eps", 1e-5))
        self.pad_token_id = int(cc["pad_token_id"])
        self.gene_encoder = PureGeneEncoder(
            mc["vocab_size"], d_model, self.pad_token_id,
            bool(mc.get("gene_encoder", {}).get("use_norm", True)), eps=eps
        )
        self.flag_encoder = nn.Embedding(2, d_model)
        ee = mc["expression_encoder"]
        self.expression_encoder = PureValueEncoder(
            d_model, ee.get("max_value", 512), ee.get("activation", "relu"),
            bool(ee.get("use_norm", True)), eps=eps
        )
        self.transformer_encoder = PureTXEncoder(
            mc["n_layers"], d_model, mc["n_heads"], mc.get("expansion_ratio", 4),
            mc.get("transformer_activation", "relu"), eps=eps, use_glu=bool(mc.get("use_glu", False))
        )

    @torch.inference_mode()
    def encode_cls(self, genes: torch.Tensor, values: torch.Tensor) -> torch.Tensor:
        # do_mlm=False -> gen_masks is all False, so flag_embs = 0 and no value masking
        key_padding_mask = genes.ne(self.pad_token_id)
        total_embs = self.gene_encoder(genes) + self.expression_encoder(values)
        out = self.transformer_encoder(total_embs, key_padding_mask)
        cls_emb = out[:, 0, :].float()
        return F.normalize(cls_emb, p=2, dim=1)

def load_tahoex1(size: str):
    mdir = f"{WROOT}/{size}-model"
    mc = yaml.safe_load(open(f"{mdir}/model_config.yml"))
    cc = yaml.safe_load(open(f"{mdir}/collator_config.yml"))
    vocab = json.load(open(f"{mdir}/vocab.json"))
    net = PureTahoeX1(mc, cc)
    sd_raw = load_file(f"{mdir}/model.safetensors")
    # Filter encoder keys (strip "model." prefix, skip decoders and optional chem_encoder since use_chem_inf=False)
    skip_prefixes = ("expression_decoder.", "mvc_decoder.", "chem_encoder.")
    sd = {}
    for k, v in sd_raw.items():
        k2 = k[6:] if k.startswith("model.") else k
        if any(k2.startswith(p) for p in skip_prefixes):
            continue
        sd[k2] = v
    miss, unexp = net.load_state_dict(sd, strict=True)
    assert len(miss) == 0 and len(unexp) == 0
    net = net.cuda().to(torch.bfloat16).eval()
    return net, vocab, mc, cc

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

def bin_nonzero_np(vals: np.ndarray, num_bins: int = 51, right: bool = False) -> np.ndarray:
    if len(vals) == 0:
        return vals.astype(np.float32)
    t = torch.from_numpy(vals.astype(np.float32))
    grades = torch.linspace(0.0, 1.0, num_bins - 1, dtype=torch.float32)
    bins = torch.quantile(t, grades)
    binned = torch.bucketize(t, bins, right=right)
    if not right:
        binned = binned + 1
    return binned.to(torch.float32).numpy()

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--size", required=True, choices=["70m", "1b", "3b"])
    ap.add_argument("--cohort", required=True, choices=["mer", "bgi"])
    ap.add_argument("--batch-size", type=int, default=128)
    ap.add_argument("--max-length", type=int, default=2048)
    ap.add_argument("--reverse", action="store_true")
    ap.add_argument("--helper-only", action="store_true")
    ap.add_argument("--smoke", type=int, default=0)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    if args.smoke == 0 and os.path.exists(args.out):
        print(f"[Tahoe-x1-{args.size}] {args.out} already exists, skipping.", flush=True)
        return

    t0 = time.time()
    cache_dir = f"/data2/brainwm/bench_final/new_fm/cache/tahoex1_{args.size}_{args.cohort}"
    if args.smoke == 0:
        os.makedirs(cache_dir, exist_ok=True)

    chunks = sorted(glob.glob(f"/data2/brainwm/bench_final/zs/nb/{args.cohort}/chunk*.h5ad"))
    idxs = list(range(len(chunks)))
    if args.reverse:
        idxs.reverse()

    net, vocab, mc, cc = None, None, None, None

    for ci in idxs:
        cp = chunks[ci]
        c_npy = f"{cache_dir}/c{ci:03d}.npy"
        c_lock = f"{cache_dir}/c{ci:03d}.lock"
        if args.smoke == 0 and not claim_lock(c_lock, c_npy):
            continue

        if net is None:
            tl = time.time()
            net, vocab, mc, cc = load_tahoex1(args.size)
            print(f"[Tahoe-x1-{args.size}] strict=True loaded encoder in {time.time()-tl:.1f}s", flush=True)

        tc = time.time()
        adata = ad.read_h5ad(cp)
        if args.smoke > 0:
            adata = adata[:args.smoke].copy()

        ens_ids = adata.var.index.astype(str).to_numpy()
        src_idx, dst_id = [], []
        for i, eid in enumerate(ens_ids):
            eid_clean = eid.split(".")[0].strip()
            if eid_clean in vocab:
                src_idx.append(i)
                dst_id.append(vocab[eid_clean])
        src_idx = np.asarray(src_idx, dtype=np.int64)
        dst_id = np.asarray(dst_id, dtype=np.int64)
        print(f"  [Tahoe-x1-{args.size} {args.cohort} c{ci:03d}] matched Ensembl genes: {len(src_idx)}/{adata.n_vars}", flush=True)

        X = adata.X
        if not sp.isspmatrix_csr(X):
            X = sp.csr_matrix(X)
        X_sub = X[:, src_idx].tocsr()
        n = adata.n_obs
        nnz_per_cell = np.diff(X_sub.indptr)
        order = np.argsort(nnz_per_cell)

        emb_dim = int(mc["d_model"])
        cls_id = int(vocab["<cls>"])
        pad_id = int(cc["pad_token_id"])
        pad_val = float(cc["pad_value"])
        num_bins = int(cc.get("num_bins", 51))
        right_bin = bool(cc.get("right_binning", False))
        max_len = int(args.max_length)

        chunk_emb = np.empty((n, emb_dim), dtype=np.float32)
        indptr, indices, data = X_sub.indptr, X_sub.indices, X_sub.data

        for s in range(0, n, args.batch_size):
            b_idx = order[s:s + args.batch_size]
            bsz = len(b_idx)
            max_ori = int(min(max_len, 1 + max(0, int(nnz_per_cell[b_idx].max()))))
            gene_arr = np.full((bsz, max_ori), pad_id, dtype=np.int64)
            expr_arr = np.full((bsz, max_ori), pad_val, dtype=np.float32)
            gene_arr[:, 0] = cls_id
            expr_arr[:, 0] = pad_val

            for r, cell_i in enumerate(b_idx):
                a, b = indptr[cell_i], indptr[cell_i + 1]
                if a == b:
                    continue
                cols = indices[a:b]
                vals = data[a:b].astype(np.float32)
                pos = vals > 0
                if not np.all(pos):
                    cols = cols[pos]
                    vals = vals[pos]
                if len(cols) == 0:
                    continue
                binned = bin_nonzero_np(vals, num_bins=num_bins, right=right_bin)
                g_tokens = dst_id[cols]
                if 1 + len(g_tokens) > max_ori:
                    rng = np.random.default_rng(42 + ci * 1000000 + int(cell_i))
                    sel = rng.choice(len(g_tokens), size=max_ori - 1, replace=False)
                    g_tokens = g_tokens[sel]
                    binned = binned[sel]
                k = len(g_tokens)
                gene_arr[r, 1:1 + k] = g_tokens
                expr_arr[r, 1:1 + k] = binned

            g_t = torch.from_numpy(gene_arr).cuda(non_blocking=True)
            e_t = torch.from_numpy(expr_arr).cuda(non_blocking=True).to(torch.bfloat16)
            emb = net.encode_cls(g_t, e_t)
            chunk_emb[b_idx] = emb.cpu().numpy()

        assert np.isfinite(chunk_emb).all(), f"NaN/Inf in chunk {ci}"
        if args.smoke > 0:
            print(f"[Tahoe-x1-{args.size} SMOKE OK] shape={chunk_emb.shape} norm_mean={np.linalg.norm(chunk_emb, axis=1).mean():.4f} time={time.time()-t0:.1f}s", flush=True)
            return
        tmp_npy = f"{c_npy}.{os.getpid()}.tmp.npy"
        np.save(tmp_npy, chunk_emb)
        os.replace(tmp_npy, c_npy)
        print(f"[Tahoe-x1-{args.size} {args.cohort}] chunk {ci:03d}/{len(chunks)} ({n} cells) saved in {time.time()-tc:.1f}s", flush=True)

    if args.helper_only:
        return
    if net is not None:
        del net
        torch.cuda.empty_cache()

    while not all(os.path.exists(f"{cache_dir}/c{i:03d}.npy") for i in range(len(chunks))):
        if os.path.exists(args.out):
            return
        time.sleep(15)

    if os.path.exists(args.out):
        return
    all_embs = [np.load(f"{cache_dir}/c{i:03d}.npy") for i in range(len(chunks))]
    mu = np.concatenate(all_embs, axis=0).astype(np.float32)
    ref = np.load(f"/data2/brainwm/bench_final/zs/charmony_{args.cohort}.npz")
    assert len(ref["batch"]) == mu.shape[0]
    out = {k: ref[k] for k in ref.files if k != "mu"}
    out["mu"] = mu
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    tmp_out = f"{args.out}.{os.getpid()}.tmp.npz"
    np.savez(tmp_out, **out)
    os.replace(tmp_out, args.out)
    print(f"[Tahoe-x1-{args.size} SAVED] {args.out} shape={mu.shape} total={time.time()-t0:.1f}s", flush=True)

if __name__ == "__main__":
    main()
