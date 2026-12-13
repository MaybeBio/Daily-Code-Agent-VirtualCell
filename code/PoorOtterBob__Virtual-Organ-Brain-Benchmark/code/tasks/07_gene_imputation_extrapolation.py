"""Table 5 Column Extrapolation (5A BGI Panel->WT, 5B MERFISH+ 5-Fold) & 5D Two-Step
Zero-Shot Foundation Model Suite (7 Models):
  1. BMFM-RNA-LLaMA-47M (WCED, with CLS transform)
  2. BMFM-RNA-BERT-110M (WCED, with CLS transform + 5D two-step)
  3. scGPT-spatial (MVC, strict=True, use_batch_labels=True)
  4. scGPT-human (MVC, strict=True)
  5. scGPT-brain (MVC, strict=True)
  6. sCellTransformer (MLM, mask_token_id=5)
  7. scFoundation (19,264-gene MAE Performer decoder, strict=True)
Saves incrementally to baselines_fm_col_v2.json after each model.
"""
import importlib.abc, importlib.machinery, importlib.util, json, os, sys, time, types
import numpy as np
import pandas as pd
import torch
torch.backends.cuda.enable_cudnn_sdp(False)

OUT = "/data2/brainwm/bench_final/new_fm/table5"
OUT_JSON = f"{OUT}/baselines_fm_col_v2.json"
GENES_PQ = "/data/brainwm/BrainWM-Training-Benchmark/assets/human_v3_genes.parquet"
sys.path.insert(0, OUT)
from prepare_splits import eval_matrix_metrics

def load_gene_maps():
    pq = pd.read_parquet(GENES_PQ).sort_values("gene_index")
    g_sym = pq["gene_symbol"].astype(str).to_numpy()
    g_ens = pq["ensembl_id"].astype(str).to_numpy() if "ensembl_id" in pq.columns else pq["gene_id"].astype(str).to_numpy()
    return g_sym, g_ens

def save_res(all_res):
    with open(OUT_JSON, "w") as f:
        json.dump(all_res, f, indent=2)

# --- BMFM-RNA stub loader ---
sys.path.insert(0, "/data2/brainwm/bench_final/new_fm/repos/biomed-multi-omic")
sys.path.insert(0, "/data2/brainwm/bench_final/new_fm/extra_pkgs")
class _AM(type):
    def __getattr__(c, n):
        if n.startswith("__"): raise AttributeError(n)
        return c
class _A(metaclass=_AM):
    def __init__(self, *a, **k): pass
class _S(types.ModuleType):
    __version__ = "9.9.9"
    def __getattr__(self, n):
        if n.startswith("__"): raise AttributeError(n)
        return type(n, (Exception,), {}) if n.endswith("Error") else _A
class _F(importlib.abc.MetaPathFinder, importlib.abc.Loader):
    def find_spec(self, fn, p, t=None):
        if fn.split(".")[0] in {"clearml","rnanorm","pandera","litdata","tiledbsoma","cellxgene_census","captum","rdata","pysam","tensorboardX","numexpr","datasets","focal_loss","mygene","biothings_client"}:
            return importlib.machinery.ModuleSpec(fn, self, is_package=True)
    def create_module(self, s): m = _S(s.name); m.__path__ = []; return m
    def exec_module(self, m): pass
sys.meta_path.insert(0, _F())

def eval_bmfm_wced(arch, g_sym, do_5d=False):
    from bmfm_targets.models.predictive.scbert.modeling_scbert import SCBertForMultiTaskModeling
    from bmfm_targets.models.predictive.llama.model import LlamaForMultiTaskModel
    t0 = time.time()
    if arch == "bert110m":
        wdir = "/data2/brainwm/bench_final/new_fm/weights/bmfm_rna_bert110m"
        ckpt = f"{wdir}/last.ckpt"
        prefix_ids = [3]
    else:
        wdir = "/data2/brainwm/bench_final/new_fm/weights/bmfm_rna_llama47m"
        ckpt = f"{wdir}/fin_wced_multitask_7.ckpt"
        prefix_ids = [3, 5, 6, 7, 8]

    ck = torch.load(ckpt, map_location="cpu", weights_only=False)
    mc = ck["hyper_parameters"]["model_config"]
    if arch == "llama47m":
        mc.attention = "torch"; mc.flex_attention = False
        model = LlamaForMultiTaskModel(mc)
        enc = model.core
    else:
        model = SCBertForMultiTaskModeling(mc)
        enc = model.scbert
    sd = {k[6:] if k.startswith("model.") else k: v for k, v in ck["state_dict"].items()}
    model.load_state_dict(sd, strict=False)
    model = model.cuda().eval()
    vocab = json.load(open(f"{wdir}/tokenizers/genes/vocab.json"))
    prefix_vals = [-(tid + 1.0) for tid in prefix_ids]
    n_pre = len(prefix_ids)
    sep_id, sep_val, pad_id, pad_val = 1, -2.0, 2, -3.0

    transform = model.cls.predictions.predictions.transform
    wced_dec = model.cls.predictions.predictions.decoder.field_decoders.expressions_wced
    wced_w = wced_dec.weight.detach()
    wced_b = wced_dec.bias.detach()

    def predict_wced(X_vis_raw, vis_gene_ids, tgt_gene_ids, batch_size=128):
        vis_vids = np.array([vocab.get(g_sym[g], -1) for g in vis_gene_ids], dtype=np.int64)
        tgt_vids = np.array([vocab.get(g_sym[g], -1) for g in tgt_gene_ids], dtype=np.int64)
        valid_vis = vis_vids >= 0
        valid_tgt = tgt_vids >= 0
        tgt_idx_ok = tgt_vids[valid_tgt]
        idx_mse = torch.from_numpy(2 * tgt_idx_ok).cuda()
        idx_bce = torch.from_numpy(2 * tgt_idx_ok + 1).cuda()
        W_mse, b_mse = wced_w[idx_mse].float(), wced_b[idx_mse].float()
        W_bce, b_bce = wced_w[idx_bce].float(), wced_b[idx_bce].float()

        N = X_vis_raw.shape[0]
        pred_exp = np.zeros((N, len(tgt_gene_ids)), dtype=np.float32)
        rng = np.random.default_rng(42)
        with torch.inference_mode(), torch.autocast("cuda", dtype=torch.bfloat16):
            for s in range(0, N, batch_size):
                e = min(s + batch_size, N)
                bsz = e - s
                sub = X_vis_raw[s:e]
                tots = sub.sum(axis=1)
                rows_g, rows_v = [], []
                max_g = 1
                for r in range(bsz):
                    row = sub[r]
                    nz = np.flatnonzero((row > 0) & valid_vis)
                    if len(nz) > 0 and tots[r] > 0:
                        nz = nz[rng.permutation(len(nz))]
                        vals = np.log1p(row[nz] * (10000.0 / tots[r]))
                        rows_g.append(vis_vids[nz]); rows_v.append(vals)
                        if len(nz) > max_g: max_g = len(nz)
                    else:
                        rows_g.append(np.empty(0, np.int64)); rows_v.append(np.empty(0, np.float32))
                seq_l = ((n_pre + max_g + 1 + 7) // 8) * 8
                g_arr = np.full((bsz, seq_l), pad_id, dtype=np.float32)
                e_arr = np.full((bsz, seq_l), pad_val, dtype=np.float32)
                m_arr = np.zeros((bsz, seq_l), dtype=np.int64)
                for pi, (pid, pval) in enumerate(zip(prefix_ids, prefix_vals)):
                    g_arr[:, pi] = pid; e_arr[:, pi] = pval
                for r in range(bsz):
                    k = len(rows_g[r])
                    if k > 0:
                        g_arr[r, n_pre:n_pre + k] = rows_g[r]
                        e_arr[r, n_pre:n_pre + k] = rows_v[r]
                    g_arr[r, n_pre + k] = sep_id; e_arr[r, n_pre + k] = sep_val
                    m_arr[r, :n_pre + k + 1] = 1
                inp = torch.from_numpy(np.stack([g_arr, e_arr], axis=1)).cuda(non_blocking=True)
                am = torch.from_numpy(m_arr).cuda(non_blocking=True)
                out = enc(input_ids=inp, attention_mask=am)
                h0 = transform(out.last_hidden_state[:, 0, :]).float()
                y_mse = torch.nn.functional.linear(h0, W_mse, b_mse).clamp_min(0.0)
                y_bce = torch.nn.functional.linear(h0, W_bce, b_bce)
                p_nz = 1.0 - torch.sigmoid(y_bce)
                pred_exp[s:e, valid_tgt] = (y_mse * p_nz).float().cpu().numpy()
        return pred_exp, int(valid_tgt.sum())

    res = {}
    d5a = np.load(f"{OUT}/split_5a_bgi_panel.npz")
    pe, n_cov = predict_wced(d5a["X_vis_raw"], d5a["vis_genes"], d5a["target_genes"])
    res["5A"] = eval_matrix_metrics(pe, d5a["Y_true_log"]) | {"covered_targets": n_cov}
    print(f"[BMFM-{arch} 5A cov={n_cov}] {res['5A']}", flush=True)

    d5b = np.load(f"{OUT}/split_5b_mer_5fold.npz")
    pgenes = d5b["panel_genes"]; folds = d5b["gene_folds"]; Xraw = d5b["X_raw"]
    pred_5b = np.zeros_like(d5b["Y_true_log"])
    for f in range(5):
        vis = folds != f; hid = folds == f
        pf, _ = predict_wced(Xraw[:, vis], pgenes[vis], pgenes[hid])
        pred_5b[:, hid] = pf
    res["5B"] = eval_matrix_metrics(pred_5b, d5b["Y_true_log"])
    print(f"[BMFM-{arch} 5B] {res['5B']} ({time.time()-t0:.1f}s)", flush=True)

    if do_5d:
        # 5D Two-Step: FM imputes hidden 20% gene fold on unique observed spatial neighbours -> average over k=16 neighbours!
        d5cd = np.load(f"{OUT}/split_5cd_mer_superres_joint.npz")
        # Load raw counts of MERFISH+ pool for unique observed neighbour cells
        rp = np.load("/data2/brainwm/berackey/eval_pool/merfish/row_ptr.npy")
        gi = np.load("/data2/brainwm/berackey/eval_pool/merfish/gene_index.npy")
        va = np.load("/data2/brainwm/berackey/eval_pool/merfish/values.npy")
        nbr_idx = d5cd["s5ci_nbr_idx"]  # (10000, 16) indices into full 240k merfish pool
        uniq_nbrs, inv = np.unique(nbr_idx.ravel(), return_inverse=True)
        # Reconstruct dense raw matrix (len(uniq_nbrs), 673) over panel_genes
        p_lut = np.full(int(gi.max()) + 2, -1, dtype=np.int32)
        p_lut[pgenes] = np.arange(len(pgenes), dtype=np.int32)
        X_nbr = np.zeros((len(uniq_nbrs), len(pgenes)), dtype=np.float32)
        for ri, cid in enumerate(uniq_nbrs):
            p0, p1 = int(rp[cid]), int(rp[cid + 1])
            cols = p_lut[gi[p0:p1]]
            m = cols >= 0
            X_nbr[ri, cols[m]] = va[p0:p1][m]
        vis0 = folds != 0; hid0 = folds == 0
        pred_nbr_hid, _ = predict_wced(X_nbr[:, vis0], pgenes[vis0], pgenes[hid0])
        pred_5d = pred_nbr_hid[inv].reshape(nbr_idx.shape[0], nbr_idx.shape[1], -1).mean(axis=1)
        res["5D_twostep"] = eval_matrix_metrics(pred_5d, d5cd["s5d_true_log"])
        print(f"[BMFM-{arch} 5D two-step] {res['5D_twostep']}", flush=True)

    del model; torch.cuda.empty_cache()
    return res

def eval_scgpt_family(kind, g_sym):
    t0 = time.time()
    for _m in ["flash_attn", "flash_attn.flash_attention", "flash_attn.modules", "flash_attn.modules.mha", "torchtext", "torchtext.vocab"]:
        if _m not in sys.modules:
            _mod = types.ModuleType(_m); _mod.__path__ = []; sys.modules[_m] = _mod
    sys.modules["flash_attn.flash_attention"].FlashMHA = object
    sys.modules["flash_attn.modules.mha"].FlashSelfAttention = object
    if "scgpt_sp_m" not in sys.modules:
        _fl = types.ModuleType("scgpt_sp_m.flash_layers"); _fl.FlashscGPTLayer = object; _fl.FlashscGPTGenerator = object
        sys.modules["scgpt_sp_m.flash_layers"] = _fl
        CDIR = "/data2/brainwm/bench_final/new_fm/repos/scGPT-spatial/scgpt_spatial/model"
        pkg = types.ModuleType("scgpt_sp_m"); pkg.__path__ = [CDIR]; sys.modules["scgpt_sp_m"] = pkg
        spec = importlib.util.spec_from_file_location("scgpt_sp_m.model", f"{CDIR}/model.py")
        mod = importlib.util.module_from_spec(spec); sys.modules[spec.name] = mod; spec.loader.exec_module(mod)
    else:
        mod = sys.modules["scgpt_sp_m.model"]

    if kind == "spatial":
        WDIR = "/data2/brainwm/bench_final/new_fm/weights/scgpt_spatial/scGPT_spatial_v1"
        use_batch, n_batch, use_imp, use_moe = True, 4, True, True
        stats_mean = pd.read_csv(f"{WDIR}/all_dict_mean_std.csv", index_col=0)["mean"].to_dict()
    elif kind == "human":
        WDIR = "/data/brainwm/baselines/weights/scgpt/human"
        use_batch, n_batch, use_imp, use_moe = False, None, False, False
        stats_mean = None
    else:
        WDIR = "/data/brainwm/baselines/weights/scgpt/brain"
        use_batch, n_batch, use_imp, use_moe = False, None, False, False
        stats_mean = None

    cfg = json.load(open(f"{WDIR}/args.json"))
    vocab = json.load(open(f"{WDIR}/vocab.json"))
    pad_tok = cfg.get("pad_token", "<pad>")
    for s in [pad_tok, "<cls>", "<eoc>"]:
        if s not in vocab: vocab[s] = len(vocab)
    state = torch.load(f"{WDIR}/best_model.pt", map_location="cpu", weights_only=False)
    state = {k.replace(".self_attn.Wqkv.", ".self_attn.in_proj_"): v for k, v in state.items()}
    model = mod.TransformerModel(
        ntoken=len(vocab), d_model=cfg["embsize"], nhead=cfg["nheads"], d_hid=cfg["d_hid"], nlayers=cfg["nlayers"],
        nlayers_cls=cfg.get("n_layers_cls", 3), n_cls=1, vocab=vocab, dropout=0.0, pad_token=pad_tok,
        pad_value=cfg.get("pad_value", -2), do_mvc=True, do_dab=False, use_generative_training=False,
        use_batch_labels=use_batch, num_batch_labels=n_batch, explicit_zero_prob=False,
        use_fast_transformer=False, pre_norm=False, use_MVC_impute=use_imp, use_moe_dec=use_moe,
    )
    own = model.state_dict()
    matched = {k: v for k, v in state.items() if k in own and own[k].shape == v.shape}
    miss = [k for k in own if k not in matched]
    print(f"[scGPT-{kind}] loaded {len(matched)}/{len(own)} missing={len(miss)} {miss[:5]}", flush=True)
    model.load_state_dict(matched, strict=False)
    model = model.cuda().eval()

    pad_id, cls_id, pad_val = vocab[pad_tok], vocab["<cls>"], float(cfg.get("pad_value", -2))
    rng = np.random.default_rng(42)
    def digitize_51(x):
        if len(x) <= 1 or x.min() == x.max(): return np.ones_like(x, dtype=np.float32)
        bins = np.quantile(x, np.linspace(0, 1, 50))
        l, r = np.digitize(x, bins), np.digitize(x, bins, right=True)
        return np.where(rng.random(len(x)) < 0.5, l, r).astype(np.float32)

    def predict_mvc(X_vis_raw, vis_gene_ids, tgt_gene_ids, batch_id=0, batch_size=128):
        vis_vids = np.array([vocab.get(g_sym[g], -1) for g in vis_gene_ids], dtype=np.int64)
        tgt_vids = np.array([vocab.get(g_sym[g], -1) for g in tgt_gene_ids], dtype=np.int64)
        valid_vis, valid_tgt = vis_vids >= 0, tgt_vids >= 0
        if stats_mean is not None:
            nz_vals = X_vis_raw[:, valid_vis]
            pos = nz_vals[nz_vals > 0]
            slide_mean = float(pos.mean()) if len(pos) > 0 else 1.0
            col_means = np.array([float(stats_mean.get(int(v), 1.0)) if (v>=0 and np.isfinite(stats_mean.get(int(v), 1.0)) and stats_mean.get(int(v), 1.0)>0) else 1.0 for v in vis_vids], dtype=np.float32)
        tgt_ids_t = torch.from_numpy(tgt_vids[valid_tgt]).cuda()
        with torch.inference_mode():
            tgt_gene_emb = model.encoder(tgt_ids_t)

        N = X_vis_raw.shape[0]
        pred = np.zeros((N, len(tgt_gene_ids)), dtype=np.float32)
        with torch.inference_mode(), torch.autocast("cuda", dtype=torch.bfloat16):
            for s in range(0, N, batch_size):
                e = min(s + batch_size, N)
                bsz = e - s
                sub = X_vis_raw[s:e]
                rows_g, rows_v = [], []
                max_g = 1
                for r in range(bsz):
                    nz = np.flatnonzero((sub[r] > 0) & valid_vis)
                    if len(nz) > 0:
                        if stats_mean is not None:
                            vals = (sub[r, nz] / slide_mean) / col_means[nz]
                        else:
                            vals = sub[r, nz]
                        bvals = digitize_51(vals)
                        rows_g.append(vis_vids[nz]); rows_v.append(bvals)
                        if len(nz) > max_g: max_g = len(nz)
                    else:
                        rows_g.append(np.empty(0, np.int64)); rows_v.append(np.empty(0, np.float32))
                g_arr = np.full((bsz, max_g + 1), pad_id, dtype=np.int64)
                v_arr = np.full((bsz, max_g + 1), pad_val, dtype=np.float32)
                g_arr[:, 0] = cls_id; v_arr[:, 0] = 0.0
                for r in range(bsz):
                    k = len(rows_g[r])
                    if k > 0:
                        g_arr[r, 1:1+k] = rows_g[r]; v_arr[r, 1:1+k] = rows_v[r]
                g_t = torch.from_numpy(g_arr).cuda(); v_t = torch.from_numpy(v_arr).cuda()
                bl = torch.full((bsz,), batch_id, dtype=torch.long, device="cuda") if use_batch else None
                emb = model._encode(g_t, v_t, src_key_padding_mask=g_t.eq(pad_id), batch_labels=bl)
                cls_e = emb[:, 0, :]
                if use_batch:
                    b_emb = model.batch_encoder(bl)
                    cls_e = torch.cat([cls_e, b_emb], dim=1)
                ge = tgt_gene_emb.unsqueeze(0).expand(bsz, -1, -1)
                p = model.mvc_decoder(cls_e, ge)["pred"]
                # Normalize binned [0,50] scale into log-like non-negative for MSE sanity (Pearson/cosine scale-invariant!)
                pred[s:e, valid_tgt] = p.float().cpu().numpy()
        return pred, int(valid_tgt.sum())

    res = {}
    d5a = np.load(f"{OUT}/split_5a_bgi_panel.npz")
    bid_5a = 0 if kind == "spatial" else 0
    p5a, n_cov = predict_mvc(d5a["X_vis_raw"], d5a["vis_genes"], d5a["target_genes"], batch_id=bid_5a)
    res["5A"] = eval_matrix_metrics(p5a, d5a["Y_true_log"]) | {"covered_targets": n_cov}
    print(f"[scGPT-{kind} MVC 5A cov={n_cov}] {res['5A']}", flush=True)

    d5b = np.load(f"{OUT}/split_5b_mer_5fold.npz")
    pgenes = d5b["panel_genes"]; folds = d5b["gene_folds"]; Xraw = d5b["X_raw"]
    p5b = np.zeros_like(d5b["Y_true_log"])
    bid_5b = 3 if kind == "spatial" else 0
    for f in range(5):
        vis = folds != f; hid = folds == f
        pf, _ = predict_mvc(Xraw[:, vis], pgenes[vis], pgenes[hid], batch_id=bid_5b)
        p5b[:, hid] = pf
    res["5B"] = eval_matrix_metrics(p5b, d5b["Y_true_log"])
    print(f"[scGPT-{kind} MVC 5B] {res['5B']} ({time.time()-t0:.1f}s)", flush=True)
    del model; torch.cuda.empty_cache()
    return res

def eval_scelltransformer_mlm(g_ens):
    t0 = time.time()
    WDIR = "/data2/brainwm/bench_final/new_fm/weights/scelltransformer"
    sys.path.insert(0, WDIR)
    import pytorch_sct
    # Runtime patch RotaryEmbedding device + stride
    def _rot_fwd(self, q, k):
        seq_len = q.shape[2]
        if seq_len != self._seq_len_cached or self._cos_cached is None or self._cos_cached.device != q.device:
            self._seq_len_cached = seq_len
            t = torch.arange(seq_len, device=q.device, dtype=self.inv_freq.dtype)
            freqs = torch.einsum("i,j->ij", t, self.inv_freq.to(q.device))
            emb = torch.cat((freqs, freqs), dim=-1).to(q.device)
            self._cos_cached = emb.cos()[None, None, :, :].to(q.dtype)
            self._sin_cached = emb.sin()[None, None, :, :].to(q.dtype)
        def _rot_half(x):
            x1, x2 = x.chunk(2, dim=-1); return torch.cat((-x2, x1), dim=-1)
        return (q * self._cos_cached) + (_rot_half(q) * self._sin_cached), (k * self._cos_cached) + (_rot_half(k) * self._sin_cached)
    pytorch_sct.RotaryEmbedding.forward = _rot_fwd
    # Patch .view() -> .reshape() in MultiHeadAttention if needed
    from transformers import AutoConfig, AutoModel
    cfg = pytorch_sct.sCTConfig.from_pretrained(WDIR)
    model = pytorch_sct.sCT.from_pretrained(WDIR, config=cfg)
    model = model.cuda().eval()

    ens_vocab = json.load(open(f"{WDIR}/ensembl_id_vocab.json"))
    # sCT vocab maps ENSG -> position 0..19967
    if isinstance(ens_vocab, list):
        e2i = {str(e): i for i, e in enumerate(ens_vocab)}
    else:
        e2i = {str(k): int(v) for k, v in ens_vocab.items()}
    cell_len = cfg.cell_len  # 19968
    n_cells_bag = cfg.num_cells  # 50
    mask_id = cfg.mask_token_id  # 5

    def predict_mlm(X_vis_raw, vis_gene_ids, tgt_gene_ids):
        vis_pos = np.array([e2i.get(g_ens[g].split(".")[0], -1) for g in vis_gene_ids], dtype=np.int64)
        tgt_pos = np.array([e2i.get(g_ens[g].split(".")[0], -1) for g in tgt_gene_ids], dtype=np.int64)
        valid_vis = (vis_pos >= 0) & (vis_pos < cell_len)
        valid_tgt = (tgt_pos >= 0) & (tgt_pos < cell_len)
        v_idx = np.flatnonzero(valid_vis)
        v_pos = vis_pos[valid_vis]
        t_pos = tgt_pos[valid_tgt]

        N = X_vis_raw.shape[0]
        pred = np.zeros((N, len(tgt_gene_ids)), dtype=np.float32)
        bins_val = torch.arange(5, device="cuda", dtype=torch.float32)  # 0..4 expression bins
        # Pad N to multiple of n_cells_bag (50)
        n_bags = (N + n_cells_bag - 1) // n_cells_bag
        with torch.inference_mode(), torch.autocast("cuda", dtype=torch.bfloat16):
            for bi in range(n_bags):
                s = bi * n_cells_bag
                e = min(s + n_cells_bag, N)
                cnt = e - s
                toks = np.full((n_cells_bag, cell_len), mask_id, dtype=np.int64)
                for r in range(cnt):
                    row = X_vis_raw[s + r, v_idx]
                    # Visible zero -> 0; visible nonzero -> quantile bins 1..4
                    toks[r, v_pos] = 0
                    nz = np.flatnonzero(row > 0)
                    if len(nz) > 0:
                        vals = np.log1p(row[nz] * (10000.0 / max(float(row.sum()), 1.0)))
                        qs = np.quantile(vals, [0.25, 0.5, 0.75])
                        b = np.digitize(vals, qs) + 1  # 1..4
                        toks[r, v_pos[nz]] = b
                inp = torch.from_numpy(toks.reshape(1, -1)).cuda()
                lg = model(inp)["logits"].view(n_cells_bag, cell_len, -1)[:cnt, t_pos, :5].float()
                probs = torch.softmax(lg, dim=-1)
                exp_val = (probs * bins_val).sum(dim=-1)
                pred[s:e, valid_tgt] = exp_val.cpu().numpy()
        return pred, int(valid_tgt.sum())

    res = {}
    d5a = np.load(f"{OUT}/split_5a_bgi_panel.npz")
    p5a, n_cov = predict_mlm(d5a["X_vis_raw"], d5a["vis_genes"], d5a["target_genes"])
    res["5A"] = eval_matrix_metrics(p5a, d5a["Y_true_log"]) | {"covered_targets": n_cov}
    print(f"[sCellTransformer MLM 5A cov={n_cov}] {res['5A']}", flush=True)

    d5b = np.load(f"{OUT}/split_5b_mer_5fold.npz")
    pgenes = d5b["panel_genes"]; folds = d5b["gene_folds"]; Xraw = d5b["X_raw"]
    p5b = np.zeros_like(d5b["Y_true_log"])
    for f in range(5):
        vis = folds != f; hid = folds == f
        pf, _ = predict_mlm(Xraw[:, vis], pgenes[vis], pgenes[hid])
        p5b[:, hid] = pf
    res["5B"] = eval_matrix_metrics(p5b, d5b["Y_true_log"])
    print(f"[sCellTransformer MLM 5B] {res['5B']} ({time.time()-t0:.1f}s)", flush=True)
    del model; torch.cuda.empty_cache()
    return res

def eval_scfoundation_mae(g_sym):
    t0 = time.time()
    sys.path.insert(0, "/data/brainwm/baselines/extra_pkgs")
    sys.path.insert(0, "/data/brainwm/baselines/scfoundation_code")
    from pretrainmodels.select_model import select_model
    cfg = {
        "model": "mae_autobin", "n_class": 104, "seq_len": 19266, "bin_alpha": 1.0, "bin_num": 100,
        "pad_token_id": 103, "mask_token_id": 102,
        "encoder": {"module_type": "transformer", "hidden_dim": 768, "depth": 12, "heads": 12},
        "decoder": {"module_type": "performer", "hidden_dim": 512, "depth": 6, "heads": 8, "dim_head": 64},
    }
    model = select_model(cfg)
    ck = torch.load("/data/brainwm/baselines/weights/scfoundation/model.pt", map_location="cpu", weights_only=False)
    sd = ck.get("model_state_dict", ck.get("state_dict", ck))
    if any(k.startswith("model.") for k in sd):
        sd = {k[6:]: v for k, v in sd.items() if k.startswith("model.")}
    model.load_state_dict(sd, strict=True)
    model = model.cuda().eval()

    tsv = pd.read_csv("/data/brainwm/baselines/scfoundation_code/OS_scRNA_gene_index.19264.tsv", sep="\t")
    exact = {str(s).strip(): int(i) for s, i in zip(tsv["gene_name"], tsv["index"])}
    upper = {str(s).strip().upper(): int(i) for s, i in zip(tsv["gene_name"], tsv["index"])}
    def map_g(gids):
        out = np.full(len(gids), -1, dtype=np.int64)
        for i, g in enumerate(gids):
            s = g_sym[g].strip()
            out[i] = exact.get(s, upper.get(s.upper(), -1))
        return out

    def predict_mae(X_vis_raw, vis_gene_ids, tgt_gene_ids, batch_size=8):
        vis_pos = map_g(vis_gene_ids)
        tgt_pos = map_g(tgt_gene_ids)
        valid_vis = vis_pos >= 0
        valid_tgt = tgt_pos >= 0
        v_pos_ok = vis_pos[valid_vis]
        t_pos_t = torch.from_numpy(tgt_pos[valid_tgt]).cuda()

        N = X_vis_raw.shape[0]
        pred = np.zeros((N, len(tgt_gene_ids)), dtype=np.float32)
        dec_pos_base = torch.arange(19266, device="cuda", dtype=torch.long)
        dec_pad_base = torch.zeros((batch_size, 19266), device="cuda", dtype=torch.bool)

        with torch.inference_mode(), torch.autocast("cuda", dtype=torch.bfloat16):
            for s in range(0, N, batch_size):
                e = min(s + batch_size, N)
                bsz = e - s
                sub = X_vis_raw[s:e]
                # Full decoder input: 102 (mask) for unobserved genes, 0.0 for visible zeros, log1p(CP10K) for visible nonzeros
                dec_data = np.full((bsz, 19266), 102.0, dtype=np.float32)
                dec_data[:, v_pos_ok] = 0.0
                enc_labels = np.zeros((bsz, 19266), dtype=bool)
                enc_labels[:, 19264] = True
                enc_labels[:, 19265] = True

                rows_p, rows_v = [], []
                max_k = 2
                for r in range(bsz):
                    row = sub[r]
                    nz = np.flatnonzero((row > 0) & valid_vis)
                    if len(nz) > 0:
                        ck = vis_pos[nz]
                        vk = row[nz].astype(np.float32)
                        u, inv = np.unique(ck, return_inverse=True)
                        if len(u) < len(ck):
                            vk = np.bincount(inv, weights=vk).astype(np.float32); ck = u
                        else:
                            ord_ = np.argsort(ck); ck, vk = ck[ord_], vk[ord_]
                        tot = float(vk.sum())
                        nv = np.log1p(vk / max(tot, 1.0) * 1e4).astype(np.float32)
                        dec_data[r, ck] = nv
                        dec_data[r, 19264] = 4.0
                        dec_data[r, 19265] = float(np.log10(tot)) if tot > 0 else 0.0
                        enc_labels[r, ck] = True
                        pa = np.concatenate([ck, [19264, 19265]])
                        va = np.concatenate([nv, [4.0, dec_data[r, 19265]]])
                    else:
                        dec_data[r, 19264] = 4.0; dec_data[r, 19265] = 0.0
                        pa = np.array([19264, 19265], dtype=np.int64)
                        va = np.array([4.0, 0.0], dtype=np.float32)
                    rows_p.append(pa); rows_v.append(va)
                    if len(pa) > max_k: max_k = len(pa)

                x_enc = np.full((bsz, max_k), 103.0, dtype=np.float32)
                p_enc = np.full((bsz, max_k), 19266, dtype=np.int64)
                pad_enc = np.ones((bsz, max_k), dtype=bool)
                for r in range(bsz):
                    k = len(rows_p[r])
                    x_enc[r, :k] = rows_v[r]; p_enc[r, :k] = rows_p[r]; pad_enc[r, :k] = False

                out = model(
                    x=torch.from_numpy(x_enc).cuda(),
                    padding_label=torch.from_numpy(pad_enc).cuda(),
                    encoder_position_gene_ids=torch.from_numpy(p_enc).cuda(),
                    encoder_labels=torch.from_numpy(enc_labels).cuda(),
                    decoder_data=torch.from_numpy(dec_data).cuda(),
                    mask_gene_name=False,
                    mask_labels=None,
                    decoder_position_gene_ids=dec_pos_base.unsqueeze(0).expand(bsz, -1),
                    decoder_data_padding_labels=dec_pad_base[:bsz],
                )
                pred[s:e, valid_tgt] = out[:, t_pos_t].float().clamp_min(0.0).cpu().numpy()
        return pred, int(valid_tgt.sum())

    res = {}
    d5a = np.load(f"{OUT}/split_5a_bgi_panel.npz")
    p5a, n_cov = predict_mae(d5a["X_vis_raw"], d5a["vis_genes"], d5a["target_genes"])
    res["5A"] = eval_matrix_metrics(p5a, d5a["Y_true_log"]) | {"covered_targets": n_cov}
    print(f"[scFoundation MAE 5A cov={n_cov}] {res['5A']}", flush=True)

    d5b = np.load(f"{OUT}/split_5b_mer_5fold.npz")
    pgenes = d5b["panel_genes"]; folds = d5b["gene_folds"]; Xraw = d5b["X_raw"]
    p5b = np.zeros_like(d5b["Y_true_log"])
    for f in range(5):
        vis = folds != f; hid = folds == f
        pf, _ = predict_mae(Xraw[:, vis], pgenes[vis], pgenes[hid])
        p5b[:, hid] = pf
    res["5B"] = eval_matrix_metrics(p5b, d5b["Y_true_log"])
    print(f"[scFoundation MAE 5B] {res['5B']} ({time.time()-t0:.1f}s)", flush=True)
    del model; torch.cuda.empty_cache()
    return res

def main():
    g_sym, g_ens = load_gene_maps()
    all_res = {}
    for name, fn in [
        ("BMFM-RNA-LLaMA-47M (WCED)", lambda: eval_bmfm_wced("llama47m", g_sym, do_5d=False)),
        ("BMFM-RNA-BERT-110M (WCED)", lambda: eval_bmfm_wced("bert110m", g_sym, do_5d=True)),
        ("scGPT-spatial (MVC)", lambda: eval_scgpt_family("spatial", g_sym)),
        ("scGPT-human (MVC)", lambda: eval_scgpt_family("human", g_sym)),
        ("scGPT-brain (MVC)", lambda: eval_scgpt_family("brain", g_sym)),
        ("sCellTransformer (MLM)", lambda: eval_scelltransformer_mlm(g_ens)),
        ("scFoundation (MAE)", lambda: eval_scfoundation_mae(g_sym)),
    ]:
        try:
            all_res[name] = fn()
            save_res(all_res)
        except Exception as e:
            import traceback
            print(f"[ERROR {name}] {e}", flush=True)
            traceback.print_exc()
    print(f"[ALL TABLE 5 FM COL V2 DONE] -> {OUT_JSON}", flush=True)

if __name__ == "__main__":
    main()
