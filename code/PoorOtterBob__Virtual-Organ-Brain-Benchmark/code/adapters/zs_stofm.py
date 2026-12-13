import argparse, glob, importlib.util, json, os, pickle, sys, time, types
import anndata as ad
import numpy as np
import scanpy as sc
import scipy.sparse as sp
if hasattr(sp, chr(99)+chr(115)+chr(114)+chr(95)+chr(97)+chr(114)+chr(114)+chr(97)+chr(121)) and not hasattr(sp.csr_array, chr(103)+chr(101)+chr(116)+chr(110)+chr(110)+chr(122)):
    sp.csr_array.getnnz = lambda self, axis=None: self._getnnz(axis=axis)
from scipy.spatial.distance import cdist
from sklearn.decomposition import PCA
import torch
import torch.nn as nn
import torch.nn.functional as F
torch.backends.cuda.enable_cudnn_sdp(False)
from transformers import BertModel

# Load SToFMConfig and SToFMModel directly without geneformer/rapids_singlecell imports
REPO = "/data2/brainwm/bench_final/new_fm/repos/SToFM"
CKPT = "/data2/brainwm/bench_final/new_fm/weights/stofm/ckpt"

# Minimal SToFMConfig matching model/utils.py
from transformers.configuration_utils import PretrainedConfig
class SToFMConfig(PretrainedConfig):
    model_type = "stofm"
    def __init__(self, kdim=None, vdim=None, self_attention=True, bias=True, norm_type_id=0, cls_type_id=1, hyper_type_id=2, pad_type_id=3, freeze_embeddings=False, **kwargs):
        self.kdim = kdim; self.vdim = vdim; self.self_attention = self_attention; self.bias = bias
        self.norm_type_id = norm_type_id; self.cls_type_id = cls_type_id; self.hyper_type_id = hyper_type_id; self.pad_type_id = pad_type_id
        self.freeze_embeddings = freeze_embeddings
        if "embedding_dim" in kwargs: self.hidden_size = kwargs["embedding_dim"]
        super().__init__(**kwargs)

_pkg = types.ModuleType("stofm_model")
_pkg.__path__ = [f"{REPO}/model"]
sys.modules["stofm_model"] = _pkg
_u = types.ModuleType("stofm_model.utils")
_u.SToFMConfig = SToFMConfig
sys.modules["stofm_model.utils"] = _u
_spec = importlib.util.spec_from_file_location("stofm_model.se2transformer", f"{REPO}/model/se2transformer.py")
_mod = importlib.util.module_from_spec(_spec)
sys.modules["stofm_model.se2transformer"] = _mod
_spec.loader.exec_module(_mod)
SToFMModel = _mod.SToFMModel

def load_cell_encoder(device):
    bert = BertModel.from_pretrained(f"{CKPT}/cell_encoder/cell_bert")
    proj = nn.Linear(bert.config.hidden_size, 256)
    proj.load_state_dict(torch.load(f"{CKPT}/cell_encoder/cell_proj.bin", map_location="cpu", weights_only=False))
    bert = bert.to(device).eval()
    proj = proj.to(device).eval()
    return bert, proj

def load_se2_model(device):
    cfg_d = json.load(open(f"{CKPT}/config.json"))
    # Fix typo "self_a ttention" if present in official config.json
    if "self_a ttention" in cfg_d:
        cfg_d["self_attention"] = cfg_d.pop("self_a ttention")
    cfg = SToFMConfig(**cfg_d)
    model = SToFMModel(cfg)
    sd = torch.load(f"{CKPT}/se2transformer.pth", map_location="cpu", weights_only=False)
    miss, unexp = model.load_state_dict(sd, strict=False)
    print(f"[SToFM SE2] loaded missing={len(miss)} unexpected={len(unexp)}", flush=True)
    return model.to(device).eval()

def encode_cells_stage1(bert, proj, cohort, batch_size=256, max_genes=2047, smoke_n=0):
    td = pickle.load(open(f"{REPO}/geneformer_001/geneformer/token_dictionary.pkl", "rb"))
    med = pickle.load(open(f"{REPO}/geneformer_001/geneformer/gene_median_dictionary.pkl", "rb"))
    cls_id = len(td)  # 25426
    pad_id = td["<pad>"]  # 0

    chunks = sorted(glob.glob(f"/data2/brainwm/bench_final/zs/nb/{cohort}/chunk*.h5ad"))
    all_embs = []
    for ci, cp in enumerate(chunks):
        tc = time.time()
        adata = ad.read_h5ad(cp)
        if smoke_n > 0:
            adata = adata[:smoke_n].copy()
        src_idx, tids, meds = [], [], []
        seen = set()
        for i, ens in enumerate(adata.var_names):
            e = str(ens).split(".")[0]
            tid = td.get(e)
            if tid is not None and tid not in seen:
                seen.add(tid)
                src_idx.append(i)
                tids.append(int(tid))
                m = float(med.get(e, 1.0))
                meds.append(m if m > 0 else 1.0)
        src_idx = np.asarray(src_idx, dtype=np.int64)
        tids = np.asarray(tids, dtype=np.int64)
        meds = np.asarray(meds, dtype=np.float32)
        if ci == 0:
            print(f"  [SToFM Stage1 {cohort}] matched genes: {len(src_idx)}/{adata.n_vars}", flush=True)

        X = adata.X
        if not sp.isspmatrix_csr(X):
            X = sp.csr_matrix(X)
        totals = np.asarray(X.sum(axis=1)).ravel().astype(np.float32)
        X_sub = X[:, src_idx].tocsr()
        n = adata.n_obs
        nnz = np.diff(X_sub.indptr)
        order = np.argsort(nnz)
        chunk_emb = np.empty((n, 256), dtype=np.float32)
        indptr, indices, data = X_sub.indptr, X_sub.indices, X_sub.data

        with torch.inference_mode(), torch.autocast("cuda", dtype=torch.bfloat16):
            for s in range(0, n, batch_size):
                b_idx = order[s:s + batch_size]
                bsz = len(b_idx)
                max_l = int(min(max_genes + 1, 1 + max(1, nnz[b_idx].max())))
                ids_arr = np.full((bsz, max_l), pad_id, dtype=np.int64)
                msk_arr = np.zeros((bsz, max_l), dtype=np.int64)
                ids_arr[:, 0] = cls_id
                msk_arr[:, 0] = 1
                for r, cell_i in enumerate(b_idx):
                    a, b = indptr[cell_i], indptr[cell_i + 1]
                    if a == b or totals[cell_i] <= 0:
                        continue
                    cols = indices[a:b]
                    vals = (data[a:b].astype(np.float32) * (10000.0 / totals[cell_i])) / meds[cols]
                    ord_g = np.argsort(-vals)[:max_genes]
                    k = len(ord_g)
                    ids_arr[r, 1:1 + k] = tids[cols[ord_g]]
                    msk_arr[r, 1:1 + k] = 1
                ids_t = torch.from_numpy(ids_arr).cuda(non_blocking=True)
                msk_t = torch.from_numpy(msk_arr).cuda(non_blocking=True)
                out = bert(input_ids=ids_t, attention_mask=msk_t)
                h0 = out.last_hidden_state[:, 0, :].float()
                e = F.normalize(proj(h0), dim=-1)
                chunk_emb[b_idx] = e.cpu().numpy()
        all_embs.append(chunk_emb)
        print(f"  [SToFM Stage1 {cohort}] chunk {ci:03d}/{len(chunks)} ({n} cells) in {time.time()-tc:.1f}s", flush=True)
        if smoke_n > 0:
            break
    return np.concatenate(all_embs, axis=0)

def split_graph(nodes, features, num=1000):
    node_num = nodes.shape[0]
    if node_num <= num:
        return [nodes], [features], [np.arange(node_num)]
    min_x, max_x = nodes[:, 0].min(), nodes[:, 0].max()
    min_y, max_y = nodes[:, 1].min(), nodes[:, 1].max()
    x_len, y_len = max(max_x - min_x, 1e-6), max(max_y - min_y, 1e-6)
    split_num = node_num // num + 1
    split_len = np.sqrt(x_len * y_len / split_num)
    sx = int(x_len / split_len) + 1
    sy = int(y_len // split_len) + 1
    sn, sf, si = [], [], []
    for i in range(sx):
        for j in range(sy):
            x0, x1 = min_x + i * split_len, min_x + (i + 1) * split_len + (1e-5 if i == sx - 1 else 0.0)
            y0, y1 = min_y + j * split_len, min_y + (j + 1) * split_len + (1e-5 if j == sy - 1 else 0.0)
            m = (nodes[:, 0] >= x0) & (nodes[:, 0] < x1) & (nodes[:, 1] >= y0) & (nodes[:, 1] < y1)
            idx = np.where(m)[0]
            if len(idx) == 0:
                continue
            if len(idx) // num >= 2:
                for sub in np.array_split(idx, len(idx) // num):
                    si.append(sub); sn.append(nodes[sub]); sf.append(features[sub])
            else:
                si.append(idx); sn.append(nodes[idx]); sf.append(features[idx])
    return sn, sf, si

def get_hypernodes(nodes, features, alpha=0.2, leiden_res=1.0):
    n_norm = max(float(np.sqrt(np.max(np.sum(nodes ** 2, axis=1)))), 1e-6)
    norm_nodes = nodes / n_norm
    pca_f = PCA(n_components=2, random_state=42).fit_transform(features)
    p_norm = max(float(np.sqrt(np.max(np.sum(pca_f ** 2, axis=1)))), 1e-6)
    cf = alpha * norm_nodes + (1.0 - alpha) * (pca_f / p_norm)
    an = sc.AnnData(X=cf.astype(np.float32))
    sc.pp.neighbors(an, n_neighbors=min(10, len(nodes) - 1), use_rep="X")
    res = leiden_res
    while True:
        sc.tl.leiden(an, flavor="igraph", resolution=res, n_iterations=2)
        if len(np.unique(an.obs["leiden"])) < 200 or res < 0.05:
            break
        res /= 2.0
    cl = an.obs["leiden"].to_numpy().astype(int)
    hn, hf = [], []
    for c in np.unique(cl):
        m = cl == c
        hn.append(nodes[m].mean(axis=0))
        hf.append(features[m].mean(axis=0))
    return np.asarray(hn, dtype=np.float32), np.asarray(hf, dtype=np.float32)

def build_subslice_input(nodes, features, indices, token_types):
    num_nodes = features.shape[0]
    an = sc.AnnData(X=nodes.astype(np.float32))
    k = min(50, max(1, num_nodes - 1))
    sc.pp.neighbors(an, n_neighbors=k, use_rep="X")
    hyper_mask = (token_types == 2)
    hyper_nodes = nodes[hyper_mask]
    hyper_dist = cdist(hyper_nodes, nodes, metric="euclidean")
    attn_bias = np.zeros((num_nodes, num_nodes), dtype=np.float32)
    attn_bias[1:, 1:] = an.obsp["distances"].toarray()[1:, 1:]
    attn_bias[hyper_mask, 1:] = hyper_dist[:, 1:]
    attn_bias[1:, hyper_mask] = hyper_dist[:, 1:].T
    attn_bias[attn_bias == 0] = 100.0
    attn_bias[:, 0] = 0.0
    attn_bias[0, :] = 0.0
    m100 = (attn_bias == 100.0)
    attn_bias[m100] += (attn_bias.T[m100] - 100.0) * (attn_bias.T[m100] != 100.0)
    np.fill_diagonal(attn_bias, 0.0)
    return {
        "spatial": torch.from_numpy(nodes.astype(np.float32)),
        "token_embeddings": torch.from_numpy(features.astype(np.float32)),
        "indices": torch.from_numpy(indices.astype(np.int32)),
        "attn_bias": torch.from_numpy(attn_bias),
        "token_types": torch.from_numpy(token_types.astype(np.int32)),
    }

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True, choices=["mer"])
    ap.add_argument("--split-num", type=int, default=1000)
    ap.add_argument("--smoke", type=int, default=0)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    t0 = time.time()
    device = torch.device("cuda")
    bert, proj = load_cell_encoder(device)
    ce_emb = encode_cells_stage1(bert, proj, args.cohort, batch_size=256, smoke_n=args.smoke)
    del bert, proj
    torch.cuda.empty_cache()

    se2 = load_se2_model(device)
    sp_all = np.nan_to_num(np.load("/data2/brainwm/berackey/eval_pool/merfish_with_xy/spatial.npy")[:, :2].astype(np.float32), nan=0.0)
    sec_all = np.load("/data2/brainwm/berackey/eval_pool/merfish/integration_batch.npy")
    if args.smoke > 0:
        sp_all = sp_all[:args.smoke]
        sec_all = sec_all[:args.smoke]

    N = len(ce_emb)
    out_emb = np.zeros((N, 256), dtype=np.float32)
    sections = sorted(np.unique(sec_all).tolist())
    print(f"[SToFM Stage2] running SE(2)-Transformer on {len(sections)} spatial sections ({N} cells)...", flush=True)

    with torch.inference_mode(), torch.autocast("cuda", dtype=torch.bfloat16):
        for s in sections:
            ts = time.time()
            idx = np.nonzero(sec_all == s)[0]
            xy = sp_all[idx].copy()
            feats = ce_emb[idx]
            min_x, max_x = xy[:, 0].min(), xy[:, 0].max()
            min_y, max_y = xy[:, 1].min(), xy[:, 1].max()
            x_mid, y_mid = 0.5 * (max_x + min_x), 0.5 * (max_y + min_y)
            gsize = max(float(np.hypot(max_x - min_x, max_y - min_y)), 1e-6)
            xy_norm = (xy - np.array([x_mid, y_mid], dtype=np.float32)) / gsize * 100.0

            sn, sf, si = split_graph(xy_norm, feats, num=args.split_num)
            hn, hf = get_hypernodes(xy_norm, feats, alpha=0.2, leiden_res=1.0)
            sec_out = np.zeros((len(idx), 256), dtype=np.float32)

            for s_node, s_feat, s_idx in zip(sn, sf, si):
                nodes_cat = np.concatenate([np.zeros((1, 2), dtype=np.float32), hn, s_node], axis=0)
                feats_cat = np.concatenate([np.zeros((1, 256), dtype=np.float32), hf, s_feat], axis=0)
                idx_cat = np.concatenate([np.full(1 + len(hn), -1, dtype=np.int32), s_idx.astype(np.int32)])
                tt = np.zeros(len(nodes_cat), dtype=np.int32)
                tt[0] = 1
                tt[1:1 + len(hn)] = 2
                g = build_subslice_input(nodes_cat, feats_cat, idx_cat, tt)
                inp = {k: v.unsqueeze(0).cuda(non_blocking=True) for k, v in g.items()}
                res = se2(**inp)
                h = res["last_hidden_state"][0].float().cpu().numpy()
                valid = idx_cat >= 0
                sec_out[idx_cat[valid]] = h[valid]

            out_emb[idx] = sec_out
            print(f"  [SToFM sec {s}] {len(idx)} cells ({len(sn)} subslices, {len(hn)} hypernodes) in {time.time()-ts:.1f}s", flush=True)

    assert np.isfinite(out_emb).all(), "NaN/Inf in SToFM output"
    if args.smoke > 0:
        print(f"[SToFM SMOKE OK] shape={out_emb.shape} norm={np.linalg.norm(out_emb, axis=1).mean():.3f} time={time.time()-t0:.1f}s mem_gb={torch.cuda.max_memory_allocated()/1e9:.2f}", flush=True)
        return

    ref = np.load("/data2/brainwm/bench_final/zs/charmony_mer.npz")
    assert len(ref["batch"]) == out_emb.shape[0]
    out = {k: ref[k] for k in ref.files if k != "mu"}
    out["mu"] = out_emb
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    np.savez(args.out, **out)
    print(f"[SToFM SAVED] {args.out} shape={out_emb.shape} total={time.time()-t0:.1f}s", flush=True)

if __name__ == "__main__":
    main()
