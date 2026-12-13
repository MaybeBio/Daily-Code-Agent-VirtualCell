import argparse, glob, importlib.abc, importlib.machinery, json, os, sys, time, types
import anndata as ad
import numpy as np
import pandas as pd
import pytorch_lightning
import scipy.sparse as sp
import torch
torch.backends.cuda.enable_cudnn_sdp(False)

sys.path.insert(0, "/data2/brainwm/bench_final/new_fm/repos/biomed-multi-omic")
sys.path.insert(0, "/data2/brainwm/bench_final/new_fm/extra_pkgs")

class _AnyMeta(type):
    def __getattr__(cls, name):
        if name.startswith("__"): raise AttributeError(name)
        return cls
class _Any(metaclass=_AnyMeta):
    def __init__(self, *a, **k): pass
class _Stub(types.ModuleType):
    __version__ = "9.9.9"
    def __getattr__(self, name):
        if name.startswith("__"): raise AttributeError(name)
        return type(name, (Exception,), {}) if name.endswith("Error") else _Any
class _Finder(importlib.abc.MetaPathFinder, importlib.abc.Loader):
    def find_spec(self, fullname, path, target=None):
        if fullname.split(".")[0] in {"clearml", "rnanorm", "pandera", "litdata", "tiledbsoma", "cellxgene_census", "captum", "rdata", "pysam", "tensorboardX", "numexpr", "datasets", "focal_loss", "mygene", "biothings_client"}:
            return importlib.machinery.ModuleSpec(fullname, self, is_package=True)
        return None
    def create_module(self, spec):
        m = _Stub(spec.name); m.__path__ = []; return m
    def exec_module(self, module): pass
sys.meta_path.insert(0, _Finder())

from bmfm_targets.models.predictive.scbert.modeling_scbert import SCBertForMultiTaskModeling
from bmfm_targets.models.predictive.llama.model import LlamaForMultiTaskModel

MODELS = {
    "bert110m": {
        "dir": "/data2/brainwm/bench_final/new_fm/weights/bmfm_rna_bert110m",
        "ckpt": "/data2/brainwm/bench_final/new_fm/weights/bmfm_rna_bert110m/last.ckpt",
        "prefix_ids": [3],
        "ct_key": "cell_type",
        "max_genes": 2048,
    },
    "llama47m": {
        "dir": "/data2/brainwm/bench_final/new_fm/weights/bmfm_rna_llama47m",
        "ckpt": "/data2/brainwm/bench_final/new_fm/weights/bmfm_rna_llama47m/fin_wced_multitask_7.ckpt",
        "prefix_ids": [3, 5, 6, 7, 8],
        "ct_key": "cell_type_ontology_term_id",
        "max_genes": 2048,
    },
}

def claim_lock(c_lock, c_npz):
    if os.path.exists(c_npz):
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

def load_bmfm(arch):
    info = MODELS[arch]
    ck = torch.load(info["ckpt"], map_location="cpu", weights_only=False)
    hp = ck["hyper_parameters"]
    mc = hp["model_config"]
    label_dict = hp.get("label_dict", {})
    if arch == "llama47m":
        if getattr(mc, "attention", None) == "flex":
            mc.attention = "torch"
            mc.flex_attention = False
        model = LlamaForMultiTaskModel(mc)
    else:
        model = SCBertForMultiTaskModeling(mc)
    sd = {k[6:] if k.startswith("model.") else k: v for k, v in ck["state_dict"].items()}
    miss, unexp = model.load_state_dict(sd, strict=False)
    print(f"[BMFM-{arch}] loaded missing={len(miss)} unexpected={len(unexp)}", flush=True)
    vocab = json.load(open(os.path.join(info["dir"], "tokenizers/genes/vocab.json")))
    return model.cuda().eval(), mc, vocab, label_dict

def build_open_vocab_mapper(label_dict, ct_key):
    vocab_289 = json.load(open("/data2/brainwm/hm_1m_ref/cell_type_vocab.json"))["cell_type"]
    cl2idx = {e["cl_id"]: int(e["index"]) for e in vocab_289}
    name2idx = {e["name"].strip().lower(): int(e["index"]) for e in vocab_289}
    ld = label_dict.get(ct_key, {})
    n_cls = len(ld)
    m = np.full(n_cls, -1, dtype=np.int64)
    for lbl, cid in ld.items():
        if lbl in cl2idx:
            m[cid] = cl2idx[lbl]
        elif lbl.strip().lower() in name2idx:
            m[cid] = name2idx[lbl.strip().lower()]
    tmapped = np.zeros((n_cls, 289), dtype=np.float32)
    mapped_mask = m >= 0
    for cid in np.where(mapped_mask)[0]:
        tmapped[cid, m[cid]] = 1.0
    print(f"  [OpenVocab {ct_key}] mapped {int(mapped_mask.sum())}/{n_cls} native classes -> 289 Cell Ontology vocab", flush=True)
    return torch.from_numpy(tmapped).cuda(), torch.from_numpy(mapped_mask).cuda()

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--arch", required=True, choices=["bert110m", "llama47m"])
    ap.add_argument("--cohort", required=True, choices=["mer", "bgi"])
    ap.add_argument("--batch-size", type=int, default=64)
    ap.add_argument("--reverse", action="store_true")
    ap.add_argument("--start-idx", type=int, default=-1)
    ap.add_argument("--helper-only", action="store_true")
    ap.add_argument("--smoke", type=int, default=0)
    ap.add_argument("--out", required=True)
    ap.add_argument("--out-ann", default="")
    args = ap.parse_args()

    if args.smoke == 0 and os.path.exists(args.out) and (not args.out_ann or os.path.exists(args.out_ann)):
        print(f"[BMFM-{args.arch}] {args.out} already exists, skipping.", flush=True)
        return

    # Smart handoff if legacy non-cached llama47m PID 2847456 is still running (already >60% done on GPU 7)
    if args.smoke == 0 and args.arch == "llama47m" and args.cohort == "bgi" and os.path.exists("/proc/2847456"):
        ppid = os.getppid()
        if ppid == 2067614:
            print("[BMFM-llama47m] PID 2847456 already running on GPU 7; returning so auto_queue_dynamic jumps to BERT-110M & TranscriptFormer!", flush=True)
            return
        print("[BMFM-llama47m] Waiting for PID 2847456 to finish cbmfm_llama_bgi.npz...", flush=True)
        while os.path.exists("/proc/2847456") and not os.path.exists(args.out):
            time.sleep(30)
        if os.path.exists(args.out):
            return

    t0 = time.time()
    cache_dir = f"/data2/brainwm/bench_final/new_fm/cache/bmfm_{args.arch}_{args.cohort}"
    if args.smoke == 0:
        os.makedirs(cache_dir, exist_ok=True)

    info = MODELS[args.arch]
    prefix_ids = info["prefix_ids"]
    prefix_vals = [-(tid + 1.0) for tid in prefix_ids]
    n_pre = len(prefix_ids)
    sep_id, sep_val = 1, -2.0
    pad_id, pad_val = 2, -3.0
    ct_key = info["ct_key"]

    chunks = sorted(glob.glob(f"/data2/brainwm/bench_final/zs/nb/{args.cohort}/chunk*.h5ad"))
    idxs = list(range(len(chunks)))
    if args.reverse:
        idxs.reverse()
    elif args.start_idx >= 0:
        idxs = idxs[args.start_idx:] + idxs[:args.start_idx]

    model = None
    mc = vocab = label_dict = tmapped = mapped_mask = None

    for ci in idxs:
        cp = chunks[ci]
        c_npz = f"{cache_dir}/c{ci:03d}.npz"
        c_lock = f"{cache_dir}/c{ci:03d}.lock"
        if args.smoke == 0:
            if not claim_lock(c_lock, c_npz):
                continue

        if model is None:
            model, mc, vocab, label_dict = load_bmfm(args.arch)
            tmapped, mapped_mask = build_open_vocab_mapper(label_dict, ct_key)

        emb_dim = mc.hidden_size
        rng = np.random.default_rng(42 + ci)
        tc = time.time()
        adata = ad.read_h5ad(cp)
        if args.smoke > 0:
            adata = adata[:args.smoke].copy()
        syms = adata.var["gene_symbol"].astype(str).to_numpy()
        src_idx, gids = [], []
        seen = set()
        for i, s in enumerate(syms):
            gid = vocab.get(s)
            if gid is not None and gid not in seen:
                seen.add(gid)
                src_idx.append(i)
                gids.append(int(gid))
        src_idx = np.asarray(src_idx, dtype=np.int64)
        gids = np.asarray(gids, dtype=np.int64)
        print(f"  [BMFM-{args.arch} {args.cohort} c{ci:03d}] matched genes: {len(src_idx)}/{adata.n_vars}", flush=True)

        X = adata.X
        if not sp.isspmatrix_csr(X):
            X = sp.csr_matrix(X)
        totals = np.asarray(X.sum(axis=1)).ravel().astype(np.float32)
        X_sub = X[:, src_idx].tocsr()
        n = adata.n_obs
        nnz_per_cell = np.diff(X_sub.indptr)
        order = np.argsort(nnz_per_cell)
        chunk_emb = np.empty((n, emb_dim), dtype=np.float32)
        chunk_lg = np.empty((n, 289), dtype=np.float32)
        indptr, indices, data = X_sub.indptr, X_sub.indices, X_sub.data
        max_genes = info["max_genes"]

        with torch.inference_mode(), torch.autocast("cuda", dtype=torch.bfloat16):
            for s in range(0, n, args.batch_size):
                b_idx = order[s:s + args.batch_size]
                bsz = len(b_idx)
                max_g = int(min(max_genes, max(1, nnz_per_cell[b_idx].max())))
                seq_l = ((n_pre + max_g + 1 + 7) // 8) * 8
                g_arr = np.full((bsz, seq_l), pad_id, dtype=np.float32)
                e_arr = np.full((bsz, seq_l), pad_val, dtype=np.float32)
                m_arr = np.zeros((bsz, seq_l), dtype=np.int64)
                for pi, (pid, pval) in enumerate(zip(prefix_ids, prefix_vals)):
                    g_arr[:, pi] = pid
                    e_arr[:, pi] = pval

                for r, cell_i in enumerate(b_idx):
                    a, b = indptr[cell_i], indptr[cell_i + 1]
                    if a == b or totals[cell_i] <= 0:
                        g_arr[r, n_pre] = sep_id
                        e_arr[r, n_pre] = sep_val
                        m_arr[r, :n_pre + 1] = 1
                        continue
                    cols = indices[a:b]
                    vals = np.log1p(data[a:b].astype(np.float32) * (10000.0 / totals[cell_i]))
                    if len(cols) > max_g:
                        sel = rng.choice(len(cols), max_g, replace=False)
                        cols = cols[sel]; vals = vals[sel]
                    else:
                        perm = rng.permutation(len(cols))
                        cols = cols[perm]; vals = vals[perm]
                    k = len(cols)
                    g_arr[r, n_pre:n_pre + k] = gids[cols]
                    e_arr[r, n_pre + k] = sep_id
                    e_arr[r, n_pre:n_pre + k] = vals
                    e_arr[r, n_pre + k] = sep_val
                    m_arr[r, :n_pre + k + 1] = 1

                inp = torch.from_numpy(np.stack([g_arr, e_arr], axis=1)).cuda(non_blocking=True)
                am = torch.from_numpy(m_arr).cuda(non_blocking=True)
                enc = model.scbert if hasattr(model, "scbert") else model.core
                if hasattr(model.cls, "predictions"):
                    delattr(model.cls, "predictions")
                    torch.cuda.empty_cache()
                enc_out = enc(input_ids=inp, attention_mask=am)
                chunk_emb[b_idx] = enc_out.pooler_output.float().cpu().numpy()
                lbl_lg = model.cls.label_predictions(enc_out.pooler_output, enc_out.last_hidden_state)
                if isinstance(lbl_lg, dict) and ct_key in lbl_lg:
                    p = torch.softmax(lbl_lg[ct_key].float(), dim=-1)
                    best_unmapped = (p * (~mapped_mask)).max(dim=1).values
                    sums = p @ tmapped
                    miss = best_unmapped > sums.max(dim=1).values
                    sums[miss] = 0.0
                    sums[miss, 0] = 1.0
                    chunk_lg[b_idx] = torch.log(sums.clamp_min(1e-30)).cpu().numpy()
                if (s // args.batch_size) % 200 == 0 and s > 0:
                    print(f"  [BMFM-{args.arch} {args.cohort} c{ci:03d}] {s}/{n} ({time.time()-tc:.1f}s)", flush=True)

        assert np.isfinite(chunk_emb).all(), f"NaN/Inf in chunk {ci}"
        if args.smoke > 0:
            print(f"[BMFM-{args.arch} SMOKE OK] mu={chunk_emb.shape} lg289={chunk_lg.shape} time={time.time()-t0:.1f}s", flush=True)
            return
        tmp_npz = f"{c_npz}.{os.getpid()}.tmp.npz"
        np.savez(tmp_npz, mu=chunk_emb, lg289=chunk_lg)
        os.replace(tmp_npz, c_npz)
        print(f"[BMFM-{args.arch} {args.cohort}] chunk {ci:03d}/{len(chunks)} ({n} cells) saved in {time.time()-tc:.1f}s", flush=True)

    if args.helper_only:
        print(f"[BMFM-{args.arch} {args.cohort}] helper worker finished!", flush=True)
        return

    if model is not None:
        del model
        torch.cuda.empty_cache()

    while not all(os.path.exists(f"{cache_dir}/c{i:03d}.npz") for i in range(len(chunks))):
        if os.path.exists(args.out) and (not args.out_ann or os.path.exists(args.out_ann)):
            return
        done_n = sum(os.path.exists(f"{cache_dir}/c{i:03d}.npz") for i in range(len(chunks)))
        print(f"[BMFM-{args.arch} {args.cohort}] waiting for helper chunks ({done_n}/{len(chunks)} ready)...", flush=True)
        time.sleep(30)

    if os.path.exists(args.out) and (not args.out_ann or os.path.exists(args.out_ann)):
        return
    loaded = [np.load(f"{cache_dir}/c{i:03d}.npz") for i in range(len(chunks))]
    mu = np.concatenate([d["mu"] for d in loaded], axis=0).astype(np.float32)
    lg289 = np.concatenate([d["lg289"] for d in loaded], axis=0).astype(np.float32)

    ref = np.load(f"/data2/brainwm/bench_final/zs/charmony_{args.cohort}.npz")
    ref_n = len(ref["batch"])
    assert ref_n == mu.shape[0], f"Row mismatch: {ref_n} vs {mu.shape[0]}"
    out = {k: ref[k] for k in ref.files if k != "mu"}
    out["mu"] = mu
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    tmp_out = f"{args.out}.{os.getpid()}.tmp.npz"
    np.savez(tmp_out, **out)
    os.replace(tmp_out, args.out)
    print(f"[BMFM-{args.arch} SAVED] {args.out} shape={mu.shape} total={time.time()-t0:.1f}s", flush=True)
    if args.out_ann:
        ann_out = {k: ref[k] for k in ("cell_type", "anatomy", "batch", "step") if k in ref.files}
        ann_out["cell_type_logits_0"] = lg289
        os.makedirs(os.path.dirname(args.out_ann), exist_ok=True)
        tmp_ann = f"{args.out_ann}.{os.getpid()}.tmp.npz"
        np.savez(tmp_ann, **ann_out)
        os.replace(tmp_ann, args.out_ann)
        print(f"[BMFM-{args.arch} ANN SAVED] {args.out_ann} shape={lg289.shape}", flush=True)

if __name__ == "__main__":
    main()
