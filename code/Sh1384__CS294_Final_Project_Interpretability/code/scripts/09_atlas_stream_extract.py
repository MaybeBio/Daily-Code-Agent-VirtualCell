"""Atlas arm, full release (GPU, streaming): scGPT gene-token activations of EVERY QC-passing cell of the scBaseCount
human experiments in data/raw/scbasecount/manifest_full.csv, without ever storing the atlas.

For each experiment of this shard (manifest rows  shard::n_shards ; the manifest is pre-shuffled):
  download <SRX>.h5ad to node-local scratch (curl, retries) -> read with anndata (untrusted data: read only) ->
  delete the file -> Ensembl -> symbol exactly as scripts/data/scbasecount_build.py (shipped symbol if in the scGPT
  vocabulary, else GENCODE v44 name of the same ID if in the vocabulary, else shipped symbol; duplicates summed) ->
  per-cell QC (>= 500 UMIs, >= 200 genes, < 20 % mito; computed on the raw Ensembl matrix, as in the build) ->
  frozen scGPT on ALL passing cells (tokenize(max_len=1200), forward(capture_layers, return_expr=False, amp=True)) ->
  keep a uniform random sample of gene tokens: per cell k = floor(rate) + Bernoulli(frac(rate)) tokens at
  uniformly random gene positions (never <cls>/pad), fp16.
Cells of an experiment are processed in order of decreasing sequence length (less padding); tokenisation runs in
CPU worker processes (same ScGPTWrapper.tokenize, seed 0, cell_offset = manifest_row * 1e6 + position).

Outputs (results/acts/<run>/shard_XX/), written incrementally:
  tok_L<l>_<chunk>.npy (fp16 [n, 512]), tok_exp_<chunk>.npy (manifest row of each token), tok_gene_<chunk>.npy,
  tok_val_<chunk>.npy;  progress.jsonl: one line per finished experiment (status, cells read / passing QC, tokens,
  bytes, seconds, chunk). A chunk is written first and its experiments are appended to progress.jsonl afterwards, so
  after a crash the experiments of an unrecorded chunk are simply redone (orphan chunk files are removed on restart).
Run with `python -I` (the script adds <repo>/src to sys.path itself).
"""
import argparse
import collections
import glob
import gzip
import hashlib
import json
import multiprocessing as mp
import os
import re
import shutil
import signal
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "src"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.sparse as sp  # noqa: E402

p = argparse.ArgumentParser()
p.add_argument("--shard", type=int, required=True)
p.add_argument("--n_shards", type=int, required=True)
p.add_argument("--manifest", default="data/raw/scbasecount/manifest_full.csv")
p.add_argument("--run", default="atlasFull_scgpt")
p.add_argument("--root", default="results")
p.add_argument("--layers", type=int, nargs="+", default=[7, 9])
p.add_argument("--rate", type=float, default=0.25, help="expected sampled gene tokens per QC-passing cell")
p.add_argument("--max_len", type=int, default=1200)
p.add_argument("--tok_budget", type=int, default=128 * 1200, help="padded tokens per GPU batch")
p.add_argument("--max_bs", type=int, default=512)
p.add_argument("--workers", type=int, default=7)
p.add_argument("--min_umi", type=int, default=500)
p.add_argument("--min_genes", type=int, default=200)
p.add_argument("--max_mito", type=float, default=20.0)
p.add_argument("--chunk_tokens", type=int, default=100_000)
p.add_argument("--chunk_seconds", type=float, default=600)
p.add_argument("--max_shard_gb", type=float, default=4.5, help="abort if this shard's token files exceed this")
p.add_argument("--tmp", default="", help="node-local scratch (default /tmp/$USER/af_stream)")
p.add_argument("--max_exp", type=int, default=0, help="stop after this many NEW experiments (testing)")
p.add_argument("--retry_failed", action="store_true", help="re-attempt experiments recorded with a download error")
a = p.parse_args()

out = f"{a.root}/acts/{a.run}/shard_{a.shard:02d}"
os.makedirs(out, exist_ok=True)
tmp_root = a.tmp or f"/tmp/{os.environ.get('USER', 'user')}/af_stream"
assert not os.path.abspath(tmp_root).startswith("/home"), "scratch must be node-local"
tmp = f"{tmp_root}/shard_{a.shard:02d}_{os.environ.get('SLURM_JOB_ID', os.getpid())}"
os.makedirs(tmp, exist_ok=True)
dl_dir = f"{tmp}/dl"  # downloads only (untrusted); nothing else is put there
os.makedirs(dl_dir, exist_ok=True)


def cleanup(*_):
    shutil.rmtree(tmp, ignore_errors=True)
    if _:
        sys.exit(143)


signal.signal(signal.SIGTERM, cleanup)

# ---------------------------------------------------------------- restart state
prog_f = f"{out}/progress.jsonl"
done, next_chunk = {}, 0
if os.path.exists(prog_f):
    for line in open(prog_f):
        line = line.strip()
        if line:
            r = json.loads(line)
            done[r["srx"]] = r
            next_chunk = max(next_chunk, r.get("chunk", -1) + 1)
for f in glob.glob(f"{out}/tok_*_*.npy") + glob.glob(f"{out}/*.tmp.npy"):
    m_ = re.search(r"_(\d+)\.npy$", f)
    if f.endswith(".tmp.npy") or (m_ and int(m_.group(1)) >= next_chunk):
        os.remove(f)  # orphan of a crashed run
man = pd.read_csv(a.manifest)
man["row"] = np.arange(len(man))
mine = man.iloc[a.shard::a.n_shards]
skip = {s for s, r in done.items() if not (a.retry_failed and str(r["status"]).startswith("download"))}
todo = [r for r in mine.itertuples() if r.srx_accession not in skip]
n_rec = len(mine) - len(todo)
if a.max_exp:
    todo = todo[: a.max_exp]
print(f"shard {a.shard}/{a.n_shards}: {len(mine)} experiments ({int(mine['obs_count'].sum())} cells), "
      f"{n_rec} already recorded, {len(todo)} to do; next chunk {next_chunk}; tmp {tmp}", flush=True)

# ---------------------------------------------------------------- tokenisation workers (forked before CUDA init)
_W = {}


def _w_init():
    signal.signal(signal.SIGTERM, signal.SIG_DFL)
    import torch

    torch.set_num_threads(1)
    from scsteer.models import load_model

    _W["m"] = load_model("scgpt", device="cpu")
    _W["genes"] = {}


def _w_tok(args):
    key, X, off, max_len = args
    g = _W["genes"].get(key)
    if g is None:
        g = _W["genes"][key] = json.load(open(f"{tmp}/genes_{key}.json"))
    b = _W["m"].tokenize(X, g, max_len=max_len, seed=0, cell_offset=off)
    return b["gene_ids"].numpy().astype(np.int32), b["values"].numpy().astype(np.int8)


pool = mp.get_context("fork").Pool(a.workers, initializer=_w_init)

import anndata as ad  # noqa: E402
import torch  # noqa: E402

from scsteer.models import load_model  # noqa: E402

m = load_model("scgpt", device="cuda")
dev = m.device
PAD_ID, PAD_VAL = int(m.pad_id), float(m.pad_value)
assert PAD_VAL == int(PAD_VAL) and -128 <= PAD_VAL < 0
print(torch.cuda.get_device_name(0), flush=True)

# ---------------------------------------------------------------- gene mapping (as scbasecount_build.py)
g44 = {}
with gzip.open("data/raw/gencode/gencode.v44.basic.annotation.gtf.gz", "rt") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.split("\t", 9)
        if f[2] != "gene":
            continue
        g44[re.search(r'gene_id "([^".]+)', f[8]).group(1)] = re.search(r'gene_name "([^"]+)"', f[8]).group(1)
vocab = set(json.load(open("models/scgpt_human/vocab.json")))
_maps = {}


def gene_map(ids, syms):
    """-> (key, C [n_ids x n_symbols] summing duplicate symbols, mito mask over ids, in-vocab mask over symbols)."""
    h = hashlib.md5(("\n".join(ids) + "\t" + "\n".join(syms)).encode()).hexdigest()[:12]
    if h not in _maps:
        sym = []
        for i, s in zip(ids, syms):
            s44 = g44.get(i)
            if s in vocab:
                sym.append(s)
            elif s44 is not None and s44 in vocab:
                sym.append(s44)
            else:
                sym.append(s if s and s != "nan" else (s44 or i))
        u, inv = np.unique(np.array(sym), return_inverse=True)
        C = sp.csr_matrix((np.ones(len(ids), np.int32), (np.arange(len(ids)), inv)), shape=(len(ids), len(u)))
        mito = np.array([s.startswith("MT-") for s in syms])
        inv_ = np.array([s in vocab for s in u])
        with open(f"{tmp}/genes_{h}.json.part", "w") as fo:
            json.dump([str(x) for x in u], fo)
        os.replace(f"{tmp}/genes_{h}.json.part", f"{tmp}/genes_{h}.json")
        _maps[h] = (h, C, mito, inv_)
        print(f"gene map {h}: {len(ids)} ids -> {len(u)} symbols, {int(inv_.sum())} in scGPT vocab", flush=True)
    return _maps[h]


# ---------------------------------------------------------------- download (prefetch thread)
def download(r):
    f = f"{dl_dir}/{r.srx_accession}.h5ad"
    t = time.time()
    c = subprocess.run(["curl", "-sS", "-f", "-L", "--retry", "4", "--retry-delay", "5", "--retry-all-errors",
                        "--connect-timeout", "30", "--max-time", "3600", "-A", "curl", "-o", f, r.url],
                       capture_output=True, text=True)
    if c.returncode != 0 or not os.path.exists(f):
        if os.path.exists(f):
            os.remove(f)
        return None, 0, time.time() - t, f"download failed rc={c.returncode}: {c.stderr.strip()[-160:]}"
    return f, os.path.getsize(f), time.time() - t, ""


# ---------------------------------------------------------------- buffers / flushing
buf = {l: [] for l in a.layers}
buf_exp, buf_gene, buf_val, pend = [], [], [], []
n_buf, t_flush, shard_bytes = 0, time.time(), sum(os.path.getsize(f) for f in glob.glob(f"{out}/tok_*.npy"))


def save(name, arr):
    global shard_bytes
    np.save(f"{out}/{name}.tmp.npy", arr)
    os.replace(f"{out}/{name}.tmp.npy", f"{out}/{name}.npy")
    shard_bytes += arr.nbytes


def flush():
    global n_buf, t_flush, next_chunk
    if not pend:
        return
    cid = -1
    if n_buf:
        cid = next_chunk
        for l in a.layers:
            save(f"tok_L{l}_{cid:05d}", np.concatenate(buf[l]))
            buf[l].clear()
        save(f"tok_exp_{cid:05d}", np.concatenate(buf_exp))
        save(f"tok_gene_{cid:05d}", np.concatenate(buf_gene))
        save(f"tok_val_{cid:05d}", np.concatenate(buf_val))
        buf_exp.clear(), buf_gene.clear(), buf_val.clear()
        next_chunk += 1
    with open(prog_f, "a") as fo:
        for r in pend:
            r["chunk"] = cid if r["tokens"] else -1
            fo.write(json.dumps(r) + "\n")
        fo.flush()
        os.fsync(fo.fileno())
    pend.clear()
    n_buf, t_flush = 0, time.time()
    if shard_bytes > a.max_shard_gb * 1e9 or shutil.disk_usage(out).free < 20e9:
        print(f"ABORT: shard holds {shard_bytes / 1e9:.1f} GB (limit {a.max_shard_gb}) or filesystem nearly full", flush=True)
        cleanup()
        sys.exit(3)


def run_gpu(gid, val, pos_rows, pos_cols):
    """forward one tokenised batch; returns {layer: fp16 [n_sel, D]} for the sampled (row, position) pairs."""
    try:
        gi = torch.from_numpy(gid.astype(np.int64)).to(dev)
        batch = dict(gene_ids=gi, values=torch.from_numpy(val.astype(np.float32)).to(dev), padding_mask=gi == PAD_ID,
                     flag_mask=torch.zeros(gi.shape, dtype=torch.bool, device=dev))
        o = m.forward(batch, capture_layers=a.layers, return_expr=False, amp=True)
        if not len(pos_rows):
            return {l: np.zeros((0, m.d_model), np.float16) for l in a.layers}
        rr, cc = torch.from_numpy(pos_rows).to(dev), torch.from_numpy(pos_cols).to(dev)
        return {l: o["acts"][l][rr, cc].float().half().cpu().numpy() for l in a.layers}
    except torch.OutOfMemoryError:
        if len(gid) < 2:
            raise
        torch.cuda.empty_cache()
        h = len(gid) // 2
        lo, hi = pos_rows < h, pos_rows >= h
        A = run_gpu(gid[:h], val[:h], pos_rows[lo], pos_cols[lo])
        B = run_gpu(gid[h:], val[h:], pos_rows[hi] - h, pos_cols[hi])
        res = {}
        for l in a.layers:  # restore the original order of the sampled pairs
            z = np.zeros((len(pos_rows), m.d_model), np.float16)
            z[lo], z[hi] = A[l], B[l]
            res[l] = z
        return res


def process(r, f):
    """-> record dict; appends sampled tokens to the buffers."""
    global n_buf
    rec = dict(srx=r.srx_accession, row=int(r.row), tissue=str(r.tissue), tech_10x=str(r.tech_10x),
               cell_prep=str(r.cell_prep), obs_count=int(r.obs_count), n_raw=0, n_qc=0, tokens=0)
    t0 = time.time()
    try:
        x = ad.read_h5ad(f)
    except Exception as e:  # truncated / corrupt file
        rec["status"] = f"unreadable: {type(e).__name__}"
        return rec
    finally:
        if os.path.exists(f):
            os.remove(f)
    rec["n_raw"] = int(x.n_obs)
    if "gene_symbols" not in x.var or x.n_obs == 0:
        rec["status"] = "no gene_symbols column" if x.n_obs else "empty"
        return rec
    ids = np.array([str(v).split(".")[0] for v in x.var_names])
    key, C, mito, in_vocab = gene_map(ids, x.var["gene_symbols"].astype(str).values)
    X = sp.csr_matrix(x.X)
    del x
    if X.nnz and np.abs(X.data - np.round(X.data)).max() > 1e-6:
        rec["status"] = "non-integer counts"
        return rec
    umi = np.asarray(X.sum(1)).ravel()
    ng = np.asarray((X > 0).sum(1)).ravel()
    pm = 100 * np.asarray(X[:, mito].sum(1)).ravel() / np.maximum(umi, 1)
    ok = np.where((umi >= a.min_umi) & (ng >= a.min_genes) & (pm < a.max_mito))[0]
    rec.update(n_qc=int(len(ok)), t_read=round(time.time() - t0, 2))
    if not len(ok):
        rec["status"] = "no cells pass QC"
        return rec
    rec.update(median_umi=float(np.median(umi[ok])), median_genes=float(np.median(ng[ok])))
    Xs = (X[ok] @ C).tocsr().astype(np.int32)
    del X
    nv = np.asarray((Xs[:, in_vocab] > 0).sum(1)).ravel()
    order = np.argsort(-nv, kind="stable")
    Xs, nv = Xs[order], nv[order]
    rng = np.random.default_rng([0, int(r.row)])
    # batches of similar length
    bounds, s = [], 0
    while s < len(nv):
        L = min(int(nv[s]), a.max_len - 1) + 1
        e = min(len(nv), s + max(8, min(a.max_bs, a.tok_budget // L)))
        bounds.append((s, e))
        s = e
    t1 = time.time()
    q, it, n_tok, n_gene_tok = collections.deque(), iter(bounds), 0, 0
    while True:
        while len(q) < 2 * a.workers:
            be = next(it, None)
            if be is None:
                break
            q.append((be, pool.apply_async(_w_tok, ((key, Xs[be[0]:be[1]], int(r.row) * 1_000_000 + be[0], a.max_len),))))
        if not q:
            break
        (s, e), res = q.popleft()
        gid, val = res.get()
        n = (gid != PAD_ID).sum(1) - 1  # gene tokens per cell (<cls> at 0, padding at the end)
        n_gene_tok += int(n.sum())
        k = np.minimum(int(a.rate) + (rng.random(e - s) < a.rate - int(a.rate)), n)
        rows_, cols_ = [], []
        for i in np.nonzero(k)[0]:
            c = rng.choice(int(n[i]), int(k[i]), replace=False) + 1
            rows_.append(np.full(len(c), i)), cols_.append(c)
        pr = np.concatenate(rows_).astype(np.int64) if rows_ else np.zeros(0, np.int64)
        pc = np.concatenate(cols_).astype(np.int64) if rows_ else np.zeros(0, np.int64)
        acts = run_gpu(gid, val, pr, pc)
        if len(pr):
            for l in a.layers:
                buf[l].append(acts[l])
            buf_exp.append(np.full(len(pr), int(r.row), np.int32))
            buf_gene.append(gid[pr, pc].astype(np.int32))
            buf_val.append(val[pr, pc].astype(np.int8))
            n_tok += len(pr)
    n_buf += n_tok
    rec.update(tokens=int(n_tok), mean_gene_tokens=round(n_gene_tok / len(ok), 1), t_gpu=round(time.time() - t1, 2),
               status="ok")
    return rec


# ---------------------------------------------------------------- main loop
T0 = time.time()
tot = collections.Counter()
ex = ThreadPoolExecutor(3)
futs = collections.deque()
it = iter(todo)
try:
    for i in range(len(todo)):
        while len(futs) < 4:
            r = next(it, None)
            if r is None:
                break
            futs.append((r, ex.submit(download, r)))
        r, fu = futs.popleft()
        f, nbytes, t_dl, err = fu.result()
        if f is None:
            rec = dict(srx=r.srx_accession, row=int(r.row), tissue=str(r.tissue), tech_10x=str(r.tech_10x),
                       cell_prep=str(r.cell_prep), obs_count=int(r.obs_count), n_raw=0, n_qc=0, tokens=0, status=err)
        else:
            try:
                rec = process(r, f)
            except torch.OutOfMemoryError:
                raise
            except Exception as e:  # keep the stream going; the experiment is logged as failed
                rec = dict(srx=r.srx_accession, row=int(r.row), tissue=str(r.tissue), tech_10x=str(r.tech_10x),
                           cell_prep=str(r.cell_prep), obs_count=int(r.obs_count), n_raw=0, n_qc=0, tokens=0,
                           status=f"error: {type(e).__name__}: {str(e)[:120]}")
                # tokens of a half-processed experiment must not stay in the buffers
                for l in a.layers:
                    while buf[l] and sum(len(z) for z in buf[l]) > n_buf:
                        buf[l].pop()
                while buf_exp and sum(len(z) for z in buf_exp) > n_buf:
                    buf_exp.pop(), buf_gene.pop(), buf_val.pop()
        rec.update(bytes=int(nbytes), t_dl=round(t_dl, 2), t_end=round(time.time() - T0, 1))
        pend.append(rec)
        tot["exp"] += 1
        tot["ok"] += rec["status"] == "ok"
        tot["raw"] += rec["n_raw"]
        tot["qc"] += rec["n_qc"]
        tot["tok"] += rec["tokens"]
        tot["bytes"] += nbytes
        el = time.time() - T0
        if rec["status"] != "ok":
            print(f"[{r.srx_accession}] {rec['status']}", flush=True)
        if i < 20 or i % 25 == 0:
            print(f"{i + 1}/{len(todo)} {r.srx_accession} {rec['status']} raw {rec['n_raw']} qc {rec['n_qc']} tok {rec['tokens']} "
                  f"len {rec.get('mean_gene_tokens')} | dl {nbytes / 1e6:.0f} MB {nbytes / 1e6 / max(t_dl, 1e-3):.0f} MB/s "
                  f"read {rec.get('t_read')}s gpu {rec.get('t_gpu')}s | total: {tot['raw']} raw {tot['qc']} qc cells, "
                  f"{tot['qc'] / el:.0f} qc cells/s, {tot['raw'] / el:.0f} raw cells/s, {tot['tok']} tokens, "
                  f"{tot['bytes'] / 1e9:.1f} GB, {el / 60:.1f} min", flush=True)
        if n_buf >= a.chunk_tokens or time.time() - t_flush > a.chunk_seconds:
            flush()
    flush()
finally:
    pool.terminate()
    ex.shutdown(wait=False, cancel_futures=True)
    cleanup()
print(f"DONE shard {a.shard}: {tot['exp']} experiments ({tot['ok']} ok), {tot['raw']} cells read, {tot['qc']} pass QC, "
      f"{tot['tok']} tokens, {tot['bytes'] / 1e9:.1f} GB downloaded, {(time.time() - T0) / 3600:.2f} h", flush=True)
