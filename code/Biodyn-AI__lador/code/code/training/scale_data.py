"""Download ~N human cells from CELLxGENE Census (or a local h5ad) and tokenize to a cache {gid,val,n}
matching the local 51-bin scGPT scheme.  Chunked so 1M cells never fully materialize in memory.

Usage:
  python scale_data.py --source census --n-cells 1000000 --vocab vocab.json --out cache_1M.pt
  python scale_data.py --source h5ad --h5ad small.h5ad --vocab vocab.json --out cache_test.pt
"""
import os, sys, json, argparse, time
import numpy as np, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scale_lib import tokenize_csr_row, MAXLEN, N_BINS  # noqa: E402

PAD_TOKEN_FALLBACK = None  # set from vocab specials below


def build_col2vocab(feature_names, vocab):
    """map gene-column index -> vocab id (or -1 if the symbol is not in the scGPT vocab)."""
    return np.array([vocab.get(str(g), -1) for g in feature_names], dtype=np.int64)


def tokenize_csr_matrix(X, col2vocab, pad_token, rng, gid_out, val_out, n_out, wptr):
    """Tokenize every row of CSR matrix X into preallocated output arrays starting at wptr. Returns new wptr."""
    import scipy.sparse as sp
    if not sp.isspmatrix_csr(X):
        X = X.tocsr()
    indptr, indices, dta = X.indptr, X.indices, X.data
    for i in range(X.shape[0]):
        s, e = indptr[i], indptr[i + 1]
        if e == s:
            continue
        r = tokenize_csr_row(indices[s:e], dta[s:e], col2vocab, rng, MAXLEN, N_BINS, pad_token)
        if r is None:
            continue
        gid_out[wptr] = r[0]; val_out[wptr] = r[1]; n_out[wptr] = r[2]; wptr += 1
    return wptr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--source", choices=["census", "h5ad"], default="census")
    ap.add_argument("--h5ad", default=None)
    ap.add_argument("--n-cells", type=int, default=1_000_000)
    ap.add_argument("--chunk", type=int, default=50_000)
    ap.add_argument("--block-size", type=int, default=4000,
                    help="census: read this many CONTIGUOUS primary-joinid cells per block (tiledb-efficient); "
                         "n_cells/block_size blocks are spread across the corpus for diversity")
    ap.add_argument("--vocab", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--census-version", default="stable")
    ap.add_argument("--organism", default="Homo sapiens")
    args = ap.parse_args()

    vocab = json.load(open(args.vocab))
    pad_token = vocab.get("<pad>", len(vocab) - 3)
    rng = np.random.default_rng(args.seed)
    t0 = time.time()

    cap = args.n_cells
    gid = np.zeros((cap, MAXLEN), dtype=np.int32)
    val = np.zeros((cap, MAXLEN), dtype=np.float32)
    n = np.zeros((cap,), dtype=np.int64)
    wptr = 0

    if args.source == "h5ad":
        import anndata as ad
        A = ad.read_h5ad(args.h5ad)
        feats = A.var["feature_name"] if "feature_name" in A.var else A.var_names
        col2vocab = build_col2vocab(list(feats), vocab)
        print(f"[data] h5ad {A.shape}, {int((col2vocab>=0).sum())} genes in vocab", flush=True)
        idx = np.arange(A.n_obs)
        if A.n_obs > cap:
            idx = rng.choice(A.n_obs, cap, replace=False); idx.sort()
        for c0 in range(0, len(idx), args.chunk):
            sub = idx[c0:c0 + args.chunk]
            X = A[sub].X
            wptr = tokenize_csr_matrix(X, col2vocab, pad_token, rng, gid, val, n, wptr)
            print(f"[data] tokenized {wptr} cells ({(time.time()-t0)/60:.1f}m)", flush=True)
    else:
        import cellxgene_census
        with cellxgene_census.open_soma(census_version=args.census_version) as census:
            org = args.organism.lower().replace(" ", "_")
            print(f"[data] reading obs joinids ({args.organism}, primary)...", flush=True)
            obs = census["census_data"][org].obs.read(
                value_filter="is_primary_data == True", column_names=["soma_joinid"]).concat().to_pandas()
            all_ids = np.sort(obs["soma_joinid"].to_numpy())
            take = min(cap, len(all_ids))
            bs = min(args.block_size, take)
            n_blocks = max(1, take // bs)
            # CONTIGUOUS blocks of the sorted primary-joinid array -> contiguous in joinid space (efficient
            # tiledb reads), n_blocks blocks spread across the corpus for tissue/dataset diversity.
            max_off = max(1, len(all_ids) - bs)
            offs = np.sort(rng.choice(max_off, min(n_blocks, max_off), replace=False))
            print(f"[data] {len(all_ids):,} primary cells; {len(offs)} contiguous blocks x {bs} = ~{take:,}", flush=True)
            for bi, off in enumerate(offs):
                coords = all_ids[off:off + bs].tolist()
                A = cellxgene_census.get_anndata(
                    census, organism=args.organism, obs_coords=coords, var_column_names=["feature_name"])
                col2vocab = build_col2vocab(list(A.var["feature_name"]), vocab)
                wptr = tokenize_csr_matrix(A.X, col2vocab, pad_token, rng, gid, val, n, wptr)
                if bi % 10 == 0 or bi == len(offs) - 1:
                    print(f"[data] block {bi+1}/{len(offs)}: tokenized {wptr:,}/{take:,} cells ({(time.time()-t0)/60:.1f}m)", flush=True)
                del A
                if wptr >= cap:
                    break

    gid, val, n = gid[:wptr], val[:wptr], n[:wptr]
    print(f"[data] FINAL {wptr:,} cells, mean n_genes={n.mean():.0f}, saving -> {args.out}", flush=True)
    torch.save({"gid": torch.from_numpy(gid), "val": torch.from_numpy(val), "n": torch.from_numpy(n)}, args.out)
    print(f"[data] DONE ({(time.time()-t0)/60:.1f}m)", flush=True)


if __name__ == "__main__":
    main()
