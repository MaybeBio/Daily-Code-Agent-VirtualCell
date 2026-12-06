"""Download + tokenize the FULL CELLxGENE Census human primary corpus (~96M cells) into SHARDS.

Why sharded: the single-file in-memory cache (scale_data.py) cannot build 96M cells — it would need
~250GB RAM and produce one unusable 250GB file. Here each shard is an independent ~5GB file, so the job is
resumable, parallelizable across workers, and streamable at train time.

Storage: gid int32 + val INT8 (bins are 1..50, pad -2, so int8 is exact) = 2560 B/cell -> ~246GB for 96M.
float32 values would be 393GB.

Sequential over sorted primary joinids = maximally tiledb-efficient (contiguous reads); we want ~all cells
so no sampling is needed.

Parallel + resumable:
  worker w of W handles shards where (shard_idx % W == w); a shard already on disk is skipped.
  python scale_data_sharded.py --out-dir /workspace/census96m --worker 0 --n-workers 4
"""
import os, sys, json, time, argparse
import numpy as np, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scale_lib import tokenize_csr_row, MAXLEN, N_BINS  # noqa: E402

IDS_CACHE = "primary_joinids.npy"


def get_all_ids(census, organism, out_dir):
    """sorted primary-data soma_joinids, cached to the volume so workers don't each re-read obs."""
    p = os.path.join(out_dir, IDS_CACHE)
    if os.path.exists(p):
        return np.load(p)
    org = organism.lower().replace(" ", "_")
    obs = census["census_data"][org].obs.read(
        value_filter="is_primary_data == True", column_names=["soma_joinid"]).concat().to_pandas()
    ids = np.sort(obs["soma_joinid"].to_numpy())
    # NB: tmp name must END in .npy — np.save appends .npy otherwise and the rename source vanishes.
    tmp = p + f".tmp{os.getpid()}.npy"
    np.save(tmp, ids); os.replace(tmp, p)          # atomic: no partial file for other workers
    return ids


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--vocab", required=True)
    ap.add_argument("--shard-cells", type=int, default=2_000_000)
    ap.add_argument("--block-size", type=int, default=4000)
    ap.add_argument("--max-cells", type=int, default=0, help="0 = all primary cells")
    ap.add_argument("--worker", type=int, default=0); ap.add_argument("--n-workers", type=int, default=1)
    ap.add_argument("--census-version", default="2025-11-08"); ap.add_argument("--organism", default="Homo sapiens")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    vocab = json.load(open(args.vocab)); pad_token = vocab.get("<pad>", len(vocab) - 3)
    rng = np.random.default_rng(0)                  # only used for tie-breaking inside binning
    t0 = time.time()

    import cellxgene_census
    with cellxgene_census.open_soma(census_version=args.census_version) as census:
        all_ids = get_all_ids(census, args.organism, args.out_dir)
        total = len(all_ids) if args.max_cells <= 0 else min(args.max_cells, len(all_ids))
        n_shards = (total + args.shard_cells - 1) // args.shard_cells
        mine = [s for s in range(n_shards) if s % args.n_workers == args.worker]
        print(f"[w{args.worker}] {total:,} cells -> {n_shards} shards; this worker: {len(mine)} shards", flush=True)

        for s in mine:
            out = os.path.join(args.out_dir, f"shard_{s:04d}.pt")
            if os.path.exists(out):
                print(f"[w{args.worker}] shard {s} exists, skip", flush=True); continue
            lo, hi = s * args.shard_cells, min((s + 1) * args.shard_cells, total)
            ids = all_ids[lo:hi]
            cap = len(ids)
            gid = np.zeros((cap, MAXLEN), np.int32)
            val = np.zeros((cap, MAXLEN), np.int8)
            n = np.zeros((cap,), np.int32)
            w = 0
            ts = time.time()
            for b0 in range(0, len(ids), args.block_size):
                coords = ids[b0:b0 + args.block_size].tolist()
                A = cellxgene_census.get_anndata(census, organism=args.organism, obs_coords=coords,
                                                 var_column_names=["feature_name"])
                col2vocab = np.array([vocab.get(str(g), -1) for g in A.var["feature_name"]], dtype=np.int64)
                X = A.X.tocsr() if not hasattr(A.X, "indptr") else A.X
                for i in range(X.shape[0]):
                    a, e = X.indptr[i], X.indptr[i + 1]
                    if e == a:
                        continue
                    r = tokenize_csr_row(X.indices[a:e], X.data[a:e], col2vocab, rng, MAXLEN, N_BINS, pad_token)
                    if r is None:
                        continue
                    gid[w] = r[0]; val[w] = np.clip(r[1], -128, 127).astype(np.int8); n[w] = r[2]; w += 1
                del A
                if (b0 // args.block_size) % 25 == 0:
                    el = (time.time() - ts) / 60
                    print(f"[w{args.worker}] shard {s}: {w:,}/{cap:,} ({el:.1f}m)", flush=True)
            tmp = out + ".tmp"
            torch.save({"gid": torch.from_numpy(gid[:w]), "val": torch.from_numpy(val[:w]),
                        "n": torch.from_numpy(n[:w].astype(np.int64))}, tmp)
            os.replace(tmp, out)                     # atomic: a shard file is complete or absent
            print(f"[w{args.worker}] SHARD {s} DONE {w:,} cells in {(time.time()-ts)/60:.1f}m "
                  f"(total {(time.time()-t0)/60:.1f}m)", flush=True)
    print(f"[w{args.worker}] ALL SHARDS DONE ({(time.time()-t0)/60:.1f}m)", flush=True)


if __name__ == "__main__":
    main()
