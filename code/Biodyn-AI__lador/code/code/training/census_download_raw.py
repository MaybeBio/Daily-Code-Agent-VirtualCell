"""Download + tokenize CELLxGENE Census into RAW BINARY shards that support pread().

Why not the .pt shards we used on RunPod: this cluster's big disk (/data, 26TB) is **virtiofs**, where
mmap fails outright (ENODEV) — and torch.load(mmap=True) is how our loader streams data. Random pread()
on the same filesystem is fine (measured 33k reads/s vs the ~400/s training needs), so we store flat
arrays and read rows by byte offset instead.

Layout per shard (fixed row stride -> row i is a pure offset computation):
  shard_XXXX.gid  int32  rows x 512   (2048 B/row)
  shard_XXXX.val  int8   rows x 512   ( 512 B/row)
  shard_XXXX.n    int32  rows         (   4 B/row)
  shard_XXXX.done written last, contains the row count -> a shard is complete or absent

Low memory by construction: rows are APPENDED per block, never buffered a whole shard (the RunPod
version pre-allocated ~5GB/worker and got OOM-killed; this VM only has 31GB for 4 GPUs).

  python census_download_raw.py --out-dir /data/census_raw --vocab vocab.json --worker 0 --n-workers 6
"""
import os, sys, json, time, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scale_lib import tokenize_csr_row, MAXLEN, N_BINS  # noqa: E402

IDS = "primary_joinids.npy"


def get_ids(census, organism, out_dir):
    p = os.path.join(out_dir, IDS)
    if os.path.exists(p):
        return np.load(p)
    org = organism.lower().replace(" ", "_")
    obs = census["census_data"][org].obs.read(
        value_filter="is_primary_data == True", column_names=["soma_joinid"]).concat().to_pandas()
    ids = np.sort(obs["soma_joinid"].to_numpy())
    tmp = p + f".tmp{os.getpid()}.npy"            # np.save appends .npy — tmp must already end in it
    np.save(tmp, ids); os.replace(tmp, p)
    return ids


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True); ap.add_argument("--vocab", required=True)
    ap.add_argument("--shard-cells", type=int, default=1_000_000)
    ap.add_argument("--block-size", type=int, default=4000)
    ap.add_argument("--max-cells", type=int, default=0)
    ap.add_argument("--worker", type=int, default=0); ap.add_argument("--n-workers", type=int, default=1)
    ap.add_argument("--census-version", default="2025-11-08"); ap.add_argument("--organism", default="Homo sapiens")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    vocab = json.load(open(args.vocab)); pad_token = vocab.get("<pad>", len(vocab) - 3)
    rng = np.random.default_rng(0); t0 = time.time()

    import cellxgene_census
    with cellxgene_census.open_soma(census_version=args.census_version) as census:
        all_ids = get_ids(census, args.organism, args.out_dir)
        total = len(all_ids) if args.max_cells <= 0 else min(args.max_cells, len(all_ids))
        n_shards = (total + args.shard_cells - 1) // args.shard_cells
        mine = [s for s in range(n_shards) if s % args.n_workers == args.worker]
        print(f"[w{args.worker}] {total:,} cells -> {n_shards} shards; mine: {len(mine)}", flush=True)

        for s in mine:
            base = os.path.join(args.out_dir, f"shard_{s:04d}")
            if os.path.exists(base + ".done"):
                continue
            ids = all_ids[s * args.shard_cells: min((s + 1) * args.shard_cells, total)]
            fg = open(base + ".gid.tmp", "wb"); fv = open(base + ".val.tmp", "wb"); fn = open(base + ".n.tmp", "wb")
            rows = 0; ts = time.time()
            for b0 in range(0, len(ids), args.block_size):
                A = cellxgene_census.get_anndata(census, organism=args.organism,
                                                 obs_coords=ids[b0:b0 + args.block_size].tolist(),
                                                 var_column_names=["feature_name"])
                c2v = np.array([vocab.get(str(g), -1) for g in A.var["feature_name"]], dtype=np.int64)
                X = A.X.tocsr() if not hasattr(A.X, "indptr") else A.X
                G = np.zeros((X.shape[0], MAXLEN), np.int32); Vv = np.zeros((X.shape[0], MAXLEN), np.int8)
                Nn = np.zeros(X.shape[0], np.int32); w = 0
                for i in range(X.shape[0]):
                    a, e = X.indptr[i], X.indptr[i + 1]
                    if e == a:
                        continue
                    r = tokenize_csr_row(X.indices[a:e], X.data[a:e], c2v, rng, MAXLEN, N_BINS, pad_token)
                    if r is None:
                        continue
                    G[w] = r[0]; Vv[w] = np.clip(r[1], -128, 127).astype(np.int8); Nn[w] = r[2]; w += 1
                fg.write(G[:w].tobytes()); fv.write(Vv[:w].tobytes()); fn.write(Nn[:w].tobytes())
                rows += w
                del A, X, G, Vv, Nn
                if (b0 // args.block_size) % 25 == 0:
                    print(f"[w{args.worker}] shard {s}: {rows:,} rows ({(time.time()-ts)/60:.1f}m)", flush=True)
            fg.close(); fv.close(); fn.close()
            for ext in (".gid", ".val", ".n"):
                os.replace(base + ext + ".tmp", base + ext)
            with open(base + ".done", "w") as f:
                f.write(str(rows))
            print(f"[w{args.worker}] SHARD {s} DONE {rows:,} rows in {(time.time()-ts)/60:.1f}m "
                  f"(total {(time.time()-t0)/60:.1f}m)", flush=True)
    print(f"[w{args.worker}] ALL SHARDS DONE ({(time.time()-t0)/60:.1f}m)", flush=True)


if __name__ == "__main__":
    main()
