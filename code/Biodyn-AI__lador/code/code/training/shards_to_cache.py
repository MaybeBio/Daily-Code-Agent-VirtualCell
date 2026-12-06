"""Build a training cache of N cells from finished shards (so a training run reuses the 96M download
instead of re-downloading). Output matches what scale_train.py / gpl_train.py expect: {gid, val, n}.
Values stay int8 on disk; both trainers already cast via .astype(np.float32)/.float().

  python shards_to_cache.py --shard-dir /workspace/census96m --n-cells 3000000 --out cache_3M.pt
"""
import os, glob, argparse
import torch


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shard-dir", required=True); ap.add_argument("--n-cells", type=int, required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    shards = sorted(glob.glob(os.path.join(args.shard_dir, "shard_*.pt")))
    if not shards:
        raise SystemExit("no shards yet")
    G, V, N = [], [], []
    got = 0
    for p in shards:
        d = torch.load(p)
        take = min(args.n_cells - got, d["gid"].shape[0])
        G.append(d["gid"][:take]); V.append(d["val"][:take]); N.append(d["n"][:take])
        got += take
        print(f"[cache] {os.path.basename(p)}: +{take:,} -> {got:,}/{args.n_cells:,}", flush=True)
        if got >= args.n_cells:
            break
    out = {"gid": torch.cat(G), "val": torch.cat(V), "n": torch.cat(N)}
    torch.save(out, args.out)
    print(f"[cache] wrote {args.out}: {out['gid'].shape} (val dtype {out['val'].dtype})", flush=True)


if __name__ == "__main__":
    main()
