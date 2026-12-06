"""Download a LABELED cell-type eval set from CELLxGENE Census (contiguous blocks) and tokenize, keeping the
cell_type label per kept cell. Saves {gid, val, n, y (int codes), label_names}.

  python celltype_data.py --n-cells 15000 --block-size 3000 --vocab vocab.json --out celltype.pt
"""
import argparse, json, time
import numpy as np, torch
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scale_lib import tokenize_csr_row, MAXLEN, N_BINS  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-cells", type=int, default=15000)
    ap.add_argument("--block-size", type=int, default=3000)
    ap.add_argument("--vocab", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--seed", type=int, default=1); ap.add_argument("--census-version", default="2025-11-08")
    ap.add_argument("--organism", default="Homo sapiens")
    args = ap.parse_args()
    vocab = json.load(open(args.vocab)); pad_token = vocab.get("<pad>", len(vocab) - 3)
    rng = np.random.default_rng(args.seed); t0 = time.time()
    cap = args.n_cells
    gid = np.zeros((cap, MAXLEN), np.int32); val = np.zeros((cap, MAXLEN), np.float32)
    n = np.zeros((cap,), np.int64); ylab = []
    wptr = 0

    import cellxgene_census, scipy.sparse as sp
    with cellxgene_census.open_soma(census_version=args.census_version) as census:
        org = args.organism.lower().replace(" ", "_")
        obs = census["census_data"][org].obs.read(
            value_filter="is_primary_data == True", column_names=["soma_joinid"]).concat().to_pandas()
        all_ids = np.sort(obs["soma_joinid"].to_numpy())
        bs = min(args.block_size, cap); n_blocks = max(1, cap // bs)
        offs = np.sort(rng.choice(max(1, len(all_ids) - bs), n_blocks, replace=False))
        print(f"[ct] {len(all_ids):,} primary cells; {len(offs)} blocks x {bs}", flush=True)
        for bi, off in enumerate(offs):
            coords = all_ids[off:off + bs].tolist()
            A = cellxgene_census.get_anndata(census, organism=args.organism, obs_coords=coords,
                                             var_column_names=["feature_name"], obs_column_names=["cell_type"])
            col2vocab = np.array([vocab.get(str(g), -1) for g in A.var["feature_name"]], dtype=np.int64)
            X = A.X.tocsr() if not sp.isspmatrix_csr(A.X) else A.X
            cts = A.obs["cell_type"].astype(str).to_numpy()
            for i in range(X.shape[0]):
                s, e = X.indptr[i], X.indptr[i + 1]
                if e == s:
                    continue
                r = tokenize_csr_row(X.indices[s:e], X.data[s:e], col2vocab, rng, MAXLEN, N_BINS, pad_token)
                if r is None:
                    continue
                gid[wptr] = r[0]; val[wptr] = r[1]; n[wptr] = r[2]; ylab.append(cts[i]); wptr += 1
                if wptr >= cap:
                    break
            print(f"[ct] block {bi+1}/{len(offs)}: {wptr}/{cap} cells ({(time.time()-t0)/60:.1f}m)", flush=True)
            del A
            if wptr >= cap:
                break
    gid, val, n = gid[:wptr], val[:wptr], n[:wptr]
    names = sorted(set(ylab)); name2i = {c: i for i, c in enumerate(names)}
    y = np.array([name2i[c] for c in ylab], dtype=np.int64)
    print(f"[ct] FINAL {wptr} cells, {len(names)} cell types (top: "
          f"{sorted([(int((y==i).sum()),names[i]) for i in range(len(names))], reverse=True)[:5]})", flush=True)
    torch.save({"gid": torch.from_numpy(gid), "val": torch.from_numpy(val), "n": torch.from_numpy(n),
                "y": torch.from_numpy(y), "label_names": names}, args.out)
    print(f"[ct] saved -> {args.out} ({(time.time()-t0)/60:.1f}m)", flush=True)


if __name__ == "__main__":
    main()
