"""UCE-100M attention-GRN on the canonical benchmark cells.

Faithful input: reuses `route_uce/uce_loader.py`, which reproduces UCE's own eval path exactly
(`sample_cell_sentences` + `data_proc/data_utils`): subset to the 19,790-symbol human vocab, weight
w = log1p(counts)/sum, sample 1024 gene tokens WITH REPLACEMENT, sort by chromosome (chrom order
shuffled per cell) then by genomic start, and build [CLS, (chrom_open, genes…, chrom_close)…, pad]
to length 1536.

Attention: UCE uses stock nn.TransformerEncoderLayer, so we wrap each layer's `self_attn` with
need_weights=True and average heads — the same reduction every other adapter uses (this is exactly
how the scGPT adapter does it).

Two UCE-specific facts that shape the read, both inherited from its native regime:
  * sampling is WITH REPLACEMENT, so a gene can occupy several positions; we average over them.
  * tokenization is STOCHASTIC (unseeded upstream); we seed per cell-row so runs are reproducible.
    Magnitudes carry sampling noise the deterministic models do not have.
"""
import os, sys, json, argparse
import numpy as np, torch

ROUTE_UCE = "/Volumes/Crucial X6/MacBook/Code/biomi_automation/projects/biotensor/codebase/route_uce"
sys.path.insert(0, ROUTE_UCE)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True); ap.add_argument("--h5ad", required=True)
    ap.add_argument("--out", required=True); ap.add_argument("--cells", type=int, default=600)
    ap.add_argument("--layer-all", action="store_true", default=True)
    args = ap.parse_args()

    from uce_loader import (load_uce_model, load_tok_aux, build_gene_maps,
                            sample_cell_sentences)

    d = np.load(args.prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    rows_wanted = d["cells"][:args.cells]
    col = {g: j for j, g in enumerate(pool)}; row = {t: i for i, t in enumerate(tfs)}
    T, P = len(tfs), len(pool)

    dev = "cpu"
    model, info = load_uce_model(device=dev)
    NL = len(model.transformer_encoder.layers)
    print(f"[uce] d_model={info.get('d_model')} layers={NL} | pool {P} x {T} TFs", flush=True)

    # capture per-layer head-averaged attention from the stock MultiheadAttention modules
    store = {}

    def wrap(orig, li):
        def w(q, k, v, **kw):
            kw["need_weights"] = True; kw["average_attn_weights"] = True
            out, ww = orig(q, k, v, **kw)
            store[li] = ww.detach()
            return out, ww
        return w

    for li, lay in enumerate(model.transformer_encoder.layers):
        lay.self_attn.forward = wrap(lay.self_attn.forward, li)

    import anndata as ad
    import scipy.sparse as sp
    A = ad.read_h5ad(args.h5ad)
    A = A[rows_wanted].copy()
    # This h5ad's var group carries gene symbols in `index` but has NO `_index` attribute, so anndata
    # silently falls back to a RangeIndex and var_names come back as '0','1',... Read them directly.
    import h5py
    with h5py.File(args.h5ad, "r") as _f:
        _vn = [x.decode() if isinstance(x, bytes) else str(x) for x in _f["var"]["index"][:]]
    if len(_vn) == A.n_vars and str(A.var_names[0]).isdigit():
        A.var_names = _vn
        print(f"[uce] var_names recovered from var/index (anndata had a RangeIndex)", flush=True)
    gene2idx, offset, chrom_df = load_tok_aux()
    # build_gene_maps REQUIRES every symbol to be in UCE's vocab AND the human chrom CSV, and it
    # cannot take duplicates — so filter first, exactly as route_uce/extract_regulatory.py does.
    from uce_loader import uce_vocab, SPECIES
    vocab = uce_vocab(gene2idx)
    chrom_ok = set(chrom_df[chrom_df.species == SPECIES]["gene_symbol"].astype(str))
    syms = np.array([str(s).upper() for s in A.var_names])
    keep, seen = [], set()
    for j, g in enumerate(syms):
        if g in vocab and g in chrom_ok and g not in seen:
            keep.append(j); seen.add(g)
    keep = np.array(keep, dtype=int)
    gene_symbols = list(syms[keep])
    print(f"[uce] {len(keep)}/{A.n_vars} genes map to UCE vocab + chrom CSV", flush=True)
    pe_row_idxs, chroms, starts = build_gene_maps(gene_symbols, gene2idx, offset, chrom_df)
    tok2sym = {int(t): gene_symbols[i] for i, t in enumerate(np.asarray(pe_row_idxs))}

    X = A.X
    X = X.tocsr() if sp.issparse(X) else sp.csr_matrix(X)
    X = X[:, keep]
    ATT = [np.zeros((T, P)) for _ in range(NL)]
    CNT = np.zeros((T, P))
    done = 0
    with torch.no_grad():
        for i in range(A.n_obs):
            import torch as _t
            counts = _t.from_numpy(X[i].toarray()).float()      # (1, n_kept_genes)
            rng = np.random.default_rng(int(rows_wanted[i]))     # seeded per original cell row
            bs, msk, longest = sample_cell_sentences(counts, pe_row_idxs, chroms, starts, rng)
            bs = bs[:1].to(dev); msk = msk[:1].to(dev)
            # UCE is (seq, batch) layout, NOT batch-first — mirror uce_loader.forward_residual exactly.
            src = bs.permute(1, 0)                              # (seq, batch)
            src = model.pe_embedding(src.long())                # (seq, batch, 5120)
            src = torch.nn.functional.normalize(src, dim=2)
            _ = model.forward(src, mask=msk)
            toks = bs[0].cpu().numpy()
            # positions holding a scoreable gene; a gene may repeat (sampling with replacement)
            tp, gp = [], []
            for p, ti in enumerate(toks):
                s = tok2sym.get(int(ti))
                if s is None:
                    continue
                if s in row:
                    tp.append((p, row[s]))
                if s in col:
                    gp.append((p, col[s]))
            if not tp or not gp:
                continue
            tpa = np.array([p for p, _ in tp]); tra = np.array([r for _, r in tp])
            gpa = np.array([p for p, _ in gp]); gca = np.array([c for _, c in gp])
            rr, cc = np.meshgrid(tra, gca, indexing="ij")
            np.add.at(CNT, (rr.ravel(), cc.ravel()), 1.0)
            for Li in range(NL):
                Amat = store[Li][0].float().cpu().numpy()
                np.add.at(ATT[Li], (rr.ravel(), cc.ravel()), Amat[np.ix_(tpa, gpa)].ravel())
            done += 1
            if done % 25 == 0:
                print(f"  cells {done}/{A.n_obs}", flush=True)
                np.savez_compressed(args.out, att=np.stack(ATT), cnt=CNT, n_cells=done)
    np.savez_compressed(args.out, att=np.stack(ATT), cnt=CNT, n_cells=done)
    print(f"[uce] wrote {args.out} ({done} cells, {NL} layers)", flush=True)


if __name__ == "__main__":
    main()
