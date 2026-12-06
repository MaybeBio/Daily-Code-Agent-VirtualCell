"""Prepare ONE cell set tokenized NATIVELY for every model family, from RAW COUNTS.

Why this exists: the existing eval cache cannot support a cross-model attention comparison. Its values
are per-cell QUANTILE bins (`scale_lib.bin_row`) over the top-512 genes by raw expression, so absolute
expression is destroyed and Geneformer's `expression / gene_median` ranking is unrecoverable from it.
Feeding our tokenization to Geneformer/MaxToki would measure the tokenizer, not the model — the
documented trap where an apparent cross-model win was a 0.104 tokenizer artifact.

So we start from raw integer counts and tokenize each family the way it was trained:

  ours / GPL / scGPT   `scale_lib.tokenize_csr_row` — top-512 by raw expression, per-cell quantile bins
  Geneformer / MaxToki rank-value encoding — counts normalised to 10k, divided by the corpus gene
                       median, ranked descending, top-2048 Ensembl tokens. The two share an identical
                       20,275-token vocabulary, so ONE tokenizer serves both.

Co-expression and abundance are computed from the SAME raw counts, so every model is scored against
identical negatives on an identical pool.

  python native_prep.py --h5ad aging_setty_schema.h5ad --cells 600 --out native600.npz
"""
import os, sys, json, pickle, argparse
from collections import defaultdict
import numpy as np, h5py
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scale_lib import tokenize_csr_row, MAXLEN, N_BINS  # noqa: E402
from unified_grn import EXCLUDE_TFS, MIN_OCC, SEED  # noqa: E402

GF = "/Volumes/Crucial X6/MacBook/Code/neuro-mechinterp/models/Geneformer/geneformer"
MT_TOK = "/Volumes/Crucial X6/MacBook/Code/biomi_automation/projects/maxtoki/setup/token_dictionary.json"
GF_MAXLEN = 2048


def h5_names(f, grp):
    g = f[grp]
    if isinstance(g, h5py.Dataset):
        return [x.decode() if isinstance(x, bytes) else str(x) for x in g[:]]
    for k in ("_index", "index", "gene_symbols", "feature_name"):
        if k in g:
            return [x.decode() if isinstance(x, bytes) else str(x) for x in g[k][:]]
    raise KeyError(f"no name field in {grp}")


def load_rows(f, rows, n_genes):
    """CSR rows -> dense (len(rows), n_genes) float32. h5ad X is CSR over cells."""
    X = f["X"]
    indptr = X["indptr"][:]
    out = np.zeros((len(rows), n_genes), np.float32)
    for i, r in enumerate(rows):
        a, b = int(indptr[r]), int(indptr[r + 1])
        out[i, X["indices"][a:b]] = X["data"][a:b]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", required=True); ap.add_argument("--cells", type=int, default=600)
    ap.add_argument("--vocab", required=True); ap.add_argument("--enets2", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--pool-from", default=None,
                    help="reuse the pool/TF list from an existing prep npz. Use this when adding cells "
                         "for statistical power: a fresh pool would change WHICH genes are scored, so "
                         "the result would not be a lower-variance estimate of the same quantity.")
    args = ap.parse_args()

    scv = json.load(open(args.vocab))
    name2id = pickle.load(open(f"{GF}/gene_name_id_dict_gc104M.pkl", "rb"))
    gftok = pickle.load(open(f"{GF}/token_dictionary_gc104M.pkl", "rb"))
    gfmed = pickle.load(open(f"{GF}/gene_median_dictionary_gc104M.pkl", "rb"))
    mttok = json.load(open(MT_TOK))

    import csv
    tf2t = defaultdict(set)
    with open(args.enets2) as fh:
        rd = csv.reader(fh, delimiter="\t"); h = next(rd); ti, gi = h.index("tf"), h.index("target")
        for row in rd:
            a, b = row[ti], row[gi]
            if a in scv and b in scv and a not in EXCLUDE_TFS and scv[a] != scv[b]:
                tf2t[a].add(b)

    with h5py.File(args.h5ad, "r") as f:
        var = h5_names(f, "var")
        n_cells, n_genes = f["X"].attrs["shape"]
        rng = np.random.default_rng(SEED)
        rows = np.sort(rng.choice(n_cells, min(args.cells, n_cells), replace=False))
        M = load_rows(f, rows, n_genes)                       # raw counts (cells x genes)
    print(f"[prep] {M.shape[0]} cells x {M.shape[1]} genes, raw counts "
          f"(int={np.allclose(M, np.round(M))}, max={M.max():.0f})", flush=True)

    gcol = {g: j for j, g in enumerate(var)}

    def usable(s):
        e = name2id.get(s)
        return s in gcol and s in scv and e in gftok and e in mttok and e in gfmed

    univ = sorted({t for ts in tf2t.values() for t in ts})
    expressed = (M > 0).sum(0)
    if args.pool_from:
        prev = np.load(args.pool_from, allow_pickle=True)
        pool = [str(x) for x in prev["pool"]]; tfs = [str(x) for x in prev["tfs"]]
        missing = [g for g in pool + tfs if g not in gcol]
        assert not missing, f"{len(missing)} pool genes absent from this h5ad, e.g. {missing[:5]}"
        print(f"[prep] REUSING pool from {os.path.basename(args.pool_from)} "
              f"({len(pool)} targets x {len(tfs)} TFs) — same quantity, more cells", flush=True)
    else:
        pool = [g for g in univ if usable(g) and expressed[gcol[g]] >= MIN_OCC]
        tfs = [t for t in sorted(tf2t) if usable(t) and expressed[gcol[t]] >= MIN_OCC]
    tf2t_cols = {t: sorted({pool.index(g) for g in tf2t[t] if g in set(pool)}) for t in tfs}
    T, P = len(tfs), len(pool)
    print(f"[prep] pool {P} targets x {T} TFs (>= {MIN_OCC} cells expressing)", flush=True)

    # ---- co-expression + abundance from the RAW counts of these very cells ----
    allg = pool + [t for t in tfs if t not in set(pool)]
    ai = {g: i for i, g in enumerate(allg)}
    A = np.log1p(M[:, [gcol[g] for g in allg]] / (M.sum(1, keepdims=True) + 1e-9) * 1e4)
    Ac = (A - A.mean(0)) / (A.std(0) + 1e-8)
    COEX = np.stack([(Ac[:, ai[t]] @ Ac[:, [ai[g] for g in pool]]) / len(A) for t in tfs])
    ABUND = np.log1p(np.array([(M[:, gcol[g]] > 0).sum() for g in pool], float))

    # ---- native tokenizations ----
    # (a) ours/GPL/scGPT: quantile-binned top-512 by raw expression
    col2vocab = np.full(M.shape[1], -1, np.int64)
    for g, j in gcol.items():
        if g in scv:
            col2vocab[j] = scv[g]
    trng = np.random.default_rng(SEED)
    o_gid = np.zeros((len(M), MAXLEN), np.int32); o_val = np.zeros((len(M), MAXLEN), np.float32)
    o_n = np.zeros(len(M), np.int32)
    # (b) Geneformer/MaxToki: normalise to 10k, divide by corpus gene median, rank desc, top-2048
    med = np.array([gfmed.get(name2id.get(g, ""), np.nan) for g in var], np.float64)
    ens_tok = np.array([gftok.get(name2id.get(g, ""), -1) for g in var], np.int64)
    g_tok = np.zeros((len(M), GF_MAXLEN), np.int32); g_n = np.zeros(len(M), np.int32)
    for i in range(len(M)):
        nz = np.nonzero(M[i])[0]
        r = tokenize_csr_row(nz, M[i, nz], col2vocab, trng, pad_token=0)
        if r is not None:
            o_gid[i], o_val[i], o_n[i] = r
        ok = nz[(ens_tok[nz] >= 0) & np.isfinite(med[nz])]
        if ok.size:
            norm = M[i, ok] / max(M[i].sum(), 1.0) * 1e4
            score_ = norm / med[ok]
            order = ok[np.argsort(-score_)][:GF_MAXLEN]
            g_tok[i, :len(order)] = ens_tok[order]; g_n[i] = len(order)
    print(f"[prep] ours tokens: median n={int(np.median(o_n))} | "
          f"geneformer/maxtoki tokens: median n={int(np.median(g_n))}", flush=True)

    np.savez_compressed(args.out, ours_gid=o_gid, ours_val=o_val, ours_n=o_n,
                        ens_tok=g_tok, ens_n=g_n, coex=COEX, abund=ABUND,
                        pool=np.array(pool), tfs=np.array(tfs),
                        tf2t=json.dumps(tf2t_cols), cells=rows)
    print(f"[prep] wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
