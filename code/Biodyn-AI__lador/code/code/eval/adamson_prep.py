"""Build a prep file for Adamson so our model runs on ADAMSON's own cells.

WHY. Adamson is the only local perturbation dataset with a usable ceiling (split-half r = 0.94 on
|Delta|; a perfect model reaches ~0.97). Replogle's ceiling is 0.07, which is why every result
measured there was uninterpretable. But our FFN, attention and circuit readouts are all built as
"rows = transcription factors from DoRothEA", and only 2 of Adamson's 86 switched-off genes are in
that list. So none of them could run.

This builds a prep whose ROWS ARE THE 86 GENES ADAMSON ACTUALLY SWITCHED OFF, and whose cells are
Adamson's own controls. Every downstream script (`ffn_gpu.py`, `ours_attn.py`, `circuit_paths.py`,
`insilico_ko.py`) then works unchanged, because they only read `ours_gid/ours_val/ours_n/pool/tfs`.

TOKENIZATION NOTE. Adamson's X is already log-normalised, not raw counts. That is fine here:
`tokenize_csr_row` picks the top-512 genes by expression and bins them by within-cell quantile, and
both steps are rank-based. Dividing by a cell's total and taking a log are monotone, so the tokens
are identical to what raw counts would give.

`tf2t` is written EMPTY on purpose. On Adamson we score against the MEASURED response, never against
a curated database — and DoRothEA has almost nothing to say about these genes anyway.
"""
import os, sys, json, argparse
from collections import defaultdict
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scale_lib import tokenize_csr_row, MAXLEN  # noqa: E402
from unified_grn import SEED  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", required=True); ap.add_argument("--vocab", required=True)
    ap.add_argument("--cells", type=int, default=2000); ap.add_argument("--out", required=True)
    ap.add_argument("--min-cells-expressed", type=int, default=10)
    ap.add_argument("--pert-col", default="condition", help="obs column holding the perturbation")
    ap.add_argument("--ctrl", default="ctrl", help="label marking control cells")
    args = ap.parse_args()
    import scanpy as sc
    rng = np.random.default_rng(SEED)

    a = sc.read_h5ad(args.h5ad)
    var = a.var_names.astype(str).values
    cond = a.obs[args.pert_col].astype(str).values
    lab = np.array([c.replace("+ctrl", "").replace("ctrl+", "") for c in cond])
    ctrl = np.flatnonzero(lab == args.ctrl)
    # singles only: GEARS marks doubles "A+B", scPerturb (Norman) marks them "A_B"
    perts = sorted({p for p in lab if p != args.ctrl and "+" not in p and "_" not in p})
    scv = json.load(open(args.vocab))

    # cells: CONTROLS only. We want the model's view of an UNPERTURBED K562 cell, then we ask what
    # each gene does from there — the same setup every other tissue prep uses.
    sel = np.sort(rng.choice(ctrl, min(args.cells, len(ctrl)), replace=False))
    X = a.X.tocsr()[sel]
    print(f"[prep] {X.shape[0]} control cells x {len(var)} genes | "
          f"{len(perts)} perturbed genes", flush=True)

    col2vocab = np.array([scv.get(g, -1) for g in var], dtype=np.int64)
    n_in_vocab = int((col2vocab >= 0).sum())
    gid = np.zeros((X.shape[0], MAXLEN), np.int32)
    val = np.zeros((X.shape[0], MAXLEN), np.float32)
    nn = np.zeros(X.shape[0], np.int32)
    trng = np.random.default_rng(SEED)
    keep_rows = []
    for i in range(X.shape[0]):
        s, e = X.indptr[i], X.indptr[i + 1]
        r = tokenize_csr_row(X.indices[s:e], X.data[s:e], col2vocab, trng, pad_token=0)
        if r is None:
            continue
        gid[len(keep_rows)], val[len(keep_rows)], nn[len(keep_rows)] = r
        keep_rows.append(i)
    n = len(keep_rows)
    gid, val, nn = gid[:n], val[:n], nn[:n]
    print(f"[prep] tokenized {n} cells | {n_in_vocab}/{len(var)} genes in our vocab", flush=True)

    # pool = measured genes in vocab and expressed often enough to get a stable representation
    expressed = np.asarray((X > 0).sum(0)).ravel()
    pool = [g for j, g in enumerate(var)
            if col2vocab[j] >= 0 and expressed[j] >= args.min_cells_expressed]
    # ROWS = the genes Adamson switched off. They must ALSO be measured genes: the model only has a
    # representation for a gene that appears as a token in the cells. Some perturbed genes (e.g.
    # TIMM23) are not in Adamson's measured gene list at all.
    tfs = [p for p in perts if p in scv and p in set(var)]
    print(f"[prep] pool {len(pool)} genes | rows (perturbed genes) {len(tfs)}", flush=True)

    gcol = {g: j for j, g in enumerate(var)}
    allg = pool + [t for t in tfs if t not in set(pool)]
    A = np.asarray(X[:, [gcol[g] for g in allg]].todense(), np.float32)
    Az = (A - A.mean(0)) / (A.std(0) + 1e-8)
    C = (Az.T @ Az) / A.shape[0]
    ti = {g: i for i, g in enumerate(allg)}
    coex = np.array([[C[ti[t], ti[g]] for g in pool] for t in tfs], np.float32)
    abund = np.log1p(expressed[[gcol[g] for g in pool]].astype(float))

    np.savez_compressed(args.out, ours_gid=gid, ours_val=val, ours_n=nn,
                        coex=coex, abund=abund, pool=np.array(pool), tfs=np.array(tfs),
                        tf2t=json.dumps({}), cells=np.array(keep_rows, np.int64))
    print(f"[prep] wrote {args.out}  coex {coex.shape}", flush=True)


if __name__ == "__main__":
    main()
