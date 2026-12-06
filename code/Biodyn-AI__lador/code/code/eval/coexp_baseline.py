"""KEY CONTROL: is the ENETS2 GRN signal present in the 1M-cell DATA at all?
Compute a gene-gene co-expression matrix from the tokenized cache (per-cell binned values), then score the
SAME Figure-1 raw cosine-GRN protocol using co-expression as the edge score. If this lands ~0.54-0.55 (the
paper's Pearson co-exp baseline is 0.549) while the trained model's embedding is 0.50, the model fails to
capture signal that IS in the data; if co-exp is also ~0.50, the signal isn't in this data/protocol.

  python coexp_baseline.py --cache cache_1M.pt --vocab vocab.json --enets2 enets2_edges.tsv --n-cells 40000
"""
import argparse, json
from collections import defaultdict
import numpy as np, torch
from sklearn.metrics import roc_auc_score

EXCLUDE_TFS = {"CTCF", "RAD21", "SMC3", "POLR2A", "TBP", "TAF1", "TAF7", "EP300", "CREBBP", "BRD4",
               "HDAC1", "HDAC2", "HDAC6", "SIRT6", "KDM1A", "EZH2", "SUZ12", "PHF8", "RCOR1",
               "SIN3A", "SIN3B", "CHD1", "CHD2"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", required=True); ap.add_argument("--vocab", required=True)
    ap.add_argument("--enets2", required=True); ap.add_argument("--n-cells", type=int, default=40000)
    ap.add_argument("--out", default="coexp_baseline.json")
    args = ap.parse_args()
    vocab = json.load(open(args.vocab))

    import csv
    tf2t = defaultdict(set)
    with open(args.enets2) as f:
        rd = csv.reader(f, delimiter="\t"); h = next(rd); ti, gi = h.index("tf"), h.index("target")
        for row in rd:
            a, b = row[ti], row[gi]
            if a in vocab and b in vocab and a not in EXCLUDE_TFS and vocab[a] != vocab[b]:
                tf2t[a].add(b)
    univ = sorted({t for ts in tf2t.values() for t in ts if t in vocab})
    genes = sorted(set(univ) | {tf for tf in tf2t})            # ENETS2 genes we need co-expression for
    gid2col = {vocab[g]: j for j, g in enumerate(genes)}        # vocab-id -> column in the co-exp matrix
    G = len(genes)

    d = torch.load(args.cache)
    N = min(args.n_cells, d["gid"].shape[0])
    gidm = d["gid"][:N].numpy(); valm = d["val"][:N].numpy(); nm = d["n"][:N].numpy()
    M = np.zeros((N, G), dtype=np.float32)                      # cell x ENETS2-gene binned-value matrix
    for i in range(N):
        k = nm[i]
        for t in range(k):
            col = gid2col.get(int(gidm[i, t]))
            if col is not None:
                M[i, col] = valm[i, t]
    Mc = (M - M.mean(0)) / (M.std(0) + 1e-8)
    C = (Mc.T @ Mc) / N                                          # gene-gene co-expression (Pearson)
    print(f"[coexp] {N} cells x {G} ENETS2 genes; co-exp matrix {C.shape}", flush=True)

    univ_syms = [g for g in univ if vocab[g] in gid2col]
    aurocs = []
    for tf, tgts in tf2t.items():
        if vocab[tf] not in gid2col:
            continue
        pos = tgts & set(univ_syms)
        if len(pos) < 3 or len(univ_syms) - len(pos) < 3:
            continue
        tfc = gid2col[vocab[tf]]
        scores = np.array([C[tfc, gid2col[vocab[g]]] for g in univ_syms])
        labels = np.array([1 if g in pos else 0 for g in univ_syms])
        aurocs.append(roc_auc_score(labels, scores))
    auc = float(np.mean(aurocs))
    print(f"[coexp] CO-EXPRESSION baseline GRN cosine-AUROC = {auc:.4f} (n_tf={len(aurocs)})  "
          f"[paper Pearson co-exp 0.549]", flush=True)
    json.dump(dict(coexp_grn_auroc=auc, n_tf=len(aurocs), n_cells=N), open(args.out, "w"), indent=1)


if __name__ == "__main__":
    main()
