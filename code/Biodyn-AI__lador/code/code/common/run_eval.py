"""Run every model over the same cells and score them the same way.

WHAT IS BEING MEASURED. A pretrained single-cell model is only useful if its frozen output vector
is a good description of a cell. Two things make a description good, and they pull in opposite
directions:

  it keeps biology     -- cells of the same type land together, even across labs
  it drops the lab     -- which machine or protocol produced the cell should not be recoverable

A model can cheat either one alone. Memorise the batch and cell-type accuracy goes up within a
batch but collapses across batches. Throw away everything and batch becomes unrecoverable, but so
does biology. So both are measured on the same vector, and cell type is always tested on batches
the probe never saw.

THE SCORES

  celltype_acc   train a linear probe on some batches, test on the HELD-OUT ones. Repeated as
                 leave-one-batch-out over up to 6 batches; we report mean and spread. Compared
                 against the majority-class rate, which is what guessing gets you.
  celltype_f1    same probe, macro-F1. Accuracy alone is misleading when one cell type is half the
                 data -- macro-F1 weights every cell type equally, so rare types count.
  batch_acc      predict the batch from the same vector, random split. LOWER IS BETTER. Compared
                 against its own majority rate; a model at the majority rate has erased the batch.
  knn_purity     of each cell's 15 nearest neighbours, what fraction share its cell type. This is
                 the no-training-involved version of the question, and it cannot be gamed by a
                 strong classifier sitting on top of a weak embedding.
  asw_celltype   silhouette by cell type, rescaled to 0..1. Higher = types form tight clusters.
  asw_batch      1 - |silhouette by batch|, rescaled. Higher = batches are mixed together.
  ari / nmi      cluster the cells with no labels at all, then compare the clusters to the true
                 cell types. This is the zero-shot question: does structure emerge unsupervised?
  pr             participation ratio -- roughly how many directions the vector actually uses. Not
                 a score. It is context: a 512-wide vector using 2 directions is a warning sign.

WHY THE BASELINES ARE NOT OPTIONAL. log1p + PCA has been standard since 2015, runs in seconds on a
CPU, and is often competitive. Reporting foundation-model numbers without it tells the reader
nothing about whether pretraining bought anything. Both baselines are run on exactly the same cells.

TRAINING CONTAMINATION. These benchmarks are public and old. Geneformer trained on Genecorpus-30M,
scGPT on the May-2023 CELLxGENE census, ours on the Nov-2025 census. All three have most likely
seen these cells. That cannot be fixed by choosing a different public dataset. It means the numbers
measure representation quality on familiar cells, not generalisation to new ones -- and it does not
favour any one model, since all three are contaminated the same way.
"""
import argparse, json, os, sys, time, traceback
import numpy as np
import scipy.sparse as sp

sys.path.insert(0, "/workspace")
sys.path.insert(0, "/workspace/ours")

CELLTYPE_COLS = ["final_annotation", "celltype", "cell_type", "CellType", "cell_ontology_class"]
BATCH_COLS = ["batch", "tech", "study", "donor", "sample", "dataset"]


def log(*a):
    print(*a, flush=True)


def load(path, n_cells, seed=0):
    """Load one benchmark file: raw counts, a cell-type label, and a batch label."""
    import anndata as ad
    a = ad.read_h5ad(path)
    ct = next((c for c in CELLTYPE_COLS if c in a.obs), None)
    bt = next((c for c in BATCH_COLS if c in a.obs), None)
    assert ct and bt, "no cell-type/batch column in %s: %s" % (path, list(a.obs.columns))

    # Raw counts, not someone else's normalisation. Geneformer's ranking needs true counts, and
    # feeding a pre-scaled matrix would put all three models on an input none of them expects.
    src = None
    if "counts" in a.layers:
        X, src = a.layers["counts"], "layers['counts']"
    elif a.raw is not None:
        X, src = a.raw[:, a.var_names].X, "raw"
    else:
        X, src = a.X, "X"
    X = sp.csr_matrix(X)
    frac_int = float(np.mean(np.isclose(X.data[:5000], np.round(X.data[:5000]))))
    log("  counts from %s  integer-valued: %.0f%%  max %.1f" % (src, 100 * frac_int, X.data.max()))
    if frac_int < 0.99:
        log("  !! WARNING: these are not raw counts; Geneformer's ranking will be distorted")

    y = a.obs[ct].astype(str).values
    b = a.obs[bt].astype(str).values
    keep = ~np.isin(y, ["nan", "None", "", "unknown", "Unknown"])
    X, y, b = X[keep], y[keep], b[keep]

    if n_cells and X.shape[0] > n_cells:              # stratify by batch so none disappears
        rng = np.random.default_rng(seed)
        idx = []
        for u in np.unique(b):
            w = np.where(b == u)[0]
            take = max(1, int(round(n_cells * len(w) / len(b))))
            idx.append(rng.choice(w, min(take, len(w)), replace=False))
        idx = np.sort(np.concatenate(idx))
        X, y, b = X[idx], y[idx], b[idx]

    var = np.array([str(v) for v in a.var_names])
    log("  %s: %d cells x %d genes | cell type '%s' (%d) | batch '%s' (%d)"
        % (os.path.basename(path), X.shape[0], X.shape[1], ct, len(np.unique(y)),
           bt, len(np.unique(b))))
    del a
    return X, y, b, var


# ------------------------------------------------------------------ scores

def probe_heldout_batch(Z, y, b, max_folds=6, seed=0):
    """Leave-one-batch-out linear probe. Testing on unseen batches is the whole point: a model
    that memorised batch-specific quirks scores well within a batch and fails across them."""
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler
    from sklearn.metrics import f1_score
    ub, cnt = np.unique(b, return_counts=True)
    order = ub[np.argsort(-cnt)][:max_folds]
    accs, f1s, majs = [], [], []
    for held in order:
        te = b == held; tr = ~te
        if te.sum() < 30 or tr.sum() < 100:
            continue
        common = np.intersect1d(np.unique(y[tr]), np.unique(y[te]))
        if len(common) < 2:
            continue
        m = np.isin(y, common)
        tr2, te2 = tr & m, te & m
        sc = StandardScaler().fit(Z[tr2])
        A, B = sc.transform(Z[tr2]), sc.transform(Z[te2])
        clf = LogisticRegression(max_iter=3000, C=0.1, n_jobs=-1).fit(A, y[tr2])
        p = clf.predict(B)
        accs.append(float((p == y[te2]).mean()))
        f1s.append(float(f1_score(y[te2], p, average="macro")))
        vals, c = np.unique(y[te2], return_counts=True)
        majs.append(float(c.max() / c.sum()))
    if not accs:
        return None
    return dict(acc=float(np.mean(accs)), acc_sd=float(np.std(accs)),
                f1=float(np.mean(f1s)), majority=float(np.mean(majs)), folds=len(accs))


def probe_batch(Z, b, seed=0):
    """How recoverable is the batch? Random split -- we want to know if the information is there
    at all, not whether it generalises."""
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler
    rng = np.random.default_rng(seed)
    te = rng.random(len(b)) < 0.3; tr = ~te
    common = np.intersect1d(np.unique(b[tr]), np.unique(b[te]))
    m = np.isin(b, common)
    tr, te = tr & m, te & m
    if len(common) < 2 or tr.sum() < 100:
        return None
    sc = StandardScaler().fit(Z[tr])
    clf = LogisticRegression(max_iter=3000, C=0.1, n_jobs=-1).fit(sc.transform(Z[tr]), b[tr])
    acc = float(clf.score(sc.transform(Z[te]), b[te]))
    vals, c = np.unique(b[te], return_counts=True)
    return dict(acc=acc, majority=float(c.max() / c.sum()), n_batches=int(len(common)))


def knn_purity(Z, y, k=15):
    from sklearn.neighbors import NearestNeighbors
    nn = NearestNeighbors(n_neighbors=k + 1).fit(Z)
    _, ind = nn.kneighbors(Z)
    lab = np.asarray(y)
    return float((lab[ind[:, 1:]] == lab[:, None]).mean())


def silhouettes(Z, y, b, seed=0, cap=8000):
    from sklearn.metrics import silhouette_samples
    rng = np.random.default_rng(seed)
    idx = rng.choice(len(Z), min(cap, len(Z)), replace=False)
    Zs, ys, bs = Z[idx], np.asarray(y)[idx], np.asarray(b)[idx]
    out = {}
    if len(np.unique(ys)) > 1:
        out["asw_celltype"] = float((silhouette_samples(Zs, ys).mean() + 1) / 2)
    # batch silhouette: per cell type, a batch that forms its own cluster is bad
    if len(np.unique(bs)) > 1:
        vals = []
        for u in np.unique(ys):
            m = ys == u
            if m.sum() < 20 or len(np.unique(bs[m])) < 2:
                continue
            s = silhouette_samples(Zs[m], bs[m])
            vals.append(np.mean(1 - np.abs(s)))
        if vals:
            out["asw_batch"] = float(np.mean(vals))
    return out


def cluster_scores(Z, y, seed=0):
    """No labels used to build the clusters. This is the zero-shot question."""
    from sklearn.cluster import KMeans
    from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score
    k = len(np.unique(y))
    lab = KMeans(n_clusters=k, n_init=10, random_state=seed).fit_predict(Z)
    return dict(ari=float(adjusted_rand_score(y, lab)), nmi=float(normalized_mutual_info_score(y, lab)))


def participation_ratio(Z):
    Zc = Z - Z.mean(0)
    ev = np.linalg.svd(Zc, compute_uv=False) ** 2
    return float(ev.sum() ** 2 / (ev ** 2).sum())


def score_all(Z, y, b, seed=0):
    from sklearn.decomposition import PCA
    from sklearn.preprocessing import StandardScaler
    # Distances are compared across models with very different widths (50 to 1024). Reducing every
    # embedding to the same 50 dimensions makes the geometry scores comparable; the linear probes
    # still run on the full vector, where extra dimensions can only help.
    n_pc = min(50, Z.shape[1], Z.shape[0] - 1)
    Zg = StandardScaler().fit_transform(PCA(n_components=n_pc, random_state=seed).fit_transform(Z))
    r = dict(dim=int(Z.shape[1]), pr=participation_ratio(Z))
    r["celltype"] = probe_heldout_batch(Z, y, b, seed=seed)
    r["batch"] = probe_batch(Z, b, seed=seed)
    r["knn_purity"] = knn_purity(Zg, y)
    r.update(silhouettes(Zg, y, b, seed=seed))
    r.update(cluster_scores(Zg, y, seed=seed))
    return r


# ------------------------------------------------------------------ main

def build(names):
    """Model specs look like 'ours' (last layer) or 'ours@16' (read from layer 16).

    Reading from a middle layer is not a trick to flatter a model -- for all three transformers the
    last layer is the WORST place to read a cell from, because the last layer's job is predicting
    expression, not describing the cell. The layer is chosen once, on one dataset, and then frozen.
    """
    import embedders as E
    G1 = "/workspace/gen1"
    reg = {"geneformer": E.Geneformer, "scgpt": E.ScGPT, "ours": E.Ours,
           "hvg_pca": E.HVGPCA, "logcpm": E.LogCPM,
           # our own ScratchSCGPT family, all RNA-only
           "gen2_1p13B": lambda: E.Scratch("/workspace/gen2/scratch_bilinear_1p13B.pt", "gen2_1p13B"),
           "gen1_314M":  lambda: E.Scratch(G1 + "/scratch_bilinear_314M.pt", "gen1_314M"),
           "s52M_1M":    lambda: E.Scratch(G1 + "/scratch_bilinear_1M.pt", "s52M_1M"),
           "s52M_3M":    lambda: E.Scratch(G1 + "/scratch_bilinear_3M.pt", "s52M_3M"),
           # the control that decides whether pretraining contributed anything
           "gen1_RANDOM": lambda: E.Scratch(G1 + "/scratch_bilinear_314M.pt",
                                            "gen1_RANDOM", random_init=True),
           # MaxToki: a causal LM over cell sentences, not an encoder -- see the class docstring
           "maxtoki_217M": lambda: E.MaxToki("217M"),
           "maxtoki_1B":   lambda: E.MaxToki("1B"),
           "maxtoki_217M_eos": lambda: E.MaxToki("217M", readout="eos")}
    out = []
    for n in names:
        n, _, spec = n.partition("@")
        M = reg[n]()
        if spec:
            ro = "mean"
            if "/" in spec:
                spec, ro = spec.split("/")
            M.layer = int(spec)
            if n in ("scgpt",) or n.startswith("maxtoki"):
                M.readout = ro
            M.name = "%s_L%s%s" % (M.name, spec, "" if ro == "mean" else "_" + ro)
            M.input_desc += " | read from layer %s" % spec
        out.append(M)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="/workspace/data/pancreas.h5ad")
    ap.add_argument("--models", default="hvg_pca,logcpm,geneformer,scgpt,ours")
    ap.add_argument("--n-cells", type=int, default=12000)
    ap.add_argument("--out", default="/workspace/out/report.json")
    ap.add_argument("--skip-selfcheck", action="store_true")
    args = ap.parse_args()

    t0 = time.time()
    tag = os.path.basename(args.data).replace(".h5ad", "")
    log("=" * 78)
    log("DATASET %s" % tag)
    X, y, b, var = load(args.data, args.n_cells)

    report = {"dataset": tag, "n_cells": int(X.shape[0]), "n_genes": int(X.shape[1]),
              "n_celltypes": int(len(np.unique(y))), "n_batches": int(len(np.unique(b))),
              "models": {}}

    for M in build(args.models.split(",")):
        log("\n--- %s  (%s)" % (M.name, M.input_desc))
        t1 = time.time()
        try:
            if not args.skip_selfcheck:
                # Sample across the whole file, not the first rows. h5ad files are usually stored
                # grouped by batch, so the first 64 cells are one sample from one lab -- scGPT
                # scored 0.132 on lung's first cells and 0.333 on immune's with identical wiring,
                # which is a property of those particular cells, not of the model.
                _r = np.random.default_rng(0).choice(X.shape[0], min(64, X.shape[0]), replace=False)
                sc = M.selfcheck(X[np.sort(_r)], var, log=log)
            else:
                sc = None
            Z = M.embed(X, var, log=log)
            assert np.isfinite(Z).all(), "embedding has NaN/inf"
            r = score_all(Z, y, b)
            r["selfcheck"] = sc
            r["minutes"] = round((time.time() - t1) / 60, 2)
            report["models"][M.name] = r
            c, ba = r["celltype"], r["batch"]
            log("  cell type (held-out batch): %.4f +- %.4f   macro-F1 %.4f   [guessing %.4f]"
                % (c["acc"], c["acc_sd"], c["f1"], c["majority"]))
            log("  batch recoverable (lower) : %.4f   [guessing %.4f]" % (ba["acc"], ba["majority"]))
            log("  kNN purity %.4f | ARI %.4f | NMI %.4f | ASW type %.4f | ASW batch %.4f"
                % (r["knn_purity"], r["ari"], r["nmi"],
                   r.get("asw_celltype", float("nan")), r.get("asw_batch", float("nan"))))
            log("  directions used: %.1f of %d   (%.1f min)" % (r["pr"], r["dim"], r["minutes"]))
            np.save("/workspace/out/emb_%s_%s.npy" % (tag, M.name), Z.astype(np.float32))
        except Exception as e:
            log("  FAILED: %s: %s" % (type(e).__name__, e))
            log(traceback.format_exc()[-1500:])
            report["models"][M.name] = {"error": "%s: %s" % (type(e).__name__, e)}
        finally:
            try:
                import torch; torch.cuda.empty_cache()
            except Exception:
                pass

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    json.dump(report, open(args.out, "w"), indent=1)
    log("\nwrote %s  (%.1f min total)" % (args.out, (time.time() - t0) / 60))
