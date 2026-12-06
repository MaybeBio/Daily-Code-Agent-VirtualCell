"""Train small heads on top of a FROZEN backbone, and check the result is real.

WHAT "FINE-TUNING" MEANS HERE. The backbone never changes. We extract a vector once, freeze it, and
train a small head on top -- a linear probe or a one-hidden-layer MLP. This is what the scGPT and
Geneformer papers do for most of their downstream tasks, and it is the only setting where a
comparison across models is cheap enough to run on many tasks at once.

TWO KINDS OF EXAMPLE. Foundation-model breadth means the model must be useful at more than one
granularity, so both are supported:

  cell-level   one example is one cell, represented by pooling the model's hidden states over the
               genes in that cell. Used for: cell type, disease state, tissue, batch.
  gene-level   one example is one GENE, represented by the model's hidden state AT THAT GENE'S
               POSITION, averaged over many cells where the gene is expressed. This is Geneformer's
               distinctive contribution and it is a genuinely different use of the model -- the
               vector describes a gene's role in context, not a cell.

THREE CONTROLS, AND NONE OF THEM IS OPTIONAL. This project has already had one "the model helps"
result die because these were missing: a frozen pretrained encoder appeared to add accuracy, and
then random weights and label-shuffled weights matched it to within 0.007. The gain was
regularisation from the frozen bottleneck, not knowledge. So every task runs:

  shuffle        same vectors, labels permuted. This is the true chance floor for THIS head, THIS
                 split and THIS class balance -- not 1/n_classes, which is usually wrong.
  random-init    the SAME architecture with random weights, same extraction, same head. If a
                 pretrained model cannot beat its own untrained twin, pretraining bought nothing.
                 This is the single most important number on the page.
  simple         a non-neural baseline built from the raw data: PCA of expression for cells, and
                 expression level plus detection rate for genes. Cheap, and it often wins.

WHY THE GENE-LEVEL BASELINE IS SPECIFICALLY EXPRESSION LEVEL. Gene classification tasks are very
easy to win for the wrong reason. Well-studied genes are highly expressed and highly detected, and
almost every interesting gene label (is it dosage sensitive, is it a network hub) correlates with
how well studied the gene is. A model that has merely learned "this gene is abundant" will score
well. So abundance and detection rate are always run as their own predictor, and a model that does
not clear them has not demonstrated anything.
"""
import json, os, sys, time
import numpy as np
import scipy.sparse as sp
import torch

sys.path.insert(0, "/workspace")
sys.path.insert(0, "/workspace/ours")
DEV = "cuda"


# ------------------------------------------------------------------ gene-level extraction

@torch.no_grad()
def gene_embeddings(M, counts, var_names, max_cells=4000, bs=32, log=print):
    """A gene's vector = its hidden state at its own token position, averaged over cells.

    Done in one pass with a scatter-add: every cell contributes to every gene it expresses, so N
    cells give embeddings for all genes at once rather than one pass per gene. Genes seen in fewer
    than 25 cells are dropped -- an average over a handful of cells is mostly noise.

    Returns (gene_symbols, matrix (n_gene, d), n_cells_seen_per_gene).
    """
    n = min(max_cells, counts.shape[0])
    rng = np.random.default_rng(0)
    rows = np.sort(rng.choice(counts.shape[0], n, replace=False))
    X = counts[rows]

    cols, ids = M.gene_map(var_names)           # dataset column -> model vocab id
    d = None
    # compact index: model vocab id -> position in our accumulator
    uniq = np.unique(ids)
    vid2pos = np.full(int(uniq.max()) + 1, -1, np.int64)
    vid2pos[uniq] = np.arange(len(uniq))
    vid2pos_t = torch.from_numpy(vid2pos).to(DEV)
    sums = None
    cnts = torch.zeros(len(uniq), dtype=torch.float32, device=DEV)

    tok_rng = np.random.default_rng(0)
    for i in range(0, n, bs):
        G, V, mask = M.tokens_for_hidden(X[i:i + bs], cols, ids, tok_rng)
        h = M.hidden(G, V, mask)                # (B, L, d), the chosen layer
        if sums is None:
            d = h.shape[-1]
            sums = torch.zeros(len(uniq), d, dtype=torch.float32, device=DEV)
        flat_g = G.reshape(-1)
        flat_h = h.reshape(-1, d).float()
        keep = mask.reshape(-1) & (flat_g < len(vid2pos_t)) & (flat_g >= 0)
        pos = vid2pos_t[flat_g[keep].clamp(min=0)]
        ok = pos >= 0
        pos, hh = pos[ok], flat_h[keep][ok]
        sums.index_add_(0, pos, hh)
        cnts.index_add_(0, pos, torch.ones(len(pos), device=DEV))

    c = cnts.cpu().numpy()
    Z = (sums / cnts.clamp(min=1).unsqueeze(-1)).cpu().numpy()
    good = c >= 25
    # map accumulator positions back to gene SYMBOLS
    sym = np.empty(len(uniq), dtype=object)
    for col, vid in zip(cols, ids):
        sym[vid2pos[vid]] = var_names[col]
    log("  gene vectors: %d genes seen in >=25 of %d cells (dropped %d)"
        % (good.sum(), n, (~good).sum()))
    return sym[good], Z[good], c[good]


def gene_expression_features(counts, var_names, max_cells=4000):
    """The gene-level baseline: how much is this gene expressed, and in how many cells.

    Deliberately crude. If a foundation-model gene vector cannot beat two numbers per gene, the
    task is measuring gene popularity rather than anything the model learned.
    """
    n = min(max_cells, counts.shape[0])
    rng = np.random.default_rng(0)
    rows = np.sort(rng.choice(counts.shape[0], n, replace=False))
    X = sp.csr_matrix(counts[rows]).astype(np.float32)
    tot = np.asarray(X.sum(1)).ravel(); tot[tot == 0] = 1
    Xn = sp.diags(1e4 / tot) @ X
    Xn.data = np.log1p(Xn.data)
    mean = np.asarray(Xn.mean(0)).ravel()
    det = np.asarray((X > 0).mean(0)).ravel()
    sq = np.asarray(Xn.multiply(Xn).mean(0)).ravel()
    var = np.maximum(sq - mean ** 2, 0)
    F = np.stack([mean, det, np.sqrt(var), np.log1p(np.asarray(X.sum(0)).ravel())], 1)
    return np.asarray(var_names), F


# ------------------------------------------------------------------ heads

def train_head(Ztr, ytr, Zte, yte, kind="linear", seed=0, epochs=300):
    """A linear probe or a one-hidden-layer MLP. Nothing bigger -- the point is to measure the
    representation, not to see how much a large head can rescue a bad one."""
    from sklearn.preprocessing import StandardScaler
    from sklearn.linear_model import LogisticRegression
    from sklearn.neural_network import MLPClassifier
    sc = StandardScaler().fit(Ztr)
    A, B = sc.transform(Ztr), sc.transform(Zte)
    if kind == "linear":
        clf = LogisticRegression(max_iter=3000, C=0.1, random_state=seed)
    else:
        clf = MLPClassifier(hidden_layer_sizes=(256,), max_iter=epochs, random_state=seed,
                            early_stopping=True, n_iter_no_change=15)
    clf.fit(A, ytr)
    return clf.predict(B), (clf.predict_proba(B) if hasattr(clf, "predict_proba") else None), clf


def score(ypred, yprob, ytrue, classes=None):
    from sklearn.metrics import f1_score, roc_auc_score, accuracy_score
    out = {"acc": float(accuracy_score(ytrue, ypred)),
           "macro_f1": float(f1_score(ytrue, ypred, average="macro"))}
    try:
        if yprob is not None and classes is not None:
            if len(classes) == 2:
                pos = list(classes).index(classes[1])
                out["auroc"] = float(roc_auc_score((ytrue == classes[1]).astype(int), yprob[:, pos]))
            else:
                out["auroc"] = float(roc_auc_score(ytrue, yprob, multi_class="ovr",
                                                   average="macro", labels=list(classes)))
    except Exception:
        pass
    vals, c = np.unique(ytrue, return_counts=True)
    out["majority"] = float(c.max() / c.sum())
    return out


def evaluate(Z, y, groups=None, kind="linear", n_folds=5, seed=0, log=print, tag=""):
    """Grouped cross-validation when groups are given, stratified otherwise.

    Groups matter enormously. For cells the group is the donor or batch, so a head cannot win by
    memorising one lab's quirks. For genes there is no batch, so we use stratified folds -- but the
    gene-level confounder (expression level) is handled by the baseline, not by the split.
    """
    from sklearn.model_selection import StratifiedKFold, GroupKFold
    y = np.asarray(y)
    classes = np.unique(y)
    if len(classes) < 2:
        return None
    folds = []
    if groups is not None and len(np.unique(groups)) >= 2:
        g = np.asarray(groups)
        k = min(n_folds, len(np.unique(g)))
        for tr, te in GroupKFold(n_splits=k).split(Z, y, g):
            folds.append((tr, te))
    else:
        k = min(n_folds, int(np.min(np.bincount(np.searchsorted(classes, y)))))
        if k < 2:
            return None
        for tr, te in StratifiedKFold(n_splits=k, shuffle=True, random_state=seed).split(Z, y):
            folds.append((tr, te))
    accs, f1s, aucs, majs = [], [], [], []
    for tr, te in folds:
        if len(np.unique(y[tr])) < 2 or len(np.unique(y[te])) < 1:
            continue
        keep = np.isin(y[te], np.unique(y[tr]))
        if keep.sum() < 5:
            continue
        te = te[keep]
        p, pr, _ = train_head(Z[tr], y[tr], Z[te], y[te], kind=kind, seed=seed)
        s = score(p, pr, y[te], np.unique(y[tr]))
        accs.append(s["acc"]); f1s.append(s["macro_f1"]); majs.append(s["majority"])
        if "auroc" in s:
            aucs.append(s["auroc"])
    if not accs:
        return None
    r = {"acc": float(np.mean(accs)), "acc_sd": float(np.std(accs)),
         "macro_f1": float(np.mean(f1s)), "majority": float(np.mean(majs)),
         "folds": len(accs), "n": int(len(y)), "n_classes": int(len(classes))}
    if aucs:
        r["auroc"] = float(np.mean(aucs)); r["auroc_sd"] = float(np.std(aucs))
    return r


def evaluate_with_controls(Z, y, groups=None, kind="linear", seed=0, log=print):
    """The real number, plus the shuffled-label floor. The random-init control is a different
    BACKBONE, so it is run by the caller and reported alongside."""
    real = evaluate(Z, y, groups, kind, seed=seed, log=log)
    rng = np.random.default_rng(seed)
    ysh = np.asarray(y).copy(); rng.shuffle(ysh)
    shuf = evaluate(Z, ysh, groups, kind, seed=seed, log=log)
    if real and shuf:
        real["shuffled"] = shuf["acc"]
        real["shuffled_auroc"] = shuf.get("auroc")
    return real


def regression_eval(Z, ytrue, groups=None, n_folds=5, seed=0):
    """For tasks where the answer is a number, not a class (e.g. predicting a protein's level)."""
    from sklearn.model_selection import GroupKFold, KFold
    from sklearn.linear_model import Ridge
    from sklearn.preprocessing import StandardScaler
    from scipy.stats import pearsonr
    Y = np.asarray(ytrue, np.float32)
    if Y.ndim == 1:
        Y = Y[:, None]
    splits = (GroupKFold(n_splits=min(n_folds, len(np.unique(groups)))).split(Z, Y[:, 0], groups)
              if groups is not None and len(np.unique(groups)) >= 2
              else KFold(n_splits=n_folds, shuffle=True, random_state=seed).split(Z))
    rs, r2s = [], []
    for tr, te in splits:
        sc = StandardScaler().fit(Z[tr])
        m = Ridge(alpha=10.0).fit(sc.transform(Z[tr]), Y[tr])
        P = m.predict(sc.transform(Z[te]))
        P = P if P.ndim == 2 else P[:, None]
        per = []
        for j in range(Y.shape[1]):
            if np.std(Y[te, j]) < 1e-8 or np.std(P[:, j]) < 1e-8:
                continue
            per.append(pearsonr(Y[te, j], P[:, j])[0])
        if per:
            rs.append(float(np.mean(per)))
        ss_res = ((Y[te] - P) ** 2).sum(); ss_tot = ((Y[te] - Y[tr].mean(0)) ** 2).sum()
        r2s.append(float(1 - ss_res / max(ss_tot, 1e-9)))
    return {"pearson": float(np.mean(rs)) if rs else float("nan"),
            "pearson_sd": float(np.std(rs)) if rs else float("nan"),
            "r2": float(np.mean(r2s)), "folds": len(r2s), "n_targets": int(Y.shape[1])}
