"""
circuit_crispri.py -- does the causal circuit graph predict real perturbation effects?

WHAT IS BEING ASKED. /workspace/out/c2_full_graph.npz holds a feature-to-feature causal graph.
It was built by ablating one sparse-autoencoder feature at a time and measuring how every
downstream feature moved. Each feature also carries a list of the genes it responds to. So an
edge from a source feature that names gene A to a target feature that names gene B is a claim:
knock down A and B will move, in this direction, by about this much.

That claim can be checked. Adamson is a CRISPRi Perturb-seq dataset: real knockdowns, real
measured changes. This script turns the graph into gene-level predictions and scores them.

  directional accuracy   does the predicted sign match the measured sign of the log fold change
  magnitude Spearman     does the predicted size rank the measured size

THE SIGN CONVENTION IS FIXED BEFORE THE RUN, NOT AFTER. In the builder (c2_full.py) the edge
statistic is delta = ablated - clean. So a positive Cohen's d means the target feature went UP
when the source feature was removed. Removing the feature that detects gene A stands in for
knocking A down. A target feature going up stands in for gene B going up. Therefore:

    predicted sign of log fold change of B  =  sign(Cohen's d)

If the real arm lands BELOW the random arm, that is reported as it is. The convention is not
flipped afterwards. Picking the better of two mirror-image conventions is a max-selection and
would inflate the result, exactly the way a max-selection artifact has already cost this project
one retraction.

THE CONTROLS, all of them mandatory.

  random-direction arm   already in the file as is_real = 0. The same 300 source features, the
                         same cells, the same positions -- but the ablated direction is a random
                         vector of EQUAL NORM instead of the feature's own decoder vector. This is
                         the arm that can kill the result.
  matched pairs          the two arms do not cover the same gene pairs, and the random arm has
                         MORE edges. Scoring each on its own coverage would compare two different
                         gene sets. The headline comparison is on the intersection: only pairs
                         both arms predict. Own-coverage numbers are printed too.
  gene-name shuffle      permute which gene list belongs to which target feature, within a layer,
                         among exactly the features the real edges point at. Graph structure and
                         the number of distinct genes are preserved; only gene identity is
                         destroyed. This is the null matched on distinct gene count.
  majority direction     most genes move the same way after a knockdown. Always guessing the more
                         common direction is the honest chance level for a sign test. 0.5 is not.
  split-half ceiling     how well the Adamson data agrees with ITSELF on disjoint halves of the
                         same cells, on the same gene set. Nothing can beat this. Every headline
                         number is also quoted as a fraction of it.
  responsiveness removed some genes move after every knockdown. That is a property of the gene,
                         not of the circuit. The residual analysis subtracts, for each
                         perturbation, the average log fold change of that gene across all OTHER
                         perturbations, and rescores. A signal that dies here is annotation of
                         gene responsiveness, not a causal circuit.

BOOTSTRAP. Always over PERTURBED GENES, never over gene pairs. Pairs from one knockdown are not
independent. Two guides against the same gene are one cluster.

THE PAPER THIS REPLICATES got 56.4% directional accuracy -- barely above chance -- and Spearman
0.038 on magnitude, and ran no control arm at all.

KILL CRITERION. If the real arm does not beat the random arm outside the bootstrap interval over
perturbed genes, the graph carries no gene-level information.

The model itself is not loaded. It is not needed: the graph file already carries the gene names.
"""
import argparse, json, os, sys, time
import numpy as np
import torch
from scipy import sparse as sp
from scipy.stats import spearmanr, rankdata

torch.set_grad_enabled(False)          # nothing here is trained; no gradient should ever be built
sys.path.insert(0, "/workspace")

EPS = 1e-12


def log(*a):
    print(*a, flush=True)


# --------------------------------------------------------------------------- self tests
# Rule of this project: if a number is produced by an identity or by ranking machinery, prove the
# machinery first. EVERYTHING BELOW IS VOID IF THESE RELATIVE ERRORS ARE NOT ABOUT 1e-12.

def _slow_aggregate(edges, vals, src_lists, tgt_lists, n_src, n_tgt):
    """The plain, obviously-correct version of the weighted average. Slow on purpose."""
    num = np.zeros((n_src, n_tgt), dtype=np.float64)
    den = np.zeros((n_src, n_tgt), dtype=np.float64)
    for e in range(edges.shape[0]):
        sl, sf, tl, tf = int(edges[e, 0]), int(edges[e, 1]), int(edges[e, 2]), int(edges[e, 3])
        d, c = float(vals[e, 0]), float(vals[e, 1])
        si, sw = src_lists.get((sl, sf), (np.array([], int), np.array([])))
        ti, tw = tgt_lists.get((tl, tf), (np.array([], int), np.array([])))
        for a, wa in zip(si, sw):
            for b, wb in zip(ti, tw):
                num[a, b] += wa * wb * c * d
                den[a, b] += wa * wb * c
    return num, den


def aggregate(edges, vals, src_lists, tgt_lists, n_src, n_tgt):
    """pred[A,B] = weighted mean of Cohen's d over every edge that says A moves B.

    Weight of one edge for one pair = (share of gene A in the source feature's gene list) times
    (share of gene B in the target feature's list) times the edge's sign consistency.
    """
    num = np.zeros((n_src, n_tgt), dtype=np.float64)
    den = np.zeros((n_src, n_tgt), dtype=np.float64)
    if edges.shape[0] == 0:
        return num, den
    key = edges[:, 0].astype(np.int64) * 1000000 + edges[:, 1].astype(np.int64)
    order = np.argsort(key, kind="stable")
    key_s = key[order]
    bounds = np.flatnonzero(np.r_[True, key_s[1:] != key_s[:-1], True])
    for b0, b1 in zip(bounds[:-1], bounds[1:]):
        rows = order[b0:b1]
        sl, sf = int(edges[rows[0], 0]), int(edges[rows[0], 1])
        got = src_lists.get((sl, sf))
        if got is None or got[0].size == 0:
            continue
        si, sw = got
        tl = edges[rows, 2]
        tf = edges[rows, 3]
        idx_parts, w_parts, lens = [], [], np.empty(rows.size, dtype=np.int64)
        for j in range(rows.size):
            g = tgt_lists.get((int(tl[j]), int(tf[j])))
            if g is None or g[0].size == 0:
                lens[j] = 0
                continue
            lens[j] = g[0].size
            idx_parts.append(g[0])
            w_parts.append(g[1])
        if not idx_parts:
            continue
        cat_idx = np.concatenate(idx_parts)
        cat_w = np.concatenate(w_parts)
        dd = np.repeat(vals[rows, 0].astype(np.float64), lens)
        cc = np.repeat(vals[rows, 1].astype(np.float64), lens)
        n_acc = np.bincount(cat_idx, weights=cat_w * cc * dd, minlength=n_tgt)
        d_acc = np.bincount(cat_idx, weights=cat_w * cc, minlength=n_tgt)
        num[si] += sw[:, None] * n_acc[None, :]
        den[si] += sw[:, None] * d_acc[None, :]
    return num, den


def self_tests():
    rng = np.random.default_rng(0)
    ok = True

    # 1. the fast aggregation must equal the slow one, in double precision
    n_src, n_tgt = 7, 11
    src_lists, tgt_lists = {}, {}
    for f in range(5):
        k = rng.integers(1, 4)
        i = rng.choice(n_src, k, replace=False)
        w = rng.random(k); w = w / w.sum()
        src_lists[(1, f)] = (i.astype(np.int64), w.astype(np.float64))
    for L in (2, 4):
        for f in range(6):
            k = rng.integers(1, 5)
            i = rng.choice(n_tgt, k, replace=False)
            w = rng.random(k); w = w / w.sum()
            tgt_lists[(L, f)] = (i.astype(np.int64), w.astype(np.float64))
    ne = 400
    E = np.stack([np.ones(ne, np.int32), rng.integers(0, 5, ne).astype(np.int32),
                  rng.choice([2, 4], ne).astype(np.int32),
                  rng.integers(0, 6, ne).astype(np.int32),
                  np.ones(ne, np.int32)]).T
    V = np.stack([rng.normal(size=ne), rng.uniform(0.7, 1.0, ne)]).T.astype(np.float64)
    n1, d1 = aggregate(E, V, src_lists, tgt_lists, n_src, n_tgt)
    n2, d2 = _slow_aggregate(E, V, src_lists, tgt_lists, n_src, n_tgt)
    e_num = float(np.max(np.abs(n1 - n2)) / max(np.max(np.abs(n2)), EPS))
    e_den = float(np.max(np.abs(d1 - d2)) / max(np.max(np.abs(d2)), EPS))
    log("  aggregation, fast vs slow      numerator rel err %.2e   denominator rel err %.2e"
        % (e_num, e_den))
    ok &= (e_num < 1e-10) and (e_den < 1e-10)

    # 2. Spearman must use AVERAGE ranks. argsort-of-argsort once turned a 9-valued score from
    #    0.507 into 0.946 in this project, so the tie case is tested on purpose.
    a = np.array([1., 1., 1., 2., 2., 3., 3., 3., 3.])
    b = np.array([5., 5., 1., 2., 9., 3., 3., 7., 0.])
    r1 = float(spearmanr(a, b).correlation)
    ra, rb = rankdata(a), rankdata(b)
    r2 = float(np.corrcoef(ra, rb)[0, 1])
    e_sp = abs(r1 - r2) / max(abs(r2), EPS)
    log("  Spearman on heavily tied data  scipy %.6f   average-rank Pearson %.6f   rel err %.2e"
        % (r1, r2, e_sp))
    ok &= e_sp < 1e-10

    # 3. the log fold change routine on a matrix whose answer is known by hand
    X = sp.csr_matrix(np.array([[10., 0., 90.], [20., 0., 80.]]))
    got = logcpm_mean(X, np.array([0, 1]), scale=100.0)
    want = np.log1p(np.array([[10., 0., 90.], [20., 0., 80.]])).mean(0)
    e_lf = float(np.max(np.abs(got - want)) / max(np.max(np.abs(want)), EPS))
    log("  per-cell normalise then log1p  rel err %.2e" % e_lf)
    ok &= e_lf < 1e-10

    log("  ALL DOWNSTREAM NUMBERS ARE VOID IF ANY RELATIVE ERROR ABOVE IS NOT ABOUT 1e-12.")
    return bool(ok)


# --------------------------------------------------------------------------- data helpers

def logcpm_mean(X, rows, scale=1e4, already_log=False):
    """Mean of log1p(counts scaled to a fixed depth) over the given cells."""
    if rows.size == 0:
        return None
    sub = X[rows]
    if already_log:
        return np.asarray(sub.mean(0)).ravel()
    tot = np.asarray(sub.sum(1)).ravel()
    tot[tot <= 0] = 1.0
    sub = sp.diags(scale / tot) @ sub
    sub = sub.tocsr()
    sub.data = np.log1p(sub.data)
    return np.asarray(sub.mean(0)).ravel()


def parse_lists(arr, sym2idx, top_k=0):
    """feature id -> (gene index array, weight array). Weight = share of the top-position list."""
    out = {}
    for f in range(len(arr)):
        s = arr[f]
        if not isinstance(s, str) or not s:
            continue
        parts = [p.strip().upper() for p in s.split("|") if p.strip()]
        if not parts:
            continue
        syms, cnts = np.unique(np.array(parts), return_counts=True)
        if top_k and len(syms) > top_k:
            keep = np.argsort(-cnts)[:top_k]
            syms, cnts = syms[keep], cnts[keep]
        w = cnts.astype(np.float64) / float(len(parts))
        idx, ww = [], []
        for s_, w_ in zip(syms, w):
            j = sym2idx.get(s_)
            if j is not None:
                idx.append(j); ww.append(w_)
        if idx:
            out[f] = (np.asarray(idx, dtype=np.int64), np.asarray(ww, dtype=np.float64))
    return out


# --------------------------------------------------------------------------- scoring

def score_arm(pred, cover, meas, base_valid, self_col, min_genes):
    """Per-perturbation scores. Returns a dict of arrays, one entry per perturbation kept."""
    n_p = pred.shape[0]
    acc, rho_mag, rho_sgn, maj, ngen, keep = [], [], [], [], [], []
    for r in range(n_p):
        ok = cover[r] & base_valid[r]
        if self_col[r] >= 0:
            ok = ok.copy()
            ok[self_col[r]] = False            # never score a gene against itself
        if ok.sum() < min_genes:
            continue
        p, m = pred[r][ok], meas[r][ok]
        acc.append(float((np.sign(p) == np.sign(m)).mean()))
        rm = spearmanr(np.abs(p), np.abs(m)).correlation
        rs = spearmanr(p, m).correlation
        rho_mag.append(0.0 if not np.isfinite(rm) else float(rm))
        rho_sgn.append(0.0 if not np.isfinite(rs) else float(rs))
        f_neg = float((m < 0).mean())
        maj.append(max(f_neg, 1.0 - f_neg))
        ngen.append(int(ok.sum()))
        keep.append(r)
    return {"acc": np.array(acc), "rho_mag": np.array(rho_mag), "rho_sgn": np.array(rho_sgn),
            "majority": np.array(maj), "n_genes": np.array(ngen), "rows": np.array(keep, int)}


def boot_mean(x, clusters, n_boot, rng):
    """Cluster bootstrap over perturbed genes. x and clusters are aligned per perturbation."""
    if len(x) == 0:
        return float("nan"), [float("nan"), float("nan")]
    uq = np.unique(clusters)
    pos = {k: np.where(clusters == k)[0] for k in uq}
    out = np.empty(n_boot)
    for b in range(n_boot):
        pick = rng.choice(uq, len(uq), replace=True)
        idx = np.concatenate([pos[k] for k in pick])
        out[b] = x[idx].mean()
    return float(np.mean(x)), [float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))]


def paired_delta(xa, xb, clusters, n_boot, rng):
    """Bootstrap the real-minus-control difference, paired inside each perturbation."""
    d = xa - xb
    m, ci = boot_mean(d, clusters, n_boot, rng)
    return {"delta": m, "ci": ci, "beats": bool(ci[0] > 0.0)}


# --------------------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--graph", default="/workspace/out/c2_full_graph.npz")
    ap.add_argument("--adamson", default="/workspace/data/adamson.h5ad")
    ap.add_argument("--out", default="/workspace/out/circuit_crispri.json")
    ap.add_argument("--min-cells", type=int, default=30)
    ap.add_argument("--min-genes", type=int, default=30, help="scored genes needed per knockdown")
    ap.add_argument("--min-detect", type=float, default=0.01, help="min fraction of cells with a count")
    ap.add_argument("--top-genes", type=int, default=0, help="cap genes per feature, 0 = all")
    ap.add_argument("--n-boot", type=int, default=2000)
    ap.add_argument("--n-shuffle", type=int, default=3)
    ap.add_argument("--strong-d", type=float, default=2.0, help="edge cut for the sensitivity row")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    t0 = time.time()
    rng = np.random.default_rng(args.seed)
    rep = {"config": vars(args), "paper_reference": {"directional_accuracy": 0.564,
                                                     "magnitude_spearman": 0.038,
                                                     "control_arm": "none"}}

    log("=" * 100)
    log("CIRCUIT vs CRISPRi -- does the feature-to-feature causal graph predict real knockdowns?")
    log("=" * 100)

    log("\nSTEP 0  self tests")
    rep["self_tests_passed"] = self_tests()
    if not rep["self_tests_passed"]:
        log("  SELF TESTS FAILED. Stopping. Nothing below would mean anything.")
        os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
        with open(args.out, "w") as fh:
            json.dump(rep, fh, indent=2)
        log("wrote %s" % args.out)
        return

    # ---------------------------------------------------------------- the graph
    log("\nSTEP 1  read the causal graph")
    Z = np.load(args.graph, allow_pickle=True)
    edges = Z["edges"].astype(np.int32)
    vals = Z["vals"].astype(np.float64)
    is_real = edges[:, 4] == 1
    src_layers = sorted(set(edges[:, 0].tolist()))
    tgt_layers = sorted(set(edges[:, 2].tolist()))
    log("  %d edges total: %d real, %d random-direction control"
        % (len(edges), int(is_real.sum()), int((~is_real).sum())))
    log("  source layers %s   target layers %s" % (src_layers, tgt_layers))
    if (~is_real).sum() > is_real.sum():
        log("  the control arm has MORE edges than the real arm. An equal-norm random direction")
        log("  moves the network at least as much as a real feature does. First warning sign.")
    else:
        log("  the real arm has %.2fx as many edges as the random-direction control."
            % (is_real.sum() / max((~is_real).sum(), 1)))
        log("  A ratio near 1 means random directions disturb the network almost as much.")
    rep["graph"] = {"n_edges": int(len(edges)), "n_real": int(is_real.sum()),
                    "n_random": int((~is_real).sum()),
                    "src_layers": [int(x) for x in src_layers],
                    "tgt_layers": [int(x) for x in tgt_layers]}

    gene_arr = {int(k[7:]): Z[k] for k in Z.keys() if k.startswith("genes_L")}
    src_keys = sorted(set(map(tuple, edges[:, [0, 1]].tolist())))
    src_gene_universe = set()
    for (L, f) in src_keys:
        s = gene_arr.get(L, np.array([], dtype=object))
        if f < len(s) and isinstance(s[f], str) and s[f]:
            src_gene_universe.update(p.strip().upper() for p in s[f].split("|") if p.strip())
    tgt_gene_universe = set()
    for L in tgt_layers:
        for s in gene_arr.get(int(L), np.array([], dtype=object)):
            if isinstance(s, str) and s:
                tgt_gene_universe.update(p.strip().upper() for p in s.split("|") if p.strip())
    log("  the 300 ablated source features name %d distinct genes" % len(src_gene_universe))
    log("  the target features name %d distinct genes" % len(tgt_gene_universe))

    # ---------------------------------------------------------------- Adamson
    log("\nSTEP 2  read Adamson CRISPRi")
    import anndata as ad
    A = ad.read_h5ad(args.adamson)
    pcol = next((c for c in ("perturbation", "condition", "gene", "guide_id", "gene_target")
                 if c in A.obs), None)
    if pcol is None:
        raise SystemExit("no perturbation column in %s: %s" % (args.adamson, list(A.obs.columns)))
    lab = A.obs[pcol].astype(str).values
    low = np.char.lower(lab.astype(str))
    ctrl_mask = ((np.char.find(low, "(mod)") >= 0) | (np.char.find(low, "gal4") >= 0) |
                 (np.char.find(low, "non-targeting") >= 0) | (np.char.find(low, "nontargeting") >= 0) |
                 np.isin(low, ["control", "ctrl", "ntc", "none", "unperturbed"]))
    if "counts" in A.layers:
        X, src_name = A.layers["counts"], "layers['counts']"
    elif A.raw is not None:
        X, src_name = A.raw[:, A.var_names].X, "raw"
    else:
        X, src_name = A.X, "X"
    X = sp.csr_matrix(X)
    frac_int = float(np.mean(np.isclose(X.data[:5000], np.round(X.data[:5000]))))
    already_log = frac_int < 0.99
    log("  matrix from %s  integer-valued %.0f%%  max %.1f  ->  %s"
        % (src_name, 100 * frac_int, X.data.max(),
           "already normalised, used as is" if already_log else "raw counts, depth-scaled + log1p"))
    # The graph names genes by symbol. If this file indexes by Ensembl id, find a symbol column,
    # otherwise nothing would ever match and the run would look like a clean negative.
    sym = np.array([str(v).upper() for v in A.var_names])
    if float(np.mean(np.char.startswith(sym, "ENSG"))) > 0.5:
        alt = next((c for c in ("gene_name", "gene_symbols", "gene_symbol", "symbol",
                                "gene_short_name", "feature_name") if c in A.var), None)
        if alt is None:
            raise SystemExit("var_names are Ensembl ids and no gene-symbol column exists in .var")
        sym = np.array([str(v).upper() for v in A.var[alt].values])
        log("  var_names are Ensembl ids; using the symbol column '%s' instead" % alt)
    log("  %d cells x %d genes   perturbation column '%s'   %d control cells"
        % (X.shape[0], X.shape[1], pcol, int(ctrl_mask.sum())))
    if ctrl_mask.sum() < 50:
        raise SystemExit("too few control cells (%d) -- check the label rule" % ctrl_mask.sum())

    # gene detection filter: a gene never seen cannot have a meaningful fold change sign
    det = np.asarray((X > 0).sum(0)).ravel() / float(X.shape[0])
    detected = det >= args.min_detect
    log("  %d of %d genes pass the detection filter (seen in >= %.0f%% of cells)"
        % (int(detected.sum()), len(sym), 100 * args.min_detect))

    # which perturbations can be scored at all
    perts = []
    for p in sorted(set(lab[~ctrl_mask])):
        if "+" in p:                        # combinations are a different question
            continue
        rows = np.where(lab == p)[0]
        if len(rows) < args.min_cells:
            continue
        g = p.split("_")[0].split("-")[0].upper()
        if g not in src_gene_universe:
            continue
        perts.append((p, g, rows))
    n_avail = len(set(x.split("_")[0].split("-")[0].upper() for x in set(lab[~ctrl_mask])))
    log("  %d distinct perturbed genes in the file" % n_avail)
    log("  %d perturbations survive: single gene, >= %d cells, and named by a source feature"
        % (len(perts), args.min_cells))
    rep["coverage"] = {"perturbed_genes_in_file": int(n_avail),
                       "perturbations_scored": int(len(perts)),
                       "perturbed_genes_scored": int(len(set(g for _, g, _ in perts)))}
    if len(perts) < 3:
        log("\n  NOT ENOUGH OVERLAP. The genes the ablated features name barely intersect the")
        log("  genes Adamson knocks down. This test cannot be run on this pair of files.")
        rep["verdict"] = "cannot run: too few perturbations overlap the graph's source genes"
        os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
        with open(args.out, "w") as fh:
            json.dump(rep, fh, indent=2)
        log("wrote %s" % args.out)
        return

    # ---------------------------------------------------------------- index spaces
    src_genes = sorted(set(g for _, g, _ in perts))
    tgt_genes = sorted(tgt_gene_universe)
    s2i = {g: i for i, g in enumerate(src_genes)}
    t2i = {g: i for i, g in enumerate(tgt_genes)}
    n_src, n_tgt = len(src_genes), len(tgt_genes)
    sym2col = {}
    for c, s_ in enumerate(sym):
        sym2col.setdefault(s_, c)
    tgt_col = np.array([sym2col.get(g, -1) for g in tgt_genes], dtype=np.int64)
    log("  %d of %d graph target genes are measured in Adamson"
        % (int((tgt_col >= 0).sum()), n_tgt))

    src_lists = {}
    for (L, f) in src_keys:
        s = gene_arr.get(int(L))
        if s is None or f >= len(s):
            continue
        d = parse_lists(np.array([s[f]], dtype=object), s2i, args.top_genes)
        if 0 in d:
            src_lists[(int(L), int(f))] = d[0]
    tgt_lists = {}
    for L in tgt_layers:
        d = parse_lists(gene_arr[int(L)], t2i, args.top_genes)
        for f, v in d.items():
            tgt_lists[(int(L), int(f))] = v
    log("  %d of %d source features name at least one perturbed gene"
        % (len(src_lists), len(src_keys)))

    # ---------------------------------------------------------------- measured fold changes
    log("\nSTEP 3  measured log fold changes")
    ctrl_rows = np.where(ctrl_mask)[0]
    ctrl_mean_full = logcpm_mean(X, ctrl_rows, already_log=already_log)
    meas = np.full((len(perts), n_tgt), np.nan)
    base_valid = np.zeros((len(perts), n_tgt), bool)
    self_col = np.full(len(perts), -1, dtype=np.int64)
    have = tgt_col >= 0
    for r, (p, g, rows) in enumerate(perts):
        mu = logcpm_mean(X, rows, already_log=already_log)
        lfc = np.full(n_tgt, np.nan)
        lfc[have] = mu[tgt_col[have]] - ctrl_mean_full[tgt_col[have]]
        meas[r] = lfc
        ok = have.copy()
        ok[have] &= detected[tgt_col[have]]
        ok &= np.isfinite(lfc) & (np.abs(lfc) > 1e-9)
        base_valid[r] = ok
        j = t2i.get(g)
        if j is not None:
            self_col[r] = j
    log("  %d knockdowns scored, median %d genes each with a usable measured change"
        % (len(perts), int(np.median(base_valid.sum(1)))))
    frac_down = float(np.nanmean([(meas[r][base_valid[r]] < 0).mean() for r in range(len(perts))]))
    log("  after a knockdown %.1f%% of measured genes go DOWN on average" % (100 * frac_down))
    log("  so always guessing 'down' already scores about %.1f%%. That is the real chance level."
        % (100 * max(frac_down, 1 - frac_down)))

    # ---------------------------------------------------------------- build the three arms
    log("\nSTEP 4  turn the graph into gene-to-gene predictions")

    def rows_for(sel_edges, sel_vals, tl):
        num, den = aggregate(sel_edges, sel_vals, src_lists, tl, n_src, n_tgt)
        P = np.zeros((len(perts), n_tgt))
        C = np.zeros((len(perts), n_tgt), bool)
        for r, (p, g, _) in enumerate(perts):
            i = s2i[g]
            d = den[i]
            c = d > 1e-9
            P[r][c] = num[i][c] / d[c]
            C[r] = c & (np.abs(P[r]) > 1e-12)
        return P, C

    E_real, V_real = edges[is_real], vals[is_real]
    E_rand, V_rand = edges[~is_real], vals[~is_real]
    P_real, C_real = rows_for(E_real, V_real, tgt_lists)
    P_rand, C_rand = rows_for(E_rand, V_rand, tgt_lists)
    log("  real arm   covers a median of %d target genes per knockdown" % int(np.median(C_real.sum(1))))
    log("  random arm covers a median of %d target genes per knockdown" % int(np.median(C_rand.sum(1))))
    matched = C_real & C_rand
    log("  both arms  cover a median of %d target genes per knockdown -- the matched set"
        % int(np.median(matched.sum(1))))
    pred_down_real = float(np.nanmean([(P_real[r][matched[r]] < 0).mean()
                                       for r in range(len(perts)) if matched[r].sum() > 0]))
    log("  the real arm predicts DOWN for %.1f%% of matched pairs (measured: %.1f%% down)"
        % (100 * pred_down_real, 100 * frac_down))

    # ---------------------------------------------------------------- split-half ceiling
    log("\nSTEP 5  split-half ceiling of the Adamson data itself")
    rng_c = np.random.default_rng(args.seed + 1)
    cr = ctrl_rows.copy(); rng_c.shuffle(cr)
    c1, c2 = cr[:len(cr) // 2], cr[len(cr) // 2:]
    cm1 = logcpm_mean(X, c1, already_log=already_log)
    cm2 = logcpm_mean(X, c2, already_log=already_log)
    half1 = np.full((len(perts), n_tgt), np.nan)
    half2 = np.full((len(perts), n_tgt), np.nan)
    for r, (p, g, rows) in enumerate(perts):
        rr = rows.copy(); rng_c.shuffle(rr)
        h1, h2 = rr[:len(rr) // 2], rr[len(rr) // 2:]
        if len(h1) < 5 or len(h2) < 5:
            continue
        m1 = logcpm_mean(X, h1, already_log=already_log)
        m2 = logcpm_mean(X, h2, already_log=already_log)
        half1[r][have] = m1[tgt_col[have]] - cm1[tgt_col[have]]
        half2[r][have] = m2[tgt_col[have]] - cm2[tgt_col[have]]

    def ceiling(mask):
        accs, rhos = [], []
        for r in range(len(perts)):
            ok = mask[r] & np.isfinite(half1[r]) & np.isfinite(half2[r])
            ok &= (np.abs(half1[r]) > 1e-9) & (np.abs(half2[r]) > 1e-9)
            if self_col[r] >= 0:
                ok = ok.copy(); ok[self_col[r]] = False
            if ok.sum() < args.min_genes:
                continue
            accs.append(float((np.sign(half1[r][ok]) == np.sign(half2[r][ok])).mean()))
            rr = spearmanr(np.abs(half1[r][ok]), np.abs(half2[r][ok])).correlation
            rhos.append(0.0 if not np.isfinite(rr) else float(rr))
        return (float(np.mean(accs)) if accs else float("nan"),
                float(np.mean(rhos)) if rhos else float("nan"), len(accs))

    ceil_acc, ceil_rho, n_ceil = ceiling(matched)
    log("  on the matched gene set, two disjoint halves of the SAME cells agree on:")
    log("    direction  %.4f   (this is the ceiling for sign accuracy)" % ceil_acc)
    log("    magnitude  %.4f   (this is the ceiling for the magnitude Spearman)" % ceil_rho)
    log("  measured over %d knockdowns. Nothing can score above these." % n_ceil)
    rep["ceiling"] = {"direction": ceil_acc, "magnitude_spearman": ceil_rho,
                      "n_perturbations": int(n_ceil)}

    # ---------------------------------------------------------------- score
    log("\nSTEP 6  score the arms")
    s_real_m = score_arm(P_real, matched, meas, base_valid, self_col, args.min_genes)
    s_rand_m = score_arm(P_rand, matched, meas, base_valid, self_col, args.min_genes)
    s_real_o = score_arm(P_real, C_real, meas, base_valid, self_col, args.min_genes)
    s_rand_o = score_arm(P_rand, C_rand, meas, base_valid, self_col, args.min_genes)
    assert np.array_equal(s_real_m["rows"], s_rand_m["rows"]), "matched arms must be paired"
    clus = np.array([perts[r][1] for r in s_real_m["rows"]])

    rb = np.random.default_rng(args.seed + 2)
    def summarise(s, cl):
        a, aci = boot_mean(s["acc"], cl, args.n_boot, rb)
        m, mci = boot_mean(s["rho_mag"], cl, args.n_boot, rb)
        g, gci = boot_mean(s["rho_sgn"], cl, args.n_boot, rb)
        j, _ = boot_mean(s["majority"], cl, args.n_boot, rb)
        return {"n_perturbations": int(len(s["acc"])),
                "median_genes": int(np.median(s["n_genes"])) if len(s["n_genes"]) else 0,
                "direction": a, "direction_ci": aci,
                "magnitude_spearman": m, "magnitude_ci": mci,
                "signed_spearman": g, "signed_ci": gci,
                "majority_direction_baseline": j}

    clus_o_real = np.array([perts[r][1] for r in s_real_o["rows"]])
    clus_o_rand = np.array([perts[r][1] for r in s_rand_o["rows"]])
    R = {"real_matched": summarise(s_real_m, clus),
         "random_matched": summarise(s_rand_m, clus),
         "real_own_coverage": summarise(s_real_o, clus_o_real),
         "random_own_coverage": summarise(s_rand_o, clus_o_rand)}

    # gene-name shuffle: same graph, same degrees, gene identity destroyed
    log("  running the gene-name shuffle null (%d repeat%s)"
        % (args.n_shuffle, "" if args.n_shuffle == 1 else "s"))
    sh_acc, sh_mag, sh_real_acc, sh_real_mag = [], [], [], []
    used_tgt = {}
    for L in tgt_layers:
        used_tgt[int(L)] = np.unique(E_real[E_real[:, 2] == L][:, 3]).tolist()
    for rep_i in range(args.n_shuffle):
        rs = np.random.default_rng(args.seed + 100 + rep_i)
        shuffled = dict(tgt_lists)
        for L, feats in used_tgt.items():
            src_f = list(feats)
            dst_f = list(rs.permutation(src_f))
            for a_, b_ in zip(src_f, dst_f):
                v = tgt_lists.get((L, int(b_)))
                if v is None:
                    shuffled.pop((L, int(a_)), None)
                else:
                    shuffled[(L, int(a_))] = v
        P_sh, C_sh = rows_for(E_real, V_real, shuffled)
        mm = C_real & C_sh
        a_sh = score_arm(P_sh, mm, meas, base_valid, self_col, args.min_genes)
        a_re = score_arm(P_real, mm, meas, base_valid, self_col, args.min_genes)
        if len(a_sh["acc"]) and np.array_equal(a_sh["rows"], a_re["rows"]):
            sh_acc.append(a_sh["acc"]); sh_mag.append(a_sh["rho_mag"])
            sh_real_acc.append(a_re["acc"]); sh_real_mag.append(a_re["rho_mag"])
            sh_rows = a_sh["rows"]
    if sh_acc:
        shuf_acc = np.mean(np.stack(sh_acc), 0)
        shuf_mag = np.mean(np.stack(sh_mag), 0)
        real_vs_shuf_acc = np.mean(np.stack(sh_real_acc), 0)
        real_vs_shuf_mag = np.mean(np.stack(sh_real_mag), 0)
        clus_sh = np.array([perts[r][1] for r in sh_rows])
        R["name_shuffle"] = {"n_perturbations": int(len(shuf_acc)),
                             "direction": float(shuf_acc.mean()),
                             "magnitude_spearman": float(shuf_mag.mean())}
        R["real_vs_name_shuffle"] = {
            "direction": paired_delta(real_vs_shuf_acc, shuf_acc, clus_sh, args.n_boot, rb),
            "magnitude": paired_delta(real_vs_shuf_mag, shuf_mag, clus_sh, args.n_boot, rb)}
    else:
        R["name_shuffle"] = {"error": "no perturbation had enough genes under the shuffle"}
        R["real_vs_name_shuffle"] = None

    # the headline comparison
    R["real_vs_random"] = {
        "direction": paired_delta(s_real_m["acc"], s_rand_m["acc"], clus, args.n_boot, rb),
        "magnitude": paired_delta(s_real_m["rho_mag"], s_rand_m["rho_mag"], clus, args.n_boot, rb)}

    # sensitivity: only strong edges, applied identically to both arms
    keep_r = np.abs(V_real[:, 0]) >= args.strong_d
    keep_n = np.abs(V_rand[:, 0]) >= args.strong_d
    if keep_r.sum() > 100 and keep_n.sum() > 100:
        Pr2, Cr2 = rows_for(E_real[keep_r], V_real[keep_r], tgt_lists)
        Pn2, Cn2 = rows_for(E_rand[keep_n], V_rand[keep_n], tgt_lists)
        m2 = Cr2 & Cn2
        a2 = score_arm(Pr2, m2, meas, base_valid, self_col, args.min_genes)
        b2 = score_arm(Pn2, m2, meas, base_valid, self_col, args.min_genes)
        if len(a2["acc"]) and np.array_equal(a2["rows"], b2["rows"]):
            c2c = np.array([perts[r][1] for r in a2["rows"]])
            R["strong_edges_only"] = {
                "cut": args.strong_d, "n_perturbations": int(len(a2["acc"])),
                "real_direction": float(a2["acc"].mean()),
                "random_direction": float(b2["acc"].mean()),
                "real_magnitude": float(a2["rho_mag"].mean()),
                "random_magnitude": float(b2["rho_mag"].mean()),
                "direction_delta": paired_delta(a2["acc"], b2["acc"], c2c, args.n_boot, rb)}

    # ---------------------------------------------------------------- responsiveness removed
    log("\nSTEP 7  remove gene-intrinsic responsiveness and rescore")
    resid = None
    if len(perts) >= 5:
        filled = np.where(np.isfinite(meas), meas, 0.0)
        cnt = np.isfinite(meas).sum(0).astype(float)
        tot = filled.sum(0)
        loo = np.zeros_like(meas)
        for r in range(len(perts)):
            n_o = np.maximum(cnt - np.isfinite(meas[r]), 1.0)
            loo[r] = (tot - np.where(np.isfinite(meas[r]), meas[r], 0.0)) / n_o
        meas_res = meas - loo
        bv = base_valid & np.isfinite(meas_res) & (np.abs(meas_res) > 1e-9)
        sr = score_arm(P_real, matched, meas_res, bv, self_col, args.min_genes)
        sn = score_arm(P_rand, matched, meas_res, bv, self_col, args.min_genes)
        if len(sr["acc"]) and np.array_equal(sr["rows"], sn["rows"]):
            cl2 = np.array([perts[r][1] for r in sr["rows"]])
            h1r, h2r = half1 - loo, half2 - loo
            accs, rhos = [], []
            for r in range(len(perts)):
                ok = matched[r] & bv[r] & np.isfinite(h1r[r]) & np.isfinite(h2r[r])
                if self_col[r] >= 0:
                    ok = ok.copy(); ok[self_col[r]] = False
                if ok.sum() < args.min_genes:
                    continue
                accs.append(float((np.sign(h1r[r][ok]) == np.sign(h2r[r][ok])).mean()))
                rr = spearmanr(np.abs(h1r[r][ok]), np.abs(h2r[r][ok])).correlation
                rhos.append(0.0 if not np.isfinite(rr) else float(rr))
            resid = {"n_perturbations": int(len(sr["acc"])),
                     "real_direction": float(sr["acc"].mean()),
                     "random_direction": float(sn["acc"].mean()),
                     "real_magnitude": float(sr["rho_mag"].mean()),
                     "random_magnitude": float(sn["rho_mag"].mean()),
                     "majority_baseline": float(sr["majority"].mean()),
                     "ceiling_direction": float(np.mean(accs)) if accs else float("nan"),
                     "ceiling_magnitude": float(np.mean(rhos)) if rhos else float("nan"),
                     "direction_delta": paired_delta(sr["acc"], sn["acc"], cl2, args.n_boot, rb),
                     "magnitude_delta": paired_delta(sr["rho_mag"], sn["rho_mag"], cl2,
                                                     args.n_boot, rb)}
        log("  done")
    else:
        log("  skipped: fewer than 5 perturbations, a leave-one-out average would be meaningless")
    R["responsiveness_removed"] = resid
    rep["results"] = R

    # ---------------------------------------------------------------- tables
    # A fraction of the ceiling only means something when the ceiling itself is real. If two
    # halves of the same cells agree at 50.1% on direction, the data does not reproduce its own
    # signs, and dividing by that headroom produces numbers like "356% of the ceiling".
    ceil_dir_usable = bool(np.isfinite(ceil_acc) and (ceil_acc - 0.5) > 0.02)
    ceil_mag_usable = bool(np.isfinite(ceil_rho) and ceil_rho > 0.02)
    rep["ceiling"]["direction_usable"] = ceil_dir_usable
    rep["ceiling"]["magnitude_usable"] = ceil_mag_usable

    def frac_dir(x):
        return (x - 0.5) / (ceil_acc - 0.5) if ceil_dir_usable else float("nan")

    def frac_mag(x):
        return x / ceil_rho if ceil_mag_usable else float("nan")

    def pct(x):
        return ("%.1f%%" % (100 * x)) if np.isfinite(x) else "no usable ceiling"

    log("\n" + "=" * 100)
    log("TABLE 1  matched gene pairs -- only pairs BOTH arms predict")
    log("=" * 100)
    log("  %-26s %10s %18s %10s %18s" % ("arm", "direction", "95% CI", "magnitude", "95% CI"))
    for name, key in (("real feature ablation", "real_matched"),
                      ("random direction (control)", "random_matched")):
        d = R[key]
        log("  %-26s %10.4f  [%.4f,%.4f] %10.4f  [%.4f,%.4f]"
            % (name, d["direction"], d["direction_ci"][0], d["direction_ci"][1],
               d["magnitude_spearman"], d["magnitude_ci"][0], d["magnitude_ci"][1]))
    if isinstance(R.get("name_shuffle"), dict) and "direction" in R["name_shuffle"]:
        log("  %-26s %10.4f  %18s %10.4f" % ("gene-name shuffle", R["name_shuffle"]["direction"],
                                             "", R["name_shuffle"]["magnitude_spearman"]))
    log("  %-26s %10.4f  %18s %10s" % ("always guess the common way",
                                       R["real_matched"]["majority_direction_baseline"], "", "-"))
    log("  %-26s %10.4f  %18s %10.4f" % ("split-half ceiling", ceil_acc, "", ceil_rho))
    log("  %-26s %10.4f  %18s %10.4f" % ("the paper being replicated", 0.564, "", 0.038))
    log("")
    log("  scored on %d knockdowns of %d distinct genes, median %d target genes each"
        % (R["real_matched"]["n_perturbations"], len(np.unique(clus)),
           R["real_matched"]["median_genes"]))

    log("\n" + "=" * 100)
    log("TABLE 2  as a fraction of what the data reproduces about itself")
    log("=" * 100)
    log("  %-26s %22s %22s" % ("arm", "direction, % of ceiling", "magnitude, % of ceiling"))
    for name, key in (("real feature ablation", "real_matched"),
                      ("random direction (control)", "random_matched")):
        d = R[key]
        log("  %-26s %22s %22s"
            % (name, pct(frac_dir(d["direction"])), pct(frac_mag(d["magnitude_spearman"]))))
    log("  direction is measured above 0.50. Both fractions are only printed when the ceiling is")
    log("  meaningfully above chance. If it is not, the data cannot reproduce its own answer and")
    log("  no method could score here -- that would be a problem with the ruler, not the model.")
    if not ceil_dir_usable:
        log("  THE DIRECTION CEILING IS AT CHANCE (%.4f). This dataset cannot test direction."
            % ceil_acc)
    if not ceil_mag_usable:
        log("  THE MAGNITUDE CEILING IS AT CHANCE (%.4f). This dataset cannot test magnitude."
            % ceil_rho)

    log("\n" + "=" * 100)
    log("TABLE 3  the comparison that decides it: real minus random, paired per knockdown")
    log("=" * 100)
    hv = R["real_vs_random"]
    log("  %-22s %12s %26s %8s" % ("what", "difference", "95% CI over perturbed genes", "beats?"))
    for k, nm in (("direction", "directional accuracy"), ("magnitude", "magnitude Spearman")):
        d = hv[k]
        log("  %-22s %+12.4f   [%+.4f, %+.4f] %11s"
            % (nm, d["delta"], d["ci"][0], d["ci"][1], "YES" if d["beats"] else "no"))
    if R.get("real_vs_name_shuffle"):
        log("  -- against the gene-name shuffle instead --")
        for k, nm in (("direction", "directional accuracy"), ("magnitude", "magnitude Spearman")):
            d = R["real_vs_name_shuffle"][k]
            log("  %-22s %+12.4f   [%+.4f, %+.4f] %11s"
                % (nm, d["delta"], d["ci"][0], d["ci"][1], "YES" if d["beats"] else "no"))
    if "strong_edges_only" in R:
        s = R["strong_edges_only"]
        log("  -- sensitivity, only edges with |Cohen's d| >= %.1f, same cut on both arms --"
            % s["cut"])
        log("     real %.4f   random %.4f   difference %+.4f  [%+.4f, %+.4f]"
            % (s["real_direction"], s["random_direction"], s["direction_delta"]["delta"],
               s["direction_delta"]["ci"][0], s["direction_delta"]["ci"][1]))

    if resid:
        log("\n" + "=" * 100)
        log("TABLE 4  after removing how responsive each gene is in general")
        log("=" * 100)
        log("  Some genes move after every knockdown. That is the gene's own behaviour, not the")
        log("  circuit. Here each gene's average change across all OTHER knockdowns is subtracted.")
        log("  %-26s %12s %12s" % ("arm", "direction", "magnitude"))
        log("  %-26s %12.4f %12.4f" % ("real feature ablation", resid["real_direction"],
                                       resid["real_magnitude"]))
        log("  %-26s %12.4f %12.4f" % ("random direction", resid["random_direction"],
                                       resid["random_magnitude"]))
        log("  %-26s %12.4f %12s" % ("always guess the common way", resid["majority_baseline"], "-"))
        log("  %-26s %12.4f %12.4f" % ("split-half ceiling", resid["ceiling_direction"],
                                       resid["ceiling_magnitude"]))
        d = resid["direction_delta"]
        log("  real minus random: %+.4f  [%+.4f, %+.4f]  %s"
            % (d["delta"], d["ci"][0], d["ci"][1], "still beats it" if d["beats"] else "no longer beats it"))

    # ---------------------------------------------------------------- verdict
    log("\n" + "=" * 100)
    log("VERDICT")
    log("=" * 100)
    beat_dir = hv["direction"]["beats"]
    beat_mag = hv["magnitude"]["beats"]
    real_acc = R["real_matched"]["direction"]
    maj = R["real_matched"]["majority_direction_baseline"]
    beats_majority = real_acc > maj
    resid_holds = bool(resid and resid["direction_delta"]["beats"])
    passed = bool(beat_dir and beats_majority)
    rep["verdict_flags"] = {"beats_random_direction": beat_dir,
                            "beats_random_magnitude": beat_mag,
                            "beats_majority_guess": bool(beats_majority),
                            "survives_responsiveness_removal": resid_holds,
                            "direction_ceiling_usable": ceil_dir_usable,
                            "magnitude_ceiling_usable": ceil_mag_usable,
                            "passed": passed}
    if not ceil_dir_usable:
        log("  READ NOTHING ELSE FIRST. Two halves of the same Adamson cells agree on direction")
        log("  only %.1f%% of the time. The measurement does not reproduce itself, so no model"
            % (100 * ceil_acc))
        log("  could score here and every number below is about the ruler, not about the graph.")
        log("")
    log("  Directional accuracy from the real circuit graph is %.1f%%. The equal-norm random"
        % (100 * real_acc))
    log("  direction ablation, run on exactly the same cells and the same gene pairs, gets %.1f%%."
        % (100 * R["random_matched"]["direction"]))
    log("  The difference is %+.1f points, 95%% interval [%+.1f, %+.1f] bootstrapping over the"
        % (100 * hv["direction"]["delta"], 100 * hv["direction"]["ci"][0],
           100 * hv["direction"]["ci"][1]))
    log("  %d perturbed genes." % len(np.unique(clus)))
    log("")
    if not beat_dir:
        log("  KILLED. The interval includes zero. Ablating a real feature predicts real")
        log("  knockdowns no better than ablating a random direction of the same size. The")
        log("  gene names on the features carry the appearance of a circuit, not a circuit.")
    elif not beats_majority:
        log("  KILLED ON THE SECOND TEST. The real arm beats the random arm, but it does not beat")
        log("  simply guessing the direction most genes move (%.1f%%). Any predictor that says"
            % (100 * maj))
        log("  'everything goes down' would score at least as well.")
    elif not resid_holds and resid:
        log("  WEAK PASS, THEN DEAD. The real arm beats the control on the raw fold changes, but")
        log("  once each gene's own average response is removed the difference goes away. What")
        log("  the graph knows is which genes respond to anything, not which gene moves which.")
    else:
        log("  PASSES. The real circuit graph beats the equal-norm random-direction control, beats")
        log("  the majority guess, and survives removal of gene-intrinsic responsiveness.")
    log("")
    log("  For scale: the same measurement made on two halves of the SAME Adamson cells agrees")
    log("  %.1f%% of the time on direction." % (100 * ceil_acc))
    if ceil_dir_usable:
        log("  The real arm reaches %s of that headroom." % pct(frac_dir(real_acc)))
    else:
        log("  There is no headroom to reach, so no share of the ceiling is reported.")
    log("  Magnitude: real Spearman %.4f against a ceiling of %.4f."
        % (R["real_matched"]["magnitude_spearman"], ceil_rho))
    if ceil_mag_usable:
        log("  That is %s of what is achievable."
            % pct(frac_mag(R["real_matched"]["magnitude_spearman"])))
    log("  The paper being replicated reported 56.4% and 0.038, with no control arm at all.")
    log("")
    log("  Not tested here: whether a different way of naming features would do better, and")
    log("  whether the result holds on a second perturbation dataset. Adamson only.")
    log("  Run time %.1f min" % ((time.time() - t0) / 60))

    rep["verdict"] = ("passes" if passed and resid_holds else
                      "killed by the random-direction control" if not beat_dir else
                      "killed by the majority-direction baseline" if not beats_majority else
                      "dies once gene-intrinsic responsiveness is removed")

    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
    with open(args.out, "w") as fh:
        json.dump(rep, fh, indent=2, default=float)
    log("wrote %s" % args.out)


if __name__ == "__main__":
    main()
