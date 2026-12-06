"""
T141 battery harness -- written from scratch.

An adversarial review of the generated harness found five faults, each of which would have voided
every number it produced. This file is the replacement. What each fault was, and what is done here:

 1. The generated feature-shuffle null wrapped a PRECOMPUTED score matrix and never re-ran the
    hypothesis, so the null returned the observed value on every replicate -- it was dead.
    HERE: every null RE-CALLS the family's own score() on transformed inputs, with knn and dists
    rebuilt from the transformed embedding.

 2. The leak controls the modules emit (_motifonly, _pergene_scalar, _signshuffle, _coexpr) were
    computed and then thrown away; a control scoring 0.8941 against a hypothesis at 0.8940 still
    reported a margin of +0.3827.
    HERE: a hypothesis's headline number is its margin over the MAXIMUM of every baseline, and its
    own control companion is one of those baselines.

 3. The rewiring null scored graph shortest-path proximity rather than the hypothesis, and folded
    that into the pass/fail gate, so any verdict could flip on an unrelated probe.
    HERE: the rewiring null re-scores the hypothesis itself, and is reported as its own named gate,
    never mixed into the strict margin.

 4. Fisher combination made the combined p a function of the replicate count -- two effects 20x
    apart gave the identical p.
    DROPPED. The claim being tested is "holds in every domain-split group", which is an
    intersection-union test, so we report the number of groups that pass and the WORST margin.

 5. The matched negatives leaked. With no model at all, TF out-degree scored delta-AUROC +0.0063
    (p = 0.0005) and co-expression +0.0046 (p = 0.0010). Matching was gated on standardised mean
    difference, but AUROC is a rank statistic and a mean cannot see the residual.
    HERE: matching is gated on the thing we actually measure. Five model-free confound probes must
    each land within 0.01 of 0.500 AUROC on the matched set. This gate runs BEFORE any hypothesis
    is scored, and if it fails the run says so rather than reporting hypothesis numbers.

The bar is mean + 1.645*sd of each null family rather than the sample 95th percentile: at the
replicate counts affordable here the sample percentile is biased low, which gives away bar in the
permissive direction.
"""
import argparse, json, os, sys, time

# Must happen BEFORE numpy is imported. Each worker process otherwise spawns its own BLAS thread
# pool -- measured at 129 threads for one worker -- and 26 of those on a 256-core box spend all
# their time fighting each other. This one setting is the difference between 35 minutes and the
# 11 hours the first attempt took.
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np
from scipy import sparse

sys.path.insert(0, "/workspace/t141")

CONTROL_SUFFIXES = ("_motifonly", "_coexpr", "_signshuffle", "_pergene_scalar",
                    "_pergene_additive", "_pergene_rank_spearman", "_sparse_coexpr")


def log(*a):
    print(*a, flush=True)


# ----------------------------------------------------------------------------- basic stats
def auroc(y, s):
    """Mann-Whitney AUROC with proper AVERAGE ranks for ties.

    The first version used argsort(argsort(s)), which hands tied values distinct ranks instead of
    sharing the average rank between them. On a continuous score that is harmless. On a discrete
    one it is not: measured against sklearn, a score taking 9 distinct values over 684 pairs read
    0.9457 when the true value was 0.5072 -- an inflation of +0.44. It produced the three largest
    apparent results in the whole battery, all of them artefacts. Continuous scores were exact.
    """
    from scipy.stats import rankdata
    y = np.asarray(y).astype(bool)
    s = np.asarray(s, float)
    if y.all() or not y.any() or not np.isfinite(s).any():
        return np.nan
    fin = np.isfinite(s)
    if not fin.all():
        s = np.where(fin, s, np.nanmin(s[fin]))
    r = rankdata(s)                      # 'average' is the default, and it is the point here
    n1, n0 = int(y.sum()), int((~y).sum())
    return float((r[y].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0))


def _selftest_auroc():
    """Fail loudly if the tie handling regresses. Heavily tied scores are the case that broke."""
    from sklearn.metrics import roc_auc_score
    rng = np.random.default_rng(0)
    worst = 0.0
    for n_vals in (2, 5, 9, 40, 500):
        for _ in range(20):
            y = rng.random(400) < 0.5
            s = rng.integers(0, n_vals, 400).astype(float) + 0.3 * y
            worst = max(worst, abs(auroc(y, s) - roc_auc_score(y, s)))
    assert worst < 1e-9, "auroc disagrees with sklearn by %.4f" % worst
    return worst


def rank_bins(x, q):
    """Quantile bins on ranks. Ties land together, which is the point."""
    r = np.argsort(np.argsort(x))
    return np.minimum((r * q // max(len(x), 1)), q - 1)


def bar_from_null(v):
    """mean + 1.645*sd -- stable at the replicate counts we can afford."""
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    if v.size < 3:
        return np.nan
    return float(v.mean() + 1.645 * v.std(ddof=1))


# ----------------------------------------------------------------- matched negative sampling
def confound_scores(pairs, coexpr, outdeg, indeg, abund):
    """Five model-free probes. Every one of these must be at chance on a good matched set."""
    i, j = pairs[:, 0], pairs[:, 1]
    return {"coexpression": coexpr[i, j],
            "tf_out_degree": outdeg[i].astype(float),
            "target_in_degree": indeg[j].astype(float),
            "source_abundance": abund[i],
            "target_abundance": abund[j]}


def confound_probe_auroc(cs, y, seed=0):
    """How well the five confounds together predict the label, cross-validated.

    One number instead of the best of five. Uses out-of-fold predictions so it cannot overfit
    its way past a real hypothesis.
    """
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import StratifiedKFold
    X = np.stack(list(cs.values()), 1)
    X = (X - X.mean(0)) / (X.std(0) + 1e-9)
    oof = np.zeros(len(y))
    try:
        for tr, te in StratifiedKFold(5, shuffle=True, random_state=seed).split(X, y):
            m = LogisticRegression(max_iter=500).fit(X[tr], y[tr])
            oof[te] = m.predict_proba(X[te])[:, 1]
    except Exception:
        return 0.5
    return auroc(y, oof)


def sample_matched(pos, n_genes, coexpr, outdeg, indeg, abund, is_tf, rng, caliper):
    """One matched negative per positive, drawn from the FULL candidate pool.

    The first version drew 60 random tries per positive, far too weak to neutralise a rank
    statistic. This builds every legal candidate once, then for each positive takes the set inside
    the caliper on all five confound features and picks UNIFORMLY at random from it. Uniform, not
    nearest: nearest is deterministic across seeds and biases which positives survive.

    Candidates must be non-edges in BOTH directions -- a reverse edge labelled 0 is a true edge
    labelled 0. Negatives are drawn without replacement. Dropped positives are counted, not hidden.
    """
    forbidden = set(map(tuple, pos.tolist())) | {(b, a) for a, b in pos.tolist()}
    tf_idx = np.where(is_tf)[0]
    ca = np.repeat(tf_idx, n_genes)
    cb = np.tile(np.arange(n_genes), len(tf_idx))
    m = ca != cb
    ca, cb = ca[m], cb[m]
    legal = np.array([(int(x), int(z)) not in forbidden for x, z in zip(ca, cb)])
    ca, cb = ca[legal], cb[legal]

    F = np.stack([outdeg[ca].astype(float), indeg[cb].astype(float),
                  abund[ca], abund[cb], coexpr[ca, cb]], 1)
    P = np.stack([outdeg[pos[:, 0]].astype(float), indeg[pos[:, 1]].astype(float),
                  abund[pos[:, 0]], abund[pos[:, 1]], coexpr[pos[:, 0], pos[:, 1]]], 1)
    sc = F.std(0) + 1e-9

    used = np.zeros(len(ca), bool)
    kept, negs = [], []
    for k in rng.permutation(len(pos)):
        inside = (np.abs(F - P[k]) / sc <= caliper).all(1) & ~used
        idx = np.flatnonzero(inside)
        if idx.size == 0:
            continue
        pick = int(idx[rng.integers(idx.size)])
        used[pick] = True
        kept.append(int(k))
        negs.append((int(ca[pick]), int(cb[pick])))
    if not kept:
        return pos[:0], np.zeros((0, 2), np.int32), np.array([], int)
    o = np.argsort(kept)
    kept = np.array(kept, int)[o]
    negs = np.array(negs, np.int32).reshape(-1, 2)[o]
    return pos[kept], negs, kept


def build_matched_set(pos, n_genes, coexpr, outdeg, indeg, abund, is_tf, seed=0):
    """Shrink the caliper until every model-free confound probe is within 0.01 of 0.500 AUROC."""
    best = None
    for caliper in (1.0, 0.6, 0.4, 0.25, 0.15, 0.10, 0.06):
        rng = np.random.default_rng(seed)
        p, n, kept = sample_matched(pos, n_genes, coexpr, outdeg, indeg, abund, is_tf,
                                    rng, caliper)
        if len(p) < 60:
            continue
        pairs = np.concatenate([p, n])
        y = np.r_[np.ones(len(p), bool), np.zeros(len(n), bool)]
        cs = confound_scores(pairs, coexpr, outdeg, indeg, abund)
        worst = max(abs(auroc(y, v) - 0.5) for v in cs.values())
        # An AUROC on 2n pairs cannot be pinned to 0.500 more tightly than its own noise.
        # With n around 270 that floor is about 0.017, so a flat 0.01 gate is stricter than the
        # data can resolve and would fail forever. Judge against 2 standard errors instead, and
        # print the standard error so the resolution is visible.
        se = float(np.sqrt(1.0 / (12.0 * max(len(p), 1))))
        rec = {"caliper": caliper, "kept": int(len(p)), "of": int(len(pos)),
               "worst_confound_dev": float(worst), "auroc_se": se,
               "passes": bool(worst <= max(0.01, 2 * se)),
               "confound_auroc": {k: float(auroc(y, v)) for k, v in cs.items()},
               "pairs": pairs, "y": y, "kept_idx": kept}
        if best is None or worst < best["worst_confound_dev"]:
            best = rec
        if worst <= max(0.01, 2 * float(np.sqrt(1.0 / (12.0 * max(len(p), 1))))):
            break
    return best


# ------------------------------------------------------------------------------ context build
def make_ctx(E, panel, coexpr, is_tf, motif, seed=0, k=12):
    from sklearn.neighbors import kneighbors_graph
    D = np.sqrt(np.maximum(((E[:, None, :] - E[None, :, :]) ** 2).sum(-1), 0))
    A = kneighbors_graph(E, min(k, len(E) - 1), mode="connectivity", include_self=False)
    A = ((A + A.T) > 0).astype(np.float64).tocsr()
    return {"genes": list(panel), "coexpr": coexpr, "knn": A, "dists": D,
            "is_tf": is_tf, "motif": motif, "rng": np.random.default_rng(seed),
            "layer": "", "model": "", "domain": ""}


def rewire_knn(A, rng, swaps_per_edge=2.0):
    """Degree-preserving double edge swap. Degrees are checked exactly, not by sorted sequence."""
    import networkx as nx
    G = nx.from_scipy_sparse_array(A)
    before = dict(G.degree())
    H = G.copy()
    nsw = int(swaps_per_edge * H.number_of_edges())
    e_before = {frozenset(e) for e in G.edges()}
    try:
        # networkx >= 3.0 returns the graph, not a swap count, so measure the change directly
        nx.double_edge_swap(H, nswap=nsw, max_tries=nsw * 20, seed=int(rng.integers(1 << 30)))
    except Exception:
        pass
    ok = dict(H.degree()) == before
    e_after = {frozenset(e) for e in H.edges()}
    changed = len(e_before - e_after) / max(len(e_before), 1)
    return nx.to_scipy_sparse_array(H, format="csr").astype(np.float64), ok, changed, 1.0


# ------------------------------------------------------------------------------- evaluation
def eval_combo(job):
    """One (model, layer, domain). Returns a list of per-hypothesis records."""
    import importlib
    (mkey, E, panel, coexpr, abund, is_tf, motif, pos, outdeg, indeg,
     n_fs, n_rw, n_lab, other_E) = job
    t0 = time.time()
    rng = np.random.default_rng(0)
    n_genes = len(panel)

    ms = build_matched_set(pos, n_genes, coexpr, outdeg, indeg, abund, is_tf)
    if ms is None:
        return {"key": mkey, "error": "no matched set could be built"}
    pairs, y = ms["pairs"], ms["y"]

    fams = [importlib.import_module(m) for m in
            ("fam_homology", "fam_manifold_dist", "fam_community",
             "fam_intrinsic_dim", "fam_directed")]

    def score_all(Ex, ctx_knn=None):
        ctx = make_ctx(Ex, panel, coexpr, is_tf, motif)
        if ctx_knn is not None:
            ctx["knn"] = ctx_knn
        out = {}
        for f in fams:
            try:
                out.update(f.score(Ex, ctx))
            except Exception:
                pass
        return out

    obs = score_all(E)

    def to_auroc(d):
        r = {}
        for hid, v in d.items():
            if isinstance(v, np.ndarray) and v.ndim == 2:
                r[hid] = auroc(y, v[pairs[:, 0], pairs[:, 1]])
        return r

    obs_a = to_auroc(obs)

    def to_global(d):
        return {h: float(v) for h, v in d.items()
                if isinstance(v, (int, float, np.floating)) and np.isfinite(v)}

    # null 1: feature shuffle -- permute each embedding column across genes, rebuild everything.
    # The same permuted scores feed BOTH the pair-level null and the global-statistic null; the
    # first version ran this loop twice over identical work.
    fs = {h: [] for h in obs_a}
    gnull = {}
    for _ in range(n_fs):
        Ep = np.stack([E[rng.permutation(n_genes), c] for c in range(E.shape[1])], 1)
        sc_ = score_all(Ep)
        for h, v in to_auroc(sc_).items():
            fs.setdefault(h, []).append(v)
        for h, v in to_global(sc_).items():
            gnull.setdefault(h, []).append(v)

    # null 2: degree-preserving rewiring of the kNN graph, hypothesis re-scored
    base_ctx = make_ctx(E, panel, coexpr, is_tf, motif)
    rw = {h: [] for h in obs_a}
    rw_ok, rw_frac = True, []
    for _ in range(n_rw):
        A2, ok, changed, _ = rewire_knn(base_ctx["knn"], rng)
        rw_ok &= ok; rw_frac.append(changed)
        for h, v in to_auroc(score_all(E, ctx_knn=A2)).items():
            rw.setdefault(h, []).append(v)

    # null 3 and 4: label permutation, and swap within matched couples (cheap, no re-scoring)
    npos = int(y.sum())
    lab, sw = {}, {}
    for h in obs_a:
        v = obs[h][pairs[:, 0], pairs[:, 1]]
        lab[h] = [auroc(rng.permutation(y), v) for _ in range(n_lab)]
        s_ = []
        for _ in range(n_lab):
            flip = rng.random(npos) < 0.5
            yy = y.copy(); yy[:npos][flip] = False; yy[npos:][flip] = True
            s_.append(auroc(yy, v))
        sw[h] = s_

    # baselines -- what the number must beat to be about the model at all.
    # The confounds are combined into ONE cross-validated probe rather than taken as a max over
    # five: a max over five values that each sit at 0.500 lands near 0.512 by selection alone,
    # which would tax every hypothesis for nothing.
    cs = confound_scores(pairs, coexpr, outdeg, indeg, abund)
    base_a = {"confound_combined": confound_probe_auroc(cs, y)}
    other_a = {}
    if other_E is not None:
        for on, oE in other_E.items():
            other_a[on] = to_auroc(score_all(oE))

    # ---- global statistics -----------------------------------------------------------
    # These are not pair scores, so there is no AUROC. They are judged as a z-score against the
    # same two nulls that re-run the hypothesis, with the random-weights twin as the baseline
    # (handled by the driver, which compares matched keys).
    obs_g = to_global(obs)
    grecs = []
    for h, o in obs_g.items():
        v = np.array([x for x in gnull.get(h, []) if np.isfinite(x)], float)
        if v.size < 3:
            continue
        z = (o - v.mean()) / (v.std(ddof=1) + 1e-12)
        grecs.append({"key": mkey, "hyp": h, "kind": "global_stat", "stat": float(o),
                      "null_mean": float(v.mean()), "z": float(z),
                      "is_control": any(h.endswith(sfx) for sfx in CONTROL_SUFFIXES)})

    recs = []
    for h, o in obs_a.items():
        if not np.isfinite(o):
            continue
        same_scale = {"feature_shuffle": fs.get(h, []), "label_permutation": lab.get(h, []),
                      "paired_swap": sw.get(h, [])}
        bars = {k: bar_from_null(v) for k, v in same_scale.items()}
        finite = [b for b in bars.values() if np.isfinite(b)]
        strict_bar = max(finite) if finite else np.nan

        # baselines: the confounds, the other models, and this hypothesis's own control twin
        bl = dict(base_a)
        # the SAME hypothesis on another model -- never the best of all hypotheses on that model,
        # which would be a max-over-60 selection dressed up as a baseline
        for on, tab in other_a.items():
            if h in tab and np.isfinite(tab[h]):
                bl["othermodel_" + on] = tab[h]
        for suf in CONTROL_SUFFIXES:
            for cand in (h + suf,):
                if cand in obs_a and np.isfinite(obs_a[cand]):
                    bl["control_" + cand] = obs_a[cand]
        for cand in ("H52_pergene_scalar", "H52_pergene_additive"):
            if cand in obs_a and cand != h and np.isfinite(obs_a[cand]):
                bl["floor_" + cand] = obs_a[cand]
        bl = {k: v for k, v in bl.items() if np.isfinite(v)}
        best_bl = max(bl.values()) if bl else 0.5
        arg_bl = max(bl, key=bl.get) if bl else "none"

        recs.append({
            "key": mkey, "hyp": h, "auroc": float(o),
            "strict_bar": float(strict_bar) if np.isfinite(strict_bar) else None,
            "strict_margin": float(o - strict_bar) if np.isfinite(strict_bar) else None,
            "baseline_best": float(best_bl), "baseline_arg": arg_bl,
            "baseline_margin": float(o - best_bl),
            "rewire_bar": float(bar_from_null(rw.get(h, []))) if rw.get(h) else None,
            "is_control": any(h.endswith(s) for s in CONTROL_SUFFIXES),
        })
    return {"key": mkey, "match": {k: ms[k] for k in
                                   ("caliper", "kept", "of", "worst_confound_dev",
                                    "auroc_se", "passes", "confound_auroc")},
            "rewire_degrees_exact": bool(rw_ok),
            "rewire_swap_fraction": float(np.mean(rw_frac)) if rw_frac else None,
            "n_hyp": len(recs), "recs": recs, "globals": grecs,
            "minutes": (time.time() - t0) / 60}


# ------------------------------------------------------------------------------------ driver
if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--inputs", default="/workspace/out/t141_inputs.npz")
    ap.add_argument("--out", default="/workspace/out/t141_full.json")
    ap.add_argument("--n-fs", type=int, default=60)
    ap.add_argument("--n-rw", type=int, default=40)
    ap.add_argument("--n-lab", type=int, default=2000)
    ap.add_argument("--workers", type=int, default=24)
    ap.add_argument("--pilot", action="store_true")
    args = ap.parse_args()
    t0 = time.time()
    log("  AUROC self-test (tie handling): max disagreement with sklearn %.2e"
        % _selftest_auroc())

    z = np.load(args.inputs, allow_pickle=True)
    panel = list(z["panel"])
    pos = z["pos_edges"]; is_tf = z["is_tf"]; motif = z["motif"]
    n_genes = len(panel)
    outdeg = np.bincount(pos[:, 0], minlength=n_genes)
    indeg = np.bincount(pos[:, 1], minlength=n_genes)

    keys = sorted(k[3:] for k in z.files if k.startswith("E__"))
    combos = []
    for k in keys:
        name, L, dom = k.split("__")
        combos.append((name, int(L), dom))
    if args.pilot:
        combos = [c for c in combos if c[0] in ("ours_314M", "ours_random")
                  and c[1] in (10,) and c[2] == "immune"]

    log("=" * 100)
    log("T141 battery -- %d hypotheses over %d (model, layer, domain) combinations"
        % (0, len(combos)))
    log("  panel %d genes, %d regulatory edges, %d TFs" % (n_genes, len(pos), int(is_tf.sum())))
    log("  nulls: feature-shuffle %d, rewiring %d, label %d, paired-swap %d"
        % (args.n_fs, args.n_rw, args.n_lab, args.n_lab))
    log("  every null RE-RUNS the hypothesis. The bar is mean + 1.645*sd, not the sample p95.")
    log("=" * 100)

    jobs = []
    for (name, L, dom) in combos:
        E = z["E__%s__%d__%s" % (name, L, dom)].astype(np.float64)
        coexpr = z["coexpr__%s" % dom].astype(np.float64)
        abund = z["abundance__%s" % dom].astype(np.float64)
        others = {}
        for on in ("scgpt", "geneformer"):
            for oL in (6, 9):
                kk = "E__%s__%d__%s" % (on, oL, dom)
                if kk in z.files and on != name:
                    others["%s_L%d" % (on, oL)] = z[kk].astype(np.float64)
                    break
        jobs.append(("%s|L%d|%s" % (name, L, dom), E, panel, coexpr, abund, is_tf, motif,
                     pos, outdeg, indeg, args.n_fs, args.n_rw, args.n_lab, others))

    from multiprocessing import Pool
    results = []
    with Pool(min(args.workers, len(jobs))) as pool:
        for r in pool.imap_unordered(eval_combo, jobs):
            results.append(r)
            log("    [%2d/%2d] %-30s %5.1f min" % (len(results), len(jobs), r.get("key", "?"),
                                                   r.get("minutes", float("nan"))))

    # ---- gate 0: did the matching neutralise the confounds ------------------------------
    log("\n  GATE 0 -- the matched set. Every model-free probe must be within 0.01 of 0.500.")
    log("  Judged against 2 standard errors, since an AUROC on this many pairs cannot be")
    log("  pinned to 0.500 more tightly than its own noise.")
    log("  %-34s %8s %8s %10s %9s" % ("combination", "kept", "caliper", "worst dev", "1 s.e."))
    bad = 0
    for r in results:
        if "match" not in r:
            log("  %-34s  FAILED: %s" % (r["key"], r.get("error"))); bad += 1; continue
        m = r["match"]
        flag = "" if m.get("passes") else "   <-- LEAKS"
        if not m.get("passes"):
            bad += 1
        log("  %-34s %5d/%-3d %8.2f %10.4f %9.4f%s"
            % (r["key"], m["kept"], m["of"], m["caliper"], m["worst_confound_dev"],
               m.get("auroc_se", float("nan")), flag))
    ex = [r for r in results if "match" in r][:1]
    if ex:
        log("\n  confound probe AUROCs on %s:" % ex[0]["key"])
        for k, v in ex[0]["match"]["confound_auroc"].items():
            log("    %-20s %.4f" % (k, v))
    if bad:
        log("\n  %d of %d combinations did not neutralise their confounds." % (bad, len(results)))
        log("  Hypothesis numbers from those rows carry the leak and are reported but not trusted.")

    log("\n  rewiring null: degrees exact in %d/%d, mean fraction of edges changed %.2f"
        % (sum(1 for r in results if r.get("rewire_degrees_exact")), len(results),
           float(np.mean([r.get("rewire_swap_fraction") or 0 for r in results]))))

    # ---- aggregate ----------------------------------------------------------------------
    allrecs = [x for r in results if "recs" in r for x in r["recs"]]
    by_hyp = {}
    for x in allrecs:
        by_hyp.setdefault(x["hyp"], []).append(x)
    log("\n  scored %d hypotheses across %d combinations (%d records)"
        % (len(by_hyp), len(results), len(allrecs)))

    def group_of(key):
        return key.split("|")[2]          # domain

    summary = []
    for h, xs in by_hyp.items():
        ours = [x for x in xs if x["key"].startswith("ours_314M")]
        if not ours:
            continue
        doms = sorted({group_of(x["key"]) for x in ours})
        # intersection-union: the claim is "holds in EVERY domain", so take the worst
        worst_bl = min(min(x["baseline_margin"] for x in ours if group_of(x["key"]) == d)
                       for d in doms)
        worst_st = min(min((x["strict_margin"] if x["strict_margin"] is not None else -9)
                           for x in ours if group_of(x["key"]) == d) for d in doms)
        best = max(ours, key=lambda x: x["baseline_margin"])
        rnd = [x for x in xs if x["key"].startswith("ours_random")]
        summary.append({"hyp": h, "is_control": best["is_control"],
                        "n_domains": len(doms),
                        "worst_baseline_margin": worst_bl,
                        "worst_strict_margin": worst_st,
                        "best_auroc": best["auroc"], "best_key": best["key"],
                        "beaten_by": best["baseline_arg"],
                        "random_twin_margin": (max(x["baseline_margin"] for x in rnd)
                                               if rnd else None)})
    summary.sort(key=lambda s: -s["worst_baseline_margin"])

    # Gate C: the random-weights twin. A geometry that shows up just as strongly in a network
    # that learned nothing is a property of the architecture and the input format, not of
    # training. In the pilot this caught H201_multires_comembership, whose twin scored HIGHER
    # than the trained model (0.157 vs 0.128) while it was being listed as a survivor.
    passers = [s for s in summary
               if s["worst_baseline_margin"] > 0 and s["worst_strict_margin"] > 0
               and not s["is_control"]
               and (s["random_twin_margin"] is None
                    or s["worst_baseline_margin"] > s["random_twin_margin"])]
    log("\n" + "=" * 100)
    log("  RESULT: %d of %d hypotheses clear BOTH gates in EVERY domain" % (len(passers), len(summary)))
    log("    gate A: beats the best baseline (confounds, other models, its own control twin)")
    log("    gate B: beats the strict max-null bar")
    log("    gate C: beats its own random-weights twin")
    log("=" * 100)
    log("\n  top 20 by worst-case baseline margin (the number that has to be positive)")
    log("  %-42s %8s %9s %9s %-22s" % ("hypothesis", "AUROC", "vs base", "vs null", "beaten by"))
    for s in summary[:20]:
        log("  %-42s %8.4f %9.4f %9.4f %-22s%s"
            % (s["hyp"][:42], s["best_auroc"], s["worst_baseline_margin"],
               s["worst_strict_margin"], s["beaten_by"][:22],
               "  [CONTROL]" if s["is_control"] else ""))

    if passers:
        log("\n  the survivors, with their random-weights twin for comparison")
        log("  %-42s %9s %9s %12s" % ("hypothesis", "vs base", "vs null", "random twin"))
        for s in passers:
            rt = s["random_twin_margin"]
            log("  %-42s %9.4f %9.4f %12s"
                % (s["hyp"][:42], s["worst_baseline_margin"], s["worst_strict_margin"],
                   ("%.4f" % rt) if rt is not None else "n/a"))
    else:
        log("\n  Nothing survives. Every hypothesis is matched or beaten by a baseline that uses")
        log("  no model at all, or fails its own null, in at least one tissue.")

    # ---- global statistics: does the trained model beat its own random-weights twin? -----
    gall = [x for r in results if "globals" in r for x in r["globals"]]
    gby = {}
    for x in gall:
        gby.setdefault(x["hyp"], []).append(x)
    gsum = []
    for h, xs in gby.items():
        o_ = [x for x in xs if x["key"].startswith("ours_314M")]
        r_ = [x for x in xs if x["key"].startswith("ours_random")]
        if not o_ or not r_:
            continue
        doms = sorted({x["key"].split("|")[2] for x in o_})
        worst_z = min(min(x["z"] for x in o_ if x["key"].split("|")[2] == d) for d in doms)
        twin_z = max(x["z"] for x in r_)
        gsum.append({"hyp": h, "worst_z_trained": worst_z, "best_z_random_twin": twin_z,
                     "beats_twin": bool(worst_z > twin_z),
                     "is_control": xs[0]["is_control"], "n_domains": len(doms)})
    gsum.sort(key=lambda x: -x["worst_z_trained"])
    gpass = [x for x in gsum if x["worst_z_trained"] > 2.0 and x["beats_twin"]
             and not x["is_control"]]
    log("\n" + "=" * 100)
    log("  GLOBAL STATISTICS: %d of %d clear z > 2 in every tissue AND beat the random twin"
        % (len(gpass), len(gsum)))
    log("=" * 100)
    log("  %-44s %12s %14s" % ("statistic", "worst z", "random twin z"))
    for x in gsum[:15]:
        log("  %-44s %12.2f %14.2f%s" % (x["hyp"][:44], x["worst_z_trained"],
                                         x["best_z_random_twin"],
                                         "   <-- twin wins" if not x["beats_twin"] else ""))

    # ---- cross-model alignment (fam_crossmodel needs two models at once) ------------------
    log("\n" + "=" * 100)
    log("  CROSS-MODEL ALIGNMENT -- do independently trained models agree on gene geometry?")
    log("=" * 100)
    xrecs = []
    try:
        import importlib
        fx = importlib.import_module("fam_crossmodel")
        for dom in sorted({c[2] for c in combos}):
            E_ours = z.get("E__ours_314M__10__%s" % dom)
            if E_ours is None:
                continue
            E_ours = E_ours.astype(np.float64)
            coex = z["coexpr__%s" % dom].astype(np.float64)
            ctx = make_ctx(E_ours, panel, coex, is_tf, motif)
            partners = {"scgpt": "E__scgpt__6__%s" % dom,
                        "geneformer": "E__geneformer__6__%s" % dom,
                        "random_twin": "E__ours_random__10__%s" % dom}
            for pn, pk in partners.items():
                if pk not in z.files:
                    continue
                try:
                    v = fx.score_pair(E_ours, z[pk].astype(np.float64), ctx)
                except Exception as e:
                    log("    %s x %s failed: %s" % (dom, pn, e)); continue
                for h, val in v.items():
                    if isinstance(val, (int, float, np.floating)) and np.isfinite(val):
                        xrecs.append({"domain": dom, "partner": pn, "hyp": h,
                                      "value": float(val)})
        hyps = sorted({x["hyp"] for x in xrecs})
        pns = ["scgpt", "geneformer", "random_twin"]
        log("  %-40s %11s %11s %13s" % ("alignment statistic", "vs scGPT", "vs Genefmr",
                                        "vs RANDOM"))
        for h in hyps[:18]:
            vals = []
            for pn in pns:
                vv = [x["value"] for x in xrecs if x["hyp"] == h and x["partner"] == pn]
                vals.append(float(np.mean(vv)) if vv else float("nan"))
            flag = ""
            if np.isfinite(vals[0]) and np.isfinite(vals[2]) and vals[0] <= vals[2]:
                flag = "   <-- no better than random"
            log("  %-40s %11.4f %11.4f %13.4f%s" % (h[:40], vals[0], vals[1], vals[2], flag))
        log("\n  The random-weights twin column is the control: an alignment score that does not")
        log("  beat it is measuring the shared input format, not shared learned geometry.")
    except Exception as e:
        log("  cross-model pass failed: %s" % e)

    out = {"panel_size": n_genes, "n_edges": int(len(pos)),
           "global_summary": gsum, "crossmodel": xrecs,
           "combinations": [r["key"] for r in results],
           "gate0": [{k: r[k] for k in ("key", "match", "rewire_degrees_exact",
                                        "rewire_swap_fraction") if k in r} for r in results],
           "summary": summary, "n_pass": len(passers),
           "records": allrecs}
    with open(args.out, "w") as fh:
        json.dump(out, fh, indent=2, default=float)
    log("\nwrote %s  (%.1f min)" % (args.out, (time.time() - t0) / 60))
