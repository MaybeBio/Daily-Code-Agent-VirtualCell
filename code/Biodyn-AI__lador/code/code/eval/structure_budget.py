"""Is there TF-SPECIFIC structure to find at all, or is the GRN benchmark mostly node degree?

THE QUESTION THIS SETTLES. Under the degree-matched (3-D) null every method — ours314M, ours1.13B,
scGPT, Geneformer, Pearson, GENIE3 — lands at 0.50-0.53 on TF->target edge recovery. That has two
completely different explanations:

  (a) every method is failing at a task that is well posed, or
  (b) there is very little TF-specific structure to recover once degree is removed.

Nothing we have run so far distinguishes them, and they imply opposite next moves. (a) says keep
building probes. (b) says the benchmark itself is near-degenerate and the field is scoring a per-gene
constant. This script measures which it is, three independent ways, none of which involves a model.

  PART A  Degree budget on DoRothEA. Popularity under raw / 2-D / 3-D nulls, with every confounder
          gated against its own matched negatives (must be ~0.5, or the null leaks and nothing else
          in the file means anything). This project has shipped a broken null twice; gates first.

  PART B  CEILING TEST. Give an oracle HALF of a TF's true targets and ask it to find the other half,
          using only annotation co-membership with TF g's own row deleted, cosine-normalised so
          degree cannot re-enter, scored under the same 3-D null. If that beats chance, TF-specific
          modular structure EXISTS in the ground truth and is recoverable in principle -> (a).
          If it sits at chance, the ground truth beyond degree is close to unstructured -> (b).
          Control: the identical procedure seeded with a RANDOM set of the same size. Real-vs-random
          is the part that makes this about TF specificity rather than about gene popularity.

  PART C  MEASURED data, no annotation anywhere. Replogle K562 and RPE1 both perturb hundreds of the
          same genes. Strip each gene's intrinsic responsiveness (the thing that scored 0.6623 and
          that Crow et al. 2019 call the DE prior), then ask whether what is left for a given TF
          REPRODUCES across two unrelated cell lines. Matched TF vs mismatched TF pairing is the
          null. This is the cleanest available existence proof for TF-specific signal: no model, no
          database, no curation, and cell line is a hard replication boundary.

Run:
  python structure_budget.py --prep runs/grn_benchmark/tissues/aging_prep.npz \
      --replogle-dir runs/grn_benchmark/replogle --out runs/grn_benchmark/structure_budget.json
"""
import os, sys, json, argparse
from collections import defaultdict
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED  # noqa: E402

N_BOOT = 2000


# ------------------------------------------------------------------ core utilities
def auroc(sp, sn):
    """Rank-based AUROC with explicit tie handling (ties -> 0.5, matching score_2d.auroc)."""
    sp, sn = np.asarray(sp, float), np.asarray(sn, float)
    if len(sp) == 0 or len(sn) == 0:
        return np.nan
    allv = np.r_[sp, sn]
    order = allv.argsort(kind="mergesort")
    ranks = np.empty(len(allv), float)
    ranks[order] = np.arange(1, len(allv) + 1)
    # average ranks within ties
    _, inv, cnt = np.unique(allv, return_inverse=True, return_counts=True)
    sums = np.zeros(len(cnt)); np.add.at(sums, inv, ranks)
    ranks = (sums / cnt)[inv]
    n1, n0 = len(sp), len(sn)
    return float((ranks[:n1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def match_nd(pos, neg, feats, rng, exact=None):
    """Nearest-unused negative for each positive in a STANDARDISED continuous feature space,
    optionally *stratified* on an EXACT integer key.

    Generalises unified_grn.matched_pairs from (co-expression[, abundance]) to an arbitrary feature
    stack. Same nearest-unused rule, which is the fix that stopped the 2-D matcher leaking
    co-expression (0.5389 -> 0.5010).

    WHY `exact` EXISTS. Treating degree as just another continuous axis does NOT neutralise it:
    positives are far more popular than the negative pool (for KLF4, median target degree 62 vs 8),
    so the nearest available negative is still systematically less popular and degree survives
    matching at AUROC 0.5559. Degree is a small integer, so we can do better than "nearest": pair
    each positive only with a negative of *identical* degree. Then degree-as-a-score TIES on every
    pair and its AUROC is 0.5000 by construction, not by hope. Positives with no same-degree
    negative left are dropped (72-99% survive, reported per run).
    """
    pos, neg = np.asarray(pos), np.asarray(neg)
    if len(pos) == 0 or len(neg) == 0:
        return np.array([], int), np.array([], int)
    Fp = np.column_stack([np.asarray(f[0], float) for f in feats])
    Fn = np.column_stack([np.asarray(f[1], float) for f in feats])
    sd = np.std(np.r_[Fp, Fn], axis=0) + 1e-9
    Fp, Fn = Fp / sd, Fn / sd
    if exact is None:
        buckets = {0: np.arange(len(neg))}
        pkey = np.zeros(len(pos), int)
    else:
        ep, en = np.asarray(exact[0]), np.asarray(exact[1])
        buckets = defaultdict(list)
        for j, k in enumerate(en):
            buckets[int(k)].append(j)
        buckets = {k: np.asarray(v) for k, v in buckets.items()}
        pkey = ep.astype(int)
    used = np.zeros(len(neg), bool)
    pi_out, ni_out = [], []
    for pi in rng.permutation(len(pos)):
        cand = buckets.get(int(pkey[pi]))
        if cand is None:
            continue
        cand = cand[~used[cand]]
        if len(cand) == 0:
            continue
        pick = cand[int(np.argmin(((Fn[cand] - Fp[pi]) ** 2).sum(1)))]
        used[pick] = True
        pi_out.append(pos[pi]); ni_out.append(neg[pick])
    return np.array(pi_out, int), np.array(ni_out, int)


def cluster_boot(per_tf, rng, B=N_BOOT):
    """Bootstrap over TFs, not over pairs. Pair-level resampling is invalid here (pairs sharing a TF
    are dependent) and produced a 'significant' 0.4536 for a RANDOM ordering — see
    directed-hierarchy-result. Resample the unit of independence: the TF."""
    v = np.asarray([x for x in per_tf if np.isfinite(x)])
    if len(v) < 2:
        return float("nan"), float("nan"), float("nan")
    bs = np.array([v[rng.integers(0, len(v), len(v))].mean() for _ in range(B)])
    return float(v.mean()), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))


# ------------------------------------------------------------------ PART A + B
def parts_ab(prep, rng, out, do_b=True):
    d = np.load(prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    COEX = d["coex"]; ABUND = np.asarray(d["abund"], float)
    tf2t = json.loads(str(d["tf2t"]))
    T, P = len(tfs), len(pool)

    # binary adjacency, TF rows x pool columns
    A = np.zeros((T, P), np.int8)
    for i, t in enumerate(tfs):
        cols = tf2t.get(t, [])
        if cols:
            A[i, np.asarray(cols, int)] = 1
    indeg = A.sum(0).astype(float)          # how many TFs regulate each target = POPULARITY
    outdeg = A.sum(1).astype(float)
    LOGDEG = np.log1p(indeg)

    print("=" * 78)
    print("PART A — the degree budget of DoRothEA")
    print("=" * 78)
    print(f"  {T} TFs x {P} targets, {int(A.sum()):,} edges, density {A.mean():.4f}")
    print(f"  target in-degree : mean {indeg.mean():.1f}  median {np.median(indeg):.0f}  "
          f"max {indeg.max():.0f}  zero {int((indeg == 0).sum()):,}")
    print(f"  TF out-degree    : mean {outdeg.mean():.1f}  median {np.median(outdeg):.0f}  "
          f"max {outdeg.max():.0f}")
    top = np.argsort(-indeg)[:10]
    print(f"  most-regulated targets: {', '.join(f'{pool[j]}({int(indeg[j])})' for j in top)}")

    # ---- score popularity, co-expression and abundance under three progressively stricter nulls
    NULLS = {
        "raw":  [],                                    # negatives = any non-annotated valid gene
        "2D":   ["coex", "abund"],                     # the null every number in BENCHMARK.md used
        "3D":   ["coex", "abund", "degree"],           # + target degree
    }
    setsets = {}
    for nm, keys in NULLS.items():
        S, kept = [], []
        for r in range(T):
            posc = np.flatnonzero(A[r])
            negc = np.flatnonzero(A[r] == 0)
            if len(posc) < 8 or len(negc) < 8:
                continue
            if not keys:
                # one "TF" annotates 7,979 of 11,741 genes, so it has FEWER negatives than
                # positives; cap the draw and subsample positives to match.
                k = min(len(posc), len(negc))
                psel = posc if k == len(posc) else rng.choice(posc, size=k, replace=False)
                S.append((r, psel, rng.choice(negc, size=k, replace=False)))
            else:
                feats = []
                for k in keys:
                    if k == "degree":
                        continue                     # degree is matched EXACTLY, not by distance
                    src = {"coex": COEX[r], "abund": ABUND}[k]
                    feats.append((src[posc], src[negc]))
                ex = (indeg[posc], indeg[negc]) if "degree" in keys else None
                pp, nn = match_nd(posc, negc, feats, rng, exact=ex)
                if len(pp) >= 8:
                    S.append((r, pp, nn))
                    kept.append(len(pp) / len(posc))
        setsets[nm] = S
        kr = f", {np.mean(kept):.0%} of positives matched" if kept else ""
        print(f"  matched sets [{nm}]: {len(S)} TFs, {sum(len(p) for _, p, _ in S):,} pairs{kr}")

    print("\n  GATES — each confounder scored against its OWN matched negatives (must be ~0.5):")
    gate_src = {"co-expression": None, "abundance": ABUND, "TARGET DEGREE": LOGDEG}
    gates = {}
    for nm, S in setsets.items():
        row = {}
        for gname, src in gate_src.items():
            per = []
            for r, pp, nn in S:
                v = COEX[r] if src is None else src
                per.append(auroc(v[pp], v[nn]))
            m, lo, hi = cluster_boot(per, rng)
            row[gname] = dict(auroc=m, lo=lo, hi=hi)
        gates[nm] = row
        print(f"    [{nm:>3}] " + "   ".join(
            f"{g} {row[g]['auroc']:.4f}" + ("!!" if abs(row[g]["auroc"] - 0.5) > 0.02 else "  ")
            for g in gate_src))
    if abs(gates["3D"]["TARGET DEGREE"]["auroc"] - 0.5) > 0.02:
        print("    *** 3-D null does NOT neutralise degree — everything below is void ***")

    print("\n  POPULARITY (deg(h), identical ranking for every TF) as an edge predictor:")
    pop = {}
    for nm, S in setsets.items():
        per = [auroc(LOGDEG[pp], LOGDEG[nn]) for _, pp, nn in S]
        m, lo, hi = cluster_boot(per, rng)
        pop[nm] = dict(auroc=m, lo=lo, hi=hi, n_tf=len(S))
        print(f"    [{nm:>3}] {m:.4f}  [{lo:.4f}, {hi:.4f}]   ({len(S)} TFs)")

    # ------------------------------------------------------------------ PART B
    if not do_b:
        out["partA"] = dict(gates=gates, popularity=pop)
        return pool, tfs, A, indeg, setsets
    print()
    print("=" * 78)
    print("PART B — CEILING TEST: knowing half a TF's targets, can you find the other half?")
    print("=" * 78)
    print("  oracle score: cosine co-membership with the seed half, TF g's OWN row deleted.")
    print("  scored under the 3-D (degree-matched) null. control = random seed set, same size.\n")

    # cosine-normalised co-membership: C[h,a] = |{f != g : f->h and f->a}| / sqrt(deg(h) deg(a))
    Af = A.astype(np.float32)
    res_b = {}
    for label in ("real", "random"):
        per, per_n = [], []
        for r, pp, nn in setsets["3D"]:
            posc = np.flatnonzero(A[r])
            if len(posc) < 10:
                continue
            perm = rng.permutation(len(posc))
            seed_c = posc[perm[: len(posc) // 2]]
            held = set(posc[perm[len(posc) // 2:]].tolist())
            if label == "random":
                # same size, drawn from targets of comparable popularity, but NOT this TF's targets
                pool_c = np.flatnonzero(A[r] == 0)
                w = np.argsort(np.abs(LOGDEG[pool_c][:, None] - LOGDEG[seed_c][None, :]).min(1))
                seed_c = pool_c[w[: len(seed_c)]]
            # co-membership with TF r removed from the counts (else r's own row leaks the answer)
            saved = Af[r].copy(); Af[r] = 0
            dg = Af.sum(0) + 1e-6
            sim = (Af[:, seed_c].T @ Af).sum(0)                     # (P,) raw co-membership
            sim = sim / np.sqrt(dg)                                 # cosine-style normalisation
            Af[r] = saved
            keep = [i for i, c in enumerate(pp) if c in held]
            if len(keep) < 5:
                continue
            per.append(auroc(sim[pp[keep]], sim[nn[keep]]))
            per_n.append(len(keep))
        m, lo, hi = cluster_boot(per, rng)
        res_b[label] = dict(auroc=m, lo=lo, hi=hi, n_tf=len(per), n_pairs=int(np.sum(per_n)))
        print(f"    seed = {label:<7} {m:.4f}  [{lo:.4f}, {hi:.4f}]   "
              f"({len(per)} TFs, {int(np.sum(per_n)):,} held-out targets)")

    if np.isfinite(res_b["real"]["auroc"]) and np.isfinite(res_b["random"]["auroc"]):
        gap = res_b["real"]["auroc"] - res_b["random"]["auroc"]
        print(f"\n    real - random = {gap:+.4f}")
        if res_b["real"]["lo"] > 0.5 and gap > 0.01:
            print("    => TF-SPECIFIC STRUCTURE EXISTS beyond degree. The task is well posed and")
            print("       every method tested is failing at it. Explanation (a).")
        else:
            print("    => essentially NO recoverable TF-specific structure beyond degree.")
            print("       The benchmark is close to degenerate. Explanation (b).")

    out["partA"] = dict(gates=gates, popularity=pop, n_tf=T, n_target=P, n_edges=int(A.sum()),
                        indeg_mean=float(indeg.mean()), indeg_max=float(indeg.max()))
    out["partB"] = res_b
    return pool, tfs, A, indeg, setsets


# ------------------------------------------------------------------ PART C
def load_replogle(path):
    import h5py
    with h5py.File(path, "r") as h:
        X = h["X"][:]
        cats = [c.decode() if isinstance(c, bytes) else str(c)
                for c in h["var/__categories/gene_name"][:]]
        gi = h["var/gene_name"][:]
        genes = [cats[i] if 0 <= i < len(cats) else f"?{i}" for i in gi]
        pert = [p.decode() if isinstance(p, bytes) else str(p) for p in h["obs/gene_transcript"][:]]
    return X, genes, pert


def part_c(rep_dir, rng, out):
    print()
    print("=" * 78)
    print("PART C — does TF-specific response REPRODUCE across two cell lines? (no model, no database)")
    print("=" * 78)
    f1 = os.path.join(rep_dir, "rpe1_normalized_bulk_01.h5ad")
    f2 = os.path.join(rep_dir, "K562_gwps_normalized_bulk_01.h5ad")
    if not (os.path.exists(f1) and os.path.exists(f2)):
        print("  (replogle files missing, skipping)")
        return
    X1, g1, p1 = load_replogle(f1)
    X2, g2, p2 = load_replogle(f2)
    print(f"  RPE1 {X1.shape} ({len(set(p1))} perturbations) | K562 {X2.shape} "
          f"({len(set(p2))} perturbations)")

    # these matrices contain +inf (not NaN) in a handful of cells; drop any gene that is
    # non-finite anywhere, or the column z-scoring silently poisons every correlation.
    ok1 = np.isfinite(X1).all(0); ok2 = np.isfinite(X2).all(0)
    g1ok = {g for g, o in zip(g1, ok1) if o}; g2ok = {g for g, o in zip(g2, ok2) if o}
    print(f"  dropped for non-finite values: RPE1 {int((~ok1).sum())}, K562 {int((~ok2).sum())} genes")
    shared_g = sorted((set(g1) & set(g2)) & g1ok & g2ok)
    i1 = {g: i for i, g in enumerate(g1)}; i2 = {g: i for i, g in enumerate(g2)}
    c1 = np.array([i1[g] for g in shared_g]); c2 = np.array([i2[g] for g in shared_g])
    # collapse duplicate perturbations to one profile each
    def collapse(X, pert, cols):
        by = defaultdict(list)
        for r, p in enumerate(pert):
            by[p].append(r)
        names = sorted(by)
        M = np.array([X[np.array(by[n])][:, cols].mean(0) for n in names], np.float64)
        return names, M
    n1, M1 = collapse(X1, p1, c1)
    n2, M2 = collapse(X2, p2, c2)
    shared_p = sorted(set(n1) & set(n2))
    print(f"  shared genes {len(shared_g):,} | shared perturbations {len(shared_p):,}")
    if len(shared_p) < 30:
        print("  (too few shared perturbations)")
        return
    j1 = {n: i for i, n in enumerate(n1)}; j2 = {n: i for i, n in enumerate(n2)}
    R1 = M1[[j1[p] for p in shared_p]]
    R2 = M2[[j2[p] for p in shared_p]]

    def resid(R):
        """Strip the per-gene responsiveness constant — the DE-prior / popularity component — by
        z-scoring each GENE column across perturbations. What survives is, by construction, the
        perturbation-specific part."""
        mu = R.mean(0, keepdims=True); sd = R.std(0, keepdims=True) + 1e-9
        return (R - mu) / sd

    # knocking down gene g trivially lowers gene g in BOTH cell lines; that self-edge would
    # manufacture cross-line agreement out of nothing. Zero it.
    gpos = {g: i for i, g in enumerate(shared_g)}
    for i, p in enumerate(shared_p):
        if p in gpos:
            R1[i, gpos[p]] = 0.0; R2[i, gpos[p]] = 0.0

    # most CRISPRi knockdowns do essentially nothing, so an average over all 2,636 is dominated by
    # null perturbations. Stratify by how much each perturbation actually moved the transcriptome.
    eff = np.minimum(np.abs(R1).mean(1), np.abs(R2).mean(1))
    STRATA = [("all", np.ones(len(eff), bool)),
              ("top-25% effect", eff >= np.quantile(eff, 0.75)),
              ("top-10% effect", eff >= np.quantile(eff, 0.90))]

    for tag, (Aa, Bb) in (("RAW response", (R1, R2)),
                          ("RESIDUAL (per-gene responsiveness removed)", (resid(R1), resid(R2)))):
        Az = (Aa - Aa.mean(1, keepdims=True)) / (Aa.std(1, keepdims=True) + 1e-9)
        Bz = (Bb - Bb.mean(1, keepdims=True)) / (Bb.std(1, keepdims=True) + 1e-9)
        Cfull = (Az @ Bz.T) / Az.shape[1]              # perturbation x perturbation correlation
        print(f"\n  --- {tag} ---")
        for sname, sel in STRATA:
            idx = np.flatnonzero(sel)
            if len(idx) < 20:
                continue
            Cm = Cfull[np.ix_(idx, idx)]
            matched = np.diag(Cm)
            off = Cm[~np.eye(len(Cm), dtype=bool)]
            ranks = []
            for i in range(len(Cm)):
                others = np.delete(Cm[i], i)
                ranks.append(float((matched[i] > others).mean()
                                   + 0.5 * (matched[i] == others).mean()))
            m, lo, hi = cluster_boot(ranks, rng)
            star = "*" if lo > 0.5 else " "
            print(f"    {sname:<15} n={len(idx):>5}  matched r {matched.mean():+.4f}  "
                  f"mismatched r {off.mean():+.4f}  delta {matched.mean() - off.mean():+.4f}  |  "
                  f"retrieval AUROC {m:.4f} [{lo:.4f},{hi:.4f}]{star}  "
                  f"rank-1 {int(np.sum([r == 1.0 for r in ranks]))}/{len(idx)}")
            out.setdefault("partC", {}).setdefault(tag, {})[sname] = dict(
                matched_r=float(matched.mean()), mismatched_r=float(off.mean()),
                retrieval_auroc=m, lo=lo, hi=hi, n=int(len(idx)))

    pc = out.get("partC", {}).get("RESIDUAL (per-gene responsiveness removed)", {})
    best = pc.get("top-10% effect") or pc.get("all")
    if best:
        if best["lo"] > 0.5:
            print("\n  => TF-SPECIFIC signal is REAL and REPRODUCIBLE across cell lines even after")
            print("     the responsiveness constant is removed. The target exists in the DATA,")
            print("     independent of any database or model.")
        else:
            print("\n  => no reproducible TF-specific signal survives across cell lines.")


# Which scores could you actually compute on a NEW system, where the network is unknown? Anything
# derived from DoRothEA's own degrees cannot: it needs the answer to produce the answer.
RUNNABLE = {"co-expression |r|", "random", "model-ESTIMATED degrees", "co-exp ESTIMATED degrees"}


def pick_layer_splithalf(M, A, rows, rng):
    """Collapse a layered probe (L, T, P) to one matrix by choosing the layer on HALF the TFs and
    reporting on the other half.

    A raw best-layer number is a max over L draws, so a 24-layer model beats a 12-layer one for
    nothing (see score_2d.layer_excess). For task metrics there is no permutation ceiling to
    subtract, so the fix is selection on held-out data instead. Returns (matrix, eval_rows, layer).
    """
    r = np.array(rows); rng.shuffle(r)
    sel, ev = r[: len(r) // 2], r[len(r) // 2:]
    best, bl = -1.0, 0
    for Li in range(M.shape[0]):
        S = np.nan_to_num(M[Li])
        p = np.mean([A[t, np.argsort(-S[t])[:20]].mean() for t in sel])
        if p > best:
            best, bl = p, Li
    return np.nan_to_num(M[bl]).astype(float), ev, bl


def combine_layers(M, A, sel_rows, all_rows, rng):
    """IDEA 6 for the TASK metrics: combine a probe across its OWN layers instead of picking one.

    A single layer throws away 23 of 24 measurements. `crosslayer_loto.py` showed that combining
    them beats the best single layer under the 2-D null (0.6698 vs 0.6508). That was an AUROC result
    on matched sets; this is the same idea evaluated on P@20 / hit@10, where the combined score must
    be defined for EVERY candidate, not just matched pairs.

    Two variants, deliberately:
      uniform    — plain mean of per-TF z-scores. Touches NO labels, so nothing can leak; if this
                   wins, layer combination is free.
      supervised — one weight per layer, fitted on the layer-selection half of the TFs and applied
                   to the reporting half. Same split as pick_layer_splithalf, so the supervised
                   variant gets exactly the label budget the single-layer baseline already spent.

    Z-scoring is WITHIN each TF's row, which leaves per-row rankings (and so P@20) unchanged for any
    single layer — it only puts layers on a common scale so a sum is meaningful.
    """
    L = M.shape[0]
    rows = np.array(sorted(set(all_rows) | set(sel_rows)))
    idx = {t: i for i, t in enumerate(rows)}
    Z = np.empty((L, len(rows), M.shape[2]), np.float32)
    for Li in range(L):
        S = np.nan_to_num(M[Li][rows]).astype(np.float32)
        Z[Li] = (S - S.mean(1, keepdims=True)) / (S.std(1, keepdims=True) + 1e-9)
    out = {"uniform": Z.mean(0)}
    try:
        from sklearn.linear_model import LogisticRegression
        Xs, ys = [], []
        for t in sel_rows:
            i = idx[t]
            pos = np.flatnonzero(A[t] == 1)
            neg = rng.choice(np.flatnonzero(A[t] == 0), size=min(len(pos) * 3,
                                                                 int((A[t] == 0).sum())),
                             replace=False)
            cols = np.r_[pos, neg]
            Xs.append(Z[:, i, cols].T)
            ys.append(np.r_[np.ones(len(pos)), np.zeros(len(neg))])
        X = np.vstack(Xs); y = np.concatenate(ys)
        lr = LogisticRegression(C=0.01, max_iter=1000, solver="lbfgs").fit(X, y)
        w = lr.coef_.ravel().astype(np.float32)
        out["supervised"] = np.tensordot(w, Z, axes=(0, 0))
        out["_w"] = w
    except Exception as e:
        print(f"  [combiner] supervised failed: {type(e).__name__} {str(e)[:60]}")
    full = {}
    for k, V in out.items():
        if k == "_w":
            full[k] = V; continue
        F = np.zeros(M.shape[1:], np.float32)
        F[rows] = V
        full[k] = F
    return full


def part_d(pool, tfs, A, indeg, prep, model_npz, layer, rng, out, setsets,
           mats_dir=None, extra_ffn=None, combine=True):
    """TASK-LEVEL utility. NO nulls, NO matched negatives, NO z-scores.

    The controls elsewhere in this file answer 'does the model add anything'. That is a credit
    question, and it is NOT the question a user of a GRN method has. This part asks only: if you
    ACTUALLY RUN the method and read off its output, what do you get? If a trivial baseline wins
    here, the trivial baseline is the method and we should say so.

    Three things a GRN is actually used for:
      D1  forward  — 'give me TF g's targets'   -> precision@20 / recall@100 per TF
      D2  reverse  — 'what regulates gene h?'   -> rank the 654 TFs, report hit@10 and MRR
      D3  coverage — how many DISTINCT genes does the method ever nominate?

    D2 and D3 are where a degree-only score dies without any statistics being invoked: it cannot
    rank TFs at all (it is constant in g), and its union of top-20 lists is 20 genes for the whole
    genome. AUROC hides both, which is exactly why AUROC was the wrong headline metric.
    """
    d = np.load(prep, allow_pickle=True)
    COEX = np.asarray(d["coex"], float)
    T, P = A.shape
    outdeg = A.sum(1).astype(float)
    # D2 (reverse) has its OWN degree confound, the mirror image of D1's: a TF annotated with 7,979
    # targets is a true regulator of most genes, so ranking TFs by out-degree could win D2 for
    # exactly the reason popularity wins D1. Include it, or repeat the mistake in mirror image.
    scores = {
        "popularity: in-deg(h)": np.tile(np.log1p(indeg), (T, 1)),
        "TF out-deg(g)": np.tile(np.log1p(outdeg)[:, None], (1, P)),
        "both degrees": np.log1p(outdeg)[:, None] + np.log1p(indeg)[None, :],
        "co-expression |r|": np.abs(COEX),
        "random": rng.random((T, P)),
    }
    if model_npz and os.path.exists(model_npz):
        M = np.load(model_npz)["ffn"]
        S = np.nan_to_num(M[layer]).astype(float)
        del M
        scores[f"ours314M FFN L{layer}"] = S
        RUNNABLE.add(f"ours314M FFN L{layer}")
        # the model's OWN row main effect: does its D2 win survive removing its per-TF offset?
        scores[f"  ^ row-mean only"] = np.tile(S.mean(1)[:, None], (1, P))
        scores[f"  ^ row-centred"] = S - S.mean(1, keepdims=True)
        # THE DECISIVE ROW. 'both degrees' is computed FROM DoRothEA, so it cannot be run on a
        # network you do not already have — it is the answer key, not a method. This is the best
        # RUNNABLE approximation to it: estimate both degrees from the model's own score matrix,
        # which needs only expression data. The gap between this and 'both degrees' is the real
        # distance between the benchmark's headline number and anything deployable.
        scores["model-ESTIMATED degrees"] = (S.mean(1)[:, None] / (S.mean() + 1e-9)
                                             + S.mean(0)[None, :] / (S.mean() + 1e-9))
        Cz = np.abs(np.asarray(d["coex"], float))
        scores["co-exp ESTIMATED degrees"] = (Cz.mean(1)[:, None] / (Cz.mean() + 1e-9)
                                              + Cz.mean(0)[None, :] / (Cz.mean() + 1e-9))

    print()
    print("=" * 78)
    print("PART D — TASK-LEVEL PERFORMANCE. No nulls, no matched negatives. Just: run it and look.")
    print("=" * 78)
    rows_all = [r for r in range(T) if 20 <= A[r].sum() <= P - 20]
    # ONE fixed split for the whole table: layered probes choose their layer on `sel`, and EVERY
    # method — layered or not — is reported on `rows`. Same TFs for everybody, no free best-of-24.
    _r = np.array(rows_all); np.random.default_rng(SEED).shuffle(_r)
    sel_rows, rows = _r[: len(_r) // 2], sorted(_r[len(_r) // 2:].tolist())
    tgt_rows = np.flatnonzero(indeg >= 1)

    # ---- every other model, from cross_model_attention.py --dump-only
    picked = {}
    bymodel = defaultdict(list)   # model -> [(probe, layered tensor)] for CROSS-PROBE combination
    if mats_dir and os.path.isdir(mats_dir):
        for f in sorted(os.listdir(mats_dir)):
            if not f.endswith(".npz") or f.startswith("._"):
                continue
            lab = f[:-4]
            try:
                z = np.load(os.path.join(mats_dir, f))
            except Exception as e:
                print(f"  [skip] {lab}: {type(e).__name__}"); continue
            for key, nm in (("attention", f"{lab} attn"), ("ffn", f"{lab} FFN"),
                            ("cosine", f"{lab} cosine")):
                if key not in z:
                    continue
                M = z[key]
                if M.shape[-2:] != (T, P):
                    print(f"  [skip] {nm}: shape {M.shape[-2:]} != ({T},{P})"); continue
                if M.ndim == 3:
                    S_, _, bl = pick_layer_splithalf(M, A, sel_rows, np.random.default_rng(SEED))
                    scores[f"{nm} L{bl}"] = S_; RUNNABLE.add(f"{nm} L{bl}")
                    picked[nm] = bl
                    if combine and M.shape[0] > 1:
                        cb = combine_layers(M, A, sel_rows, rows, np.random.default_rng(SEED))
                        for v in ("uniform", "supervised"):
                            if v in cb:
                                scores[f"{nm} COMBINED-{v}"] = cb[v].astype(float)
                                RUNNABLE.add(f"{nm} COMBINED-{v}")
                        bymodel[lab].append((key, np.nan_to_num(M).astype(np.float32)))
                else:
                    scores[nm] = np.nan_to_num(M).astype(float); RUNNABLE.add(nm)
    # ours' directed FFN tensors live in matrices/, not mats/
    for lab, path in (extra_ffn or []):
        if not os.path.exists(path):
            print(f"  [skip] {lab}: {path} absent"); continue
        M = np.load(path)["ffn"]
        if M.shape[-2:] != (T, P):
            print(f"  [skip] {lab}: shape {M.shape[-2:]} != ({T},{P})"); continue
        S_, _, bl = pick_layer_splithalf(M, A, sel_rows, np.random.default_rng(SEED))
        scores[f"{lab} L{bl}"] = S_; RUNNABLE.add(f"{lab} L{bl}"); picked[lab] = bl
        if combine and M.shape[0] > 1:
            cb = combine_layers(M, A, sel_rows, rows, np.random.default_rng(SEED))
            for v in ("uniform", "supervised"):
                if v in cb:
                    scores[f"{lab} COMBINED-{v}"] = cb[v].astype(float)
                    RUNNABLE.add(f"{lab} COMBINED-{v}")
            bymodel[lab.replace(" FFN", "")].append(("ffn", np.nan_to_num(M).astype(np.float32)))
        del M
    # ---- CROSS-PROBE: stack a model's attention layers AND its FFN layers into ONE feature set.
    # Attention and FFN win OPPOSITE directions (1.13B: FFN best forward 0.231, attn best reverse
    # 0.434), so a combiner that sees both has something real to trade off. Table D of
    # COMPARISON_TABLE.md found cross-probe combination HURT under the 2-D AUROC null — worth
    # knowing, but that measured a different quantity on a metric blind to the reverse direction.
    if combine:
        for mdl, parts in bymodel.items():
            if len(parts) < 2:
                continue
            M = np.concatenate([t for _, t in parts], axis=0)
            cb = combine_layers(M, A, sel_rows, rows, np.random.default_rng(SEED))
            tag = "+".join(k for k, _ in parts)
            for v in ("uniform", "supervised"):
                if v in cb:
                    scores[f"{mdl} [{tag}] XPROBE-{v}"] = cb[v].astype(float)
                    RUNNABLE.add(f"{mdl} [{tag}] XPROBE-{v}")
            print(f"  cross-probe {mdl}: {tag} -> {M.shape[0]} layers")
            del M
    if picked:
        print("  split-half selected layers: "
              + ", ".join(f"{k}=L{v}" for k, v in picked.items()))
    print(f"  reported on {len(rows)} held-out TFs (layer selection used the other "
          f"{len(sel_rows)}) and {len(tgt_rows):,} annotated target genes\n")
    hdr = (f"  {'method':<38}{'AUROCr':>8}{'AU3D':>8} |{'P@20':>7}{'95% CI':>16}{'lift':>6}"
           f" |{'hit@10':>7}{'95% CI':>16} |{'distinct':>7}{'RUN?':>6}")
    print(hdr); print("  " + "-" * (len(hdr) - 2))
    base_rate = float(A[rows].mean())
    res_d = {}
    for name, S in scores.items():
        p20, r100, nominated = [], [], set()
        for r in rows:
            o = np.argsort(-S[r])
            top20 = o[:20]; top100 = o[:100]
            p20.append(float(A[r, top20].mean()))
            r100.append(float(A[r, top100].sum() / max(1, A[r].sum())))
            nominated.update(top20.tolist())
        # reverse task: for each annotated target, rank TFs by their score for it
        hits, mrr = [], []
        Ssub = S[:, tgt_rows]
        for jj, h in enumerate(tgt_rows):
            col = Ssub[:, jj]
            true_tf = np.flatnonzero(A[:, h])
            if len(true_tf) == 0 or len(true_tf) == T:
                continue
            order = np.argsort(-col)
            rank_of = np.empty(T, int); rank_of[order] = np.arange(T)
            best = int(rank_of[true_tf].min())
            hits.append(1.0 if best < 10 else 0.0)
            mrr.append(1.0 / (best + 1))
        m_p20 = float(np.mean(p20))
        # CIs by CLUSTER bootstrap: P@20 resamples TFs, hit@10 resamples TARGET GENES. Those are the
        # units of independence for each metric (a per-pair bootstrap is invalid here — see
        # cluster_boot). Needed before any head-to-head is quoted: 0.434 vs 0.410 is not a win
        # without them.
        _rb = np.random.default_rng(SEED)
        _, p20_lo, p20_hi = cluster_boot(p20, _rb, B=1000)
        _, h10_lo, h10_hi = cluster_boot(hits, _rb, B=1000)
        # the SAME methods scored with the SAME AUROC the rest of the project quotes, so the two
        # families of number sit in one table and the re-ordering between them is visible.
        au = {}
        for nm, S_ in setsets.items():
            au[nm] = float(np.mean([auroc(S[r][pp], S[r][nn]) for r, pp, nn in S_]))
        res_d[name] = dict(p20=m_p20, r100=float(np.mean(r100)), lift=m_p20 / base_rate,
                           tf_hit10=float(np.mean(hits)), tf_mrr=float(np.mean(mrr)),
                           distinct=len(nominated), auroc=au, runnable=name in RUNNABLE,
                           p20_ci=[p20_lo, p20_hi], hit10_ci=[h10_lo, h10_hi])
        v = res_d[name]
        print(f"  {name:<38}{au['raw']:>8.3f}{au['3D']:>8.3f} |{v['p20']:>7.3f}"
              f" [{p20_lo:.3f},{p20_hi:.3f}]{v['lift']:>6.2f}x |{v['tf_hit10']:>7.3f}"
              f" [{h10_lo:.3f},{h10_hi:.3f}] |{v['distinct']:>7,}{'  yes' if v['runnable'] else '   NO':>6}")
    print(f"\n  (base rate = {base_rate:.3f}: the chance a random gene is a target of a random TF.")
    print( "   'distinct genes' = size of the union of every TF's top-20 list. A method that names")
    print( "   the same genes for every TF has no TF-specificity, whatever its AUROC.)")
    out["partD"] = dict(base_rate=base_rate, n_tf=len(rows), n_targets=int(len(tgt_rows)),
                        methods=res_d)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True)
    ap.add_argument("--replogle-dir", required=True)
    ap.add_argument("--model-npz", default=None)
    ap.add_argument("--layer", type=int, default=9)
    ap.add_argument("--parts", default="abcd")
    ap.add_argument("--mats-dir", default=None)
    ap.add_argument("--no-combine", action="store_true")
    ap.add_argument("--extra-ffn", nargs="+", default=[], help="label=path.npz")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)
    out = {}
    if "a" in args.parts or "d" in args.parts:
        pool, tfs, A, indeg, setsets = parts_ab(args.prep, rng, out, do_b="b" in args.parts)
        if "d" in args.parts:
            xf = [tuple(x.split("=", 1)) for x in args.extra_ffn]
            part_d(pool, tfs, A, indeg, args.prep, args.model_npz, args.layer, rng, out, setsets,
                   mats_dir=args.mats_dir, extra_ffn=xf, combine=not args.no_combine)
    if "c" in args.parts:
        part_c(args.replogle_dir, rng, out)
    json.dump(out, open(args.out, "w"), indent=1, default=float)
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
