"""
Bioinformatics 42(7) btag379 (causal circuit tracing) -- the analyses our CT run did not cover.

Already done: the tracing pipeline itself (CT, 8.6M possible edges), inhibitory dominance, hub
features, and the CRISPRi validation (CIRCUIT-CRISPRI). Covered here, all off the saved graph:

  #2  effect-size distribution           paper: mean |d| 1.05, median 0.92, 41.4% above 1, 4.3% above 2
  #5  ontology coherence + SELECTION BIAS paper: annotation-selected 50.9-68.5% share a term
                                          (2.9-6.2x over null) BUT random features 21.5-26.3%
  #6  marginal co-expression independence paper: R^2 0.0095, Spearman 0.133 -- "beyond correlation"
  #7  propagation depth                   paper: Geneformer L0 keeps >200 edges for 5 layers
  #10 disease-domain centrality           paper: disease 14 edges vs non-disease 3, p 1.2e-11
  #12 direct vs indirect targets          paper: direct +0.89pp vs indirect +0.03pp, a 30x ratio
  #13 annotation-free domain pairs        paper: 80.5% of annotated edges are novel pairs
  #14 gene-level novelty                  paper: 975,369 predictions, 98.7% candidate novel

THE DIFFERENCE THROUGHOUT. Half of our graph is a control arm the paper does not have: every real
feature ablation is paired with an EQUAL-NORM RANDOM DIRECTION at the same positions (is_real = 0).
So every number below is computed on BOTH arms. On the CRISPRi test that control already turned a
headline into nothing. Any statistic that looks the same in both arms is a property of removing a
vector, not of the circuit.
"""
import argparse, json, os, sys, time, warnings
import numpy as np
from scipy.stats import mannwhitneyu, spearmanr, pearsonr, hypergeom

warnings.filterwarnings("ignore")
sys.path.insert(0, "/workspace")

DISEASE = ["cancer", "tumor", "tumour", "oncogen", "apoptosis", "immune", "inflamm", "interferon",
           "leukemia", "leukaemia", "neurodegener", "diabet", "fibrosis"]


def log(*a):
    print(*a, flush=True)


def load_lib(p):
    out = {}
    if not os.path.exists(p):
        return out
    for line in open(p):
        q = line.rstrip("\n").split("\t")
        if len(q) > 2:
            out[q[0]] = set(x.split(",")[0].strip().upper() for x in q[2:] if x.strip())
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--graph", default="/workspace/out/c2_full_graph.npz")
    ap.add_argument("--out", default="/workspace/out/circuit_rest.json")
    args = ap.parse_args()
    t0 = time.time(); rng = np.random.default_rng(0)
    log("=" * 100)
    log("Causal circuit tracing paper -- the analyses CT did not cover")
    log("=" * 100)
    z = np.load(args.graph, allow_pickle=True)
    E = z["edges"]; V = z["vals"]
    real = E[:, 4] == 1
    d = V[:, 0]; cons = V[:, 1]
    log("  %s edges: %s real, %s equal-norm random control"
        % (format(len(E), ","), format(int(real.sum()), ","), format(int((~real).sum()), ",")))
    genes = {}
    for k in z.files:
        if k.startswith("genes_L"):
            genes[int(k[7:])] = [set(x.split("|")) - {""} for x in z[k]]
    rep = {}

    # ---------- #2 effect-size distribution -------------------------------------------
    log("\n  #2 EFFECT SIZE  (paper: mean |d| 1.05, median 0.92, 41.4%% above 1, 4.3%% above 2)")
    log("     %-10s %8s %8s %10s %10s" % ("arm", "mean|d|", "median", ">1.0", ">2.0"))
    for nm, m in (("real", real), ("random", ~real)):
        a = np.abs(d[m])
        rep.setdefault("effect_size", {})[nm] = {
            "mean": float(a.mean()), "median": float(np.median(a)),
            "pct_gt1": float(100 * (a > 1).mean()), "pct_gt2": float(100 * (a > 2).mean())}
        log("     %-10s %8.3f %8.3f %9.1f%% %9.1f%%"
            % (nm, a.mean(), np.median(a), 100 * (a > 1).mean(), 100 * (a > 2).mean()))

    # ---------- #7 propagation depth ---------------------------------------------------
    log("\n  #7 PROPAGATION DEPTH  (paper: L0 features keep >200 edges for 5 downstream layers)")
    log("     %-10s %-8s %s" % ("arm", "src", "edges per source feature, by target layer"))
    for nm, m in (("real", real), ("random", ~real)):
        for src in sorted(set(E[m][:, 0]))[:2]:
            sub = E[m & (E[:, 0] == src)]
            nfeat = len(set(sub[:, 1]))
            per = []
            for tl in sorted(set(sub[:, 2])):
                per.append((int(tl), int((sub[:, 2] == tl).sum()) / max(nfeat, 1)))
            rep.setdefault("propagation", {})["%s_L%d" % (nm, src)] = per
            log("     %-10s L%-7d %s" % (nm, src, " ".join("L%d:%.0f" % x for x in per[:8])))

    # ---------- #5 ontology coherence, with the selection-bias control -----------------
    libs = {}
    for fn in ("go_bp.gmt", "kegg.gmt", "reactome.gmt"):
        libs.update(load_lib("/workspace/%s" % fn))
    log("\n  #5 ONTOLOGY COHERENCE  (paper: selected features 50.9-68.5%%, RANDOM features 21.5-26.3%%)")

    def term_sets(gset):
        return {t for t, mem in libs.items() if len(mem & gset) >= 3}

    cache = {}

    def terms_of(layer, feat):
        key = (layer, feat)
        if key not in cache:
            g = genes.get(layer, [set()])[feat] if feat < len(genes.get(layer, [])) else set()
            cache[key] = term_sets(g) if len(g) >= 3 else set()
        return cache[key]

    for nm, m in (("real", real), ("random", ~real)):
        idx = np.where(m)[0]
        idx = rng.choice(idx, min(4000, len(idx)), replace=False)
        shared, testable = 0, 0
        for i in idx:
            a = terms_of(int(E[i, 0]), int(E[i, 1]))
            b = terms_of(int(E[i, 2]), int(E[i, 3]))
            if not a or not b:
                continue
            testable += 1
            shared += int(len(a & b) > 0)
        pct = 100.0 * shared / max(testable, 1)
        # the selection-bias control: same question on RANDOM feature pairs from the same layers
        # The first version drew only 200 random feature pairs and most were unusable, giving a
        # degenerate baseline of 100.0%. 4000 draws, and the count of usable ones is reported.
        nl = []
        for _ in range(4000):
            i = idx[rng.integers(len(idx))]
            la, lb = int(E[i, 0]), int(E[i, 2])
            fa = rng.integers(len(genes.get(la, [1])))
            fb = rng.integers(len(genes.get(lb, [1])))
            a = terms_of(la, int(fa)); b = terms_of(lb, int(fb))
            if a and b:
                nl.append(int(len(a & b) > 0))
        base = 100.0 * float(np.mean(nl)) if len(nl) >= 100 else np.nan
        rep.setdefault("ontology", {})[nm] = {"pct_shared": pct, "testable": testable,
                                              "random_feature_pct": base,
                                              "n_baseline_draws": len(nl),
                                              "enrichment": pct / max(base, 1e-9)}
        log("     %-8s edges sharing a term %5.1f%% (n=%d)   random feature pairs %5.1f%% (n=%d)   enrichment %.2fx"
            % (nm, pct, testable, base, len(nl), pct / max(base, 1e-9)))

    # ---------- #13 / #14 novelty ------------------------------------------------------
    log("\n  #13/#14 NOVELTY  (paper: 80.5%% of domain pairs novel; 98.7%% of gene pairs novel)")
    known = set()
    for line in open("/workspace/t141_data/trrust_human.tsv"):
        p = line.rstrip("\n").split("\t")
        if len(p) >= 2:
            known.add((p[0].upper(), p[1].upper()))
    for nm, m in (("real", real), ("random", ~real)):
        idx = np.where(m)[0]
        idx = rng.choice(idx, min(3000, len(idx)), replace=False)
        tot, hit = 0, 0
        for i in idx:
            ga = genes.get(int(E[i, 0]), [set()])[int(E[i, 1])] if int(E[i, 1]) < len(genes.get(int(E[i, 0]), [])) else set()
            gb = genes.get(int(E[i, 2]), [set()])[int(E[i, 3])] if int(E[i, 3]) < len(genes.get(int(E[i, 2]), [])) else set()
            for a in list(ga)[:6]:
                for b in list(gb)[:6]:
                    if a == b:
                        continue
                    tot += 1
                    hit += int((a, b) in known or (b, a) in known)
        rep.setdefault("novelty", {})[nm] = {"pairs": tot, "known_pct": 100.0 * hit / max(tot, 1)}
        log("     %-8s %s gene pairs, %.2f%% already in TRRUST, %.2f%% candidate novel"
            % (nm, format(tot, ","), 100.0 * hit / max(tot, 1), 100 - 100.0 * hit / max(tot, 1)))

    # ---------- #6 marginal co-expression independence ---------------------------------
    log("\n  #6 CO-EXPRESSION INDEPENDENCE  (paper: R^2 0.0095, Spearman 0.133 -- 'beyond correlation')")
    try:
        from run_eval import load
        Xc, _, _, varc = load("/workspace/data/immune.h5ad", 1200)
        Xd = np.asarray(Xc.todense() if hasattr(Xc, "todense") else Xc, np.float32)
        Xd = np.log1p(Xd / np.maximum(Xd.sum(1, keepdims=True), 1) * 1e4)
        col = {str(v).upper(): i for i, v in enumerate(varc)}
        for nm, m in (("real", real), ("random", ~real)):
            idx = np.where(m)[0]
            idx = rng.choice(idx, min(2500, len(idx)), replace=False)
            xs, ys = [], []
            for i in idx:
                ga = genes.get(int(E[i, 0]), [set()])[int(E[i, 1])] if int(E[i, 1]) < len(genes.get(int(E[i, 0]), [])) else set()
                gb = genes.get(int(E[i, 2]), [set()])[int(E[i, 3])] if int(E[i, 3]) < len(genes.get(int(E[i, 2]), [])) else set()
                aa = [col[g] for g in list(ga)[:4] if g in col]
                bb = [col[g] for g in list(gb)[:4] if g in col]
                if not aa or not bb:
                    continue
                best = 0.0
                for u_ in aa:
                    for v_ in bb:
                        if u_ == v_:
                            continue
                        c_ = abs(np.corrcoef(Xd[:, u_], Xd[:, v_])[0, 1])
                        if np.isfinite(c_):
                            best = max(best, c_)
                xs.append(best); ys.append(abs(d[i]))
            if len(xs) > 100:
                r_ = pearsonr(xs, ys); sp_ = spearmanr(xs, ys)
                rep.setdefault("coexpr_independence", {})[nm] = {
                    "r2": float(r_.statistic ** 2), "spearman": float(sp_.statistic), "n": len(xs)}
                log("     %-8s R^2 %.4f   Spearman %+.4f   (n=%d edges)"
                    % (nm, r_.statistic ** 2, sp_.statistic, len(xs)))
    except Exception as e:
        log("     could not run: %s" % str(e)[:90])

    # ---------- #10 disease-domain centrality ------------------------------------------
    log("\n  #10 DISEASE CENTRALITY  (paper: disease domains 14 edges vs non-disease 3, p 1.2e-11)")
    for nm, m in (("real", real), ("random", ~real)):
        sub = E[m]
        deg = {}
        for r_ in sub:
            deg[(int(r_[0]), int(r_[1]))] = deg.get((int(r_[0]), int(r_[1])), 0) + 1
        dis, non = [], []
        for (l_, f_), c in deg.items():
            t = terms_of(l_, f_)
            isd = any(any(k in x.lower() for k in DISEASE) for x in t)
            (dis if isd else non).append(c)
        if len(dis) > 5 and len(non) > 5:
            u = mannwhitneyu(dis, non, alternative="greater")
            rep.setdefault("disease", {})[nm] = {"disease_median": float(np.median(dis)),
                                                 "other_median": float(np.median(non)),
                                                 "p": float(u.pvalue), "n_disease": len(dis)}
            log("     %-8s disease-linked features median %.0f edges vs %.0f  (p %.2e, n=%d)"
                % (nm, np.median(dis), np.median(non), u.pvalue, len(dis)))

    with open(args.out, "w") as fh:
        json.dump(rep, fh, indent=2, default=float)
    log("\n" + "=" * 100)
    o = rep.get("ontology", {})
    if "real" in o and "random" in o:
        log("  The control the paper does not run: an equal-norm random direction gives %.1f%% edge")
        log("  coherence against the real arm's %.1f%%." % (o["random"]["pct_shared"], o["real"]["pct_shared"])
            if False else "  real %.1f%% vs random-direction arm %.1f%%"
            % (o["real"]["pct_shared"], o["random"]["pct_shared"]))
    log("\nwrote %s  (%.1f min)" % (args.out, (time.time() - t0) / 60))
