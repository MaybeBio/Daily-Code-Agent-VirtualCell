"""
SAE paper replication -- STAGE E: STRING in the annotation libraries, and cross-layer highways.

  #4 (completed)  add STRING to the gene-set libraries, so all FIVE the paper uses are present:
                  GO BP, KEGG, Reactome, TRRUST, STRING. Reported with and without STRING so its
                  contribution is visible rather than folded in.
  #10             cross-layer information highways -- functional connectivity between features at
                  different layers, measured by pointwise mutual information.
                  paper (Geneformer): L0->L5 97.4% of features are highways, L5->L11 98.4%,
                  L11->L17 99.8%; mean max PMI 6.61-6.79; individual links above 10.
                  paper (scGPT): upstream 86.6-95.5%, downstream 62.9-95.7%, a progressive
                  bottleneck.

THE CONTROL THE PAPER DOES NOT RUN, and it decides this one.
"Is this feature a highway?" is answered by taking the MAXIMUM PMI over every feature in the target
layer. That is a maximum over about 4,000 comparisons, and a maximum over 4,000 draws is large even
when nothing is connected. So every layer pair here is also computed with the CELL ORDER SHUFFLED in
the downstream layer, which destroys any real coupling while preserving each feature's activation
rate exactly. The highway percentage is then reported against that null, not against zero.

PMI also has a hard ceiling set by how sparse the binarisation is: with activation rate p the most
two features can score is -log(p). At the 99th percentile that ceiling is 4.61. The paper reports
mean max PMI of 6.6-6.8, which implies a much sparser binarisation than ours, so the ABSOLUTE PMI
values are not comparable between the two studies. The highway PERCENTAGE, measured against its own
null, is.
"""
import argparse, gzip, json, os, sys, time
import numpy as np

sys.path.insert(0, "/workspace")


def log(*a):
    print(*a, flush=True)


def string_sets(links_gz, info_gz, min_score=700, min_members=5):
    """Each protein's high-confidence STRING neighbourhood, as a gene-symbol set."""
    name = {}
    with gzip.open(info_gz, "rt") as fh:
        next(fh)
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 2:
                name[p[0]] = p[1].upper()
    nbr = {}
    with gzip.open(links_gz, "rt") as fh:
        next(fh)
        for line in fh:
            p = line.split()
            if len(p) < 3:
                continue
            if int(p[2]) < min_score:
                continue
            a, b = name.get(p[0]), name.get(p[1])
            if not a or not b:
                continue
            nbr.setdefault(a, set()).add(b)
            nbr.setdefault(b, set()).add(a)
    out = {}
    for g, s in nbr.items():
        s = s | {g}
        if len(s) >= min_members:
            out["STRING_" + g] = s
    return out


def enrich_count(feat_genes, gene_sets, background, min_hits=3):
    from scipy.stats import hypergeom
    N = len(background)
    annotated, n_terms = 0, 0
    for genes in feat_genes:
        gs = set(genes) & background
        if len(gs) < min_hits:
            continue
        pv = []
        for term, members in gene_sets.items():
            m = members & background
            if len(m) < 5:
                continue
            k = len(gs & m)
            if k < min_hits:
                continue
            pv.append(hypergeom.sf(k - 1, N, len(m), len(gs)))
        if not pv:
            continue
        pv = np.sort(np.array(pv))
        q = pv * len(pv) / np.arange(1, len(pv) + 1)
        h = int((q < 0.05).sum())
        if h:
            annotated += 1; n_terms += h
    return annotated, n_terms


def matched_null(feat_genes, gene_sets, background, rng):
    bg = sorted(background)
    shuf = [list(rng.choice(bg, len(set(g)), replace=False)) for g in feat_genes]
    return enrich_count(shuf, gene_sets, background)[0]


def binarise(act, pct=99.0):
    thr = np.percentile(act, pct, axis=0, keepdims=True)
    return act > thr


def cross_pmi(Aa, Ab, chunk=512):
    """max PMI from every feature in layer A to any feature in layer B."""
    n = Aa.shape[0]
    pa = Aa.mean(0); pb = Ab.mean(0)
    live_a = pa > 0; live_b = pb > 0
    Aa = Aa[:, live_a]; Ab = Ab[:, live_b]
    pa = pa[live_a]; pb = pb[live_b]
    best = np.full(Aa.shape[1], -np.inf, np.float32)
    Bf = Ab.astype(np.float32)
    for i in range(0, Aa.shape[1], chunk):
        sl = slice(i, i + chunk)
        C = (Aa[:, sl].astype(np.float32).T @ Bf) / n
        P = np.outer(pa[sl], pb)
        with np.errstate(divide="ignore", invalid="ignore"):
            M = np.log(np.where(C > 0, C, np.nan) / P)
        M = np.nan_to_num(M, nan=-np.inf, posinf=-np.inf, neginf=-np.inf)
        best[sl] = M.max(1)
    return best[np.isfinite(best)], int(live_a.sum()), int(live_b.sum())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="/workspace/sae_atlas_full")
    ap.add_argument("--cache", default="/workspace/t141_data")
    ap.add_argument("--pairs", default="0-5,5-10,10-17,17-24,0-24")
    ap.add_argument("--ann-layers", default="0,5,10,14,20,24")
    ap.add_argument("--pct", type=float, default=99.0)
    ap.add_argument("--out", default="/workspace/out/sae_stageE.json")
    args = ap.parse_args()
    t0 = time.time()
    rep = {}
    log("=" * 100)
    log("SAE replication -- STAGE E: STRING library, and cross-layer information highways")
    log("=" * 100)

    # ---------- STRING ----------------------------------------------------------------
    st = string_sets(os.path.join(args.cache, "string_links.txt.gz"),
                     os.path.join(args.cache, "string_info.txt.gz"))
    log("  STRING: %d neighbourhood sets at combined_score >= 700" % len(st))

    libs = {}
    for fn in ("go_bp.gmt", "kegg.gmt", "reactome.gmt"):
        p = "/workspace/%s" % fn
        if os.path.exists(p):
            for line in open(p):
                q = line.rstrip("\n").split("\t")
                if len(q) > 2:
                    libs[q[0]] = set(x.split(",")[0].strip().upper() for x in q[2:] if x.strip())
    tr = {}
    for line in open(os.path.join(args.cache, "trrust_human.tsv")):
        p = line.rstrip("\n").split("\t")
        if len(p) >= 2:
            tr.setdefault("TRRUST_" + p[0].upper(), set()).add(p[1].upper())
    libs.update({k: v for k, v in tr.items() if len(v) >= 3})
    log("  four-library baseline: %d sets;  with STRING: %d sets" % (len(libs), len(libs) + len(st)))

    fg = {}
    for L in [int(x) for x in args.ann_layers.split(",")]:
        fg[L] = json.load(open(os.path.join(args.dir, "featgenes_L%d.json" % L)))
    background = set()
    for L in fg:
        for g in fg[L]:
            background |= set(g)
    log("  background: %d genes the model sees" % len(background))

    with_str = dict(libs); with_str.update(st)
    rng = np.random.default_rng(0)
    log("\n  #4 ANNOTATION WITH AND WITHOUT STRING (both against a distinct-gene matched floor)")
    log("  %-6s %22s %22s" % ("layer", "4 libraries", "5 libraries (+STRING)"))
    log("  %-6s %10s %10s %10s %10s" % ("", "annot", "floor", "annot", "floor"))
    ann = {}
    for L in sorted(fg):
        n = len(fg[L])
        a4, _ = enrich_count(fg[L], libs, background)
        f4 = matched_null(fg[L], libs, background, rng)
        a5, t5 = enrich_count(fg[L], with_str, background)
        f5 = matched_null(fg[L], with_str, background, rng)
        ann["L%d" % L] = {"annot4": 100.0 * a4 / n, "floor4": 100.0 * f4 / n,
                          "annot5": 100.0 * a5 / n, "floor5": 100.0 * f5 / n,
                          "ratio4": a4 / max(f4, 1e-9), "ratio5": a5 / max(f5, 1e-9)}
        log("  L%-5d %9.1f%% %9.1f%% %9.1f%% %9.1f%%"
            % (L, 100.0 * a4 / n, 100.0 * f4 / n, 100.0 * a5 / n, 100.0 * f5 / n))
    rep["annotation"] = ann
    r4 = np.mean([v["ratio4"] for v in ann.values()])
    r5 = np.mean([v["ratio5"] for v in ann.values()])
    log("  mean ratio to floor: %.2fx without STRING, %.2fx with it" % (r4, r5))
    log("  paper uses all five libraries and reports no floor at all.")

    # ---------- cross-layer highways ---------------------------------------------------
    log("\n  #10 CROSS-LAYER INFORMATION HIGHWAYS (PMI, %.1fth percentile binarisation)" % args.pct)
    ceiling = -np.log(1 - args.pct / 100.0)
    log("  PMI ceiling at this sparsity: %.2f. The paper reports mean max PMI 6.6-6.8, which needs" % ceiling)
    log("  a much sparser binarisation, so absolute PMI is not comparable -- the %% is.")
    log("  %-10s %12s %12s %14s %16s" % ("pair", "mean maxPMI", "null maxPMI", "highways", "null highways"))
    hw = {}
    for pr in args.pairs.split(","):
        a_, b_ = [int(x) for x in pr.split("-")]
        Aa = binarise(np.load(os.path.join(args.dir, "percell_L%d.npy" % a_)).astype(np.float32), args.pct)
        Ab = binarise(np.load(os.path.join(args.dir, "percell_L%d.npy" % b_)).astype(np.float32), args.pct)
        real, la, lb = cross_pmi(Aa, Ab)
        idx = np.random.default_rng(0).permutation(Ab.shape[0])
        null, _, _ = cross_pmi(Aa, Ab[idx])
        thr = 0.5 * ceiling
        hw[pr] = {"mean_max_pmi": float(real.mean()), "null_mean_max_pmi": float(null.mean()),
                  "pct_highway": float(100 * (real > thr).mean()),
                  "null_pct_highway": float(100 * (null > thr).mean()),
                  "live_a": la, "live_b": lb, "threshold": float(thr)}
        log("  L%-2d->L%-4d %12.2f %12.2f %13.1f%% %15.1f%%"
            % (a_, b_, real.mean(), null.mean(), 100 * (real > thr).mean(),
               100 * (null > thr).mean()))
    rep["highways"] = hw
    rep["pmi_ceiling"] = float(ceiling)
    log("\n  The null column is a maximum over ~4,000 shuffled comparisons. Any highway percentage")
    log("  at or below it is a selection effect, not connectivity.")

    with open(args.out, "w") as fh:
        json.dump(rep, fh, indent=2, default=float)
    log("\nwrote %s  (%.1f min)" % (args.out, (time.time() - t0) / 60))
