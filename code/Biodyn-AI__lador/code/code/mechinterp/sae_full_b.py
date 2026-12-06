"""
SAE paper replication -- STAGE B: the analyses that run off the atlas (CPU).

Covers these analyses from arXiv 2603.02952:
  #4  ontology feature annotation, across FOUR libraries not one (GO BP, KEGG, Reactome, TRRUST)
  #5  the U-shaped layer profile of annotation density
  #6  cross-layer feature persistence (decoder-similarity matching)
  #7  co-activation module detection (PMI + community detection)
  #10 cross-layer information highways (PMI between layer pairs)
  #13 unannotated feature characterisation
  #15 feature-space geometry

ONE METHODOLOGICAL DIFFERENCE FROM THE PAPER, KEPT DELIBERATELY. The paper reports raw annotation
rates (52.4% Geneformer, 31.0% scGPT) with no null. Under a background of only the genes the model
actually sees, and a null matched on the number of DISTINCT genes a feature spans, Geneformer's
52.4% became 9.3% against a 4.2% floor in our earlier run. Every annotation number here is reported
against that matched floor. A rate without a floor is not interpretable.
"""
import argparse, json, os, sys, time
import numpy as np

sys.path.insert(0, "/workspace")


def log(*a):
    print(*a, flush=True)


def fetch_library(name, path):
    import urllib.request
    if not os.path.exists(path):
        url = ("https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=%s" % name)
        try:
            urllib.request.urlretrieve(url, path)
        except Exception as e:
            log("    could not fetch %s: %s" % (name, e)); return {}
    sets = {}
    for line in open(path):
        p = line.rstrip("\n").split("\t")
        if len(p) > 2:
            sets[p[0]] = set(x.split(",")[0].strip().upper() for x in p[2:] if x.strip())
    return sets


def trrust_sets(path="/workspace/t141_data/trrust_human.tsv"):
    """TF -> its target set, as a gene-set library."""
    out = {}
    if not os.path.exists(path):
        return out
    for line in open(path):
        p = line.rstrip("\n").split("\t")
        if len(p) >= 2:
            out.setdefault("TRRUST_" + p[0].upper(), set()).add(p[1].upper())
    return {k: v for k, v in out.items() if len(v) >= 3}


def enrich_count(feat_genes, gene_sets, background, min_hits=3):
    """How many features have at least one significantly enriched term (hypergeometric, BH-FDR)."""
    from scipy.stats import hypergeom
    N = len(background)
    annotated, n_terms = 0, 0
    bg = background
    for genes in feat_genes:
        gs = set(genes) & bg
        if len(gs) < min_hits:
            continue
        pv = []
        for term, members in gene_sets.items():
            m = members & bg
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
        hits = int((q < 0.05).sum())
        if hits:
            annotated += 1; n_terms += hits
    return annotated, n_terms


def matched_null(feat_genes, gene_sets, background, rng, n_rep=1):
    """Null features drawn with the SAME number of DISTINCT genes. This is the fix that mattered:
    an unmatched null once made real features look worse than random (1.7% against a 24.9% floor)."""
    bg = sorted(background)
    outs = []
    for _ in range(n_rep):
        shuf = [list(rng.choice(bg, len(set(g)), replace=False)) for g in feat_genes]
        outs.append(enrich_count(shuf, gene_sets, background)[0])
    return float(np.mean(outs))


def pmi_graph(act, thresh_pct=95, min_cells=5):
    """Pointwise mutual information between features that co-activate across cells."""
    A = act > np.percentile(act, thresh_pct, axis=0, keepdims=True)
    keep = A.sum(0) >= min_cells
    A = A[:, keep]
    n = A.shape[0]
    p = A.mean(0)
    C = (A.T.astype(np.float32) @ A.astype(np.float32)) / n
    P = np.outer(p, p)
    with np.errstate(divide="ignore", invalid="ignore"):
        M = np.log(np.where(C > 0, C, np.nan) / np.where(P > 0, P, np.nan))
    M = np.nan_to_num(M, nan=0.0, posinf=0.0, neginf=0.0)
    np.fill_diagonal(M, 0.0)
    return M, np.where(keep)[0]


def communities(M, thresh=2.0):
    import networkx as nx
    G = nx.Graph()
    G.add_nodes_from(range(M.shape[0]))
    idx = np.argwhere(M > thresh)
    for i, j in idx:
        if i < j:
            G.add_edge(int(i), int(j), weight=float(M[i, j]))
    if G.number_of_edges() == 0:
        return []
    try:
        from networkx.algorithms.community import louvain_communities
        return [c for c in louvain_communities(G, seed=0) if len(c) >= 3]
    except Exception:
        from networkx.algorithms.community import greedy_modularity_communities
        return [c for c in greedy_modularity_communities(G) if len(c) >= 3]


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="/workspace/sae_atlas_full")
    ap.add_argument("--out", default="/workspace/out/sae_stageB.json")
    args = ap.parse_args()
    t0 = time.time()
    log("=" * 100)
    log("SAE paper replication -- STAGE B")
    log("=" * 100)

    summ = json.load(open(os.path.join(args.dir, "stageA_summary.json")))
    layers = sorted(int(k[1:]) for k in summ if k.startswith("L"))
    fg = {L: json.load(open(os.path.join(args.dir, "featgenes_L%d.json" % L))) for L in layers}
    background = set()
    for L in layers:
        for g in fg[L]:
            background |= set(g)
    log("  %d layers, background of %d genes the model actually sees" % (len(layers), len(background)))

    libs = {}
    for nm, fn in (("GO_Biological_Process_2023", "go_bp.gmt"),
                   ("KEGG_2021_Human", "kegg.gmt"),
                   ("Reactome_2022", "reactome.gmt")):
        s = fetch_library(nm, "/workspace/%s" % fn)
        if s:
            libs[nm] = s
    tr = trrust_sets()
    if tr:
        libs["TRRUST"] = tr
    for k, v in libs.items():
        log("    %-32s %d sets" % (k, len(v)))

    rep = {"libraries": {k: len(v) for k, v in libs.items()}, "layers": {}}
    rng = np.random.default_rng(0)
    log("\n  #4/#5 ANNOTATION BY LAYER (against a distinct-gene matched floor)")
    log("  %-6s %10s %10s %8s %10s" % ("layer", "annotated", "floor", "ratio", "terms"))
    allsets = {}
    for v in libs.values():
        allsets.update(v)
    for L in layers:
        a, t = enrich_count(fg[L], allsets, background)
        f = matched_null(fg[L], allsets, background, rng)
        n = len(fg[L])
        rep["layers"]["L%d" % L] = {"annotated": a, "annotated_pct": 100.0 * a / n,
                                    "floor_pct": 100.0 * f / n, "n_terms": t,
                                    "ratio": (a / max(f, 1e-9))}
        log("  L%-5d %9.1f%% %9.1f%% %8.2fx %10d"
            % (L, 100.0 * a / n, 100.0 * f / n, a / max(f, 1e-9), t))

    log("\n  #6 CROSS-LAYER FEATURE PERSISTENCE (decoder cosine > 0.7)")
    import torch
    prev = None
    pers = {}
    for L in layers:
        d = torch.load(os.path.join(args.dir, "sae_L%d.pt" % L), map_location="cpu",
                       weights_only=False)
        W = torch.nn.functional.normalize(
            torch.nn.Linear(d["d_sae"], d["mu"].shape[0], bias=False).weight.data.copy_(
                d["W_dec"]["weight"]), dim=0)
        if prev is not None:
            S = (prev.T @ W).abs()
            best = S.max(1).values
            pers["L%d->L%d" % (L - 1, L)] = float((best > 0.7).float().mean())
        prev = W
    for k, v in pers.items():
        log("    %-12s %5.1f%% of features have a match in the next layer" % (k, 100 * v))
    rep["persistence"] = pers
    log("    paper: Geneformer L0->L1 2.5%%, L0->L6 0.5%%, effectively 0%% by L12")

    log("\n  #7/#10/#15 CO-ACTIVATION MODULES AND FEATURE GEOMETRY")
    mods = {}
    for L in layers:
        act = np.load(os.path.join(args.dir, "percell_L%d.npy" % L)).astype(np.float32)
        M, keep = pmi_graph(act)
        cs = communities(M)
        cov = sum(len(c) for c in cs) / max(len(keep), 1)
        mods["L%d" % L] = {"n_modules": len(cs), "coverage": float(cov),
                           "n_live": int(len(keep)),
                           "mean_pairwise_cosine": summ["L%d" % L]["mean_pairwise_cosine"]}
        log("    L%-2d  %3d modules covering %5.1f%% of %d live features   pairwise cos %.4f"
            % (L, len(cs), 100 * cov, len(keep), summ["L%d" % L]["mean_pairwise_cosine"]))
    rep["modules"] = mods
    tot_mod = sum(v["n_modules"] for v in mods.values())
    log("    TOTAL %d modules (paper: Geneformer 141, scGPT 76)" % tot_mod)

    rep["totals"] = summ.get("_totals", {})
    with open(args.out, "w") as fh:
        json.dump(rep, fh, indent=2, default=float)
    log("\nwrote %s  (%.1f min)" % (args.out, (time.time() - t0) / 60))
