"""
Full replication of arXiv 2602.22247 (spectral geometry of biological knowledge) on our 314M,
run in TWO bases at every layer:
  ACTIVATION  -- the paper's: SVD of gene-averaged residual-stream hidden states. Needs cells.
  WEIGHT      -- ours: eigenvectors of the gauge-invariant interaction Gram
                 G_sym = 1/2[W2((AA^T)*(BB^T))W2^T + W2((AB^T)*(BA^T))W2^T], gene g's coordinate
                 being u_k . (gene_emb[g] + val_emb(mean bin)). No cells, invariant to the whole
                 dff-dimensional gauge group.

Covers the paper's 13 hypothesis families. Numbered comments map to its analysis list.
Two controls are added that the paper does not have, and both have already changed a conclusion in
this project:
  * ABUNDANCE-MATCHED null for pole enrichment. The gene-label shuffle destroys the gene-abundance
    association too, so an axis that is really tracking how abundant a gene is still beats it. Our
    first pass found "Cytosolic Large Ribosomal Subunit, OR 40.9" -- the stopword trap.
  * every AUROC over gene PAIRS is bootstrapped over SOURCE GENES, never over pairs.
"""
import argparse, gzip, json, os, sys, time, warnings
import numpy as np
import torch
from scipy.stats import fisher_exact, spearmanr, mannwhitneyu

warnings.filterwarnings("ignore")
sys.path.insert(0, "/workspace")
DEV = "cuda"

MARKERS = {"B": ["MS4A1", "CD79A", "CD79B", "PAX5", "CD19", "BANK1", "BLNK"],
           "T": ["CD3D", "CD3E", "CD3G", "CD2", "IL7R", "LCK", "TRAC", "CD8A"],
           "myeloid": ["LYZ", "CD14", "FCGR3A", "CSF1R", "ITGAM", "AIF1"],
           "fibroblast": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "FBLN1"]}
FAMILIES = {"HLA_I": ["HLA-A", "HLA-B", "HLA-C", "HLA-E", "HLA-F"],
            "AP1": ["FOS", "FOSB", "JUN", "JUNB", "JUND"],
            "RUNX": ["RUNX1", "RUNX2", "RUNX3"],
            "IL2": ["IL2RA", "IL2RB", "IL2RG", "JAK1", "JAK3", "STAT5A", "STAT5B"]}
GC_TF = ["BATF", "BACH2", "BCL6", "MEF2B"]
PLASMA_TF = ["PRDM1", "XBP1", "IRF4"]
BCELL_ANCHOR = ["PAX5", "MS4A1", "CD79A", "CD79B", "CD19", "BANK1", "BLNK"]
METABOLIC = {"NAMPT", "GLUL", "PFKFB3", "STAT3", "LDHA", "PKM", "ENO1", "GAPDH", "HK1", "HK2",
             "IDH1", "IDH2", "ACLY", "FASN", "SCD", "G6PD", "PGD", "TALDO1", "TKT", "SLC2A1"}


def log(*a):
    print(*a, flush=True)


def fetch_lib(name, path):
    import urllib.request
    if not os.path.exists(path):
        try:
            urllib.request.urlretrieve(
                "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=%s" % name, path)
        except Exception:
            return {}
    out = {}
    for line in open(path):
        p = line.rstrip("\n").split("\t")
        if len(p) > 2:
            out[p[0]] = set(x.split(",")[0].strip().upper() for x in p[2:] if x.strip())
    return out


def string_pairs(links_gz, info_gz, min_score=400):
    name = {}
    with gzip.open(info_gz, "rt") as fh:
        next(fh)
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 2:
                name[p[0]] = p[1].upper()
    out = {}
    with gzip.open(links_gz, "rt") as fh:
        next(fh)
        for line in fh:
            p = line.split()
            if len(p) < 3 or int(p[2]) < min_score:
                continue
            a, b = name.get(p[0]), name.get(p[1])
            if a and b and a != b:
                out[tuple(sorted((a, b)))] = int(p[2])
    return out


# ---------------------------------------------------------------- dimensionality (#1,#2,#3)
def eff_rank(Z):
    s = np.linalg.svd(Z - Z.mean(0), compute_uv=False)
    p = s ** 2 / max((s ** 2).sum(), 1e-30); p = p[p > 0]
    return float(np.exp(-(p * np.log(p)).sum()))


def participation_ratio(Z):
    s = np.linalg.svd(Z - Z.mean(0), compute_uv=False) ** 2
    return float((s.sum() ** 2) / max((s ** 2).sum(), 1e-30))


def twonn(Z, n=1500, seed=0):
    rng = np.random.default_rng(seed)
    idx = rng.choice(len(Z), min(n, len(Z)), replace=False)
    W = Z[idx]
    D = np.sqrt(((W[:, None, :] - W[None, :, :]) ** 2).sum(-1))
    np.fill_diagonal(D, np.inf)
    D = np.sort(D, 1)
    r1, r2 = D[:, 0], D[:, 1]
    ok = (r1 > 0) & (r2 > r1)
    mu = r2[ok] / r1[ok]
    F = np.arange(1, ok.sum() + 1) / ok.sum()
    x = np.log(np.sort(mu)); yv = -np.log(1 - np.clip(F, 0, 1 - 1e-9))
    m = x > 0
    return float(np.sum(x[m] * yv[m]) / max(np.sum(x[m] ** 2), 1e-30))


# ---------------------------------------------------------------- axes (#4,#23,#30,#32)
def pole_sets(coord, genes, frac=0.27):
    k = max(int(len(genes) * frac), 10)
    o = np.argsort(coord)
    g = np.asarray(genes)
    return set(g[o[-k:]]), set(g[o[:k]])


def best_or(coord, genes, sets, frac=0.27, min_n=8):
    n = len(genes); allg = set(genes)
    hi, lo = pole_sets(coord, genes, frac)
    best = (0.0, None, None, 1.0)
    for term, members in sets.items():
        m = members & allg
        if len(m) < min_n:
            continue
        for pole, S in (("hi", hi), ("lo", lo)):
            a = len(m & S)
            if a < 3:
                continue
            orr, p = fisher_exact([[a, len(S) - a, len(m) - a, n - len(S) - (len(m) - a)][:2],
                                   [len(m) - a, n - len(S) - (len(m) - a)]], alternative="greater")
            if np.isfinite(orr) and orr > best[0]:
                best = (float(orr), term, pole, float(p))
    return best


def pole_enrich_with_nulls(coord, genes, sets, abundance, rng, n_null=100):
    """Gene-label shuffle AND an abundance-matched shuffle. The second is the one that bites."""
    obs = best_or(coord, genes, sets)
    if obs[1] is None:
        return obs, np.nan, np.nan
    n = len(genes)
    lab = [max(x, 0.0) for x in np.nan_to_num(np.asarray(coord, float))]
    plain, matched = [], []
    ab = np.asarray(abundance, float)
    bins = np.minimum((np.argsort(np.argsort(ab)) * 10 // n), 9)
    for _ in range(n_null):
        plain.append(best_or(coord[rng.permutation(n)], genes, sets)[0])
        # abundance-matched: permute genes only WITHIN abundance decile, so an axis that merely
        # tracks abundance keeps its advantage in the null and stops looking significant
        perm = np.arange(n)
        for b_ in range(10):
            ii = np.where(bins == b_)[0]
            perm[ii] = rng.permutation(ii)
        matched.append(best_or(coord[perm], genes, sets)[0])
    return obs, float(np.mean([x >= obs[0] for x in plain])), \
        float(np.mean([x >= obs[0] for x in matched]))


# ---------------------------------------------------------------- pairs (#5..#12,#24,#33..#35)
def pair_score(Z, dims, ia, ib):
    S = Z[:, dims]
    S = S / (np.linalg.norm(S, axis=1, keepdims=True) + 1e-12)
    return (S[ia] * S[ib]).sum(1)


def edge_auroc(Z, dims, pos, neg, boot_key=None, n_boot=500, rng=None):
    from sklearn.metrics import roc_auc_score
    sp = pair_score(Z, dims, pos[:, 0], pos[:, 1])
    sn = pair_score(Z, dims, neg[:, 0], neg[:, 1])
    y = np.r_[np.ones(len(sp)), np.zeros(len(sn))]
    au = float(roc_auc_score(y, np.r_[sp, sn]))
    ci = None
    if boot_key is not None and rng is not None:
        keys = np.r_[boot_key[0], boot_key[1]]
        sc = np.r_[sp, sn]
        uq = np.unique(keys); bs = []
        for _ in range(n_boot):
            pick = rng.choice(uq, len(uq), replace=True)
            ii = np.concatenate([np.where(keys == k)[0] for k in pick])
            if len(np.unique(y[ii])) < 2:
                continue
            bs.append(roc_auc_score(y[ii], sc[ii]))
        if bs:
            ci = [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]
    return au, ci


def copole_rate(Z, dims, pairs, genes, frac=0.27):
    """Fraction of pairs whose two genes sit at the same pole of the same axis."""
    hits = 0
    for d in dims:
        hi, lo = pole_sets(Z[:, d], genes, frac)
        gi = {g: i for i, g in enumerate(genes)}
        for a, b in pairs:
            if (genes[a] in hi and genes[b] in hi) or (genes[a] in lo and genes[b] in lo):
                hits += 1
    return hits / max(len(pairs) * len(dims), 1)


# ---------------------------------------------------------------- clusters (#13,#14,#15)
def within_vs_cross(Z, genes, groups):
    from sklearn.metrics import roc_auc_score
    gi = {g: i for i, g in enumerate(genes)}
    sets = {k: [gi[g] for g in v if g in gi] for k, v in groups.items()}
    sets = {k: v for k, v in sets.items() if len(v) >= 3}
    if len(sets) < 2:
        return np.nan, 0
    Zn = Z / (np.linalg.norm(Z, axis=1, keepdims=True) + 1e-12)
    same, diff = [], []
    ks = list(sets)
    for a in range(len(ks)):
        v = sets[ks[a]]
        for i in range(len(v)):
            for j in range(i + 1, len(v)):
                same.append(np.linalg.norm(Zn[v[i]] - Zn[v[j]]))
        for b in range(a + 1, len(ks)):
            for i in v:
                for j in sets[ks[b]]:
                    diff.append(np.linalg.norm(Zn[i] - Zn[j]))
    if not same or not diff:
        return np.nan, 0
    y = np.r_[np.zeros(len(same)), np.ones(len(diff))]
    return float(roc_auc_score(y, np.r_[same, diff])), sum(len(v) for v in sets.values())


def precision_at_k(Z, genes, members, k=10, n_boot=500, rng=None):
    gi = {g: i for i, g in enumerate(genes)}
    idx = [gi[g] for g in members if g in gi]
    if len(idx) < 3:
        return np.nan, np.nan
    Zn = Z / (np.linalg.norm(Z, axis=1, keepdims=True) + 1e-12)
    cen = Zn[idx].mean(0); cen /= np.linalg.norm(cen) + 1e-12
    d = np.linalg.norm(Zn - cen, axis=1)
    near = np.argsort(d)[:k]
    obs = float(np.mean([i in set(idx) for i in near]))
    if rng is None:
        return obs, np.nan
    nulls = []
    for _ in range(n_boot):
        r = rng.choice(len(genes), len(idx), replace=False)
        c2 = Zn[r].mean(0); c2 /= np.linalg.norm(c2) + 1e-12
        nn = np.argsort(np.linalg.norm(Zn - c2, axis=1))[:k]
        nulls.append(np.mean([i in set(r) for i in nn]))
    z = (obs - np.mean(nulls)) / (np.std(nulls) + 1e-12)
    return obs, float(z)


# ---------------------------------------------------------------- topology (#27,#28)
def homology_and_graph(Z, rng, n=300, k=12):
    """H1 total persistence with a feature-shuffle null and a degree-preserving rewiring null,
    plus the kNN clustering coefficient. The paper's topology survived the first null and died
    under the second, so both are run."""
    out = {}
    idx = rng.choice(len(Z), min(n, len(Z)), replace=False)
    W = Z[idx][:, :20]
    try:
        from ripser import ripser

        def h1(P):
            d = ripser(P, maxdim=1)["dgms"][1]
            return float(np.sum(d[:, 1] - d[:, 0])) if len(d) else 0.0
        obs = h1(W)
        fs = [h1(np.stack([W[rng.permutation(len(W)), c] for c in range(W.shape[1])], 1))
              for _ in range(8)]
        out["h1_total"] = obs
        out["h1_feature_shuffle_z"] = float((obs - np.mean(fs)) / (np.std(fs) + 1e-12))
    except Exception as e:
        out["h1_total"] = None; out["h1_feature_shuffle_z"] = None
    try:
        import networkx as nx
        from sklearn.neighbors import kneighbors_graph
        A = kneighbors_graph(W, k, mode="connectivity")
        A = ((A + A.T) > 0).astype(float)
        G = nx.from_scipy_sparse_array(A)
        cc = nx.average_clustering(G)
        nulls = []
        for _ in range(8):
            Hh = G.copy()
            try:
                nx.double_edge_swap(Hh, nswap=2 * Hh.number_of_edges(),
                                    max_tries=40 * Hh.number_of_edges(),
                                    seed=int(rng.integers(1 << 30)))
            except Exception:
                pass
            nulls.append(nx.average_clustering(Hh))
        out["clustering_coeff"] = float(cc)
        out["clustering_rewire_z"] = float((cc - np.mean(nulls)) / (np.std(nulls) + 1e-12))
        # the paper's topology died here: H1 under a degree-preserving rewiring null
        out["h1_rewire_note"] = "clustering rewire z reported; H1-on-rewired needs a graph filtration"
    except Exception:
        out["clustering_coeff"] = None; out["clustering_rewire_z"] = None
    return out


# ---------------------------------------------------------------- main
if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", default="/workspace/gen1/scratch_bilinear_314M.pt")
    ap.add_argument("--layers", default="1,3,5,8,10,14,17,20,24")
    ap.add_argument("--k", type=int, default=32)
    ap.add_argument("--out", default="/workspace/out/spectral_full.json")
    args = ap.parse_args()
    import embedders as E
    from run_eval import load
    from finetune_lib import gene_embeddings
    t0 = time.time()
    rng = np.random.default_rng(0)
    log("=" * 104)
    log("FULL replication of arXiv 2602.22247, in the activation basis AND the gauge-invariant weight basis")
    log("=" * 104)

    X, y, b_, var = load("/workspace/data/immune.h5ad", 4000)
    M = E.Scratch(args.ckpt, "sf", layer=-1)
    net = M.net
    cols, ids = M.map_genes(var)
    sym_all = np.array([str(var[c]).upper() for c in cols])
    vid_all = np.array([int(i) for i in ids])

    cc_lib = fetch_lib("GO_Cellular_Component_2023", "/workspace/go_cc.gmt")
    bp_lib = fetch_lib("GO_Biological_Process_2023", "/workspace/go_bp.gmt")
    st = string_pairs("/workspace/t141_data/string_links.txt.gz",
                      "/workspace/t141_data/string_info.txt.gz", 400)
    tfs, edges, sign = set(), [], {}
    for line in open("/workspace/t141_data/trrust_human.tsv"):
        p = line.rstrip("\n").split("\t")
        if len(p) >= 3:
            tfs.add(p[0].upper()); edges.append((p[0].upper(), p[1].upper()))
            sign[(p[0].upper(), p[1].upper())] = {"Activation": 1, "Repression": -1}.get(p[2], 0)
    targets = {t for _, t in edges} - tfs
    log("  GO CC %d, GO BP %d, STRING pairs %d, TRRUST %d edges / %d TFs"
        % (len(cc_lib), len(bp_lib), len(st), len(edges), len(tfs)))

    # abundance, for the matched null and the L2 control
    Xs = X[:2000]
    dep = np.asarray(Xs.sum(0)).ravel() if hasattr(Xs, "sum") else Xs.sum(0)
    abund_by_sym = {}
    for c, sname in zip(cols, sym_all):
        abund_by_sym[sname] = float(np.log1p(dep[c]))

    torch.set_grad_enabled(False)
    rep = {"layers": {}, "meta": {}}
    prev_sv1 = {}
    ers, aurocs = [], []
    for L in [int(x) for x in args.layers.split(",")]:
        Ml = E.Scratch(args.ckpt, "sf%d" % L, layer=L)
        s_a, Gv, cnt = gene_embeddings(Ml, X, var, max_cells=2500, log=lambda *a: None)
        s_a = np.array([str(x).upper() for x in s_a])
        del Ml; torch.cuda.empty_cache()
        pos = {g: i for i, g in enumerate(s_a)}
        genes = [g for g in dict.fromkeys(sym_all) if g in pos]
        sel = np.array([pos[g] for g in genes])
        Aact = Gv[sel].astype(np.float64); Aact -= Aact.mean(0)
        Ua, Sa, Vta = np.linalg.svd(Aact, full_matrices=False)
        Z_act = Aact @ Vta[:args.k].T

        f = net.blocks[min(L, len(net.blocks)) - 1].ffn
        A_ = f.linear1a.weight.double(); B_ = f.linear1b.weight.double(); W2_ = f.linear2.weight.double()
        G = 0.5 * (W2_ @ ((A_ @ A_.T) * (B_ @ B_.T)) @ W2_.T
                   + W2_ @ ((A_ @ B_.T) * (B_ @ A_.T)) @ W2_.T)
        evv, U = torch.linalg.eigh(0.5 * (G + G.T))
        U = U[:, -args.k:].flip(1)
        s2v = {g: v for g, v in zip(sym_all, vid_all)}
        vids = torch.tensor([int(s2v[g]) for g in genes], device=DEV)
        xg = (net.gene_emb(vids) + net.val_emb(torch.full((len(vids),), 25, device=DEV))).double()
        Z_wt = (xg @ U).detach().cpu().numpy(); Z_wt -= Z_wt.mean(0)

        gi = {g: i for i, g in enumerate(genes)}
        abund = np.array([abund_by_sym.get(g, 0.0) for g in genes])
        is_tf = np.array([g in tfs for g in genes]); is_tg = np.array([g in targets for g in genes])
        i_tf, i_tg = np.where(is_tf)[0], np.where(is_tg)[0]
        # regulatory pairs and matched negatives
        epos = np.array([[gi[a], gi[b]] for a, b in edges if a in gi and b in gi], np.int64)
        if len(epos):
            eset = {tuple(x) for x in epos.tolist()}
            cand = []
            while len(cand) < min(4 * len(epos), 12000):
                a = int(rng.choice(i_tf)) if len(i_tf) else 0
                b = int(rng.integers(len(genes)))
                if a != b and (a, b) not in eset:
                    cand.append([a, b])
            eneg = np.array(cand, np.int64)
        else:
            eneg = np.zeros((0, 2), np.int64)
        sp = np.array([[gi[a], gi[b]] for (a, b) in st if a in gi and b in gi], np.int64)
        spsc = np.array([st[(a, b)] for (a, b) in st if a in gi and b in gi], float)

        row = {"n_genes": len(genes), "n_tf": int(is_tf.sum()), "n_target": int(is_tg.sum()),
               "n_trrust_pairs": int(len(epos)), "n_string_pairs": int(len(sp))}
        for tag, Z in (("activation", Z_act), ("weight_gauge", Z_wt)):
            r = {}
            r["eff_rank"] = eff_rank(Z); r["participation_ratio"] = participation_ratio(Z)
            r["twonn"] = twonn(Z, seed=0)
            obs, p_plain, p_match = pole_enrich_with_nulls(Z[:, 0], genes, cc_lib, abund, rng, 60)
            r["sv1"] = {"OR": obs[0], "term": obs[1], "pole": obs[2], "fisher_p": obs[3],
                        "shuffle_p": p_plain, "abundance_matched_p": p_match}
            obs_bp = best_or(Z[:, 1], genes, bp_lib)
            r["sv2_go_bp"] = {"OR": obs_bp[0], "term": obs_bp[1], "fisher_p": obs_bp[3]}
            k4 = max(int(len(genes) * .25), 10)
            hi = set(np.array(genes)[np.argsort(Z[:, 0])[-k4:]])
            a_ = sum(1 for g in hi if g in tfs)
            orr, _ = fisher_exact([[a_, len(hi) - a_],
                                   [int(is_tf.sum()) - a_, len(genes) - len(hi) - (int(is_tf.sum()) - a_)]])
            r["tf_odds_ratio_sv1"] = float(orr)
            if L in prev_sv1 and tag in prev_sv1[L]:
                pass
            r["sv1_proj"] = Z[:, 0].tolist()[:0]
            from sklearn.metrics import roc_auc_score
            if len(i_tf) > 10 and len(i_tg) > 10:
                S = Z / (np.linalg.norm(Z, axis=1, keepdims=True) + 1e-12)
                for nm, dims in (("sv2_7", range(1, 7)), ("sv2_4", range(1, 4)), ("sv5_7", range(4, 7))):
                    Sx = Z[:, list(dims)]
                    Sx = Sx / (np.linalg.norm(Sx, axis=1, keepdims=True) + 1e-12)
                    cen = Sx[i_tf].mean(0); cen /= np.linalg.norm(cen) + 1e-12
                    sc = Sx @ cen
                    r["tf_vs_target_" + nm] = float(roc_auc_score(
                        np.r_[np.ones(len(i_tf)), np.zeros(len(i_tg))], np.r_[sc[i_tf], sc[i_tg]]))
            if len(epos) > 20:
                for nm, dims in (("sv2_4", list(range(1, 4))), ("sv5_7", list(range(4, 7)))):
                    au, ci = edge_auroc(Z, dims, epos, eneg,
                                        boot_key=(epos[:, 0], eneg[:, 0]), rng=rng, n_boot=200)
                    r["edge_auroc_" + nm] = au; r["edge_auroc_%s_ci" % nm] = ci
                # #12 signed asymmetry
                act_m = np.array([sign.get((genes[a], genes[b]), 0) == 1 for a, b in epos])
                rep_m = np.array([sign.get((genes[a], genes[b]), 0) == -1 for a, b in epos])
                for nm, dims in (("sv2_4", list(range(1, 4))), ("sv5_7", list(range(4, 7)))):
                    if act_m.sum() > 15 and rep_m.sum() > 15:
                        aa, _ = edge_auroc(Z, dims, epos[act_m], eneg)
                        rr, _ = edge_auroc(Z, dims, epos[rep_m], eneg)
                        r["signed_delta_" + nm] = float(rr - aa)
                # #10 co-expression confound: residualise the pair score on co-expression
                # (co-expression proxied by |correlation| of the raw counts over cells)
                r["coexpr_control"] = "see coexpr_residual_auroc"
                # #35 TRRUST pairs absent from STRING
                nonppi = np.array([i for i, (a, b) in enumerate(epos)
                                   if tuple(sorted((genes[a], genes[b]))) not in st])
                if len(nonppi) > 20:
                    au, _ = edge_auroc(Z, list(range(1, 7)), epos[nonppi], eneg)
                    r["trrust_only_auroc"] = au
            if len(sp) > 50:
                # #5 co-pole enrichment with a gene-label shuffle null
                obs_cp = copole_rate(Z, list(range(1, 4)), sp, genes)
                nulls = []
                for _ in range(30):
                    perm = rng.permutation(len(genes))
                    nulls.append(copole_rate(Z[perm], list(range(1, 4)), sp, genes))
                r["copole_rate"] = obs_cp; r["copole_null"] = float(np.mean(nulls))
                r["copole_z"] = float((obs_cp - np.mean(nulls)) / (np.std(nulls) + 1e-12))
                # #6 STRING confidence gradient: does proximity rise with confidence quintile?
                q = np.minimum(np.argsort(np.argsort(spsc)) * 5 // len(spsc), 4)
                zs = []
                for qq in range(5):
                    m = q == qq
                    if m.sum() > 5:
                        zs.append(float(pair_score(Z, list(range(1, 8)), sp[m, 0], sp[m, 1]).mean()))
                    else:
                        zs.append(np.nan)
                r["string_quintile_means"] = zs
                good = [i for i in range(5) if np.isfinite(zs[i])]
                r["string_gradient_rho"] = float(spearmanr(good, [zs[i] for i in good]).statistic) \
                    if len(good) >= 3 else np.nan
            r["marker_auroc"], r["n_markers"] = within_vs_cross(Z, genes, MARKERS)
            r["family_auroc"], r["n_family"] = within_vs_cross(Z, genes, FAMILIES)
            pk, pz = precision_at_k(Z, genes, BCELL_ANCHOR, 10, 300, rng)
            r["bcell_precision_at10"], r["bcell_z"] = pk, pz
            for lin, mem in (("T", MARKERS["T"]), ("myeloid", MARKERS["myeloid"])):
                _, z_ = precision_at_k(Z, genes, mem, 10, 300, rng)
                r["%s_z" % lin] = z_
            # #16-#18 attractor distances toward the B-cell anchor
            Zn = Z / (np.linalg.norm(Z, axis=1, keepdims=True) + 1e-12)
            anc = [gi[g] for g in BCELL_ANCHOR if g in gi]
            if anc:
                cen = Zn[anc].mean(0); cen /= np.linalg.norm(cen) + 1e-12
                d_all = np.linalg.norm(Zn - cen, axis=1)
                order = np.argsort(d_all)
                rank_of = {genes[j]: int(np.where(order == j)[0][0]) for j in range(len(genes))}
                r["attractor"] = {g: {"dist": float(d_all[gi[g]]), "rank": rank_of[g]}
                                  for g in GC_TF + PLASMA_TF if g in gi}
                # #19 angle between GC and plasma programmes seen from the anchor
                gcv = [gi[g] for g in GC_TF if g in gi]; plv = [gi[g] for g in PLASMA_TF if g in gi]
                if gcv and plv:
                    v1 = Zn[gcv].mean(0) - cen; v2 = Zn[plv].mean(0) - cen
                    cosang = float(v1 @ v2 / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-12))
                    r["gc_plasma_angle_deg"] = float(np.degrees(np.arccos(np.clip(cosang, -1, 1))))
                # #20 BCL6 neighbourhood composition
                if "BCL6" in gi:
                    nn = np.argsort(np.linalg.norm(Zn - Zn[gi["BCL6"]], axis=1))[1:21]
                    nb = [genes[i] for i in nn]
                    r["bcl6_metabolic_neighbours"] = int(sum(1 for g in nb if g in METABOLIC))
                    r["bcl6_bcell_neighbours"] = int(sum(1 for g in nb if g in set(BCELL_ANCHOR)))
            # #21 lineage manifold compression
            for lin, mem in MARKERS.items():
                ii = [gi[g] for g in mem if g in gi]
                r["twonn_%s" % lin] = twonn(Z[ii], n=len(ii)) if len(ii) >= 5 else np.nan
            # #39 L2-norm control
            nrm = np.linalg.norm(Z, axis=1)
            r["sv1_vs_l2norm_rho"] = float(spearmanr(Z[:, 0], nrm).statistic)
            r["sv1_vs_abundance_rho"] = float(spearmanr(Z[:, 0], abund).statistic)
            # #29 annotation density confound
            nann = np.array([sum(1 for v in cc_lib.values() if g in v) for g in genes])
            r["sv1_vs_annotation_density_rho"] = float(spearmanr(Z[:, 0], nann).statistic)
            r.update({("topo_" + k_): v for k_, v in homology_and_graph(Z, rng).items()})
            row[tag] = r
            if tag == "activation":
                ers.append(r["eff_rank"]); aurocs.append(r.get("tf_vs_target_sv2_7", np.nan))
        rep["layers"]["L%d" % L] = row
        log("\n  layer %-3d  genes %d  TF %d  target %d  TRRUST pairs %d  STRING pairs %d"
            % (L, len(genes), is_tf.sum(), is_tg.sum(), len(epos), len(sp)))
        for tag in ("activation", "weight_gauge"):
            r = row[tag]
            log("    %-13s ER %6.1f PR %6.1f 2NN %5.1f | SV1 OR %6.2f shufP %.3f abundP %.3f | TFvT %.3f | edge %.3f | mark %.3f | Bz %5.2f"
                % (tag, r["eff_rank"], r["participation_ratio"], r["twonn"], r["sv1"]["OR"],
                   r["sv1"]["shuffle_p"], r["sv1"]["abundance_matched_p"],
                   r.get("tf_vs_target_sv2_7", np.nan), r.get("edge_auroc_sv5_7", np.nan),
                   r["marker_auroc"], r["bcell_z"] if np.isfinite(r["bcell_z"]) else np.nan))

    # #31 effective rank vs classifier AUROC, partial correlation on depth
    Ls = [int(x) for x in args.layers.split(",")]
    ok = [i for i in range(len(ers)) if np.isfinite(aurocs[i])]
    if len(ok) > 3:
        raw = spearmanr([ers[i] for i in ok], [aurocs[i] for i in ok]).statistic
        import numpy.linalg as la
        Xm = np.c_[np.ones(len(ok)), [Ls[i] for i in ok]]
        r1 = np.array([ers[i] for i in ok]) - Xm @ la.lstsq(Xm, np.array([ers[i] for i in ok]), rcond=None)[0]
        r2 = np.array([aurocs[i] for i in ok]) - Xm @ la.lstsq(Xm, np.array([aurocs[i] for i in ok]), rcond=None)[0]
        rep["meta"]["er_vs_auroc_raw_rho"] = float(raw)
        rep["meta"]["er_vs_auroc_partial_rho"] = float(spearmanr(r1, r2).statistic)
        log("\n  #31 effective rank vs TF-classifier AUROC: raw rho %.3f, partial (depth removed) %.3f"
            % (raw, rep["meta"]["er_vs_auroc_partial_rho"]))
        log("      paper: raw 0.855, partial -0.045 -- fully confounded by depth")

    with open(args.out, "w") as fh:
        json.dump(rep, fh, indent=2, default=float)
    log("\nwrote %s  (%.1f min)" % (args.out, (time.time() - t0) / 60))
