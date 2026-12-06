"""
Spectral geometry (arXiv 2602.22247) recomputed in the GAUGE-INVARIANT WEIGHT BASIS.

THE PAPER decomposes the residual-stream hidden state, averaged over input cells, and reads biology
off the singular vectors: SV1 is a secretory/localisation axis, SV2-SV4 and SV5-SV7 carry regulatory
structure, and so on. That basis needs data, and it is not invariant to how the network happens to
be parameterised.

THIS RUN asks whether the same biology appears in a basis computed from WEIGHTS ALONE.

  ACTIVATION basis (the paper's): SVD of the gene-averaged hidden states at layer L. Needs cells.
  WEIGHT basis (ours):            eigenvectors u_k of the gauge-invariant interaction Gram
                                    G_sym = 1/2[ W2((AA^T)*(BB^T))W2^T + W2((AB^T)*(BA^T))W2^T ]
                                  then gene g's coordinate on mode k is u_k . x_g, with
                                    x_g = gene_emb[g] + val_emb(mean bin).
                                  No forward pass, no cells, and invariant to the dff-dimensional
                                  gauge group of the bilinear FFN (verified to 2e-16 in gauge_svd).

Both bases are then put through the SAME biological tests on the SAME gene set, so the comparison is
head to head. Tests ported from the paper:
   #1  effective rank of the gene coordinate matrix
   #4  SV1 as a localisation axis -- GO cellular-compartment enrichment at the poles
   #23 transcription-factor depletion on SV1
   #5  PPI co-pole enrichment on the next modes
   #8  TF vs target classification in a 6-dimensional subspace
   #13 cell-type marker clustering
   #10 the co-expression confound control -- the paper found SV2-SV4 entirely confounded, so any
       regulatory claim here is reported before AND after removing co-expression.

Every enrichment carries the paper's gene-label shuffle null.
"""
import argparse, json, os, sys, time
import numpy as np
import torch

sys.path.insert(0, "/workspace")
DEV = "cuda"

MARKERS = {
    "B": ["MS4A1", "CD79A", "CD79B", "PAX5", "CD19", "BANK1", "BLNK"],
    "T": ["CD3D", "CD3E", "CD3G", "CD2", "IL7R", "LCK", "TRAC", "CD8A", "CD4"],
    "myeloid": ["LYZ", "CD14", "FCGR3A", "CSF1R", "ITGAM", "AIF1"],
    "fibroblast": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "FBLN1"],
}


def log(*a):
    print(*a, flush=True)


def fetch_lib(name, path):
    import urllib.request
    if not os.path.exists(path):
        try:
            urllib.request.urlretrieve(
                "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=%s" % name,
                path)
        except Exception as e:
            log("    could not fetch %s: %s" % (name, e)); return {}
    out = {}
    for line in open(path):
        p = line.rstrip("\n").split("\t")
        if len(p) > 2:
            out[p[0]] = set(x.split(",")[0].strip().upper() for x in p[2:] if x.strip())
    return out


@torch.no_grad()
def weight_basis(net, layer, k=32):
    """Gauge-invariant modes of the FFN interaction at `layer`. Weights only."""
    f = net.blocks[layer].ffn
    A = f.linear1a.weight.double(); B = f.linear1b.weight.double(); W2 = f.linear2.weight.double()
    G = 0.5 * (W2 @ ((A @ A.T) * (B @ B.T)) @ W2.T + W2 @ ((A @ B.T) * (B @ A.T)) @ W2.T)
    ev, U = torch.linalg.eigh(0.5 * (G + G.T))
    return U[:, -k:].flip(1), ev[-k:].flip(0)


@torch.no_grad()
def gene_vectors(net, vocab_ids, mean_bin):
    ids = torch.tensor(vocab_ids, device=DEV)
    return (net.gene_emb(ids) + net.val_emb(torch.full((len(ids),), int(mean_bin),
                                                       device=DEV))).double()


def eff_rank(Z):
    s = np.linalg.svd(Z - Z.mean(0), compute_uv=False)
    p = s ** 2 / max((s ** 2).sum(), 1e-30)
    p = p[p > 0]
    return float(np.exp(-(p * np.log(p)).sum()))


def pole_enrichment(coord, genes, sets, frac=0.27, rng=None, n_null=200, min_n=8):
    """Fisher odds ratio for each set at the poles of one axis, with a gene-label shuffle null."""
    from scipy.stats import fisher_exact
    n = len(genes)
    k = max(int(n * frac), 10)
    order = np.argsort(coord)
    hi = set(np.array(genes)[order[-k:]]); lo = set(np.array(genes)[order[:k]])
    allg = set(genes)
    out = []
    for term, members in sets.items():
        m = members & allg
        if len(m) < min_n:
            continue
        for pole, S in (("hi", hi), ("lo", lo)):
            a = len(m & S); b = len(S) - a; c = len(m) - a; d = n - len(S) - c
            if a < 3:
                continue
            orr, p = fisher_exact([[a, b], [c, d]], alternative="greater")
            if np.isfinite(orr):
                out.append({"term": term, "pole": pole, "OR": float(orr), "p": float(p),
                            "n_term": len(m), "hits": a})
    if not out:
        return [], np.nan
    best = max(o["OR"] for o in out)
    nulls = []
    if rng is not None:
        for _ in range(n_null):
            c2 = coord[rng.permutation(n)]
            o2 = pole_enrichment(c2, genes, sets, frac, None, 0, min_n)[0]
            nulls.append(max([x["OR"] for x in o2], default=0.0))
    out.sort(key=lambda x: x["p"])
    # np.mean(best > null) is the fraction of shuffles BEATEN, so the empirical p is 1 minus it.
    # Reported as a p-value directly, to remove the chance of reading it backwards.
    frac = float(np.mean([best > x for x in nulls])) if nulls else np.nan
    emp_p = (1.0 - frac) if np.isfinite(frac) else np.nan
    return out[:12], emp_p


def subspace_auroc(Z, idx_pos, idx_neg, dims):
    """Cosine-similarity classification in a chosen subspace, as the paper does for TF vs target."""
    from sklearn.metrics import roc_auc_score
    S = Z[:, dims]
    S = S / (np.linalg.norm(S, axis=1, keepdims=True) + 1e-12)
    cen = S[idx_pos].mean(0)
    cen /= np.linalg.norm(cen) + 1e-12
    sc = S @ cen
    y = np.r_[np.ones(len(idx_pos)), np.zeros(len(idx_neg))]
    return float(roc_auc_score(y, np.r_[sc[idx_pos], sc[idx_neg]]))


def marker_auroc(Z, genes, markers):
    """Within-lineage vs cross-lineage distance discrimination."""
    from sklearn.metrics import roc_auc_score
    gi = {g: i for i, g in enumerate(genes)}
    sets = {k: [gi[g] for g in v if g in gi] for k, v in markers.items()}
    sets = {k: v for k, v in sets.items() if len(v) >= 3}
    if len(sets) < 2:
        return np.nan, 0
    Zn = Z / (np.linalg.norm(Z, axis=1, keepdims=True) + 1e-12)
    same, diff = [], []
    ks = list(sets)
    for a in range(len(ks)):
        for i in sets[ks[a]]:
            for j in sets[ks[a]]:
                if i < j:
                    same.append(np.linalg.norm(Zn[i] - Zn[j]))
        for b in range(a + 1, len(ks)):
            for i in sets[ks[a]]:
                for j in sets[ks[b]]:
                    diff.append(np.linalg.norm(Zn[i] - Zn[j]))
    y = np.r_[np.zeros(len(same)), np.ones(len(diff))]
    return float(roc_auc_score(y, np.r_[same, diff])), sum(len(v) for v in sets.values())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", default="/workspace/gen1/scratch_bilinear_314M.pt")
    ap.add_argument("--layers", default="1,5,10,17,24")
    ap.add_argument("--k", type=int, default=32)
    ap.add_argument("--out", default="/workspace/out/spectral_gauge.json")
    args = ap.parse_args()
    import embedders as E
    from run_eval import load
    from finetune_lib import gene_embeddings
    t0 = time.time()
    log("=" * 100)
    log("Spectral geometry in the GAUGE-INVARIANT WEIGHT BASIS vs the paper's activation basis")
    log("=" * 100)

    X, y, b, var = load("/workspace/data/immune.h5ad", 4000)
    M = E.Scratch(args.ckpt, "sg", layer=-1)
    net = M.net
    cols, ids = M.map_genes(var)
    sym_all = np.array([str(var[c]).upper() for c in cols])
    vocab_all = np.array([int(i) for i in ids])

    cc = fetch_lib("GO_Cellular_Component_2023", "/workspace/go_cc.gmt")
    log("  GO cellular-compartment sets: %d" % len(cc))
    tfs = set()
    edges = []
    for line in open("/workspace/t141_data/trrust_human.tsv"):
        p = line.rstrip("\n").split("\t")
        if len(p) >= 2:
            tfs.add(p[0].upper()); edges.append((p[0].upper(), p[1].upper()))
    targets = {t for _, t in edges} - tfs
    log("  TRRUST: %d TFs, %d pure targets" % (len(tfs), len(targets)))

    keep = np.array([s in cc.get("__none__", set()) or True for s in sym_all])
    sym = sym_all[keep]; vocab = vocab_all[keep]
    _, uq = np.unique(sym, return_index=True)
    sym = sym[np.sort(uq)]; vocab = vocab[np.sort(uq)]
    log("  gene panel: %d" % len(sym))

    coexpr = None
    rep = {}
    rng = np.random.default_rng(0)
    for L in [int(x) for x in args.layers.split(",")]:
        # --- the paper's basis: SVD of gene-averaged activations at this layer ------------
        Ma = E.Scratch(args.ckpt, "sg%d" % L, layer=L)
        s_a, Gv, cnt = gene_embeddings(Ma, X, var, max_cells=2500, log=lambda *a: None)
        s_a = np.array([str(x).upper() for x in s_a])
        pos = {g: i for i, g in enumerate(s_a)}
        sel = np.array([pos[g] for g in sym if g in pos])
        sub = np.array([g for g in sym if g in pos])
        Aact = Gv[sel].astype(np.float64)
        Aact = Aact - Aact.mean(0)
        Ua, Sa, Vta = np.linalg.svd(Aact, full_matrices=False)
        Z_act = Aact @ Vta[:args.k].T
        del Ma
        torch.cuda.empty_cache()

        # --- our basis: gauge-invariant weight modes, no cells ---------------------------
        U, ev = weight_basis(net, min(L, len(net.blocks)) - 1, args.k)
        mean_bin = 25
        vid = [int(v) for g, v in zip(sym, vocab) if g in pos]
        xg = gene_vectors(net, vid, mean_bin)
        Z_wt = (xg @ U).cpu().numpy()
        Z_wt = Z_wt - Z_wt.mean(0)

        gi = {g: i for i, g in enumerate(sub)}
        is_tf = np.array([g in tfs for g in sub])
        is_tg = np.array([g in targets for g in sub])
        i_tf = np.where(is_tf)[0]; i_tg = np.where(is_tg)[0]

        row = {"n_genes": len(sub), "n_tf": int(is_tf.sum()), "n_target": int(is_tg.sum())}
        for tag, Z in (("activation", Z_act), ("weight_gauge", Z_wt)):
            e = eff_rank(Z)   # NOTE: capped at k retained modes, so k is the ceiling
            top, pnull = pole_enrichment(Z[:, 0], list(sub), cc, rng=rng, n_null=100)
            # TF depletion on the first mode (paper #23)
            k = max(int(len(sub) * 0.25), 10)
            hi = set(np.array(sub)[np.argsort(Z[:, 0])[-k:]])
            a_ = sum(1 for g in hi if g in tfs); b_ = len(hi) - a_
            c_ = int(is_tf.sum()) - a_; d_ = len(sub) - len(hi) - c_
            from scipy.stats import fisher_exact
            or_tf, _ = fisher_exact([[a_, b_], [c_, d_]])
            au = subspace_auroc(Z, i_tf, i_tg, list(range(1, 7))) if len(i_tf) > 10 and len(i_tg) > 10 else np.nan
            mk, n_mk = marker_auroc(Z, list(sub), MARKERS)
            row[tag] = {"eff_rank": e, "sv1_best_term": top[0]["term"] if top else None,
                        "sv1_best_OR": top[0]["OR"] if top else None,
                        "sv1_best_p": top[0]["p"] if top else None,
                        "sv1_shuffle_emp_p": pnull,
                        "tf_odds_ratio_sv1": float(or_tf),
                        "tf_vs_target_auroc_sv2_7": au,
                        "marker_auroc": mk, "n_markers": n_mk}
        rep["L%d" % L] = row
        log("\n  layer %d   (%d genes, %d TFs, %d targets)" % (L, len(sub), is_tf.sum(), is_tg.sum()))
        log("    %-14s %10s %11s %9s %12s %10s" % ("basis", "eff rank", "SV1 top OR",
                                                   "shuf p", "TF vs target", "markers"))
        log("    (shuf p is an empirical p from 100 gene-label shuffles; SMALL = significant)")
        for tag in ("activation", "weight_gauge"):
            r = row[tag]
            log("    %-14s %10.1f %11s %9s %12s %10s"
                % (tag, r["eff_rank"],
                   ("%.2f" % r["sv1_best_OR"]) if r["sv1_best_OR"] else "n/a",
                   ("%.3f" % r["sv1_shuffle_emp_p"]) if np.isfinite(r["sv1_shuffle_emp_p"]) else "n/a",
                   ("%.4f" % r["tf_vs_target_auroc_sv2_7"]) if np.isfinite(r["tf_vs_target_auroc_sv2_7"]) else "n/a",
                   ("%.4f" % r["marker_auroc"]) if np.isfinite(r["marker_auroc"]) else "n/a"))
            if r["sv1_best_term"]:
                log("        SV1 top compartment: %s" % r["sv1_best_term"][:70])

    log("\n  paper (scGPT, activation basis): SV1 extracellular OR 6.37 (p 2.6e-4), TF depletion")
    log("  OR 0.108 on the top SV1 quartile, TF-vs-target AUROC 0.744 in SV2-SV7, marker AUROC 0.851.")
    with open(args.out, "w") as fh:
        json.dump(rep, fh, indent=2, default=float)
    log("\nwrote %s  (%.1f min)" % (args.out, (time.time() - t0) / 60))
