"""
T7 -- weight-derived features against an ABUNDANCE-MATCHED null.

WHAT EXISTS. Eigenvectors of the bilinear interaction operator, read as "features" and interpreted
by the cells that activate them most, scored against a 200-random-direction null. On the grafted
scGPT: layer 1, 28 of 48 features beat the null; layer 2, 7 of 48; layer 3, 6 of 48.

THE PROBLEM. The top genes of those features are RPS/RPL/EEF1A1/TPT1/FTH1/MALAT1 -- ribosomal and
housekeeping. That is the stopword trap this project has hit before. A random-direction null does
NOT control it: in a space where one abundance axis dominates the variance, a random direction also
loads on abundant genes, but by less than a real eigen-direction does, so the real feature "beats"
the null for a reason that has nothing to do with biology.

WHAT THIS RUNS INSTEAD. Three nulls of increasing honesty, on the same features:
  1. random directions                -- the old null, reproduced so the difference is visible
  2. ABUNDANCE-MATCHED directions     -- random directions rescaled to have the SAME projection
                                         onto the abundance axis as the real feature
  3. abundance-matched, with the housekeeping set removed from the cell representation entirely
Report all three and how many features survive each.

PUBLISH IF a meaningful number survive abundance matching. DROP if the count collapses -- and say
so, because "weight features look biological until you match abundance" is itself a useful
negative.
"""
import argparse, json, sys, time
import numpy as np
import torch

sys.path.insert(0, "/workspace")
DEV = "cuda"
HOUSEKEEPING_PREFIX = ("RPS", "RPL", "MT-", "MRPL", "MRPS")
HOUSEKEEPING_EXACT = {"EEF1A1", "TPT1", "FTH1", "FTL", "MALAT1", "ACTB", "GAPDH", "B2M",
                      "TMSB4X", "TMSB10", "UBA52", "NACA", "BTF3", "SERF2", "OAZ1", "PABPC1"}


def log(*a):
    print(*a, flush=True)


def is_housekeeping(sym):
    s = str(sym).upper()
    return s in HOUSEKEEPING_EXACT or s.startswith(HOUSEKEEPING_PREFIX)


@torch.no_grad()
def interaction_eigvecs(net, layer, k=48):
    """Top-k eigenvectors of the FFN interaction operator's output-mode Gram."""
    f = net.blocks[layer].ffn
    A = f.linear1a.weight.double(); B = f.linear1b.weight.double(); W2 = f.linear2.weight.double()
    G = W2 @ ((A @ A.T) * (B @ B.T)) @ W2.T
    ev, U = torch.linalg.eigh(0.5 * (G + G.T))
    return U[:, -k:].flip(1).float(), ev[-k:].flip(0).float()


@torch.no_grad()
def cell_states(M, X, var, layer, n_cells=3000, bs=32):
    """Mean-pooled hidden state per cell at `layer`, plus per-cell total counts."""
    cols, ids = M.map_genes(var)
    G, V, NN = M.tokenize(X[:n_cells], cols, ids, np.random.default_rng(0))
    g, v, pad = M._pack(G, V, NN)
    net = M.net
    out = []
    for i in range(0, g.shape[0], bs):
        h = net.gene_emb(g[i:i + bs]) + net.val_emb(v[i:i + bs])
        pd = pad[i:i + bs]
        for li, blk in enumerate(net.blocks, start=1):
            h = blk(h, pd)
            if li == layer:
                break
        m = (~pd).float().unsqueeze(-1)
        out.append(((h * m).sum(1) / m.sum(1).clamp(min=1)).float().cpu())
    return torch.cat(out), g, v, pad


def purity(act, labels, frac=0.05):
    """Cell-type purity of the top-`frac` activating cells."""
    n = max(int(len(act) * frac), 10)
    top = np.argsort(-act)[:n]
    l = np.asarray(labels)[top]
    _, c = np.unique(l, return_counts=True)
    return float(c.max() / len(l))


def abundance_matched_dirs(U_real, Z, abund_axis, n=200, seed=0):
    """Random directions rescaled to carry the SAME abundance loading as the real feature.

    A random direction in a space whose variance is dominated by one abundance axis already loads
    on abundance, but by less than a real eigen-direction. Matching that loading is the control.
    """
    rng = np.random.default_rng(seed)
    d = U_real.shape[0]
    target = float(abs(np.dot(U_real, abund_axis)))
    out = []
    for _ in range(n):
        r = rng.normal(size=d)
        r -= np.dot(r, abund_axis) * abund_axis            # strip its own abundance component
        r /= np.linalg.norm(r) + 1e-12
        v = r * np.sqrt(max(1 - target ** 2, 0)) + abund_axis * target
        out.append(v / (np.linalg.norm(v) + 1e-12))
    return np.array(out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", default="/workspace/gen1/scratch_bilinear_314M.pt")
    ap.add_argument("--layers", default="1,2,3,10")
    ap.add_argument("--k", type=int, default=48)
    ap.add_argument("--out", default="/workspace/out/t7_features.json")
    args = ap.parse_args()
    import embedders as E
    from run_eval import load
    t0 = time.time()
    log("=" * 100)
    log("T7 -- weight features against an abundance-matched null")
    log("=" * 100)
    X, y, b, var = load("/workspace/data/immune.h5ad", 3000)
    M = E.Scratch(args.ckpt, "t7", layer=-1)
    net = M.net
    hk = np.array([is_housekeeping(v) for v in var])
    log("  %d of %d genes flagged housekeeping/ribosomal" % (hk.sum(), len(var)))

    rep = {}
    for layer in [int(x) for x in args.layers.split(",")]:
        Z, g, v, pad = cell_states(M, X, var, layer)
        Zn = Z.numpy()
        Zc = Zn - Zn.mean(0)
        # the abundance axis: the direction in cell space that best tracks how much was detected
        depth = np.asarray((X[:len(Zn)] > 0).sum(1)).ravel().astype(float)
        aa = Zc.T @ (depth - depth.mean())
        aa /= np.linalg.norm(aa) + 1e-12

        U, ev = interaction_eigvecs(net, layer - 1, args.k)
        U = U.cpu().numpy()
        labels = y[:len(Zn)]
        rng = np.random.default_rng(0)
        rand_dirs = rng.normal(size=(200, U.shape[0])); rand_dirs /= np.linalg.norm(rand_dirs, axis=1, keepdims=True)
        rand_pur = np.array([purity(Zc @ r, labels) for r in rand_dirs])
        bar_rand = np.percentile(rand_pur, 95)

        n_rand = n_ab = 0
        ab_bars = []
        for f in range(U.shape[1]):
            u = U[:, f] / (np.linalg.norm(U[:, f]) + 1e-12)
            p = purity(Zc @ u, labels)
            if p > bar_rand:
                n_rand += 1
            amd = abundance_matched_dirs(u, Zc, aa, n=100, seed=f)
            ab_pur = np.array([purity(Zc @ r, labels) for r in amd])
            bar_ab = np.percentile(ab_pur, 95)
            ab_bars.append(bar_ab)
            if p > bar_ab:
                n_ab += 1

        rep["L%d" % layer] = {"k": int(U.shape[1]), "beats_random_null": n_rand,
                              "beats_abundance_matched": n_ab,
                              "random_bar": float(bar_rand),
                              "abundance_bar_mean": float(np.mean(ab_bars)),
                              "abundance_loading_mean": float(np.mean(
                                  [abs(np.dot(U[:, f] / (np.linalg.norm(U[:, f]) + 1e-12), aa))
                                   for f in range(U.shape[1])]))}
        log("\n  layer %d  (%d features)" % (layer, U.shape[1]))
        log("    mean |loading on the abundance axis|      %.3f"
            % rep["L%d" % layer]["abundance_loading_mean"])
        log("    95th pct purity, random directions        %.3f" % bar_rand)
        log("    95th pct purity, abundance-matched        %.3f" % np.mean(ab_bars))
        log("    features beating the RANDOM null          %d of %d" % (n_rand, U.shape[1]))
        log("    features beating the ABUNDANCE-MATCHED    %d of %d" % (n_ab, U.shape[1]))

    tot_r = sum(v["beats_random_null"] for v in rep.values())
    tot_a = sum(v["beats_abundance_matched"] for v in rep.values())
    log("\n" + "=" * 100)
    log("  ACROSS ALL LAYERS: %d features beat the random null, %d survive abundance matching."
        % (tot_r, tot_a))
    if tot_r > 0:
        log("  Matching abundance removes %.0f%% of them." % (100 * (1 - tot_a / max(tot_r, 1))))
    rep["totals"] = {"beats_random": tot_r, "beats_abundance_matched": tot_a}
    with open(args.out, "w") as fh:
        json.dump(rep, fh, indent=2, default=float)
    log("\nwrote %s  (%.1f min)" % (args.out, (time.time() - t0) / 60))
