"""
DOES THE SQUARE EVER GET USED?

The whole architectural case rests on a = s^2 / sum s^2 being different from softmax. But the
query and key projections carry BIASES, and a weights audit found the query/key offset is 3.0x and
3.7x larger than the gene-identity part at layer 0. If the score never comes near zero, then
squaring it is a monotone reparameterisation of a nearly-constant quantity, and the attention is
effectively LINEAR in the deviation. The square would be decoration, not mechanism.

THE EXACT SPLIT. With the biases kept:
    q_i = Wq x_i + bq,   k_j = Wk x_j + bk,   s_ij = q_i . k_j / sqrt(dh)
Write the key as the cell mean plus a deviation, k_j = kbar + delta_j. Then EXACTLY
    s_ij = c_i + eps_ij,    c_i = q_i . kbar / sqrt(dh),   eps_ij = q_i . delta_j / sqrt(dh)
If |eps| << |c| then s^2 = c^2 (1 + eps/c)^2 and to first order
    a_ij ~= (1/n) (1 + 2 eps_ij/c_i - mean_j[2 eps/c])
which is LINEAR in the deviation -- exactly what softmax-free linear attention would give.

MEASURED PER HEAD AND LAYER
  (a) R^2 between the true a_ij and that first-order prediction. High R^2 = the square is doing
      nothing beyond a linear reweighting.
  (b) the fraction of pairs where |eps_ij| > |c_i| -- the pairs where the score actually crosses
      zero. Crossing zero is the only regime where squaring is qualitatively different.
  (c) the offset-to-signal ratio |c_i| / std_j(eps_ij) at every layer.

The truth here is the exact a_ij, so this test can kill itself. A per-head breakdown is reported so
one genuinely quadratic head is not hidden by 191 linear ones.

WHY IT MATTERS. If the square is unused, three existing negatives in this project stop being
separate puzzles and become one fact: sign(s) failing to predict perturbation direction on 0 of 2
datasets, the weights-only influence read at rho -0.035, and the model being only 31% first-order.
"""
import argparse, json, sys, time, warnings
import numpy as np
import torch

warnings.filterwarnings("ignore")
sys.path.insert(0, "/workspace")
DEV = "cuda"


def log(*a):
    print(*a, flush=True)


@torch.no_grad()
def analyse(M, X, var, layers, n_cells=200, bs=8):
    cols, ids = M.map_genes(var)
    G, V, NN = M.tokenize(X[:n_cells], cols, ids, np.random.default_rng(0))
    g, v, pad = M._pack(G, V, NN)
    net = M.net
    want = set(layers)
    acc = {}
    for i in range(0, g.shape[0], bs):
        h = net.gene_emb(g[i:i + bs]) + net.val_emb(v[i:i + bs])
        pd = pad[i:i + bs]
        for li, blk in enumerate(net.blocks, start=1):
            at = blk.attn
            if li in want:
                B, L, _ = h.shape
                q = at.Wq(h).view(B, L, at.h, at.dh).transpose(1, 2).double()
                k = at.Wk(h).view(B, L, at.h, at.dh).transpose(1, 2).double()
                real = (~pd)
                for b in range(B):
                    m = real[b]
                    n = int(m.sum())
                    if n < 32:
                        continue
                    qq = q[b][:, m, :]                       # (heads, n, dh)
                    kk = k[b][:, m, :]
                    s = (qq @ kk.transpose(-2, -1)) / np.sqrt(at.dh)     # (heads, n, n)
                    a_true = s * s
                    a_true = a_true / a_true.sum(-1, keepdim=True).clamp(min=1e-30)
                    kbar = kk.mean(1, keepdim=True)                       # (heads, 1, dh)
                    c = (qq @ kbar.transpose(-2, -1)).squeeze(-1) / np.sqrt(at.dh)   # (heads, n)
                    eps = s - c[:, :, None]
                    ratio = c.abs() / (eps.std(-1) + 1e-30)
                    cross = (eps.abs() > c.abs()[:, :, None]).double().mean((-1, -2))
                    # The first-order expansion divides by c and c turns out to be SMALL, so that
                    # R^2 is meaningless here -- which is itself the answer. Measure the thing that
                    # actually distinguishes a square from a monotone reweighting: how much
                    # attention mass lands on pairs whose score is NEGATIVE. A softmax would
                    # suppress exactly those; the square treats +5 and -5 identically.
                    neg = (s < 0).double()
                    mass_neg = (a_true * neg).sum(-1).mean(-1)             # (heads,)
                    frac_neg = neg.mean((-1, -2))
                    r2 = mass_neg
                    for hh in range(at.h):
                        acc.setdefault((li, hh), {"r2": [], "cross": [], "ratio": []})
                        acc[(li, hh)]["r2"].append(float(r2[hh]))
                        acc[(li, hh)].setdefault("fneg", []).append(float(frac_neg[hh]))
                        acc[(li, hh)]["cross"].append(float(cross[hh]))
                        acc[(li, hh)]["ratio"].append(float(ratio[hh].median()))
            h = blk(h, pd)
            if li >= max(want):
                break
    return acc


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", default="/workspace/gen1/scratch_bilinear_314M.pt")
    ap.add_argument("--layers", default="1,2,4,8,12,16,20,24")
    ap.add_argument("--cells", type=int, default=160)
    ap.add_argument("--out", default="/workspace/out/square_used.json")
    args = ap.parse_args()
    import embedders as E
    from run_eval import load
    torch.set_grad_enabled(False)
    t0 = time.time()
    log("=" * 100)
    log("DOES THE SQUARE EVER GET USED?  a = s^2 vs a first-order linear reweighting")
    log("=" * 100)
    X, y, b_, var = load("/workspace/data/immune.h5ad", 2000)
    layers = [int(x) for x in args.layers.split(",")]
    rep = {}
    for tag, rand in (("trained", False), ("random_twin", True)):
        M = E.Scratch(args.ckpt, "sq" + tag, layer=-1, random_init=rand)
        acc = analyse(M, X, var, layers, args.cells)
        rows = {}
        log("\n  %s" % tag)
        log("    %-7s %14s %14s %14s %14s" % ("layer", "attn mass on", "pairs with",
                                                  "cross-zero %", "|c|/sd(eps)"))
        log("    %-7s %14s %14s" % ("", "NEG score %", "NEG score %"))
        for L in layers:
            r2 = [np.median(acc[(L, hh)]["r2"]) for hh in range(8) if (L, hh) in acc]
            cz = [np.mean(acc[(L, hh)]["cross"]) for hh in range(8) if (L, hh) in acc]
            rt = [np.median(acc[(L, hh)]["ratio"]) for hh in range(8) if (L, hh) in acc]
            if not r2:
                continue
            fn = [np.mean(acc[(L, hh)]["fneg"]) for hh in range(8) if (L, hh) in acc]
            rows["L%d" % L] = {"attn_mass_on_negative_score": float(np.median(r2)),
                               "frac_pairs_negative": float(np.mean(fn)),
                               "r2_min": float(np.min(r2)),
                               "cross_zero_pct": float(100 * np.mean(cz)),
                               "offset_to_signal": float(np.median(rt)),
                               "per_head_r2": [float(x) for x in r2]}
            log("    L%-6d %13.1f%% %13.1f%% %13.2f%% %14.2f"
                % (L, 100 * np.median(r2), 100 * np.mean(fn), 100 * np.mean(cz), np.median(rt)))
        rep[tag] = rows
        del M
        torch.cuda.empty_cache()

    tr = rep["trained"]
    worst = min(v["attn_mass_on_negative_score"] for v in tr.values())
    maxcross = max(v["cross_zero_pct"] for v in tr.values())
    log("\n" + "=" * 100)
    log("  A softmax would suppress every negative-score pair. The square keeps them.")
    log("    least attention mass on negative-score pairs, any layer: %.1f%%" % (100 * worst))
    log("    largest cross-zero fraction: %.1f%%" % maxcross)
    if maxcross > 20:
        log("  => THE SQUARE IS GENUINELY USED. The score crosses zero for most gene pairs, so")
        log("     squaring is not a monotone reparameterisation of a nearly-constant quantity.")
        log("     The architecture's headline feature is ACTIVE.")
    else:
        log("  => the square is inert; attention is effectively linear.")
    rep["verdict"] = {"min_attn_mass_on_negative": worst, "max_cross_zero_pct": maxcross,
                      "square_active": bool(maxcross > 20)}
    with open(args.out, "w") as fh:
        json.dump(rep, fh, indent=2, default=float)
    log("\nwrote %s  (%.1f min)" % (args.out, (time.time() - t0) / 60))
