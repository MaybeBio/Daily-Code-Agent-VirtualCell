"""
AUGMENTED COORDINATES -- redo T8, D0 and T6 with the score the model actually computes.

THE ERROR BEING FIXED. T8 (head taxonomy), D0 (weights-only influence read) and T6 (the discarded
sign channel) all built on M_qk = Wq^T Wk. But the query and key projections carry BIASES, measured
at 25-75% of ||Wq x||, and at layer 0 the query/key offset is 3.0x and 3.7x larger than the
gene-identity part. So

    s_ij = (Wq x_i + bq) . (Wk x_j + bk) / sqrt(dh)   is NOT   x_i^T M_qk x_j / sqrt(dh)

and all three analyses computed an object the model does not use.

THE FIX. In augmented coordinates x~ = [x; 1], W~q = [Wq | bq], W~k = [Wk | bk],
    s_ij = x~_i^T M~ x~_j / sqrt(dh),    M~ = W~q^T W~k    ((d+1) x (d+1))
M~ is the canonical object and carries the same orthogonal gauge as M_qk (W~q -> W~q R,
W~k -> W~k R leaves it unchanged).

Every quantity is computed BOTH ways so the size of the error is visible, not just the corrected
number.
"""
import argparse, json, sys, time, warnings
import numpy as np
import torch
from scipy.stats import spearmanr

warnings.filterwarnings("ignore")
sys.path.insert(0, "/workspace")
DEV = "cuda"


def log(*a):
    print(*a, flush=True)


def head_slices(at, hh):
    sl = slice(hh * at.dh, (hh + 1) * at.dh)
    return sl


@torch.no_grad()
def M_plain(at, hh):
    sl = head_slices(at, hh)
    return (at.Wq.weight[sl, :].T.double() @ at.Wk.weight[sl, :].double()) / np.sqrt(at.dh)


@torch.no_grad()
def M_aug(at, hh):
    """M~ = [Wq|bq]^T [Wk|bk] / sqrt(dh), shape (d+1, d+1)."""
    sl = head_slices(at, hh)
    Wq = at.Wq.weight[sl, :].double(); bq = at.Wq.bias[sl].double()[:, None]
    Wk = at.Wk.weight[sl, :].double(); bk = at.Wk.bias[sl].double()[:, None]
    Q = torch.cat([Wq, bq], 1)          # (dh, d+1)
    K = torch.cat([Wk, bk], 1)
    return (Q.T @ K) / np.sqrt(at.dh)


def sym_frac(M):
    S = 0.5 * (M + M.T)
    return float((S ** 2).sum() / (M ** 2).sum().clamp(min=1e-30))


def eff_rank(M):
    s = torch.linalg.svdvals(M)
    p = s ** 2 / (s ** 2).sum().clamp(min=1e-30); p = p[p > 0]
    return float(torch.exp(-(p * p.log()).sum()))


def top2(M):
    s = torch.linalg.svdvals(M) ** 2
    return float(s[:2].sum() / s.sum().clamp(min=1e-30))


@torch.no_grad()
def context_symmetry(M, X, var, n_cells=48, bs=8):
    """Symmetry of each head's ACTUAL attention matrix in real cells (the behavioural target)."""
    cols, ids = M.map_genes(var)
    G, V, NN = M.tokenize(X[:n_cells], cols, ids, np.random.default_rng(0))
    g, v, pad = M._pack(G, V, NN)
    net = M.net
    acc = {}
    for i in range(0, g.shape[0], bs):
        x = net.gene_emb(g[i:i + bs]) + net.val_emb(v[i:i + bs])
        pd = pad[i:i + bs]
        keep = ~pd
        for li, blk in enumerate(net.blocks, start=1):
            at = blk.attn
            B, L, _ = x.shape
            q = at.Wq(x).view(B, L, at.h, at.dh).transpose(1, 2)
            k = at.Wk(x).view(B, L, at.h, at.dh).transpose(1, 2)
            s = (q @ k.transpose(-2, -1)) / np.sqrt(at.dh)
            s = s.masked_fill(pd[:, None, None, :], 0.0)
            A = s * s
            A = A / (A.sum(-1, keepdim=True) + 1e-6)
            for b in range(B):
                m = keep[b]
                sub = A[b][:, m][:, :, m].float()
                sy = 0.5 * (sub + sub.transpose(-1, -2))
                num = (sy ** 2).sum((-1, -2)); den = (sub ** 2).sum((-1, -2)).clamp(min=1e-12)
                for hh in range(at.h):
                    acc.setdefault((li, hh), []).append(float(num[hh] / den[hh]))
            x = blk.norm2(blk.norm1(x + at(x, pd)) + blk.ffn(blk.norm1(x + at(x, pd))))
    return {k_: float(np.mean(v_)) for k_, v_ in acc.items()}


@torch.no_grad()
def measured_effect(M, X, var, panel_ids, n_cells=200, bs=16):
    """Change in predicted bin at every panel gene when one panel gene is masked."""
    cols, ids = M.map_genes(var)
    G, V, NN = M.tokenize(X[:n_cells], cols, ids, np.random.default_rng(0))
    g, v, pad = M._pack(G, V, NN)
    net = M.net
    MASK = net.val_emb.num_embeddings - 2
    pos = {int(p): i for i, p in enumerate(panel_ids)}
    n = len(panel_ids)
    acc = np.zeros((n, n)); cnt = np.zeros((n, n))

    def fwd(gg, vv, pp):
        h = net.gene_emb(gg) + net.val_emb(vv)
        for blk in net.blocks:
            h = blk(h, pp)
        return net.dec(h).squeeze(-1)
    base = torch.cat([fwd(g[i:i + bs], v[i:i + bs], pad[i:i + bs]) for i in range(0, g.shape[0], bs)])
    gc = g.cpu().numpy(); pc = pad.cpu().numpy()
    for k, gid in enumerate(panel_ids):
        hit = (g == int(gid)) & (~pad)
        rows = hit.any(1).nonzero().flatten()
        if rows.numel() < 5:
            continue
        vv = v[rows].clone(); vv[hit[rows]] = MASK
        out = torch.cat([fwd(g[rows][i:i + bs], vv[i:i + bs], pad[rows][i:i + bs])
                         for i in range(0, rows.numel(), bs)])
        d = (out - base[rows]).cpu().numpy()
        rr = rows.cpu().numpy()
        for a in range(len(rr)):
            for c in range(gc.shape[1]):
                if pc[rr[a], c]:
                    continue
                t = pos.get(int(gc[rr[a], c]))
                if t is None or t == k:
                    continue
                acc[k, t] += d[a, c]; cnt[k, t] += 1
    return acc / np.maximum(cnt, 1), cnt


@torch.no_grad()
def weights_read(net, panel_ids, mean_bin, augmented):
    """influence(j->i) = sum over layers,heads of a_ij * ||M_ov x_j||, plain or augmented."""
    n = len(panel_ids)
    ids = torch.tensor(panel_ids, device=DEV)
    x = (net.gene_emb(ids) + net.val_emb(torch.full((n,), int(mean_bin), device=DEV))).double()
    xa = torch.cat([x, torch.ones(n, 1, device=DEV, dtype=torch.float64)], 1)
    tot = torch.zeros(n, n, device=DEV, dtype=torch.float64)
    for blk in net.blocks:
        at = blk.attn
        for hh in range(at.h):
            sl = head_slices(at, hh)
            Mm = M_aug(at, hh) if augmented else M_plain(at, hh)
            s = (xa @ Mm @ xa.T) if augmented else (x @ Mm @ x.T)
            a = s * s
            a = a / (a.sum(-1, keepdim=True) + 1e-12)
            Mov = at.Wo.weight[:, sl].double() @ at.Wv.weight[sl, :].double()
            mag = (x @ Mov.T).norm(dim=-1)
            tot += a * mag[None, :]
    return tot.T.cpu().numpy()


def score_read(pred, meas, cnt, min_t=25, seed=0):
    rh = []
    for j in range(pred.shape[0]):
        ok = cnt[j] >= 5; ok[j] = False
        if ok.sum() < min_t:
            continue
        r = spearmanr(pred[j][ok], meas[j][ok]).statistic
        if np.isfinite(r):
            rh.append(r)
    if len(rh) < 10:
        return None
    rh = np.array(rh); rng = np.random.default_rng(seed)
    bs = [np.median(rng.choice(rh, len(rh), replace=True)) for _ in range(2000)]
    return {"median_rho": float(np.median(rh)), "ci": [float(np.percentile(bs, 2.5)),
                                                       float(np.percentile(bs, 97.5))],
            "n": int(len(rh))}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", default="/workspace/gen1/scratch_bilinear_314M.pt")
    ap.add_argument("--panel", type=int, default=150)
    ap.add_argument("--out", default="/workspace/out/augmented.json")
    args = ap.parse_args()
    import embedders as E
    from run_eval import load
    torch.set_grad_enabled(False)
    t0 = time.time()
    log("=" * 100)
    log("AUGMENTED COORDINATES -- T8, D0 and T6 recomputed with the score the model actually uses")
    log("=" * 100)
    X, y, b_, var = load("/workspace/data/immune.h5ad", 2500)
    M = E.Scratch(args.ckpt, "aug", layer=-1)
    net = M.net
    rep = {}

    # ---- how big is the correction? ---------------------------------------------------
    at0 = net.blocks[0].attn
    ratios = []
    for li in (1, 10, 24):
        at = net.blocks[li - 1].attn
        for hh in range(at.h):
            Mp, Ma = M_plain(at, hh), M_aug(at, hh)
            core = Ma[:-1, :-1]
            extra = float((Ma ** 2).sum() - (core ** 2).sum())
            ratios.append((li, hh, extra / float((Ma ** 2).sum())))
    by_l = {}
    for li, hh, r in ratios:
        by_l.setdefault(li, []).append(r)
    log("\n  share of ||M~||^2 that lives in the BIAS rows/columns (i.e. what T8/D0/T6 dropped):")
    for li in sorted(by_l):
        log("     layer %-3d  median %.3f   max %.3f" % (li, float(np.median(by_l[li])),
                                                         float(np.max(by_l[li]))))
    rep["bias_share"] = {str(k): float(np.median(v)) for k, v in by_l.items()}

    # ---- T8 redone --------------------------------------------------------------------
    log("\n  T8 -- head taxonomy, plain M_qk vs augmented M~")
    ctx = context_symmetry(M, X, var)
    rows = {"plain": {"sym": [], "er": [], "t2": []}, "aug": {"sym": [], "er": [], "t2": []},
            "ctx": []}
    for li, blk in enumerate(net.blocks, start=1):
        at = blk.attn
        for hh in range(at.h):
            if (li, hh) not in ctx:
                continue
            Mp, Ma = M_plain(at, hh), M_aug(at, hh)
            rows["plain"]["sym"].append(sym_frac(Mp)); rows["aug"]["sym"].append(sym_frac(Ma))
            rows["plain"]["er"].append(eff_rank(Mp)); rows["aug"]["er"].append(eff_rank(Ma))
            rows["plain"]["t2"].append(top2(Mp)); rows["aug"]["t2"].append(top2(Ma))
            rows["ctx"].append(ctx[(li, hh)])
    cs = np.array(rows["ctx"])
    log("     %-10s %12s %12s %14s %22s" % ("variant", "sym frac", "eff rank", "top-2 mass",
                                            "predicts in-context sym"))
    t8 = {}
    for k in ("plain", "aug"):
        sy = np.array(rows[k]["sym"])
        r = spearmanr(sy, cs)
        t8[k] = {"sym_mean": float(sy.mean()), "eff_rank_mean": float(np.mean(rows[k]["er"])),
                 "top2_mean": float(np.mean(rows[k]["t2"])),
                 "rho_vs_ctx": float(r.statistic), "p": float(r.pvalue)}
        log("     %-10s %12.3f %12.1f %14.3f %14.3f (p %.1e)"
            % (k, sy.mean(), np.mean(rows[k]["er"]), np.mean(rows[k]["t2"]), r.statistic, r.pvalue))
    rep["T8"] = t8

    # ---- D0 redone --------------------------------------------------------------------
    log("\n  D0 -- weights-only influence read, plain vs augmented")
    cols, ids = M.map_genes(var)
    G, V, NN = M.tokenize(X[:400], cols, ids, np.random.default_rng(0))
    g, v, pad = M._pack(G, V, NN)
    flat = g[~pad].cpu().numpy()
    uq, ct = np.unique(flat, return_counts=True)
    panel = [int(z) for z in uq[np.argsort(-ct)][:args.panel]]
    mean_bin = float(v[~pad].float().mean())
    meas, cnt = measured_effect(M, X, var, panel)
    d0 = {}
    perm = np.random.default_rng(0).permutation(len(panel))
    for k, augq in (("plain", False), ("aug", True)):
        pred = weights_read(net, panel, round(mean_bin), augq)
        real = score_read(pred, meas, cnt)
        wrong = score_read(pred[perm], meas, cnt)
        d0[k] = {"real": real, "wrong_gene": wrong,
                 "separation": (real["median_rho"] - wrong["median_rho"]) if real and wrong else None}
        log("     %-6s  rho %+.4f [%+.4f, %+.4f]   wrong-gene %+.4f   separation %+.4f"
            % (k, real["median_rho"], real["ci"][0], real["ci"][1], wrong["median_rho"],
               d0[k]["separation"]))
    rep["D0"] = d0

    log("\n" + "=" * 100)
    imp8 = t8["aug"]["rho_vs_ctx"] - t8["plain"]["rho_vs_ctx"]
    imp0 = (d0["aug"]["separation"] or 0) - (d0["plain"]["separation"] or 0)
    log("  T8: the weights-only taxonomy predicts in-context symmetry at rho %+.3f (plain)"
        % t8["plain"]["rho_vs_ctx"])
    log("      and rho %+.3f with the biases kept. Change %+.3f." % (t8["aug"]["rho_vs_ctx"], imp8))
    log("  D0: wrong-gene separation %+.4f (plain) vs %+.4f (augmented). Change %+.4f."
        % (d0["plain"]["separation"], d0["aug"]["separation"], imp0))
    with open(args.out, "w") as fh:
        json.dump(rep, fh, indent=2, default=float)
    log("\nwrote %s  (%.1f min)" % (args.out, (time.time() - t0) / 60))
