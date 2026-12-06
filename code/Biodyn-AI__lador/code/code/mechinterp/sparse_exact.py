"""
CAN THE EXACT FEATURES BE MADE SPARSE? Spending degenerate-eigenspace gauge freedom on readability.

THE SETUP. For the bilinear FFN, u . ffn(x) = sum_m lambda_m (v_m . x)^2 exactly, where v_m are the
eigenvectors of B_u. Those features are exact — and useless, because they are DENSE: each carries a
median of 7,819 of 12,077 genes, against 1-2 for a trained sparse autoencoder feature. Exactness and
interpretability turned out to be different properties.

THE REMAINING ROUTE. If two eigenvalues are EQUAL, any rotation inside their eigenspace leaves B_u —
and therefore the function — completely unchanged. That is spare gauge freedom currently sitting at
an arbitrary value. It could be spent on sparsity instead. Exact degeneracy is rare in floating
point, but a NEAR-degenerate cluster gives a NEARLY free rotation, and the error is exactly
computable:
    rotating a cluster by R changes B_u by  V_c (R diag(lam_c) R^T - diag(lam_c)) V_c^T
whose size is bounded by the eigenvalue SPREAD inside the cluster, not by the eigenvalues themselves.
So there is an exact tradeoff curve: how much sparsity per unit of function error.

THE FIRST MEASUREMENT DECIDES EVERYTHING. If the spectrum has no near-degenerate structure, there is
no freedom to spend and "exact but dense" is final. That is measured before anything else.

Sparsity is bought with a varimax rotation on the GENE-LOADING matrix, which is the standard way to
rotate a subspace toward few large loadings, and it is orthogonal so it stays inside the eigenspace.
"""
import argparse, json, os, sys, time, warnings
import numpy as np
import torch
from scipy.stats import hypergeom

warnings.filterwarnings("ignore")
sys.path.insert(0, "/workspace")
DEV = "cuda"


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


def enrich_count(fg, sets, bg, min_hits=3):
    N = len(bg); ann = 0
    for genes in fg:
        gs = set(genes) & bg
        if len(gs) < min_hits:
            continue
        pv = []
        for t, mem in sets.items():
            m = mem & bg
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
        if (q < 0.05).any():
            ann += 1
    return ann


def matched_null(fg, sets, bg, rng):
    b = sorted(bg)
    return enrich_count([list(rng.choice(b, len(set(g)), replace=False)) for g in fg], sets, bg)


def participation(v):
    a = np.abs(v) / (np.abs(v).sum() + 1e-30)
    return float(1.0 / (a ** 2).sum())


def varimax(L, iters=40, tol=1e-7):
    """Orthogonal rotation of the loading matrix toward few large loadings."""
    n, k = L.shape
    if k < 2:
        return np.eye(k)
    R = np.eye(k)
    d_old = 0.0
    for _ in range(iters):
        Lam = L @ R
        u, s, vt = np.linalg.svd(
            L.T @ (Lam ** 3 - Lam @ np.diag((Lam ** 2).sum(0)) / n))
        R = u @ vt
        d = s.sum()
        if d_old and abs(d - d_old) / max(d_old, 1e-30) < tol:
            break
        d_old = d
    return R


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", default="/workspace/gen1/scratch_bilinear_314M.pt")
    ap.add_argument("--layer", type=int, default=10)
    ap.add_argument("--modes", type=int, default=24)
    ap.add_argument("--out", default="/workspace/out/sparse_exact.json")
    args = ap.parse_args()
    import embedders as E
    from run_eval import load
    torch.set_grad_enabled(False)
    t0 = time.time(); rng = np.random.default_rng(0)
    log("=" * 100)
    log("CAN THE EXACT FEATURES BE MADE SPARSE? degenerate-eigenspace gauge freedom, layer %d"
        % args.layer)
    log("=" * 100)
    X, y, b_, var = load("/workspace/data/immune.h5ad", 2000)
    M = E.Scratch(args.ckpt, "sx", layer=-1)
    net = M.net
    cols, ids = M.map_genes(var)
    sym = np.array([str(var[c]).upper() for c in cols]); vid = np.array([int(i) for i in ids])
    _, uq = np.unique(sym, return_index=True)
    sym = sym[np.sort(uq)]; vid = vid[np.sort(uq)]
    f = net.blocks[args.layer - 1].ffn
    A_ = f.linear1a.weight.double(); B_ = f.linear1b.weight.double(); W2_ = f.linear2.weight.double()
    G = 0.5 * (W2_ @ ((A_ @ A_.T) * (B_ @ B_.T)) @ W2_.T + W2_ @ ((A_ @ B_.T) * (B_ @ A_.T)) @ W2_.T)
    _, U = torch.linalg.eigh(0.5 * (G + G.T)); U = U[:, -args.modes:].flip(1)
    xg = (net.gene_emb(torch.tensor(vid, device=DEV))
          + net.val_emb(torch.full((len(vid),), 25, device=DEV))).double()

    # ---- 1. IS THERE ANY DEGENERACY TO SPEND? ------------------------------------------
    log("\n  1. DEGENERACY OF THE SPECTRUM  (relative gap between neighbouring eigenvalues)")
    gapstats = []
    Bs = []
    for k in range(args.modes):
        c = W2_.T @ U[:, k]
        Mq = (A_ * c[:, None]).T @ B_
        Bu = 0.5 * (Mq + Mq.T)
        Bs.append(Bu)
        lam = torch.linalg.eigvalsh(Bu)
        o = torch.argsort(lam.abs(), descending=True)
        lam_s = lam[o]
        scale = lam_s.abs().max().clamp(min=1e-30)
        gap = (lam_s[:-1] - lam_s[1:]).abs() / scale
        gapstats.append(gap.cpu().numpy())
    gp = np.concatenate(gapstats)
    log("     relative gaps: median %.2e   10th pct %.2e   1st pct %.2e" %
        (float(np.median(gp)), float(np.percentile(gp, 10)), float(np.percentile(gp, 1))))
    for tau in (1e-6, 1e-4, 1e-3, 1e-2):
        frac = float((gp < tau).mean())
        log("     fraction of neighbouring pairs closer than %.0e : %.4f  -> %s"
            % (tau, frac, "usable clusters exist" if frac > 0.02 else "essentially none"))
    rep = {"gap_median": float(np.median(gp)),
           "frac_below": {str(t): float((gp < t).mean()) for t in (1e-6, 1e-4, 1e-3, 1e-2)}}

    # ---- 2. SPEND IT: rotate within clusters, measure the tradeoff ----------------------
    libs = {}
    for fn in ("go_bp.gmt", "kegg.gmt", "reactome.gmt", "go_cc.gmt"):
        libs.update(load_lib("/workspace/%s" % fn))
    log("\n  2. SPARSITY BOUGHT PER UNIT OF FUNCTION ERROR")
    log("     %-10s %10s %14s %16s %12s %12s" % ("tolerance", "clusters", "rel B_u error",
                                                 "genes/feature", "annotated", "floor"))
    rows = {}
    base_feats, base_load = [], []
    for k in range(args.modes):
        lam, V = torch.linalg.eigh(Bs[k])
        o = torch.argsort(lam.abs(), descending=True)[:64]
        Lg = (xg @ V[:, o]).cpu().numpy()
        for j in range(Lg.shape[1]):
            base_load.append(Lg[:, j])
    base_part = float(np.median([participation(v) for v in base_load[:512]]))
    for tau in (0.0, 1e-4, 1e-3, 1e-2, 1e-1):
        newload, err_num, err_den, nclust = [], 0.0, 0.0, 0
        for k in range(args.modes):
            lam, V = torch.linalg.eigh(Bs[k])
            o = torch.argsort(lam.abs(), descending=True)[:64]
            lam_s = lam[o]; V_s = V[:, o]
            scale = float(lam_s.abs().max())
            Lg = (xg @ V_s).cpu().numpy()
            # group neighbouring eigenvalues into clusters within relative tolerance tau
            groups, cur = [], [0]
            for j in range(1, len(lam_s)):
                if abs(float(lam_s[j] - lam_s[j - 1])) / max(scale, 1e-30) <= tau:
                    cur.append(j)
                else:
                    groups.append(cur); cur = [j]
            groups.append(cur)
            for gidx in groups:
                if len(gidx) >= 2:
                    nclust += 1
                    R = varimax(Lg[:, gidx])
                    lc = lam_s[gidx].cpu().numpy()
                    D = np.diag(lc)
                    dB = R @ D @ R.T - D
                    err_num += float((dB ** 2).sum()); err_den += float((D ** 2).sum())
                    Lr = Lg[:, gidx] @ R
                    for j in range(Lr.shape[1]):
                        newload.append(Lr[:, j])
                else:
                    newload.append(Lg[:, gidx[0]])
        rel_err = float(np.sqrt(err_num / max(err_den, 1e-30)))
        part = float(np.median([participation(v) for v in newload[:512]]))
        fg = [[sym[i] for i in np.argsort(-np.abs(v))[:15]] for v in newload[:2048]]
        bg = set()
        for gset in fg:
            bg |= set(gset)
        a_ = enrich_count(fg, libs, bg); fl = matched_null(fg, libs, bg, rng)
        rows[str(tau)] = {"clusters": nclust, "rel_error": rel_err, "participation": part,
                          "annotated_pct": 100.0 * a_ / len(fg), "floor_pct": 100.0 * fl / len(fg),
                          "ratio": a_ / max(fl, 1e-9)}
        log("     %-10.0e %10d %14.3e %16.0f %11.1f%% %11.1f%%"
            % (tau, nclust, rel_err, part, 100.0 * a_ / len(fg), 100.0 * fl / len(fg)))
    rep["tradeoff"] = rows
    rep["baseline_participation"] = base_part
    log("\n     unrotated features carry a median of %.0f genes of %d" % (base_part, len(sym)))
    best = max(rows.items(), key=lambda kv: kv[1]["ratio"] if kv[1]["rel_error"] < 1e-3 else -1)
    log("\n" + "=" * 100)
    if rep["frac_below"]["0.0001"] < 0.02:
        log("  VERDICT: the spectrum has essentially no near-degenerate structure, so there is no")
        log("  free rotation to spend. Sparsity can only be bought by changing the function.")
    log("  At a function error below 1e-3 the best annotation ratio is %.2fx (tolerance %s)."
        % (best[1]["ratio"], best[0]))
    log("  For comparison: the trained sparse autoencoder at this layer reaches 2.23x, and the")
    log("  unrotated exact features reach 1.15x.")
    rep["verdict_best_ratio_at_low_error"] = best[1]["ratio"]
    with open(args.out, "w") as fh:
        json.dump(rep, fh, indent=2, default=float)
    log("\nwrote %s  (%.1f min)" % (args.out, (time.time() - t0) / 60))
