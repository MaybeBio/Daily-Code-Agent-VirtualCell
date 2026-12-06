"""T9 -- pruning the feed-forward layer in its interaction basis.

THE QUESTION. How much of a feed-forward layer can we throw away before the model gets worse?
"Throw away" here means: keep only a k-dimensional slice of the layer's output space and delete the
rest. We measure "worse" as the drop in held-out masked-value correlation, and we ask for the
smallest k whose drop is at most 0.01.

WHY THIS LAYER ADMITS AN EXACT ANSWER AND A GELU LAYER DOES NOT. Our feed-forward layer is

    ffn(x) = W2[(W1a x + ba) * (W1b x + bb)]

with no pointwise activation. Write x~ = [x; 1] and A~ = [W1a | ba], B~ = [W1b | bb]. Then

    u . ffn(x) = x~^T T~_u x~ ,   T~_u = sum_h W2[u,h] A~_h (x) B~_h

exactly, for every input. So each output coordinate is one fixed quadratic form. The size of those
forms is captured by a single matrix that contains no data at all:

    G_sym = 1/2 [ W2 ((A A^T)*(B B^T)) W2^T + W2 ((A B^T)*(B A^T)) W2^T ]

G_sym[u,u'] is the Frobenius inner product of the symmetrised forms of output u and u'. It is the
gauge-invariant object: per-unit rescaling of W1a against W1b, swapping a and b on a unit, and
permuting hidden units all leave it unchanged, and all three leave the function unchanged.

Eigendecompose G_sym, keep the top-k eigenvectors U_k, and replace the layer's output by U_k U_k^T
ffn(x). Then for any unit w in the discarded directions, |w . ffn(x)| <= ||sym(T~_w)||_F ||x~||^2,
and summing over the discarded directions gives

    || (I - U_k U_k^T) ffn(x) ||  <=  ||x~||^2 * sqrt( sum_{j>k} lambda_j )

This is an exact bound. It holds for every input, and it is computed from weights only. A GELU layer
has no such object: its second-order operator is W1^T diag(c * gelu''(W1 x)) W1, which moves with x,
so there is no input-independent interaction tensor to decompose and no weights-only bound. That
asymmetry is the point of this experiment.

WHAT COULD KILL IT. Three controls, all run at every k:
  (a) a RANDOM k-dimensional projector of the same rank. This is the arm that decides the whole
      thing. If any k-dimensional slice of output space works as well as the interaction slice, the
      basis is not special, the exact bound buys nothing, and the result is a negative.
  (b) magnitude pruning of W2, removing the same fraction of squared Frobenius norm that the
      interaction arm removes of interaction energy. A cheap, standard, basis-free alternative.
  (c) the untrained twin: same architecture, same tokenizer, random weights. If a random network's
      interaction spectrum concentrates just as hard, concentration is an architecture fact, not a
      training fact.

NOTHING IS FITTED TO THE EVALUATION CELLS. The pruning basis comes from the weights alone. So every
cell used to score it is held out by construction, and there is no split to get wrong.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse, json, math, sys, time
import numpy as np
import torch
import torch.nn as nn

sys.path.insert(0, "/workspace")
sys.path.insert(0, "/workspace/gen1")

torch.set_grad_enabled(False)
DEV = "cuda" if torch.cuda.is_available() else "cpu"
try:
    torch.backends.cuda.matmul.allow_tf32 = True
    torch.backends.cudnn.allow_tf32 = True
except Exception:
    pass

T0 = time.time()


def log(*a):
    print(*a, flush=True)


# --------------------------------------------------------------------------- correlation, honestly

def cell_stats(pred, true, mask):
    """Per-cell sufficient statistics for a Pearson correlation.

    We need a correlation over masked positions, and a confidence interval for it. Masked positions
    inside one cell are not independent of each other -- they share the same cell context and the
    same forward pass. The independent unit is the CELL. So we keep per-cell sums and bootstrap by
    resampling cells, never by resampling positions.
    """
    m = mask.astype(np.float64)
    p = pred.astype(np.float64) * m
    t = true.astype(np.float64) * m
    return np.stack([m.sum(1), p.sum(1), t.sum(1), (p * p).sum(1), (t * t).sum(1), (p * t).sum(1)], 1)


def r_from(s):
    """Pearson r from summed sufficient statistics (n, sx, sy, sxx, syy, sxy)."""
    n, sx, sy, sxx, syy, sxy = [s[..., i] for i in range(6)]
    num = n * sxy - sx * sy
    den = np.sqrt(np.maximum(n * sxx - sx * sx, 0) * np.maximum(n * syy - sy * sy, 0))
    return np.where(den > 0, num / np.maximum(den, 1e-30), np.nan)


def r_point(S):
    return float(r_from(S.sum(0)))


def pct_ci(v):
    """(median, 2.5th, 97.5th) of a bootstrap draw, after dropping non-finite draws.

    A degenerate arm -- one whose predictions are constant, so its correlation is undefined --
    produces all-nan draws. np.percentile on the empty leftover raises, so it is caught here and
    reported as nan instead of crashing the run or, worse, being silently read as zero.
    """
    v = np.asarray(v, dtype=np.float64)
    v = v[np.isfinite(v)]
    if v.size == 0:
        return float("nan"), float("nan"), float("nan")
    return (float(np.median(v)), float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5)))


def boot_delta(S_base, S_arm, bidx):
    """Paired bootstrap over cells of (r_base - r_arm). Same resampled cells for both arms."""
    a = r_from(S_base[bidx].sum(1))
    b = r_from(S_arm[bidx].sum(1))
    d = a - b
    d = d[np.isfinite(d)]
    if d.size == 0:
        return float("nan"), float("nan")
    return float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))


# --------------------------------------------------------------------------- the interaction Gram

def mhat(A, B):
    """The dff x dff middle matrix, so that G_sym = W2 @ Mhat @ W2^T for ANY W2.

    G_sym = 1/2 [ W2((AA^T)*(BB^T))W2^T + W2((AB^T)*(BA^T))W2^T ]
          = W2 [ 1/2 ((AA^T)*(BB^T) + (AB^T)*(BA^T)) ] W2^T
    Factoring the W2 out is what lets us re-score a magnitude-pruned W2 for free.
    """
    return 0.5 * ((A @ A.T) * (B @ B.T) + (A @ B.T) * (B @ A.T))


def gram_from(Mh, W2):
    G = W2 @ Mh @ W2.T
    return 0.5 * (G + G.T)


def eig_desc(G):
    ev, U = torch.linalg.eigh(G)
    return ev.flip(0), U.flip(1)


def sym_T(A, B, W2, w):
    """The symmetrised interaction form of output direction w, built directly. Used to check the
    closed form. sym(T_w) = 1/2 (A^T diag(c) B + B^T diag(c) A) with c = W2^T w."""
    c = W2.T @ w
    M = (A * c[:, None]).T @ B
    return 0.5 * (M + M.T)


# --------------------------------------------------------------------------- surgery on one layer

class ProjFFN(nn.Module):
    """Replace ffn(x) by P ffn(x). P is symmetric, so y @ P is P y row-wise."""
    def __init__(self, ffn, P):
        super().__init__()
        self.ffn = ffn
        self.register_buffer("P", P)

    def forward(self, x):
        return self.ffn(x) @ self.P


def rand_proj(d, k, seed, device):
    g = torch.Generator(device="cpu").manual_seed(seed)
    Z = torch.randn(d, k, generator=g, dtype=torch.float64)
    Q, _ = torch.linalg.qr(Z)
    Q = Q[:, :k].to(device)
    return Q


def magnitude_mask(W2, frac_removed):
    """Zero the smallest-magnitude entries of W2 until they account for `frac_removed` of ||W2||_F^2.

    Matching on SQUARED norm, because interaction energy (an eigenvalue sum) is also a squared
    quantity. The actual removed fraction is reported, not assumed.
    """
    w = W2.abs().reshape(-1)
    if frac_removed <= 0:
        return torch.ones_like(W2, dtype=torch.bool), 0.0, 0
    order = torch.argsort(w)
    cs = torch.cumsum(w[order] ** 2, 0)
    tot = float(cs[-1])
    target = torch.tensor([frac_removed * tot], device=cs.device, dtype=cs.dtype)
    n_cut = int(torch.searchsorted(cs, target)[0].item())
    n_cut = max(0, min(n_cut, w.numel() - 1))
    keep = torch.ones(w.numel(), dtype=torch.bool, device=W2.device)
    keep[order[:n_cut]] = False
    actual = float((cs[n_cut - 1] / tot).item()) if n_cut > 0 else 0.0
    return keep.reshape(W2.shape), actual, n_cut


# --------------------------------------------------------------------------- forward passes

def eval_stats(net, g, vin, pad, vtrue, mask, bs):
    out = []
    for i in range(0, g.shape[0], bs):
        pr = net(g[i:i + bs], vin[i:i + bs], pad[i:i + bs]).float().cpu().numpy()
        out.append(cell_stats(pr, vtrue[i:i + bs].float().cpu().numpy(),
                              mask[i:i + bs].cpu().numpy()))
    return np.concatenate(out, 0)


def ffn_input_at(net, g, v, pad, li):
    """The vector that actually enters block li's feed-forward layer: norm1(x + attn(x))."""
    x = net.gene_emb(g) + net.val_emb(v)
    for j, b in enumerate(net.blocks):
        if j < li:
            x = b(x, pad)
        else:
            return b.norm1(x + b.attn(x, pad))
    raise IndexError("layer index past the end")


# --------------------------------------------------------------------------- identity checks

def identity_checks(f, xs, rng):
    """Everything downstream is void unless these relative errors are about 1e-12.

    (1) closed form vs direct build:  w^T G_sym w  ==  ||sym(T_w)||_F^2
    (2) the quadratic part:           u . W2[(Ax)*(Bx)]  ==  x^T sym(T_u) x
    (3) the whole layer, biases and all, in the augmented variable x~ = [x;1]
    """
    A = f.linear1a.weight.double(); ba = f.linear1a.bias.double()
    B = f.linear1b.weight.double(); bb = f.linear1b.bias.double()
    W2 = f.linear2.weight.double()
    d = A.shape[1]
    Aa = torch.cat([A, ba[:, None]], 1)
    Bb = torch.cat([B, bb[:, None]], 1)
    G = gram_from(mhat(A, B), W2)
    Ga = gram_from(mhat(Aa, Bb), W2)

    e1 = []
    for s in range(4):
        w = torch.randn(d, generator=rng, dtype=torch.float64, device=A.device)
        w = w / w.norm()
        lhs = float(w @ G @ w)
        rhs = float((sym_T(A, B, W2, w) ** 2).sum())
        e1.append(abs(lhs - rhs) / max(abs(rhs), 1e-300))

    e2, e3 = [], []
    for x in xs[:4]:
        x = x.double()
        xt = torch.cat([x, torch.ones(1, dtype=torch.float64, device=x.device)])
        u = torch.randn(d, generator=rng, dtype=torch.float64, device=x.device)
        u = u / u.norm()
        q = W2 @ ((A @ x) * (B @ x))
        lhs = float(u @ q)
        rhs = float(x @ sym_T(A, B, W2, u) @ x)
        e2.append(abs(lhs - rhs) / max(abs(rhs), 1e-300))
        full = W2 @ ((A @ x + ba) * (B @ x + bb))
        lhs = float(u @ full)
        rhs = float(xt @ sym_T(Aa, Bb, W2, u) @ xt)
        e3.append(abs(lhs - rhs) / max(abs(rhs), 1e-300))
    return float(max(e1)), float(max(e2)), float(max(e3)), G, Ga


def bound_check(f, xs, U, ev, Ua, eva, ks):
    """Measure the real projection error and compare it to the exact bound. Ratio must be <= 1.

    Spec basis (no bias): the bound covers the QUADRATIC part W2[(Ax)*(Bx)] only.
    Augmented basis: the bound covers the WHOLE layer output including bias terms.
    """
    A = f.linear1a.weight.double(); ba = f.linear1a.bias.double()
    B = f.linear1b.weight.double(); bb = f.linear1b.bias.double()
    W2 = f.linear2.weight.double()
    X = torch.stack([x.double() for x in xs])
    Q = ((X @ A.T) * (X @ B.T)) @ W2.T                    # quadratic part only
    F = ((X @ A.T + ba) * (X @ B.T + bb)) @ W2.T          # the whole layer
    n2 = (X * X).sum(1)
    tail = ev.clamp(min=0).flip(0).cumsum(0).flip(0)
    taila = eva.clamp(min=0).flip(0).cumsum(0).flip(0)
    rows = []
    for k in ks:
        if k >= U.shape[1]:
            continue
        Pk = U[:, :k] @ U[:, :k].T
        res = (Q - Q @ Pk).norm(dim=1)
        bnd = n2 * torch.sqrt(tail[k])
        Pa = Ua[:, :k] @ Ua[:, :k].T
        resa = (F - F @ Pa).norm(dim=1)
        bnda = (n2 + 1.0) * torch.sqrt(taila[k])
        rows.append(dict(k=int(k),
                         quad_worst_ratio=float((res / bnd.clamp(min=1e-300)).max()),
                         quad_median_ratio=float((res / bnd.clamp(min=1e-300)).median()),
                         full_worst_ratio=float((resa / bnda.clamp(min=1e-300)).max()),
                         full_median_ratio=float((resa / bnda.clamp(min=1e-300)).median()),
                         # how much of the layer's output the projector actually deletes. If this is
                         # ~0 the surgery is not wired up and a flat sweep would mean nothing.
                         rel_residual=float((resa / F.norm(dim=1).clamp(min=1e-30)).median())))
    quad_share = float((Q.norm(dim=1) / F.norm(dim=1).clamp(min=1e-30)).median())
    return rows, quad_share


def gelu_drift(f, xs, rng):
    """Show the structural asymmetry in one number.

    For our bilinear layer the second-order operator of output u is 2*sym(T_u): the same matrix for
    every input, so the cosine between its top eigenvectors across inputs is exactly 1.

    For a GELU layer H(x) = W1^T diag(c * gelu''(W1 x)) W1 depends on x, so the top eigenvector
    moves. The GELU layer used here has RANDOM weights of matching shape -- it is a shape match, not
    a trained model. It shows only that the operator moves with the input, which is the structural
    point. It is not a claim about how a trained GELU model behaves.
    """
    d = f.linear1a.weight.shape[1]
    dff = f.linear1a.weight.shape[0]
    W1 = torch.randn(dff, d, generator=rng, dtype=torch.float64, device=f.linear1a.weight.device)
    W1 *= float(f.linear1a.weight.double().std()) / max(float(W1.std()), 1e-30)
    b1 = torch.zeros(dff, dtype=torch.float64, device=W1.device)
    W2 = f.linear2.weight.double()
    u = torch.randn(d, generator=rng, dtype=torch.float64, device=W1.device)
    u = u / u.norm()
    c = W2.T @ u
    tops = []
    for x in xs[:8]:
        z = W1 @ x.double() + b1
        g2 = torch.exp(-0.5 * z * z) / math.sqrt(2 * math.pi) * (2.0 - z * z)   # gelu''
        H = (W1 * (c * g2)[:, None]).T @ W1
        _, V = torch.linalg.eigh(0.5 * (H + H.T))
        tops.append(V[:, -1])
    Tm = torch.nn.functional.normalize(torch.stack(tops), dim=1)
    S = (Tm @ Tm.T).abs()
    n = S.shape[0]
    return float((S.sum() - S.diagonal().sum()) / (n * (n - 1)))


# --------------------------------------------------------------------------- main

def kstar(ks, drops, thresh=0.01):
    """Smallest k whose drop is within the threshold AND stays within it for every larger k."""
    ks = list(ks)
    ok = [d <= thresh for d in drops]
    best = None
    for i in range(len(ks)):
        if all(ok[j] for j in range(len(ks)) if ks[j] >= ks[i]):
            if best is None or ks[i] < best:
                best = ks[i]
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", default="/workspace/gen1/scratch_bilinear_314M.pt")
    ap.add_argument("--data", default="/workspace/data/immune.h5ad")
    ap.add_argument("--n-cells", type=int, default=1024)
    ap.add_argument("--bs", type=int, default=24)
    ap.add_argument("--mask-frac", type=float, default=0.40)
    ap.add_argument("--layers", default="")           # blank = early / readout / late, auto
    ap.add_argument("--readout-layer", type=int, default=10)
    ap.add_argument("--ks", default="1024,512,384,256,192,128,96,64,48,32,16,8")
    ap.add_argument("--n-rand-seeds", type=int, default=3)
    ap.add_argument("--n-boot", type=int, default=500)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default="/workspace/out/t9_prune.json")
    args = ap.parse_args()

    import embedders as E
    from run_eval import load

    log("=" * 104)
    log("T9 -- how much of the feed-forward layer can be deleted before the model gets worse")
    log("=" * 104)
    log("Question: keep only a k-dimensional slice of the layer's output space. What is the smallest")
    log("k whose held-out masked-value correlation is within 0.01 of the full model?")
    log("The interaction basis is computed from WEIGHTS ONLY, so no evaluation cell is used to pick")
    log("it. Every cell below is held out by construction.\n")

    M = E.Scratch(args.ckpt, "t9", layer=-1)
    net = M.net
    d = M.cfg["d"]; nl = M.cfg["layers"]; dff = M.cfg["dff"]
    log("  model: d=%d  dff=%d  layers=%d  heads=%d  kind=%s"
        % (d, dff, nl, M.cfg["heads"], M.cfg.get("kind", "bilinear")))
    assert M.cfg.get("kind", "bilinear") == "bilinear", "this experiment only means anything for a bilinear FFN"
    assert net.val_emb.num_embeddings - 2 == M.MASK_BIN, "mask bin does not match the embedding table"

    if args.layers.strip():
        layers = [int(t) for t in args.layers.split(",") if t.strip()]
    else:
        layers = sorted({2, args.readout_layer, nl - 3})
    layers = [li for li in layers if 0 <= li < nl]
    # k = d is always included. At k = d the projector is the identity, so that row is the check
    # that the surgery is wired up at all. Leaving it to the --ks string meant that any d not
    # equal to 1024 silently skipped the check and the sweep went unverified.
    ks = sorted({d} | {min(int(t), d) for t in args.ks.split(",") if t.strip()}, reverse=True)
    log("  layers under test: %s   (early / best-readout %d / late)" % (layers, args.readout_layer))
    log("  ranks k: %s   (d = %d)" % (ks, d))

    # ---------------------------------------------------------------- data and the fixed mask
    X, y, batch, var = load(args.data, args.n_cells)
    cols, ids = M.map_genes(var)
    hit = len(cols) / max(1, len(var))
    log("\n  data: %s  cells=%d  genes mapped %d/%d (%.1f%%)"
        % (args.data, X.shape[0], len(cols), len(var), 100 * hit))
    assert hit > 0.30, "gene mapping collapsed -- refusing to produce numbers"
    G, V, NN = M.tokenize(X, cols, ids, np.random.default_rng(args.seed))
    g, vtrue, pad = M._pack(G, V, NN)
    gg = torch.Generator(device=DEV).manual_seed(args.seed)
    mask = (torch.rand(g.shape, device=DEV, generator=gg) < args.mask_frac) & (~pad)
    vin = torch.where(mask, torch.full_like(vtrue, M.MASK_BIN), vtrue)
    log("  masked %d of %d real positions (%.1f%%) with the MASK bin (%d)"
        % (int(mask.sum()), int((~pad).sum()), 100 * float(mask.float().sum() / (~pad).sum()),
           M.MASK_BIN))
    n_cells = g.shape[0]
    keep_cell = mask.sum(1).cpu().numpy() > 0
    log("  cells with at least one masked position: %d" % int(keep_cell.sum()))

    rngb = np.random.default_rng(args.seed + 77)
    bidx = rngb.integers(0, n_cells, size=(args.n_boot, n_cells))

    S_base = eval_stats(net, g, vin, pad, vtrue, mask, args.bs)
    r_base = r_point(S_base)
    log("\n  BASELINE held-out masked-value correlation, full model: r = %.4f" % r_base)
    assert r_base > 0.30, "the unpruned model is not reconstructing expression -- wiring is wrong"

    # ---------------------------------------------------------------- identity + bound checks
    li0 = args.readout_layer if args.readout_layer in layers else layers[0]
    f0 = net.blocks[li0].ffn
    h = ffn_input_at(net, g[:8], vin[:8], pad[:8], li0)
    real = (~pad[:8]).reshape(-1)
    xs_all = h.reshape(-1, d)[real]
    sel = torch.randperm(xs_all.shape[0], generator=torch.Generator().manual_seed(1))[:512]
    xs = [xs_all[int(i)] for i in sel]
    rngt = torch.Generator(device=xs_all.device).manual_seed(3)

    log("\n" + "-" * 104)
    log("STEP 1  numerical check of the algebra, in double precision, at layer %d" % li0)
    log("-" * 104)
    e1, e2, e3, Gd, Gad = identity_checks(f0, xs, rngt)
    log("  closed-form Gram    vs direct  ||sym(T_w)||_F^2 : relative error %.3e" % e1)
    log("  quadratic part      vs x^T sym(T_u) x           : relative error %.3e" % e2)
    log("  whole layer + bias  vs x~^T sym(T~_u) x~        : relative error %.3e" % e3)
    ok_alg = max(e1, e2, e3) < 1e-9
    log("  EVERYTHING BELOW IS VOID IF THESE ARE NOT ABOUT 1e-12.  status: %s"
        % ("OK" if ok_alg else "FAILED -- do not use the numbers below"))
    ev0, U0 = eig_desc(Gd)
    eva0, Ua0 = eig_desc(Gad)
    log("  smallest eigenvalue / largest = %.2e (must be >= about -1e-12; the Gram is PSD)"
        % float(ev0[-1] / ev0[0]))

    brows, quad_share = bound_check(f0, xs, U0, ev0, Ua0, eva0, ks)
    # k = d is skipped inside bound_check (the residual and the bound are both zero there), so if
    # every requested k were >= d the table would be empty and the max() calls below would raise.
    assert brows, "no k below d was requested -- the bound cannot be checked"
    log("\n  the exact bound, on real activations at layer %d" % li0)
    log("  %6s %14s %14s %14s %14s %16s"
        % ("k", "quad worst", "quad median", "full worst", "full median", "output deleted"))
    for r in brows:
        log("  %6d %14.4f %14.4f %14.4f %14.4f %16.4f"
            % (r["k"], r["quad_worst_ratio"], r["quad_median_ratio"],
               r["full_worst_ratio"], r["full_median_ratio"], r["rel_residual"]))
    worst = max([r["full_worst_ratio"] for r in brows] + [r["quad_worst_ratio"] for r in brows])
    live = max(r["rel_residual"] for r in brows)
    log("  Last column is the share of the layer's output the projector actually deletes, at that k.")
    log("  Largest = %.4f. If that were near zero the surgery would not be wired up and a flat" % live)
    log("  sweep would mean nothing.")
    assert live > 0.01, "the projector deletes almost nothing -- the surgery is not wired up"
    log("  These are measured error divided by the bound. Every one must be <= 1. Worst = %.4f  (%s)"
        % (worst, "OK" if worst <= 1.0 + 1e-9 else "BOUND VIOLATED -- the algebra is wrong"))
    log("  The median is far below 1 because the bound is worst-case over all inputs.")
    log("  Share of the layer's output that is the pure quadratic part: %.3f (median of the ratio of"
        % quad_share)
    log("  norms). The rest is the bias-driven linear and constant terms. The spec Gram covers only")
    log("  the quadratic part; the augmented Gram covers the whole layer, which is why both are run.")

    drift = gelu_drift(f0, xs, rngt)
    log("\n  the asymmetry, in one number:")
    log("    bilinear layer: the second-order operator is the same matrix for every input, so the")
    log("                    cosine between top eigenvectors across inputs is 1.000 by construction.")
    log("    GELU layer:     mean |cosine| between top eigenvectors across 8 real inputs = %.3f" % drift)
    log("    The GELU layer has random weights of matching shape. It shows only that the operator")
    log("    moves with the input. It is not a claim about a trained GELU model.")

    # ---------------------------------------------------------------- the sweep
    log("\n" + "-" * 104)
    log("STEP 2  the sweep. One layer is pruned at a time; every other layer is left alone.")
    log("-" * 104)
    rep = {"config": vars(args), "model": {"d": d, "dff": dff, "layers": nl},
           "r_baseline": r_base, "n_cells": int(n_cells),
           "n_masked": int(mask.sum()),
           "algebra": {"gram_closed_form_relerr": e1, "quadratic_relerr": e2,
                       "augmented_relerr": e3, "ok": bool(ok_alg),
                       "bound_rows": brows, "worst_bound_ratio": worst,
                       "quad_share_of_output": quad_share,
                       "gelu_top_eigvec_cosine_across_inputs": drift,
                       "bilinear_top_eigvec_cosine_across_inputs": 1.0},
           "layers": {}}

    def run_with(li, mod=None, w2=None):
        blk = net.blocks[li]
        old_ffn = blk.ffn
        old_w = None
        try:
            if w2 is not None:
                old_w = old_ffn.linear2.weight.data.clone()
                old_ffn.linear2.weight.data.copy_(w2)
            if mod is not None:
                blk.ffn = mod
            return eval_stats(net, g, vin, pad, vtrue, mask, args.bs)
        finally:
            blk.ffn = old_ffn
            if old_w is not None:
                old_ffn.linear2.weight.data.copy_(old_w)

    for li in layers:
        f = net.blocks[li].ffn
        A = f.linear1a.weight.double(); ba = f.linear1a.bias.double()
        B = f.linear1b.weight.double(); bb = f.linear1b.bias.double()
        W2 = f.linear2.weight.double()
        Mh = mhat(A, B)
        Mha = mhat(torch.cat([A, ba[:, None]], 1), torch.cat([B, bb[:, None]], 1))
        Gs = gram_from(Mh, W2); Ga = gram_from(Mha, W2)
        ev, U = eig_desc(Gs); eva, Ua = eig_desc(Ga)
        tot = float(ev.clamp(min=0).sum()); tota = float(eva.clamp(min=0).sum())
        cum = ev.clamp(min=0).cumsum(0) / max(tot, 1e-300)
        k90 = int((cum < 0.90).sum().item()) + 1
        k99 = int((cum < 0.99).sum().item()) + 1
        log("\n  LAYER %d   interaction energy: k for 90%% = %d, k for 99%% = %d  (out of d = %d)"
            % (li, k90, k99, d))

        rows = []
        for k in ks:
            row = {"k": int(k), "energy_interaction": float(cum[k - 1])}
            # arm 1: the interaction basis, spec formula (no bias column)
            P = (U[:, :k] @ U[:, :k].T).float().contiguous()
            row["r_int"] = r_point(run_with(li, ProjFFN(f, P)))
            # arm 2: the interaction basis of the augmented Gram (the one the full-output bound uses)
            Pa = (Ua[:, :k] @ Ua[:, :k].T).float().contiguous()
            Sa = run_with(li, ProjFFN(f, Pa))
            row["r_int_aug"] = r_point(Sa)
            row["energy_interaction_aug"] = float(eva.clamp(min=0).cumsum(0)[k - 1] / max(tota, 1e-300))
            row["subspace_overlap_spec_aug"] = float(
                ((U[:, :k].T @ Ua[:, :k]) ** 2).sum() / k)
            # arm 3 (control a): random projectors of the same rank
            rr, re, Srand = [], [], None
            for s in range(args.n_rand_seeds):
                Q = rand_proj(d, k, 1000 + 17 * s + li, U.device)
                Pr = (Q @ Q.T)
                re.append(float((Q * (Gs @ Q)).sum() / max(tot, 1e-300)))
                S = run_with(li, ProjFFN(f, Pr.float().contiguous()))
                if s == 0:
                    Srand = S
                rr.append(r_point(S))
            row["r_rand_mean"] = float(np.mean(rr)); row["r_rand_sd"] = float(np.std(rr))
            row["r_rand_all"] = [float(x) for x in rr]
            row["energy_random_mean"] = float(np.mean(re))
            # arm 4 (control b): magnitude pruning of W2, matched on removed fraction
            frac_rm = max(0.0, 1.0 - row["energy_interaction"])
            keep, actual, n_cut = magnitude_mask(W2, frac_rm)
            W2p = (W2 * keep).float()
            row["mag_target_frac_removed"] = frac_rm
            row["mag_actual_frac_removed"] = actual
            row["mag_weights_zeroed"] = int(n_cut)
            W2pd = W2p.double()
            row["mag_energy_left"] = float(((W2pd @ Mh) * W2pd).sum() / max(tot, 1e-300))
            row["r_mag"] = r_point(run_with(li, None, W2p))
            for nm, key in (("int", "r_int"), ("int_aug", "r_int_aug"),
                            ("rand", "r_rand_mean"), ("mag", "r_mag")):
                row["drop_" + nm] = r_base - row[key]
            rows.append(row)
            log("   k=%4d  energy %.4f | int %.4f  int+bias %.4f  rand %.4f+-%.4f (energy %.4f)  mag %.4f (cut %.3f of |W2|^2)"
                % (k, row["energy_interaction"], row["r_int"], row["r_int_aug"],
                   row["r_rand_mean"], row["r_rand_sd"], row["energy_random_mean"],
                   row["r_mag"], row["mag_actual_frac_removed"]))

        # k = d must reproduce the full model exactly (U U^T = I)
        top = [r for r in rows if r["k"] == d]
        if top:
            dd = abs(top[0]["r_int"] - r_base)
            log("   sanity: at k = d the projector is the identity. |r - r_full| = %.2e (%s)"
                % (dd, "OK" if dd < 1e-4 else "SOMETHING IS WRONG WITH THE SURGERY"))

        kk = [r["k"] for r in rows]
        ks_int = kstar(kk, [r["drop_int"] for r in rows])
        ks_aug = kstar(kk, [r["drop_int_aug"] for r in rows])
        ks_rnd = kstar(kk, [r["drop_rand"] for r in rows])
        ks_mag = kstar(kk, [r["drop_mag"] for r in rows])
        ks_rnd_each = [kstar(kk, [r_base - r["r_rand_all"][s] for r in rows])
                       for s in range(args.n_rand_seeds)]
        log("   k* (smallest rank whose correlation drop stays <= 0.01):")
        log("     interaction basis        %s" % ks_int)
        log("     interaction + bias       %s" % ks_aug)
        log("     random projector         %s   (per seed: %s)" % (ks_rnd, ks_rnd_each))
        log("     magnitude pruning of W2  %s" % ks_mag)

        # head-to-head with a bootstrap over cells, at the interaction arm's k*
        ci = None
        if ks_int is not None:
            kq = ks_int
            P = (U[:, :kq] @ U[:, :kq].T).float().contiguous()
            S_i = run_with(li, ProjFFN(f, P))
            Q = rand_proj(d, kq, 1000 + li, U.device)
            S_r = run_with(li, ProjFFN(f, (Q @ Q.T).float().contiguous()))
            # control (b) at the same operating point: magnitude pruning of W2, removing the same
            # fraction of interaction energy the rank-k* projector removes. Without this the
            # magnitude arm was only ever a printed column and never a comparison.
            e_at_k = float(cum[kq - 1])
            keep_m, actual_m, ncut_m = magnitude_mask(W2, max(0.0, 1.0 - e_at_k))
            S_m = run_with(li, None, (W2 * keep_m).float())
            lo_i, hi_i = boot_delta(S_base, S_i, bidx)
            lo_r, hi_r = boot_delta(S_base, S_r, bidx)
            lo_m, hi_m = boot_delta(S_base, S_m, bidx)
            r_i_b = r_from(S_i[bidx].sum(1))
            gap = pct_ci(r_i_b - r_from(S_r[bidx].sum(1)))
            gap_m = pct_ci(r_i_b - r_from(S_m[bidx].sum(1)))
            ci = {"k": int(kq),
                  "drop_int": r_base - r_point(S_i), "drop_int_ci": [lo_i, hi_i],
                  "drop_rand": r_base - r_point(S_r), "drop_rand_ci": [lo_r, hi_r],
                  "drop_mag": r_base - r_point(S_m), "drop_mag_ci": [lo_m, hi_m],
                  "mag_frac_of_W2_removed": actual_m, "mag_weights_zeroed": int(ncut_m),
                  "gain_over_random": gap[0], "gain_ci": [gap[1], gap[2]],
                  "beats_random": bool(gap[1] > 0),
                  "gain_over_magnitude": gap_m[0], "gain_mag_ci": [gap_m[1], gap_m[2]],
                  "beats_magnitude": bool(gap_m[1] > 0)}
            log("   at k = %d, bootstrapped over CELLS (%d resamples):" % (kq, args.n_boot))
            log("     drop with interaction basis  %.4f  [%.4f, %.4f]" % (ci["drop_int"], lo_i, hi_i))
            log("     drop with random projector   %.4f  [%.4f, %.4f]" % (ci["drop_rand"], lo_r, hi_r))
            log("     drop with magnitude pruning  %.4f  [%.4f, %.4f]  (%.3f of |W2|^2 zeroed)"
                % (ci["drop_mag"], lo_m, hi_m, actual_m))
            log("     interaction minus random     %+.4f [%+.4f, %+.4f]  (positive = the basis helps)"
                % (ci["gain_over_random"], ci["gain_ci"][0], ci["gain_ci"][1]))
            log("     interaction minus magnitude  %+.4f [%+.4f, %+.4f]  (positive = the basis beats"
                " the cheap basis-free alternative)"
                % (ci["gain_over_magnitude"], ci["gain_mag_ci"][0], ci["gain_mag_ci"][1]))

        rep["layers"][str(li)] = {"k_for_90pct_energy": k90, "k_for_99pct_energy": k99,
                                  "rows": rows,
                                  "kstar": {"interaction": ks_int, "interaction_aug": ks_aug,
                                            "random": ks_rnd, "random_per_seed": ks_rnd_each,
                                            "magnitude": ks_mag},
                                  "headtohead": ci}
        del Mh, Mha, Gs, Ga, U, Ua
        if DEV == "cuda":
            torch.cuda.empty_cache()

    # ---------------------------------------------------------------- control (c): untrained twin
    log("\n" + "-" * 104)
    log("STEP 3  control (c): the untrained twin. Same architecture, same tokenizer, random weights.")
    log("-" * 104)
    Mr = E.Scratch(args.ckpt, "t9_rand", layer=-1, random_init=True)
    netr = Mr.net
    S_br = eval_stats(netr, g, vin, pad, vtrue, mask, args.bs)
    r_br = r_point(S_br)
    log("  untrained twin baseline correlation r = %.4f" % r_br)
    log("  A 0.01 drop is not a meaningful yardstick against a baseline this low, so k* is not")
    log("  reported for the twin. What IS comparable is how hard its interaction spectrum")
    log("  concentrates -- that tells us whether concentration is training or just architecture.")
    if not np.isfinite(r_br):
        log("  the twin's correlation is undefined (its predictions do not vary), so its correlation")
        log("  sweep below carries no information. Its SPECTRUM is still a valid comparison.")
    twin = {}
    twin_beaten = []
    for li in layers:
        fr = netr.blocks[li].ffn
        Ar = fr.linear1a.weight.double(); Br = fr.linear1b.weight.double()
        W2r = fr.linear2.weight.double()
        evr, _ = eig_desc(gram_from(mhat(Ar, Br), W2r))
        cr = evr.clamp(min=0).cumsum(0) / max(float(evr.clamp(min=0).sum()), 1e-300)
        k90r = int((cr < 0.90).sum().item()) + 1
        k99r = int((cr < 0.99).sum().item()) + 1
        tr = rep["layers"][str(li)]
        tighter = bool(tr["k_for_90pct_energy"] < k90r)
        twin_beaten.append(tighter)
        log("    layer %2d   trained: k90 = %4d  k99 = %4d      untrained twin: k90 = %4d  k99 = %4d"
            "   %s"
            % (li, tr["k_for_90pct_energy"], tr["k_for_99pct_energy"], k90r, k99r,
               "training concentrates it" if tighter else "NO TIGHTER THAN RANDOM WEIGHTS"))
        twin[str(li)] = {"k_for_90pct_energy": k90r, "k_for_99pct_energy": k99r,
                         "trained_k_for_90pct_energy": int(tr["k_for_90pct_energy"]),
                         "trained_concentrates_more": tighter}
    n_twin = sum(1 for t in twin_beaten if t)
    log("  layers where the TRAINED spectrum concentrates tighter than the untrained twin: %d of %d"
        % (n_twin, len(twin_beaten)))
    if n_twin < len(twin_beaten):
        log("  At the layers where it does not, the concentration is a fact about the architecture,")
        log("  not about training, and the pruning result there says nothing about what was learned.")
    # one correlation sweep on the twin at the readout layer, for completeness
    lr = args.readout_layer if args.readout_layer in layers else layers[0]
    fr = netr.blocks[lr].ffn
    Ar = fr.linear1a.weight.double(); Br = fr.linear1b.weight.double(); W2r = fr.linear2.weight.double()
    evr, Ur = eig_desc(gram_from(mhat(Ar, Br), W2r))
    twin_rows = []
    for k in ks:
        blk = netr.blocks[lr]; old = blk.ffn
        try:
            blk.ffn = ProjFFN(fr, (Ur[:, :k] @ Ur[:, :k].T).float().contiguous())
            rv = r_point(eval_stats(netr, g, vin, pad, vtrue, mask, args.bs))
        finally:
            blk.ffn = old
        twin_rows.append({"k": int(k), "r": rv, "drop": r_br - rv})
    log("  twin, layer %d, interaction basis: %s"
        % (lr, ", ".join("k=%d r=%.4f" % (r["k"], r["r"]) for r in twin_rows)))
    rep["untrained_twin"] = {"r_baseline": r_br, "spectrum": twin, "rows": twin_rows,
                             "layer_swept": int(lr),
                             "r_baseline_usable": bool(np.isfinite(r_br)),
                             "n_layers_trained_concentrates_more": int(n_twin),
                             "n_layers_tested": int(len(twin_beaten))}
    del netr, Mr
    if DEV == "cuda":
        torch.cuda.empty_cache()

    # ---------------------------------------------------------------- the summary table
    log("\n" + "=" * 104)
    log("SUMMARY -- smallest rank k whose held-out correlation stays within 0.01 of the full model")
    log("=" * 104)
    log("  %-7s %10s %12s %14s %12s %12s %12s"
        % ("layer", "k* int", "k* int+bias", "k* random", "k* magnitude", "energy@k*", "int-rand"))
    verdicts = []
    for li in layers:
        L = rep["layers"][str(li)]
        kst = L["kstar"]
        e_at = ""
        for r in L["rows"]:
            if kst["interaction"] is not None and r["k"] == kst["interaction"]:
                e_at = "%.4f" % r["energy_interaction"]
        gp = L["headtohead"]["gain_over_random"] if L["headtohead"] else float("nan")
        log("  %-7d %10s %12s %14s %12s %12s %+12.4f"
            % (li, kst["interaction"], kst["interaction_aug"], kst["random"], kst["magnitude"],
               e_at, gp))
        ki, kr = kst["interaction"], kst["random"]
        if ki is None:
            verdicts.append(False)
        elif kr is None:
            verdicts.append(True)
        else:
            verdicts.append(ki < kr)
    rep["verdict_per_layer_interaction_beats_random"] = [bool(v) for v in verdicts]

    # kill criterion
    gains = [rep["layers"][str(li)]["headtohead"] for li in layers]
    gains = [gg for gg in gains if gg is not None]
    beats = sum(1 for gg in gains if gg["gain_ci"][0] > 0)
    beats_mag = sum(1 for gg in gains if gg["gain_mag_ci"][0] > 0)
    n_better = sum(1 for v in verdicts if v)
    log("\n  KILL CRITERION: if the interaction basis is no better than a random projector of the")
    log("  same rank, the exact bound buys nothing and this is a negative.")
    log("  layers where the interaction k* is smaller than the random k*: %d of %d" % (n_better, len(verdicts)))
    log("  layers where the interaction arm beats random at matched k with a 95% interval that")
    log("  excludes zero: %d of %d" % (beats, len(gains)))
    log("  layers where it also beats magnitude pruning of W2 at the same removed energy: %d of %d"
        % (beats_mag, len(gains)))
    log("  layers where the trained spectrum concentrates tighter than the untrained twin: %d of %d"
        % (n_twin, len(twin_beaten)))

    if not ok_alg or worst > 1.0 + 1e-9:
        verdict = ("VOID. The algebra did not check out numerically, so no number above can be "
                   "trusted. Fix the identity or the bound first.")
    elif n_better == 0 and beats == 0:
        verdict = ("NEGATIVE. A random slice of the layer's output space of the same size works as "
                   "well as the interaction slice. The exact bound is real algebra but it buys "
                   "nothing in practice: the layer is simply not using most of its output "
                   "directions, whichever ones you keep.")
    elif beats == len(gains) and n_better == len(verdicts) and beats_mag == len(gains) \
            and n_twin == len(twin_beaten):
        verdict = ("POSITIVE. The interaction basis prunes strictly harder than a random slice of "
                   "the same rank at every layer tested, and the gap's 95% interval excludes zero. "
                   "It also beats magnitude pruning at the same removed energy, and the trained "
                   "spectrum concentrates tighter than the untrained twin's, so this is a fact "
                   "about training and not only about the architecture. The weights-only basis, "
                   "and with it the exact error bound, is doing real work.")
    elif beats == len(gains) and n_twin < len(twin_beaten):
        verdict = ("WEAK. The interaction basis beats a random projector, but the untrained twin's "
                   "interaction spectrum concentrates just as hard at %d of %d layers. The "
                   "concentration is then a property of the architecture, not of what the model "
                   "learned." % (len(twin_beaten) - n_twin, len(twin_beaten)))
    elif beats == len(gains) and beats_mag == 0:
        verdict = ("WEAK. The interaction basis beats a random projector but does not beat plain "
                   "magnitude pruning of W2 at the same removed energy. The gauge-invariant basis "
                   "is not buying anything a cheap basis-free method does not already give.")
    else:
        verdict = ("MIXED. The interaction basis helps at some layers and not others. Read the "
                   "per-layer table, not this line.")
    log("\n  VERDICT: " + verdict)
    log("\n  In plain words: we deleted output directions from one feed-forward layer at a time and")
    log("  watched the model's ability to fill in held-out expression values. The interaction basis")
    log("  is picked from the weights alone and comes with a guarantee on the error. The random")
    log("  basis is the arm that decides whether that guarantee is worth anything.")
    log("  What was NOT done: we pruned one layer at a time, never all layers together, so this")
    log("  says nothing about a compressed model end to end. We also did not retrain after pruning.")
    rep["verdict"] = verdict
    rep["n_layers_interaction_kstar_smaller"] = int(n_better)
    rep["n_layers_gain_ci_excludes_zero"] = int(beats)
    rep["n_layers_beats_magnitude_ci_excludes_zero"] = int(beats_mag)
    rep["n_layers_trained_concentrates_more_than_twin"] = int(n_twin)
    rep["runtime_min"] = (time.time() - T0) / 60.0

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    json.dump(rep, open(args.out, "w"), indent=1, default=float)
    log("\n  ran in %.1f min" % ((time.time() - T0) / 60.0))
    log("wrote %s" % args.out)


if __name__ == "__main__":
    main()
