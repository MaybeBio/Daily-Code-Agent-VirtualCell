"""
T2 -- the closed-form operator, written down and verified at d=1024 on the 314M.

PART 1 -- the FFN interaction operator.
For the bilinear FFN  ffn(x) = W2 ((W1a x + ba) * (W1b x + bb))  and an output direction u,
with c = W2^T u,

    u . ffn(x) = x^T B_u x + (linear in x) + const,     B_u = sym( sum_h c_h * a_h (outer) b_h )

where a_h and b_h are rows h of W1a and W1b. The Gram trick avoids ever building the d^3 tensor:
the output-mode Gram is

    G = W2 [ (W1a W1a^T) * (W1b W1b^T) ] W2^T          (* is elementwise)

so a 1024^3 = 1.07e9-entry tensor SVD becomes a 1024x1024 eigendecomposition.

TWO CHECKS, and the second is the one the plan actually asks for:
  (a) algebraic -- does G match the Gram computed from explicitly built slices?
  (b) BEHAVIOURAL -- does B_u reproduce the layer's ACTUAL second-order response to a two-gene
      perturbation, measured by central differences on the real module, on real cells at d=1024?
      An operator that is algebraically correct but does not predict the layer's own response is
      not a description of the computation. The earlier 1.4e-06 check was algebra only, at d=512,
      on a grafted scGPT.

PART 2 -- the four-term split of the attention score.
x = gene_emb + val_emb, so  s_ij = x_i^T M_qk x_j  splits exactly into four pieces:
    gene x gene, gene x level, level x gene, level x level.
This says how much of the attention score is gene identity and how much is expression level.
"""
import json, sys, time
import numpy as np
import torch

sys.path.insert(0, "/workspace")
DEV = "cuda"


def log(*a):
    print(*a, flush=True)


@torch.no_grad()
def gram_closed_form(ffn):
    """G = W2 [ (W1a W1a^T) * (W1b W1b^T) ] W2^T, in float64."""
    A = ffn.linear1a.weight.double()      # (dff, d)
    B = ffn.linear1b.weight.double()      # (dff, d)
    W2 = ffn.linear2.weight.double()      # (d, dff)
    return W2 @ ((A @ A.T) * (B @ B.T)) @ W2.T


@torch.no_grad()
def B_of_u(ffn, u):
    """B_u = sym(sum_h c_h a_h b_h^T), built directly."""
    A = ffn.linear1a.weight.double()
    B = ffn.linear1b.weight.double()
    c = (ffn.linear2.weight.double().T @ u.double())         # (dff,)
    M = (A * c[:, None]).T @ B                               # (d, d)
    return 0.5 * (M + M.T)


@torch.no_grad()
def check_gram(ffn, n_probe=24, seed=0):
    """(a) algebraic: G[u,u'] must equal <T_u, T_u'> for random output directions."""
    G = gram_closed_form(ffn)
    d = ffn.linear2.weight.shape[0]
    g = torch.Generator(device=DEV).manual_seed(seed)
    idx = torch.randperm(d, generator=g, device=DEV)[:n_probe]
    errs = []
    for a_ in idx[:8]:
        ua = torch.zeros(d, device=DEV); ua[a_] = 1.0
        Ta = B_of_u(ffn, ua)
        for b_ in idx[:8]:
            ub = torch.zeros(d, device=DEV); ub[b_] = 1.0
            Tb = B_of_u(ffn, ub)
            # <sym(T_a), sym(T_b)> vs the Gram entry; the Gram is on the unsymmetrised tensor,
            # so compare against the unsymmetrised inner product
            A = ffn.linear1a.weight.double(); B = ffn.linear1b.weight.double()
            ca = ffn.linear2.weight.double().T @ ua.double()
            cb = ffn.linear2.weight.double().T @ ub.double()
            direct = float(((A * ca[:, None]).T @ B * ((A * cb[:, None]).T @ B)).sum())
            errs.append(abs(direct - float(G[a_, b_])) / max(abs(float(G[a_, b_])), 1e-12))
    return float(np.median(errs)), float(np.max(errs))


@torch.no_grad()
def check_behavioural(ffn, x, u, pairs, eps=1e-3):
    """(b) does B_u predict the module's own mixed second derivative?

    For q(x) = u . ffn(x), the mixed second derivative in coordinates i, j is exactly 2*B_u[i,j].
    Central differences on the REAL module:
        d2 = [q(x+ei+ej) - q(x+ei-ej) - q(x-ei+ej) + q(x-ei-ej)] / (4 eps^2)
    """
    d = x.shape[-1]
    got, want = [], []
    for (i, j) in pairs:
        e_i = torch.zeros(d, device=x.device, dtype=x.dtype); e_i[i] = eps
        e_j = torch.zeros(d, device=x.device, dtype=x.dtype); e_j[j] = eps
        q = lambda z: float(u.double() @ ffn(z).double())
        d2 = (q(x + e_i + e_j) - q(x + e_i - e_j) - q(x - e_i + e_j) + q(x - e_i - e_j)) / (4 * eps ** 2)
        got.append(d2)
        want.append(2.0 * float(B_of_u(ffn, u)[i, j]))
    got, want = np.array(got), np.array(want)
    rel = np.abs(got - want) / np.maximum(np.abs(want), 1e-9)
    return float(np.median(rel)), float(np.corrcoef(got, want)[0, 1]), got, want


@torch.no_grad()
def four_term_split(net, g, v, pad, layer=0, bs=8, n=64):
    """s_ij = (gene_i + level_i)^T M_qk (gene_j + level_j) -- exact four-way split."""
    blk = net.blocks[layer]; at = blk.attn
    dh = at.dh
    shares = np.zeros(4)
    tot = 0.0
    for b0 in range(0, min(n, g.shape[0]), bs):
        G = net.gene_emb(g[b0:b0 + bs]).double()
        Vv = net.val_emb(v[b0:b0 + bs]).double()
        pd = pad[b0:b0 + bs]
        m = ~pd
        Wq = at.Wq.weight.double(); Wk = at.Wk.weight.double()
        bq = at.Wq.bias.double(); bk = at.Wk.bias.double()
        parts = []
        for (L_, R_) in ((G, G), (G, Vv), (Vv, G), (Vv, Vv)):
            q = L_ @ Wq.T
            k = R_ @ Wk.T
            s = torch.einsum("bld,bmd->blm", q, k) / np.sqrt(dh)
            parts.append(s)
        # bias terms are shared by all four and are excluded from the split
        stack = torch.stack(parts)                                   # (4, B, L, L)
        for bi in range(stack.shape[1]):
            mm = m[bi]
            sub = stack[:, bi][:, mm][:, :, mm]
            shares += (sub ** 2).sum((1, 2)).cpu().numpy()
            tot += float((sub.sum(0) ** 2).sum())
    return shares / max(shares.sum(), 1e-12), float(tot)


if __name__ == "__main__":
    import embedders as E
    from run_eval import load
    t0 = time.time()
    CK = "/workspace/gen1/scratch_bilinear_314M.pt"
    log("=" * 96)
    log("T2 -- the closed-form operator, verified at d=1024 on the 314M")
    log("=" * 96)
    X, y, b, var = load("/workspace/data/immune.h5ad", 500)
    M = E.Scratch(CK, "t2", layer=-1)
    net = M.net
    d = net.blocks[0].ffn.linear2.weight.shape[0]
    dff = net.blocks[0].ffn.linear1a.weight.shape[0]
    log("  d = %d, dff = %d, layers = %d" % (d, dff, len(net.blocks)))
    log("  the full interaction tensor would be d^2 x dff = %s entries; the Gram is %d x %d"
        % (format(d * d * dff, ","), d, d))

    out = {"d": d, "dff": dff}
    log("\n  (a) ALGEBRAIC CHECK -- Gram closed form vs directly built slices")
    log("  %-8s %16s %16s" % ("layer", "median rel err", "max rel err"))
    alg = {}
    for L_ in (0, 10, 23):
        med, mx = check_gram(net.blocks[L_].ffn)
        alg[L_] = {"median_rel_err": med, "max_rel_err": mx}
        log("  L%-7d %16.3e %16.3e" % (L_, med, mx))
    out["algebraic"] = alg

    log("\n  (b) BEHAVIOURAL CHECK -- does B_u predict the module's own second-order response?")
    log("      central differences on the real module, at real cell activations")
    cols, ids = M.map_genes(var)
    G_, V_, NN = M.tokenize(X[:8], cols, ids, np.random.default_rng(0))
    gg, vv, pdd = M._pack(G_, V_, NN)
    rng = np.random.default_rng(0)
    beh = {}
    for L_ in (0, 10, 23):
        h = net.gene_emb(gg[:1]) + net.val_emb(vv[:1])
        for li in range(L_):
            h = net.blocks[li](h, pdd[:1])
        x = h[0, 0].double()
        u = torch.zeros(d, device=DEV, dtype=torch.float64); u[rng.integers(d)] = 1.0
        pairs = [(int(rng.integers(d)), int(rng.integers(d))) for _ in range(40)]
        ffn = net.blocks[L_].ffn.double()
        med, r, got, want = check_behavioural(ffn, x, u, pairs)
        net.blocks[L_].ffn.float()
        beh[L_] = {"median_rel_err": med, "pearson_r": r}
        log("  L%-7d median relative error %.3e   correlation with prediction %.6f"
            % (L_, med, r))
    out["behavioural"] = beh

    log("\n  PART 2 -- the four-term split of the attention score s_ij")
    log("  %-8s %12s %12s %12s %12s" % ("layer", "gene x gene", "gene x lvl", "lvl x gene", "lvl x lvl"))
    sp = {}
    for L_ in (0, 10, 23):
        sh, _ = four_term_split(net, gg, vv, pdd, layer=L_)
        sp[L_] = {"gene_gene": sh[0], "gene_level": sh[1], "level_gene": sh[2], "level_level": sh[3]}
        log("  L%-7d %12.4f %12.4f %12.4f %12.4f" % (L_, sh[0], sh[1], sh[2], sh[3]))
    out["score_split"] = sp
    log("\n  gene x gene is the only term that carries a gene-to-gene interaction. The rest are")
    log("  gene identity against expression level, or level against level.")

    with open("/workspace/out/t2_closedform.json", "w") as fh:
        json.dump(out, fh, indent=2, default=float)
    log("\nwrote /workspace/out/t2_closedform.json  (%.1f min)" % ((time.time() - t0) / 60))
