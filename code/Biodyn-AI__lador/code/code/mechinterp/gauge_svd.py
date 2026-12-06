"""
GAUGE -- the weight-space spectral read that only a bilinear model admits.

THE CLAIM. For ffn(x) = W2[(W1a x + ba) * (W1b x + bb)] there is a large group of reparameterisations
that leave the function EXACTLY unchanged:
   (1) per-unit scaling   W1a -> D W1a, ba -> D ba, W1b -> D^-1 W1b, bb -> D^-1 bb   (D diagonal)
   (2) per-unit a/b swap  (multiplication commutes)
   (3) permutation of hidden units, absorbed by W2
That is dff dimensions of pure gauge. So the singular values of W1a on their own are NOT a property
of the network -- rescaling rows changes them while the function is identical.

The gauge-INVARIANT object is the interaction tensor
   T[u,i,j] = sum_h W2[u,h] W1a[h,i] W1b[h,j]
Scaling cancels inside the product, permutation vanishes in the sum, and the a/b swap transposes
(i,j) -- so sym(T) is the invariant. Its spectrum comes from the Gram
   G = W2 [ (W1a W1a^T) * (W1b W1b^T) ] W2^T
without ever building the d^2 x dff tensor.

A GELU FFN admits no such object. gelu is not homogeneous so the scaling gauge does not exist, and
its second-order operator W1^T diag(c * gelu''(W1 x)) W1 DEPENDS ON x. There is no
input-independent interaction tensor to decompose.

THE CONTROL THIS RUN EXISTS TO PROVIDE. An earlier gauge result in this project (T3) was empty: the
read was invariant to a normaliser, but it was ALSO invariant to a meaningless shuffle, and
something that does not react to nonsense is not evidence. So invariance is only claimed here if
BOTH hold:
   - the spectrum is unchanged under transformations that provably preserve the function, AND
   - the spectrum DOES change under a transformation that breaks the function.
Both are measured below, and the function change is measured alongside so the two cannot be confused.
"""
import argparse, glob, json, os, sys, time
import numpy as np
import torch

sys.path.insert(0, "/workspace")
sys.path.insert(0, "/workspace/c2")
DEV = "cuda"


def log(*a):
    print(*a, flush=True)


def gram_spectrum(f, symmetrised=True):
    """Eigenvalues of the interaction Gram, descending.

    G_raw = W2 [ (A A^T) * (B B^T) ] W2^T is the output-mode Gram of the UNSYMMETRISED tensor T.
    It is invariant under the scaling and permutation parts of the gauge group, but NOT under a
    partial a/b swap: for a unit h that is swapped and a unit h' that is not, the term
    (A_h.A_h')(B_h.B_h') becomes (B_h.A_h')(A_h.B_h'), which is a different number.

    The fully invariant object is the Gram of sym(T), and it has a closed form too:
        G_sym = 1/2 [ W2 ((A A^T)*(B B^T)) W2^T  +  W2 ((A B^T)*(B A^T)) W2^T ]
    because <T_u, T_u'^T> = sum_ij T_uij T_u'ji = W2 ((A B^T)*(B A^T)) W2^T.
    Since the a/b swap exchanges those two terms, their mean is invariant under all three parts of
    the group. That is the correct gauge-invariant spectrum, and the difference is measured below.
    """
    A = f.linear1a.weight.double(); B = f.linear1b.weight.double(); W2 = f.linear2.weight.double()
    G = W2 @ ((A @ A.T) * (B @ B.T)) @ W2.T
    if symmetrised:
        G = 0.5 * (G + W2 @ ((A @ B.T) * (B @ A.T)) @ W2.T)
    ev = torch.linalg.eigvalsh(0.5 * (G + G.T))
    return ev.flip(0).clamp(min=0)


def naive_svd(f):
    """Singular values of W1a alone -- the thing that is NOT gauge invariant."""
    return torch.linalg.svdvals(f.linear1a.weight.double())


def apply_gauge(f, rng, scale=True, swap=True, perm=True):
    """A transformation that provably leaves the function unchanged."""
    dff = f.linear1a.weight.shape[0]
    with torch.no_grad():
        if scale:
            d = torch.exp(torch.randn(dff, generator=rng, device=f.linear1a.weight.device) * 0.8)
            f.linear1a.weight.mul_(d[:, None]); f.linear1a.bias.mul_(d)
            f.linear1b.weight.div_(d[:, None]); f.linear1b.bias.div_(d)
        if swap:
            m = torch.rand(dff, generator=rng, device=f.linear1a.weight.device) < 0.5
            wa = f.linear1a.weight[m].clone(); ba = f.linear1a.bias[m].clone()
            f.linear1a.weight[m] = f.linear1b.weight[m]; f.linear1a.bias[m] = f.linear1b.bias[m]
            f.linear1b.weight[m] = wa; f.linear1b.bias[m] = ba
        if perm:
            p = torch.randperm(dff, generator=rng, device=f.linear1a.weight.device)
            f.linear1a.weight.copy_(f.linear1a.weight[p]); f.linear1a.bias.copy_(f.linear1a.bias[p])
            f.linear1b.weight.copy_(f.linear1b.weight[p]); f.linear1b.bias.copy_(f.linear1b.bias[p])
            f.linear2.weight.copy_(f.linear2.weight[:, p])
    return f


def apply_fake_gauge(f, rng):
    """Scale W1a WITHOUT compensating W1b. Breaks the function -- the control."""
    dff = f.linear1a.weight.shape[0]
    with torch.no_grad():
        d = torch.exp(torch.randn(dff, generator=rng, device=f.linear1a.weight.device) * 0.8)
        f.linear1a.weight.mul_(d[:, None]); f.linear1a.bias.mul_(d)
    return f


def rel_spec_change(s0, s1, k=64):
    a = s0[:k] / s0[:k].sum().clamp(min=1e-30)
    b = s1[:k] / s1[:k].sum().clamp(min=1e-30)
    return float((a - b).abs().sum())


@torch.no_grad()
def hessian_input_dependence(f, xs, u, kind):
    """How much does the layer's second-order operator move as the input moves?

    bilinear: the Hessian is 2*sym(T_u) and does not depend on x at all -- constant by construction.
    gelu:     H = W1^T diag(c * gelu''(W1 x)) W1, which moves with x.
    Returns the mean pairwise cosine between top eigenvectors across the given inputs.
    """
    W1 = (f.linear1a.weight if kind == "bilinear" else f.linear1.weight).double()
    W2 = f.linear2.weight.double()
    c = W2.T @ u.double()
    tops = []
    for x in xs:
        if kind == "bilinear":
            A = f.linear1a.weight.double(); B = f.linear1b.weight.double()
            M = (A * c[:, None]).T @ B
            H = M + M.T
        else:
            z = W1 @ x.double() + f.linear1.bias.double()
            # gelu'' (tanh approximation is close enough for a spectrum comparison)
            g2 = torch.exp(-0.5 * z * z) / np.sqrt(2 * np.pi) * (2 - z * z)
            H = W1.T @ torch.diag(c * g2) @ W1
        ev, V = torch.linalg.eigh(0.5 * (H + H.T))
        tops.append(V[:, -1])
    T = torch.stack(tops)
    T = torch.nn.functional.normalize(T, dim=1)
    S = (T @ T.T).abs()
    n = S.shape[0]
    return float((S.sum() - S.diagonal().sum()) / (n * (n - 1)))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt-dir", default="/workspace/c2/ckpt")
    ap.add_argument("--big", default="/workspace/gen1/scratch_bilinear_314M.pt")
    ap.add_argument("--out", default="/workspace/out/gauge_svd.json")
    args = ap.parse_args()
    from scale_lib_c2 import ScratchSCGPT, N_BINS
    t0 = time.time()
    log("=" * 100)
    log("GAUGE -- the weight-space spectral read that only a bilinear model admits")
    log("=" * 100)
    rep = {}

    def load(path):
        d = torch.load(path, map_location="cpu", weights_only=False)
        cfg = d["config"]
        sd = d["model"]
        key = "gene_emb.weight" if "gene_emb.weight" in sd else next(
            k for k in sd if k.endswith("gene_emb.weight"))
        pre = key[:-len("gene_emb.weight")]
        if pre:
            sd = {k[len(pre):]: v for k, v in sd.items() if k.startswith(pre)}
        m = ScratchSCGPT(sd["gene_emb.weight"].shape[0], d["kind"], cfg["d"], cfg["layers"],
                         cfg["heads"], cfg["dff"], N_BINS, cfg.get("attn", "sqnorm"))
        m.load_state_dict(sd)
        return m.to(DEV).eval(), d["kind"], cfg.get("attn", "sqnorm")

    cks = sorted(glob.glob(os.path.join(args.ckpt_dir, "*.pt")))
    if os.path.exists(args.big):
        cks = cks + [args.big]
    for path in cks:
        name = os.path.basename(path)
        try:
            m, kind, attn = load(path)
        except Exception as e:
            log("  %s: could not load (%s)" % (name, e)); continue
        tag = "%s+%s" % (attn, kind)
        L = len(m.blocks) // 2
        f = m.blocks[L].ffn
        x = torch.randn(64, m.gene_emb.weight.shape[1], device=DEV)
        y0 = f(x).clone()

        if kind != "bilinear":
            u = torch.zeros(m.gene_emb.weight.shape[1], device=DEV); u[0] = 1.0
            xs = [torch.randn(m.gene_emb.weight.shape[1], device=DEV) for _ in range(12)]
            dep = hessian_input_dependence(f, xs, u, "gelu")
            rep[name] = {"arm": tag, "kind": kind,
                         "gauge_group": "permutation only (gelu is not homogeneous)",
                         "interaction_tensor": "does not exist -- second order depends on x",
                         "hessian_top_eigvec_agreement_across_inputs": dep}
            log("\n  %-42s  [%s]" % (name, tag))
            log("    no input-independent interaction tensor exists.")
            log("    top eigenvector of the second-order operator, agreement across 12 inputs: %.4f"
                % dep)
            del m; torch.cuda.empty_cache(); continue

        # which part of the gauge group does each construction actually survive?
        per_op = {}
        for opname, kw in (("scale", dict(scale=True, swap=False, perm=False)),
                           ("swap", dict(scale=False, swap=True, perm=False)),
                           ("permute", dict(scale=False, swap=False, perm=True)),
                           ("all_three", dict(scale=True, swap=True, perm=True))):
            mm, _, _ = load(path)
            ff = mm.blocks[L].ffn
            g_raw0 = gram_spectrum(ff, symmetrised=False)
            g_sym0 = gram_spectrum(ff, symmetrised=True)
            yy0 = ff(x).clone()
            apply_gauge(ff, torch.Generator(device=DEV).manual_seed(0), **kw)
            per_op[opname] = {
                "function": float((ff(x) - yy0).abs().max() / yy0.abs().max()),
                "gram_raw": rel_spec_change(g_raw0, gram_spectrum(ff, symmetrised=False)),
                "gram_sym": rel_spec_change(g_sym0, gram_spectrum(ff, symmetrised=True))}
            del mm
            torch.cuda.empty_cache()

        s_gram0 = gram_spectrum(f); s_svd0 = naive_svd(f)
        rng = torch.Generator(device=DEV).manual_seed(0)
        apply_gauge(f, rng)
        y1 = f(x)
        s_gram1 = gram_spectrum(f); s_svd1 = naive_svd(f)
        fn_change_gauge = float((y1 - y0).abs().max() / y0.abs().max())
        d_gram_gauge = rel_spec_change(s_gram0, s_gram1)
        d_svd_gauge = rel_spec_change(s_svd0, s_svd1)

        m2, _, _ = load(path)
        f2 = m2.blocks[L].ffn
        y0b = f2(x).clone()
        s_gram0b = gram_spectrum(f2)
        rng2 = torch.Generator(device=DEV).manual_seed(1)
        apply_fake_gauge(f2, rng2)
        y2 = f2(x)
        fn_change_fake = float((y2 - y0b).abs().max() / y0b.abs().max())
        d_gram_fake = rel_spec_change(s_gram0b, gram_spectrum(f2))

        u = torch.zeros(m.gene_emb.weight.shape[1], device=DEV); u[0] = 1.0
        xs = [torch.randn(m.gene_emb.weight.shape[1], device=DEV) for _ in range(12)]
        dep = hessian_input_dependence(m2.blocks[L].ffn, xs, u, "bilinear")

        rep[name] = {"arm": tag, "kind": kind,
                     "gauge_function_change": fn_change_gauge,
                     "gauge_interaction_spectrum_change": d_gram_gauge,
                     "gauge_naive_W1a_svd_change": d_svd_gauge,
                     "fake_function_change": fn_change_fake,
                     "fake_interaction_spectrum_change": d_gram_fake,
                     "hessian_top_eigvec_agreement_across_inputs": dep,
                     "per_operation": per_op}
        log("\n  %-42s  [%s]" % (name, tag))
        log("    which construction survives which part of the gauge group?")
        log("      %-10s %14s %14s %14s" % ("operation", "fn change", "raw Gram", "sym Gram"))
        for k_, v_ in per_op.items():
            log("      %-10s %14.3e %14.3e %14.3e"
                % (k_, v_["function"], v_["gram_raw"], v_["gram_sym"]))
        log("    TRUE GAUGE (scale + swap + permute)")
        log("      function changes by                       %.3e   <- must be ~0" % fn_change_gauge)
        log("      interaction spectrum changes by           %.3e   <- must be ~0" % d_gram_gauge)
        log("      naive SVD of W1a changes by               %.4f     <- must be LARGE" % d_svd_gauge)
        log("    FAKE GAUGE (scale W1a only, no compensation) -- the control")
        log("      function changes by                       %.4f     <- must be large" % fn_change_fake)
        log("      interaction spectrum changes by           %.4f     <- must be large" % d_gram_fake)
        log("    second-order operator agreement across inputs: %.4f (1.0 = constant)" % dep)
        del m, m2; torch.cuda.empty_cache()

    with open(args.out, "w") as fh:
        json.dump(rep, fh, indent=2, default=float)
    log("\nwrote %s  (%.1f min)" % (args.out, (time.time() - t0) / 60))
